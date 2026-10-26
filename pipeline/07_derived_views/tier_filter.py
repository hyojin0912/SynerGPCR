"""Tier filter of the GPCRact predictions: is_retained / tier / removed_reason / evidenced_families.

Producer of the retained set of ``gpcract_predictions.csv`` (366,797 rows; 104,641 retained at
151 targets, 59,888 compounds).  The scripts that wrote the released column were not retained;
the rules below are taken from the step reports in ``pipeline/reports/`` (STEP5e1_tier_canonical,
STEP5e2_fix, STEP5e2_stat_recompute) and reproduce the released tier, is_retained,
removed_reason and evidenced_families columns for all 366,797 rows.

Rules
  U  universe = cells of the L2 annotation (confidence_raw >= config.L2_T) and the L3 annotation
     (>= config.L3_T) with binding_prob >= config.BINDER_GATE_MIN_PROB, target in the 600-GPCR
     scope of the pair table, compound in its 277,544-compound panel, and the pair's state at
     that layer empty in the pair table (366,801 cells).
  T1 anchored: the compound-target pair has an experimental Active at any layer.
  family(target) = gpcr_family of the target lookup; evidenced_families(c) = families of the
     targets where compound c has an experimental Active at any layer.
  T2_within_family: de novo cell whose target family is in evidenced_families(c).
  hub(c): c has de novo cross-family cells (family not in evidenced_families(c); targets GLP1R,
     PTH1R, CRHR2 ignored) in >= K_HUB = 5 distinct families.
  T2_focused_crossfam: de novo cross-family cell of a non-hub compound.
  REMOVED panfamily_hub_crossfam: de novo cross-family cell of a hub compound.
  Modality targets (14, MODALITY_GENES): a cell is kept (T1) only if the pair has an Active at
     L1-L3; otherwise REMOVED modality_target_unanchored.
  Edge-band fix: retained cells with predicted_moa == 'non-binder' (4 cells at binding_prob = 0.5)
     are dropped (366,801 -> 366,797 rows).

Inputs (read-only; ``config.input_path``): compound_chain_summary.csv,
synergpcr_annotation_L2.csv, synergpcr_annotation_L3.csv, target_lookup_filled.csv.
Output: ``$SYNERGPCR_OUT/gpcract_predictions_tier.csv`` (default ``./output``).

Run: python pipeline/07_derived_views/tier_filter.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))   # pipeline/config.py
import config  # noqa: E402

K_HUB = 5
MODALITY_GENES = ["TSHR", "FSHR", "LHCGR", "GLP1R", "GCGR", "GIPR", "PTH1R", "GLP2R", "CRHR1", "CRHR2",
                  "VIPR1", "VIPR2", "CALCR", "CALCRL"]
SPAN_IGNORED_GENES = ["GLP1R", "PTH1R", "CRHR2"]
KEY = ["InChIKey", "UniProt_AC", "layer"]
TARGET_LOOKUP = "target_lookup_filled.csv"


# ------------------------------------------------------------------ inputs
def load_pair_table(path=None):
    """Pair table with boolean Active columns aL1..aL4."""
    df = pd.read_csv(path or config.input_path("compound_chain_summary.csv"), low_memory=False)
    for lay in config.LAYERS:
        df["a" + lay] = df[lay + "_state"] == "Active"
    return df


def load_lookups():
    """Family lookup (UniProt_AC, family) and the modality / span-ignored target sets."""
    tl = pd.read_csv(config.input_path(TARGET_LOOKUP))
    fam = tl[["UniProt_AC", "gpcr_family"]].rename(columns={"gpcr_family": "family"})
    gene2ac = tl.dropna(subset=["gene_name"]).drop_duplicates("gene_name").set_index("gene_name").UniProt_AC
    assert all(g in gene2ac.index for g in MODALITY_GENES), "modality target missing from lookup"
    return fam, set(gene2ac[MODALITY_GENES]), set(gene2ac[SPAN_IGNORED_GENES])


# ------------------------------------------------------------------ universe
def gated_cells(annot, layer, thr, scope, panel, pair):
    """Gated cells of one layer inside scope and panel whose pair-layer state is empty."""
    g = annot[(annot.confidence_raw >= thr) & config.passes_binder_gate(annot.binding_prob)
              & annot.UniProt_AC.isin(scope) & annot.InChIKey.isin(panel)].copy()
    st = pair[["InChIKey", "UniProt_AC", layer + "_state"]]
    m = g.merge(st, on=["InChIKey", "UniProt_AC"], how="left")
    m = m[m[layer + "_state"].isna()].drop(columns=[layer + "_state"])
    m["layer"] = layer
    return m


def build_universe(pair):
    """DB-load universe (rule U)."""
    scope, panel = set(pair.UniProt_AC), set(pair.InChIKey)
    l2 = pd.read_csv(config.input_path("synergpcr_annotation_L2.csv"))
    l3 = pd.read_csv(config.input_path("synergpcr_annotation_L3.csv"))
    return pd.concat([gated_cells(l2, "L2", config.L2_T, scope, panel, pair),
                      gated_cells(l3, "L3", config.L3_T, scope, panel, pair)], ignore_index=True)


# ------------------------------------------------------------------ evidence
def pair_evidence_pair_table(pair):
    """Pair-level Active flags from the pair table: any L1-L4 (act_any) and any L1-L3 (act_def)."""
    ev = pair[["InChIKey", "UniProt_AC"]].copy()
    ev["act_any"] = pair[["aL1", "aL2", "aL3", "aL4"]].any(axis=1).values
    ev["act_def"] = pair[["aL1", "aL2", "aL3"]].any(axis=1).values
    return ev[ev.act_any]


def evidenced_families(ev, flag, fam):
    """Per compound: frozenset of families of targets with `flag` evidence."""
    e = ev[ev[flag]][["InChIKey", "UniProt_AC"]].merge(fam, on="UniProt_AC")
    e = e.dropna(subset=["family"])
    return e.groupby("InChIKey").family.agg(lambda s: frozenset(s))


# ------------------------------------------------------------------ tiering
def tier_cells(cells, fam, m_ac, ignored_ac, anchor_any, anchor_def, evid):
    """Apply the tier rules; returns the cells frame with tier / removed_reason columns.

    anchor_any / anchor_def: sets of (InChIKey, UniProt_AC) for the anchored and defined-anchored test.
    evid: Series InChIKey -> frozenset of evidenced families.
    """
    d = cells.merge(fam, on="UniProt_AC", how="left")
    keys = list(zip(d.InChIKey, d.UniProt_AC))
    d["anchored"] = [k in anchor_any for k in keys]
    d["anchored_def"] = [k in anchor_def for k in keys]
    d["is_M"] = d.UniProt_AC.isin(m_ac)
    ev_sets = d.InChIKey.map(evid)
    d["in_evid"] = [(isinstance(s, frozenset) and f in s) for s, f in zip(ev_sets, d.family)]
    d["evidenced_families"] = [";".join(sorted(s)) if isinstance(s, frozenset) else np.nan for s in ev_sets]
    cross = (~d.anchored) & (~d.in_evid) & (~d.UniProt_AC.isin(ignored_ac))
    span = d[cross].groupby("InChIKey").family.nunique()
    d["denovo_crossfam_span"] = d.InChIKey.map(span).fillna(0).astype(int)
    d["hub"] = d.denovo_crossfam_span >= K_HUB
    tier = np.where(d.anchored, "T1_anchored",
                    np.where(d.in_evid, "T2_within_family",
                             np.where(d.hub, "REMOVED", "T2_focused_crossfam")))
    reason = np.where((tier == "REMOVED"), "panfamily_hub_crossfam", None)
    m_un = d.is_M & ~d.anchored_def
    tier = np.where(m_un, "REMOVED", np.where(d.is_M & d.anchored_def, "T1_anchored", tier))
    reason = np.where(m_un, "modality_target_unanchored", np.where(d.is_M & d.anchored_def, None, reason))
    d["tier"], d["removed_reason"] = tier, reason
    d["is_retained"] = d.tier != "REMOVED"
    return d


def apply_edge_band_fix(d):
    """Drop retained cells whose predicted_moa is 'non-binder'; returns (frame, number dropped)."""
    drop = d.is_retained & (d.predicted_moa == "non-binder")
    return d[~drop].copy(), int(drop.sum())


def run_variant(cells, fam, m_ac, ignored_ac, pt_ev, ms_ev, anchor, evid_v, mdef):
    """One (anchor, evidence, modality-anchor) variant -> (tiered frame, fix count, tier counts, hubs).

    The released table is the primary variant (anchor "A", evidence "E1", mdef "D1"), which needs
    only the pair table (`ms_ev` may be None).  Variants "B" / "E3" / "D2" use Master-derived
    evidence `ms_ev` and are kept for sensitivity analyses (see reproduce/r2_tier_filter.py).
    """
    ev_any = pt_ev if anchor == "A" else ms_ev
    anchor_any = set(zip(ev_any.InChIKey, ev_any.UniProt_AC))
    ev_def_src = pt_ev if mdef == "D1" else ms_ev
    adef = ev_def_src[ev_def_src.act_def]
    anchor_def = set(zip(adef.InChIKey, adef.UniProt_AC))
    if evid_v == "E1":
        evid = evidenced_families(pt_ev, "act_any", fam)
    elif evid_v == "E2":
        evid = evidenced_families(pt_ev, "act_def", fam)
    else:
        evid = evidenced_families(ms_ev, "act_any", fam)
    d = tier_cells(cells, fam, m_ac, ignored_ac, anchor_any, anchor_def, evid)
    full_counts = d.tier.value_counts().to_dict()
    fixed, n_fix = apply_edge_band_fix(d)
    return fixed, n_fix, full_counts, int(d[d.hub].InChIKey.nunique())


def build_tiers():
    """Primary tier table (pair table evidence only) -> (frame, edge-band cells dropped)."""
    pair = load_pair_table()
    fam, m_ac, ignored_ac = load_lookups()
    cells = build_universe(pair)
    pt_ev = pair_evidence_pair_table(pair)
    fixed, n_fix, _, _ = run_variant(cells, fam, m_ac, ignored_ac, pt_ev, None, "A", "E1", "D1")
    return fixed, n_fix


def main():
    """Write the tier table and print the headline counts."""
    fixed, n_fix = build_tiers()
    keep = KEY + ["binding_prob", "confidence_raw", "predicted_moa", "tier", "removed_reason", "is_retained",
                  "evidenced_families"]
    config.OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = config.OUT_DIR / "gpcract_predictions_tier.csv"
    fixed[keep].to_csv(out, index=False)
    ret = fixed[fixed.is_retained]
    print("rows %d (edge-band cells dropped: %d); retained %d at %d targets, %d compounds" % (
        len(fixed), n_fix, len(ret), ret.UniProt_AC.nunique(), ret.InChIKey.nunique()))
    print(fixed.tier.value_counts().to_string())
    print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
