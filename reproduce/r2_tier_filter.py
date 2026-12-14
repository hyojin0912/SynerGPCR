"""r2 - rebuild is_retained / tier / removed_reason of gpcract_predictions.csv from the STEP5 rules.

Published file to reproduce (cell level on the three columns):
  Zenodo: gpcract_predictions.csv  (md5 b35416fa19100a5333d74ca3db3db615;
  366,797 rows; retained 104,641 at 151 targets).  The build scripts (/tmp/step5drev2.py,
  /tmp/step5drev3.py, step5e1.py) are not retained, so the rules are taken from the reports
  STEP0p5_ai_inventory, STEP5d_rev_family_anchored_tier, STEP5d_rev2_panfamily_hub_tier,
  STEP5d_rev3_target_side_hub, STEP5e1_tier_canonical and STEP5e2_fix (target_analysis/).

Rules implemented:
  U  DB-load universe = cells of synergpcr_annotation_L2 (confidence_raw >= 0.40) and _L3 (>= 0.97)
     with binding_prob >= 0.5 (binder gate), target in the 600-GPCR scope of the pair table,
     compound in the 277,544-compound panel, and the pair's L2 / L3 state NA in the pair table
     (pair absent or state empty).  366,801 cells expected (STEP0p5).
  T1 anchored: the (compound, target) pair has an experimental Active at the pair.
  family(target) = gpcr_family of target_lookup.csv; evidenced_families(c) = families of targets where c
     has >= 1 experimental Active.
  T2_within_family: de novo cell whose target family is in evidenced_families(c).
  hub(c): number of distinct families among c's de novo cross-family cells (family not in
     evidenced_families(c); targets GLP1R, PTH1R, CRHR2 ignored) >= K = 5.
  T2_focused_crossfam: de novo cross-family cell of a non-hub compound.
  REMOVED panfamily_hub_crossfam: de novo cross-family cell of a hub compound.
  Modality set M (14 targets: TSHR, FSHR, LHCGR, GLP1R, GCGR, GIPR, PTH1R, GLP2R, CRHR1, CRHR2, VIPR1,
     VIPR2, CALCR, CALCRL): a cell at an M target is kept (T1) only if anchored to a defined-layer
     (L1/L2/L3) experiment, otherwise REMOVED modality_target_unanchored (rev3 Option B).
  Fix (STEP5e2): retained cells with predicted_moa == 'non-binder' (4 cells) are dropped.
Ambiguous points are run as variants and all are reported (nothing is chosen silently):
  anchor  A = pair-table Active in any of L1-L4 at the pair;  B = Master Active-MoA record in any layer
            incl. Unknown at the pair
  evid    E1 = pair-table Active L1-L4;  E2 = pair-table Active L1-L3;  E3 = Master Active-MoA, any layer
  mdef    D1 = pair-table Active L1-L3 at the pair;  D2 = Master Active-MoA in Layer 1-3 at the pair

Inputs (md5): pair table b6372d1c..., Master a8487ac1..., annotation L2 d13083c3..., L3 ba734410...,
  target_lookup_filled.csv (released lookup; md5 in r2_inputs.csv), released predictions (compare).
Outputs ($SYNERGPCR_OUT): r2_variants.csv, r2_rebuilt_tier.csv (best variant),
  r2_row_diffs.csv, r2_diff_summary.csv, r2_inputs.csv.

Run: python reproduce/r2_tier_filter.py
"""
import itertools
import sys

import numpy as np
import pandas as pd

import common as C
import tier_filter as TF    # pipeline/07_derived_views/

ACTIVE_MOA = {"Binder", "Agonist", "Antagonist", "Inverse Agonist", "Partial Agonist", "PAM", "NAM"}
DEFINED_LAYERS = ["Layer 1 (Binding)", "Layer 2 (Proximal)", "Layer 3 (Biased)"]
TARGET_LOOKUP = C.ZEN + TF.TARGET_LOOKUP
KEY = TF.KEY
EXPECTED_COUNTS = dict(universe=366801, rows_after_fix=366797, retained=104641, T1_anchored=69696,
                       T2_within_family=16528, T2_focused_crossfam=18417,
                       modality_target_unanchored=241444, panfamily_hub_crossfam=20712)


def pair_evidence_master(scope, panel):
    """Pair-level Active-MoA flags from the Master: any layer (incl. Unknown) and Layer 1-3."""
    m = pd.read_csv(C.MASTER, usecols=["Ligand_InChIKey", "GPCR_UniProt", "Assay_Layer", "MoA"]).rename(
        columns={"Ligand_InChIKey": "InChIKey", "GPCR_UniProt": "UniProt_AC"})
    m = m[m.MoA.isin(ACTIVE_MOA) & m.UniProt_AC.isin(scope) & m.InChIKey.isin(panel)]
    m = m.assign(act_def=m.Assay_Layer.isin(DEFINED_LAYERS))
    ev = m.groupby(["InChIKey", "UniProt_AC"]).act_def.agg(["size", "max"]).reset_index()
    ev.columns = ["InChIKey", "UniProt_AC", "n", "act_def"]
    ev["act_any"] = True
    return ev[["InChIKey", "UniProt_AC", "act_any", "act_def"]]


def compare_with_release(rebuilt, released):
    """Row-level agreement on is_retained / tier / removed_reason; returns (summary, differing rows)."""
    rel = released[KEY + ["is_retained", "tier", "removed_reason"]].copy()
    reb = rebuilt[KEY + ["is_retained", "tier", "removed_reason"]].copy()
    for df in (rel, reb):
        df["removed_reason"] = df.removed_reason.fillna("(none)")
    m = rel.merge(reb, on=KEY, how="outer", suffixes=("_rel", "_reb"), indicator=True)
    both = m[m._merge == "both"]
    bad = both[(both.tier_rel != both.tier_reb) | (both.is_retained_rel != both.is_retained_reb)
               | (both.removed_reason_rel != both.removed_reason_reb)]
    only = m[m._merge != "both"]
    summ = dict(rows_released=len(rel), rows_rebuilt=len(reb), rows_only_released=int((m._merge == "left_only").sum()),
                rows_only_rebuilt=int((m._merge == "right_only").sum()), rows_both=len(both),
                rows_differing=len(bad), rows_agreeing=len(both) - len(bad),
                agreement_pct=100.0 * (len(both) - len(bad)) / len(rel))
    summ["exact"] = bool(len(bad) == 0 and len(only) == 0)
    return summ, pd.concat([bad, only], ignore_index=True)


def variant_row(label, fixed, n_fix, full_counts, n_hub, summ, released):
    """One line of the variants table."""
    ret = fixed[fixed.is_retained]
    row = dict(variant=label, edge_band_dropped=n_fix, rows=len(fixed), retained=int(fixed.is_retained.sum()),
               retained_targets=ret.UniProt_AC.nunique(), retained_compounds=ret.InChIKey.nunique(),
               hub_compounds=n_hub, **{"n_" + k: v for k, v in fixed.tier.value_counts().to_dict().items()})
    rr = fixed.removed_reason.value_counts().to_dict()
    row.update({"n_" + str(k): v for k, v in rr.items()})
    row.update(summ)
    return row


def evidence_column_agreement(best, released):
    """Agreement of the rebuilt evidenced_families with the released column (diagnostic)."""
    m = released[KEY + ["evidenced_families"]].merge(best[KEY + ["evidenced_families"]], on=KEY, suffixes=("_rel", "_reb"))
    same = (m.evidenced_families_rel == m.evidenced_families_reb) | (m.evidenced_families_rel.isna() & m.evidenced_families_reb.isna())
    return int(same.sum()), len(m)


def compute_primary():
    """Primary variant (anchor A, evid E1, mdef D1: pair table only) -> {file stem: DataFrame} for the tests."""
    pair = C.load_pair_table()
    fam, m_ac, ignored_ac = TF.load_lookups()
    cells = TF.build_universe(pair)
    pt_ev = TF.pair_evidence_pair_table(pair)
    fixed, n_fix, full_counts, n_hub = TF.run_variant(cells, fam, m_ac, ignored_ac, pt_ev, None, "A", "E1", "D1")
    released = pd.read_csv(C.ZEN + "gpcract_predictions.csv")
    summ, _ = compare_with_release(fixed, released)
    var = pd.DataFrame([variant_row("anchorA_evidE1_mdefD1", fixed, n_fix, full_counts, n_hub, summ, released)])
    return {"r2_rebuilt_tier": fixed, "r2_variants": var}


def main():
    """Run all variants, compare with the release, write outputs."""
    C.banner("r2: tier / is_retained / removed_reason rebuild")
    pair = C.load_pair_table()
    inputs = C.check_inputs([C.PAIR, C.MASTER, C.L2_ANNOT, C.L3_ANNOT, C.ZEN + "gpcract_predictions.csv"])
    extra = pd.DataFrame([dict(path=TARGET_LOOKUP, md5=C.md5(TARGET_LOOKUP), expected="", ok=True)])
    inputs = pd.concat([inputs, extra], ignore_index=True)
    fam, m_ac, ignored_ac = TF.load_lookups()
    released = pd.read_csv(C.ZEN + "gpcract_predictions.csv")
    cells = TF.build_universe(pair)
    print("universe cells:", len(cells), "expected", EXPECTED_COUNTS["universe"], "; per layer",
          cells.layer.value_counts().to_dict(), "; cells with NaN family:", int(cells.merge(fam, on="UniProt_AC").family.isna().sum()))
    scope, panel = set(pair.UniProt_AC), set(pair.InChIKey)
    pt_ev = TF.pair_evidence_pair_table(pair)
    ms_ev = pair_evidence_master(scope, panel)
    rows, results = [], {}
    for anchor, evid_v, mdef in itertools.product("AB", ("E1", "E2", "E3"), ("D1", "D2")):
        label = "anchor%s_evid%s_mdef%s" % (anchor, evid_v, mdef)
        fixed, n_fix, full_counts, n_hub = TF.run_variant(cells, fam, m_ac, ignored_ac, pt_ev, ms_ev, anchor, evid_v, mdef)
        summ, bad = compare_with_release(fixed, released)
        rows.append(variant_row(label, fixed, n_fix, full_counts, n_hub, summ, released))
        results[label] = (fixed, bad, summ)
        print(label, "retained", rows[-1]["retained"], "differing rows", summ["rows_differing"],
              "only rel/reb", summ["rows_only_released"], summ["rows_only_rebuilt"])
    variants = pd.DataFrame(rows).sort_values(["exact", "rows_differing"], ascending=[False, True])
    best_label = variants.iloc[0].variant
    fixed, bad, summ = results[best_label]
    n_ok, n_all = evidence_column_agreement(fixed, released)
    print("best variant:", best_label, summ, "evidenced_families column agreement %d/%d" % (n_ok, n_all))
    summ_df = pd.DataFrame([dict(best_variant=best_label, evidenced_families_agree=n_ok,
                                 evidenced_families_compared=n_all, **summ)])
    C.save_csv(inputs, "r2_inputs.csv")
    C.save_csv(variants, "r2_variants.csv")
    C.save_csv(summ_df, "r2_diff_summary.csv")
    C.save_csv(bad, "r2_row_diffs.csv")
    keep = KEY + ["binding_prob", "confidence_raw", "predicted_moa", "anchored", "anchored_def", "is_M",
                  "in_evid", "denovo_crossfam_span", "hub", "tier", "removed_reason", "is_retained"]
    C.save_csv(fixed[keep], "r2_rebuilt_tier.csv")
    return 0 if summ["exact"] else 1


if __name__ == "__main__":
    sys.exit(main())
