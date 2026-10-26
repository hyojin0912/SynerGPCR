"""r8 - supporting counts for manuscript numbers not covered by r1-r7 (needed by reproduce.yaml).

All values are written to r8_basic_counts.csv as tidy rows (id, value, n, k, lo, hi, note).
Inputs (md5): pair table b6372d1c84f29ca8cd162259970492f4 (canonical, 396,169 pairs), Catalog_v3
  ffaadee91609672c712a0aee1df4d49a (481,240 compounds; approval = max_phase == 4), Human_MoA_Master_Integrated.csv
  (md5 in r8_inputs.csv; only for the 979-drug scope), released target_clinical_enrichment.tsv
  and candidate_shortlist.csv.
Definitions:
  tested(layer)  = compound has >= 1 pair with a non-empty L{i}_state (Active or Inactive), pair table.
  pairs with a layer state = pairs with >= 1 non-empty state among L1-L4.
  approved scope: all 2,420; in panel (= has a pair row) 932; with a curated clinical target among the 600
    GPCRs (a row in Human_MoA_Master_Integrated at one of the 600 targets) 979 .
  no L2 / no L3 = approved compound without a Tested state at that layer (pair-table states, primary).
    The Catalog_v3 variant (adds Catalog-only Inactive states) is written as `*_catalog_states` and is the
    origin of the retired value 78.4%.
  L2-L3 dependency = 2x2 Active(L2) x Active(L3) among compounds tested at BOTH layers, Fisher exact
    (conditional MLE).  Catalog_v3 states reproduce the published 9.24; pair-table states are also written.
  MoA concordance = Catalog_v3 `moa_concordance_status` within L1+L2+L4 all-Active compounds (2,580);
    OR reported both as the sample OR (a*d)/(b*c) (published 2.84) and as Fisher conditional MLE.
  same-target = compound with >= 1 pair having every panel layer Active.
  phase>=1 sensitivity = max_phase >= 1 within the union groups.
  target enrichment (released table): targets with enough_n_exp, Wilson lower bound > pooled rate.
Outputs ($SYNERGPCR_OUT): r8_basic_counts.csv, r8_inputs.csv.

Run: python reproduce/r8_basic_counts.py
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

import common as C

HMOA = C.HUMAN_MOA
ENRICH = C.ZEN + "target_clinical_enrichment.tsv"
SHORTLIST = C.ZEN + "candidate_shortlist.csv"
PANELS = {"Full_chain": ["L1", "L2", "L3", "L4"], "L1+L2+L4": ["L1", "L2", "L4"], "L1+L3+L4": ["L1", "L3", "L4"]}
ROWS = []


def add(id_, value, n=None, k=None, lo=None, hi=None, note=""):
    """Append one tidy result row."""
    ROWS.append(dict(id=id_, value=value, n=n, k=k, lo=lo, hi=hi, note=note))


def add_prop(id_, k, n, note=""):
    """Add a proportion (in percent) with Wilson CI (in percent)."""
    lo, hi = C.wilson(k, n)
    add(id_, 100.0 * k / n, n=n, k=k, lo=100 * lo, hi=100 * hi, note=note)


def pair_counts(pair):
    """Pair-table shape, pairs with a state, tested compounds per layer."""
    add("pair_rows", len(pair))
    n_comp = pair.InChIKey.nunique()
    add("pair_compounds", n_comp)
    add("pair_targets", pair.UniProt_AC.nunique())
    any_state = pair[[lay + "_state" for lay in C.LAYERS]].notna().any(axis=1)
    add("pairs_with_layer_state", int(any_state.sum()), note="rows with >= 1 non-empty L1-L4 state")
    add("pairs_without_layer_state", int((~any_state).sum()))
    add_prop("pairs_with_layer_state_pct", int(any_state.sum()), len(pair))
    for lay in C.LAYERS:
        t = pair[lay + "_state"].notna().groupby(pair.InChIKey.values).any()
        add_prop("tested_pct_" + lay, int(t.sum()), n_comp, note="compounds tested at layer / 277,544")
        add("tested_n_" + lay, int(t.sum()))


def catalog_scope(pair, cat):
    """Approved counts and the L2 / L3 data gap in three scopes, pair-table and Catalog states."""
    appr = cat[cat.approved]
    add("catalog_compounds", len(cat))
    add("approved_total", len(appr))
    panel = set(pair.InChIKey)
    a_set = set(appr.index) & panel
    add("approved_in_panel", len(a_set))
    add_prop("approved_in_panel_pct", len(a_set), len(appr))
    hm = pd.read_csv(HMOA, usecols=["Ligand_InChIKey", "GPCR_UniProt"])
    b_set = set(appr.index) & set(hm[hm.GPCR_UniProt.isin(set(pair.UniProt_AC))].Ligand_InChIKey)
    key = pair.InChIKey.values
    tested = {lay: pair[lay + "_state"].notna().groupby(key).any() for lay in ("L2", "L3")}
    scopes = {"all_approved": set(appr.index), "in_panel": a_set, "clinical_target_600": b_set}
    for name, ks in scopes.items():
        idx = pd.Index(sorted(ks))
        add("approved_" + name + "_n", len(idx))
        for lay in ("L2", "L3"):
            has = tested[lay].reindex(idx, fill_value=False)
            add_prop("no_%s_pct_%s" % (lay, name), int((~has).sum()), len(idx), note="pair-table states")
            add("no_%s_n_%s" % (lay, name), int((~has).sum()))
            has_c = cat.loc[idx, lay + "_state"].notna()
            add_prop("no_%s_pct_%s_catalog_states" % (lay, name), int((~has_c).sum()), len(idx),
                     note="Catalog_v3 states (adds Catalog-only Inactive); origin of retired values")


def dependency(pair, cat):
    """L2-L3 Active x Active association among compounds tested at both layers."""
    key = pair.InChIKey.values
    variants = {"catalog_states": (cat.L2_state, cat.L3_state, cat.index)}
    t2 = pair.L2_state.notna().groupby(key).any()
    t3 = pair.L3_state.notna().groupby(key).any()
    a2 = pair.aL2.groupby(key).any()
    a3 = pair.aL3.groupby(key).any()
    both = t2[t2 & t3.reindex(t2.index)].index
    for name in ("catalog_states", "pair_table_states"):
        if name == "catalog_states":
            s = cat[cat.L2_state.notna() & cat.L3_state.notna()]
            x, y = (s.L2_state == "Active"), (s.L3_state == "Active")
        else:
            x, y = a2.reindex(both), a3.reindex(both)
        tab = [[int((x & y).sum()), int((x & ~y).sum())], [int((~x & y).sum()), int((~x & ~y).sum())]]
        fo = C.fisher_or(tab[0][0], tab[0][0] + tab[0][1], tab[1][0], tab[1][0] + tab[1][1])
        add("L2L3_dependency_OR_" + name, fo["odds_ratio"], n=int(sum(map(sum, tab))), lo=fo["or_lo"], hi=fo["or_hi"],
            note="2x2 %s; Fisher p=%.3g" % (tab, fisher_exact(tab)[1]))
        add("L2L3_dependency_OR_sample_" + name, (tab[0][0] * tab[1][1]) / (tab[0][1] * tab[1][0]),
            note="sample OR (a*d)/(b*c); the published 9.24")
        add("L2L3_dependency_p_" + name, fisher_exact(tab)[1])
        add("L2L3_dependency_n_" + name, int(sum(map(sum, tab))))


def concordance(cat):
    """MoA concordant vs discordant within the L1+L2+L4 union pool."""
    m = cat[(cat.L1_state == "Active") & (cat.L2_state == "Active") & (cat.L4_state == "Active")]
    c = m[m.moa_concordance_status == "concordant"]
    d = m[m.moa_concordance_status == "discordant"]
    kc, nc, kd, nd = int(c.approved.sum()), len(c), int(d.approved.sum()), len(d)
    add("moa_concordant_n", nc)
    add("moa_concordant_k", kc)
    add_prop("moa_concordant_pct", kc, nc)
    add("moa_discordant_n", nd)
    add("moa_discordant_k", kd)
    add_prop("moa_discordant_pct", kd, nd)
    add("moa_OR_sample", (kc * (nd - kd)) / ((nc - kc) * kd), note="(a*d)/(b*c)")
    fo = C.fisher_or(kc, nc, kd, nd)
    add("moa_OR_fisher", fo["odds_ratio"], lo=fo["or_lo"], hi=fo["or_hi"])
    add("moa_p_fisher", fo["p_value"])


def panel_groups(pair, cat):
    """Phase>=1 sensitivity, same-target counts and Full_chain pair count."""
    flags = C.compound_flags_from_pairs(pair, cat.index)
    flags.columns = ["a" + lay for lay in C.LAYERS]
    phase = pd.to_numeric(cat.max_phase, errors="coerce")
    for name, lays in PANELS.items():
        un = flags[["a" + lay for lay in lays]].all(axis=1)
        add_prop("phase1_pct_" + name, int((phase[un] >= 1).sum()), int(un.sum()), note="max_phase >= 1")
        add("phase1_k_" + name, int((phase[un] >= 1).sum()))
        hit = pair[["a" + lay for lay in lays]].all(axis=1)
        keys = set(pair.loc[hit, "InChIKey"])
        st = pd.Series(cat.index.isin(keys), index=cat.index)
        n, k = int(st.sum()), int(cat.loc[st, "approved"].sum())
        add("same_target_n_" + name, n)
        add_prop("same_target_pct_" + name, k, n)
        add("same_target_k_" + name, k)
        if name == "Full_chain":
            add("full_chain_pairs", int(hit.sum()))


def enrichment():
    """Target prioritisation numbers from the released enrichment table."""
    te = pd.read_csv(ENRICH, sep="\t")
    e = te[te.enough_n_exp]
    pooled = float(e.baseline_pool_exp.iloc[0])
    add("target_enrichment_rows", len(te))
    add("target_enough_n", len(e))
    add("target_pooled_pct", 100 * pooled)
    add("target_wilson_lo_gt_pooled", int((e.wilson_lo_exp > e.baseline_pool_exp).sum()))
    d = te[te.GPCR_name == "DRD2"].iloc[0]
    add("DRD2_cond_approval_pct", 100 * float(d.approval_rate_cond_exp), n=int(d.n_co_active_exp), k=int(d.n_approved_exp),
        lo=100 * float(d.wilson_lo_exp), hi=100 * float(d.wilson_hi_exp))


def shortlist():
    """Rows of candidate_shortlist.csv (the retired 1,179 is a different quantity)."""
    add("candidate_shortlist_rows", len(pd.read_csv(SHORTLIST)), note="AI-enabled synergy shortlist, not 'fully covered'")


def compute():
    """Tidy table of all supporting counts (main and tests)."""
    del ROWS[:]
    pair = C.load_pair_table()
    cat = C.load_catalog()
    pair_counts(pair)
    catalog_scope(pair, cat)
    dependency(pair, cat)
    concordance(cat)
    panel_groups(pair, cat)
    enrichment()
    shortlist()
    return {"r8_basic_counts": pd.DataFrame(ROWS)}


def main():
    """Compute everything and write the tidy table."""
    C.banner("r8: supporting counts")
    inputs = pd.concat([C.check_inputs([C.PAIR, C.CATALOG]),
                        pd.DataFrame([dict(path=p, md5=C.md5(p), expected="", ok=True) for p in (HMOA, ENRICH, SHORTLIST)])],
                       ignore_index=True)
    out = compute()["r8_basic_counts"]
    print(out[["id", "value"]].to_string(index=False))
    C.save_csv(inputs, "r8_inputs.csv")
    C.save_csv(out, "r8_basic_counts.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
