"""Build repro/reproduce.yaml: one entry per manuscript number, and verify every entry against the saved outputs.

Each entry records: id, description, source (where the number is stated), value (the value to be reproduced:
the published value of the submitted manuscript, an earlier reference output or the
released table, see `value_origin`), input files with md5, the script (repro/rN_*.py), the output file and the
selector (query, column, reduce) that returns the number, and the status.

The script (1) writes reproduce.yaml, (2) reads each saved *.csv, applies the selector and compares with
`value` (printed decimals as recorded), writing reproduce_check.csv.  Values come from CSV files only.

Run (after r1-r8): python reproduce/build_reproduce_yaml.py
"""
import datetime
import sys

import pandas as pd
import yaml

import common as C

PAIR_Q = "states == 'pair_table'"
INPUTS = {
    "r1": [C.CATALOG, C.CHAIN_DIST, C.PAIR_CATALOG, C.MASTER, C.L2_ANNOT, C.L3_ANNOT, C.ZEN + "gpcract_3point_si.csv"],
    "r2": [C.PAIR, C.L2_ANNOT, C.L3_ANNOT, C.ZEN + "target_lookup_filled.csv", C.ZEN + "gpcract_predictions.csv"],
    "r3": [C.PAIR, C.CATALOG, C.ZEN + "gpcract_predictions.csv"],
    "r5": [C.PAIR, C.CATALOG, C.ZEN + "synergy_stats.csv", C.ZEN + "single_layer_table.csv"],
    "r6": [C.BASE + "repurposing_view_full.csv", C.ZEN + "drug_indication.csv", C.ZEN + "repurposing_view_crossfam.csv"],
    "r7": [C.PAIR, C.CATALOG],
    "r8": [C.PAIR, C.CATALOG, C.HUMAN_MOA,
           C.ZEN + "target_clinical_enrichment.tsv", C.ZEN + "candidate_shortlist.csv"],
}
SCRIPT = {"r1": "r1_three_point_si.py", "r2": "r2_tier_filter.py", "r3": "r3_augmented_counts.py",
          "r4": "r4_fig3_benchmark.py", "r5": "r5_pattern_table.py", "r6": "r6_repurposing_crossfam.py",
          "r7": "r7_three_state_main.py", "r8": "r8_basic_counts.py"}
ENTRIES = []


def add(id_, desc, value, script, stem, query, column, reduce="value", kind="count", decimals=None,
        source="published value", origin="manuscript", status="reproduced", inputs=None, note="", v1=None, scale=1.0):
    """Append one entry."""
    ENTRIES.append(dict(id=id_, description=desc, source=source, value=value, value_origin=origin, kind=kind,
                        decimals=decimals, script="repro/" + SCRIPT[script], output_file="%s.csv" % stem,
                        selector=dict(query=query, column=column, reduce=reduce, scale=scale),
                        inputs=inputs if inputs is not None else INPUTS.get(script, []), status=status,
                        note=note, manuscript_v1_value=v1))


def r8(id_, desc, value, kind="count", decimals=None, **kw):
    """Entry whose number is a row of r8_basic_counts.csv."""
    add(id_, desc, value, "r8", "r8_basic_counts", "id == %r" % id_, "value", kind=kind, decimals=decimals, **kw)


def csv(name):
    """Read an earlier official output."""
    return pd.read_csv(C.OUT + "reference/" + name)


def dataset_entries():
    """Dataset size, layer coverage, approved drugs and data gaps."""
    r8("pair_rows", "pair-level chain records", 396169)
    r8("pair_compounds", "compounds in the pair table", 277544)
    r8("pair_targets", "GPCR targets in the pair table", 600)
    r8("pairs_with_layer_state", "pairs with a layer assignment", 394600)
    r8("pairs_without_layer_state", "pairs without any layer state (excluded)", 1569)
    r8("pairs_with_layer_state_pct", "share of pairs with a layer assignment (%)", 99.6, "pct", 1)
    for lay, v in (("L1", 34.1), ("L2", 30.1), ("L3", 2.5), ("L4", 54.2)):
        r8("tested_pct_" + lay, "compounds tested at %s / 277,544 (%%)" % lay, v, "pct", 1)
    r8("catalog_compounds", "Catalog_v3 compounds", 481240, source="reference analysis")
    r8("approved_total", "approved compounds (max_phase 4, any source)", 2420)
    r8("approved_in_panel", "approved compounds with pair records", 932)
    r8("approved_in_panel_pct", "932 / 2,420 (%)", 38.5, "pct", 1)
    r8("no_L2_pct_all_approved", "approved drugs without L2 data, pair-table states (%)", 78.5, "pct", 1,
       note="denominator includes 1,488 compounds with no GPCR record")
    r8("no_L3_pct_all_approved", "approved drugs without L3 data (%)", 96.2, "pct", 1)
    r8("no_L2_pct_all_approved_catalog_states", "RETIRED 78.4%: same quantity with Catalog_v3 states", 78.4, "pct", 1,
       status="retired_value_origin", note="78.4% = Catalog_v3 states (adds Catalog-only Inactive); use 78.5%")
    r8("no_L2_pct_in_panel", "approved in panel without L2 (%)", 44.2, "pct", 1, source="reference analysis", origin="reference analysis output")
    r8("no_L3_pct_in_panel", "approved in panel without L3 (%)", 90.1, "pct", 1, source="reference analysis", origin="reference analysis output")
    r8("approved_clinical_target_600_n", "approved with a curated clinical target among the 600", 979,
       source="reference analysis", origin="reference analysis output")
    r8("no_L2_pct_clinical_target_600", "979-drug scope without L2 (%)", 67.4, "pct", 1, source="reference analysis", origin="reference analysis output")
    r8("no_L3_pct_clinical_target_600", "979-drug scope without L3 (%)", 92.6, "pct", 1, source="reference analysis", origin="reference analysis output")


def pattern_entries():
    """Single-layer table, patterns, same-target, concordance, phase 1."""
    S = "r5_single_layer_table"
    for lay, n, k in (("L1", 65755, 109), ("L2", 36546, 77), ("L3", 1812, 10), ("L4", 59592, 169)):
        add("single_%s_n" % lay, "single-layer-only compounds, %s" % lay, n, "r5", S, "layer == %r" % lay, "n_compounds")
        add("single_%s_k" % lay, "approved among single-layer-only, %s" % lay, k, "r5", S, "layer == %r" % lay, "n_approved")
    add("single_rate_min_pct", "lowest single-layer approval rate (L1, %)", 0.17, "r5", S, "layer == 'L1'",
        "approval_rate_pct", kind="pct", decimals=2)
    add("single_rate_max_pct", "highest single-layer approval rate (L3, %)", 0.55, "r5", S, "layer == 'L3'",
        "approval_rate_pct", kind="pct", decimals=2)
    P = "r5_synergy_stats"
    for pat, n, k, rate, e, si in (("Full_chain", 228, 37, 16.2, 1.2069, 13.45), ("L1+L2+L4", 2580, 165, 6.40, 0.66, 9.71),
                                   ("L1+L3+L4", 331, 43, 12.99, 0.9983, 13.01)):
        q = "chain_pattern == %r" % pat
        add("pattern_%s_n" % pat, "compounds with all layers of %s Active" % pat, n, "r5", P, q, "n_compounds")
        add("pattern_%s_k" % pat, "approved, %s" % pat, k, "r5", P, q, "n_approved")
        add("pattern_%s_rate_pct" % pat, "approval rate (%%), %s" % pat, rate, "r5", P, q, "approval_rate_pct", kind="pct",
            decimals=2 if pat != "Full_chain" else 1)
        add("pattern_%s_si" % pat, "Bliss SI, %s" % pat, si, "r5", P, q, "bliss_SI", kind="ratio", decimals=2)
    add("pattern_L1+L2+L4_ebliss_pct", "E_Bliss L1+L2+L4 (%)", 0.66, "r5", P, "chain_pattern == 'L1+L2+L4'",
        "e_bliss", kind="pct", decimals=2, scale=100.0, note="table column is a fraction; selector scale 100")
    r8("L2L3_dependency_OR_sample_catalog_states", "Full_chain L2-L3 non-independence OR (sample OR)", 9.24, "ratio", 2,
       note="reproduced only with Catalog_v3 states (pair-table states give 10.51)")
    r8("L2L3_dependency_p_catalog_states", "p of the L2-L3 Fisher test", 1.91e-63, "p")
    for pat, n, k in (("Full_chain", 163, 26), ("L1+L2+L4", 1615, 92), ("L1+L3+L4", 261, 32)):
        r8("same_target_n_" + pat, "same-target compounds, " + pat, n, source="reference analysis")
        r8("same_target_k_" + pat, "approved, same-target " + pat, k, source="reference analysis", origin="reference analysis output")
    r8("full_chain_pairs", "Full_chain pairs (same-target)", 184)
    r8("moa_concordant_n", "MoA concordant compounds (L1+L2+L4)", 385)
    r8("moa_concordant_k", "approved among concordant", 123)
    r8("moa_concordant_pct", "concordant approval rate (%)", 31.9, "pct", 1)
    r8("moa_discordant_n", "MoA discordant compounds", 176)
    r8("moa_discordant_k", "approved among discordant", 25)
    r8("moa_discordant_pct", "discordant approval rate (%)", 14.2, "pct", 1)
    r8("moa_OR_sample", "concordant vs discordant OR (sample OR)", 2.84, "ratio", 2,
       note="Fisher conditional MLE is 2.83 (moa_OR_fisher)")
    r8("moa_p_fisher", "Fisher p, concordant vs discordant", 7.56e-6, "p")
    for pat, k, n, pct in (("Full_chain", 51, 228, 22.4), ("L1+L2+L4", 268, 2580, 10.4), ("L1+L3+L4", 60, 331, 18.1)):
        r8("phase1_k_" + pat, "max_phase >= 1, %s (count)" % pat, k)
        r8("phase1_pct_" + pat, "max_phase >= 1, %s (%%)" % pat, pct, "pct", 1)


def gpcract_entries():
    """Three-point table, upgraded-only, within-pool OR (r1)."""
    rel = pd.read_csv(C.ZEN + "gpcract_3point_si.csv")
    T = "r1_gpcract_3point_si_release_patch"
    for r in rel.itertuples():
        q = "layer == %r and point == %r" % (r.layer, r.point)
        for col in ("n_pool", "n_approved", "SI", "SI_ci_lo", "SI_ci_hi", "null95", "recovery_pct"):
            v = getattr(r, col)
            if pd.isna(v):
                continue
            kind, dec = ("count", None) if col in ("n_pool", "n_approved") else ("ratio", 4 if col.startswith("SI") or col == "null95" else 1)
            add("gpcract_%s_%s_%s" % (r.layer, r.point, col), "%s %s %s" % (r.layer, r.point, col), v.item() if hasattr(v, "item") else v,
                "r1", T, q, col, kind=kind, decimals=dec, origin="released gpcract_3point_si.csv",
                note="L2 gpcract CI cells reproduced only with the inferred rounded-E patch" if (r.layer == "L2" and r.point == "gpcract" and col.startswith("SI_ci")) else "")
    add("gpcract_L2_threshold", "published L2 operating point", 0.40, "r1", T, "layer == 'L2' and point == 'gpcract'", "threshold",
        kind="ratio", decimals=2)
    add("gpcract_L3_threshold", "published L3 operating point", 0.97, "r1", T, "layer == 'L3' and point == 'gpcract'", "threshold",
        kind="ratio", decimals=2)
    U = "r1_upgraded_only"
    for lay, t, k, n, orr, lo, hi, label in (("L2", 0.50, 29, 1229, 3.21, 1.92, 5.32, "(a)/(b) 0.50"), ("L2", 0.40, 30, 1246, 3.35, 2.01, 5.54, "post-selection 0.40"),
                                              ("L3", 0.50, 73, 1249, 3.79, 2.78, 5.14, "(a) 0.50"), ("L3", 0.98, 35, 424, 4.65, 3.09, 6.84, "(b) 0.98"),
                                              ("L3", 0.97, 40, 472, 4.91, 3.34, 7.09, "post-selection 0.97")):
        q = "layer == %r and t == %s and basis == 'gated'" % (lay, t)
        tag = "%s_%s" % (lay, ("%.2f" % t))
        add("upgraded_%s_k" % tag, "upgraded-only approved, %s %s" % (lay, label), k, "r1", U, q, "up_k", source="reference analysis", origin="reference analysis output")
        add("upgraded_%s_n" % tag, "upgraded-only compounds, %s %s" % (lay, label), n, "r1", U, q, "up_n", source="reference analysis", origin="reference analysis output")
        for col, v in (("OR_vs_not_upgraded", orr), ("OR_lo", lo), ("OR_hi", hi)):
            add("upgraded_%s_%s" % (tag, col), "within-pool %s, %s %s" % (col, lay, label), v, "r1", U, q, col, kind="ratio",
                decimals=2, source="reference analysis", origin="reference analysis output")


def tier_entries():
    """104,641 / 151, tiers, 1,022, repurposing (r2, r3, r6)."""
    V = "r2_variants"
    q = "variant == 'anchorA_evidE1_mdefD1'"
    for id_, desc, v, col in (("tier_rows", "rows of gpcract_predictions.csv", 366797, "rows"),
                              ("tier_retained", "high-confidence retained predictions", 104641, "retained"),
                              ("tier_retained_targets", "targets with a retained prediction", 151, "retained_targets"),
                              ("tier_retained_compounds", "compounds with a retained prediction", 59888, "retained_compounds"),
                              ("tier_T1", "T1_anchored cells", 69696, "n_T1_anchored"),
                              ("tier_T2_within", "T2_within_family cells", 16528, "n_T2_within_family"),
                              ("tier_T2_focused", "T2_focused_crossfam cells", 18417, "n_T2_focused_crossfam"),
                              ("tier_removed_modality", "removed: modality_target_unanchored", 241444, "n_modality_target_unanchored"),
                              ("tier_removed_hub", "removed: panfamily_hub_crossfam", 20712, "n_panfamily_hub_crossfam"),
                              ("tier_hub_compounds", "pan-family hub compounds (K = 5)", 887, "hub_compounds"),
                              ("tier_edge_band_dropped", "non-binder edge-band cells dropped", 4, "edge_band_dropped"),
                              ("tier_rows_differing", "rows differing from the released table", 0, "rows_differing")):
        add(id_, desc, v, "r2", V, q, col, source="reference analysis", origin="released gpcract_predictions.csv / reports")
    R = "r2_rebuilt_tier"
    add("tier_retained_L2", "retained L2 cells", 70761, "r2", R, "is_retained and layer == 'L2'", "layer", reduce="count", source="reference analysis")
    add("tier_retained_L3", "retained L3 cells", 33880, "r2", R, "is_retained and layer == 'L3'", "layer", reduce="count", source="reference analysis")
    A = "r3_augmented_counts"
    for v, n, note in (("V0", 228, "experimental Full_chain (compound-level union)"), ("V1", 1022, "experimental-or-retained-AI, compound level"),
                       ("V2", 1014, "AI fills only untested layers"), ("V3", 429, "same-target augmented")):
        add("augmented_" + v, "four-layer compounds, " + v, n, "r3", A, "variant == %r" % v, "n_compounds", source="reference analysis",
            note=note)
    add("repurposing_rows", "cross-family repurposing records", 458, "r6", "r6_crossfam_rebuilt", "", "inchikey", reduce="count")
    add("repurposing_drugs", "approved drugs with cross-family records", 146, "r6", "r6_crossfam_rebuilt", "", "inchikey",
        reduce="nunique:inchikey")
    r8("target_enough_n", "targets with enough co-active compounds", 126)
    r8("target_wilson_lo_gt_pooled", "targets with Wilson lower bound > pooled rate", 28)
    r8("target_pooled_pct", "pooled approval rate (%)", 1.40, "pct", 2)
    r8("DRD2_cond_approval_pct", "DRD2 conditional approval rate (%)", 3.71, "pct", 2)
    r8("candidate_shortlist_rows", "candidate_shortlist.csv rows (NOT the retired 'fully covered 1,179')", 1179,
       status="informational")


def benchmark_entries():
    """Fig. 3 held-out benchmark (r4)."""
    M = "r4_benchmark_metrics"
    dep = {"L2": "L2_v2_clinical/predictions_test.csv", "L3": "L3_v1_clinical_egnn/predictions_test.csv"}
    abl = "L2_v2_clinical/ablation/withoutInactives/predictions_test.csv"
    ins = lambda f: [C.RESULTS + f]
    for lay, v1, v, n in (("L2", 0.875, 0.882, 395), ("L3", 0.834, 0.833, 83)):
        q = "file == %r" % dep[lay]
        add("fig3_n_" + lay, "held-out n, %s" % lay, n, "r4", M, q, "n_label12", source="published value", inputs=ins(dep[lay]))
        add("fig3_bacc_" + lay, "direction BACC of the deployed %s model (3 dp)" % lay, v, "r4", M, q, "dir_bacc_3dp", kind="ratio",
            decimals=3, status="differs_from_v1", v1=v1, inputs=ins(dep[lay]), source="reference analysis",
            note="manuscript v1 states %s; the deployed model gives %s" % (v1, v))
    add("fig3_bacc_L2_withoutInactives", "direction BACC of the withoutInactives ablation (source of the v1 0.875)", 0.875, "r4", M,
        "file == %r" % abl, "dir_bacc_3dp", kind="ratio", decimals=3, inputs=ins(abl), source="reference analysis",
        note="not the deployed model; denovo predictions match it for 53.7% of pairs")
    for lay, acc, c3, nb in (("L2", 0.868, 0.656, 280), ("L3", 0.819, 0.422, 38)):
        q = "file == %r" % dep[lay]
        add("fig3_diracc_" + lay, "direction accuracy, %s" % lay, acc, "r4", M, q, "dir_acc", kind="ratio", decimals=3, inputs=ins(dep[lay]),
            source="reference analysis", origin="reference analysis output")
        add("fig3_cls3_" + lay, "3-class accuracy, %s" % lay, c3, "r4", M, q, "cls3_acc", kind="ratio", decimals=3, inputs=ins(dep[lay]),
            source="reference analysis", origin="reference analysis output")
        add("fig3_called_binder_" + lay, "benchmark rows called binder, %s" % lay, nb, "r4", M, q, "n_called_binder", inputs=ins(dep[lay]),
            source="reference analysis", origin="reference analysis output")
    CURVES = "r4_accuracy_coverage"
    for model, lay, n90 in (("L2_v2_clinical", "L2", 330), ("L3_v1_clinical_egnn", "L3", 65)):
        add("fig3_cov_%s_t0.90_n" % lay, "benchmark rows kept at confidence_raw >= 0.90, %s" % lay, n90, "r4", CURVES,
            "model == %r and threshold == 0.9" % model, "n_kept", origin="reference analysis output", source="reference analysis",
            inputs=ins(dep[lay]))


def threestate_entries():
    """Three-state main finding (r7): values from the reference three-state outputs."""
    cells = csv("c4_main_cells.csv")
    cells = cells[cells.scenario == "S0"]
    Mc = "r7_main_cells"
    for r in cells.itertuples():
        q = "%s and panel == %r and tested_layers == %d" % (PAIR_Q, r.panel, r.tested_layers)
        add("tested_%s_%d_n" % (r.panel, r.tested_layers), "compounds tested at %d panel layers, %s" % (r.tested_layers, r.panel),
            int(r.n), "r7", Mc, q, "n", source="reference analysis", origin="reference analysis output")
        add("tested_%s_%d_k" % (r.panel, r.tested_layers), "approved, %d tested layers, %s" % (r.tested_layers, r.panel), int(r.events),
            "r7", Mc, q, "events", source="reference analysis", origin="reference analysis output")
        if r.tested_layers >= 2:
            add("tested_%s_%d_rate_pct" % (r.panel, r.tested_layers), "approval rate (%%), %d tested layers, %s" % (r.tested_layers, r.panel),
                round(100 * r.rate, 2), "r7", Mc, q, "rate", kind="pct", decimals=2, source="reference analysis", origin="reference analysis output",
                scale=100.0)
    tr = csv("c4_main_trend.csv")
    tr = tr[tr.scenario == "S0"]
    for r in tr.itertuples():
        q = "%s and panel == %r" % (PAIR_Q, r.panel)
        add("trend_z_" + r.panel, "Cochran-Armitage z over tested layers, %s" % r.panel, float(r.trend_z), "r7", "r7_main_trend", q,
            "trend_z", kind="ratio", source="reference analysis", origin="reference analysis output",
            note="negative: the 0-tested group has a higher rate than the 1-tested group ")
        add("trend_p_" + r.panel, "trend p, %s" % r.panel, float(r.trend_p), "r7", "r7_main_trend", q, "trend_p", kind="p",
            source="reference analysis", origin="reference analysis output")
    aa = csv("c4_allactive_vs_not.csv")
    aa = aa[aa.scenario == "S0"]
    for r in aa.itertuples():
        q = "%s and panel == %r" % (PAIR_Q, r.panel)
        for col in ("all_active_n", "all_active_k", "not_all_n", "not_all_k"):
            add("allactive_%s_%s" % (r.panel, col), "%s, %s" % (col, r.panel), int(getattr(r, col)), "r7", "r7_allactive_vs_not", q, col,
                source="reference analysis", origin="reference analysis output")
        for col in ("odds_ratio", "or_lo", "or_hi"):
            add("allactive_%s_%s" % (r.panel, col), "all-Active vs not-all-Active %s, %s" % (col, r.panel), float(getattr(r, col)), "r7",
                "r7_allactive_vs_not", q, col, kind="ratio", source="reference analysis", origin="reference analysis output")
    la = csv("c4_layer_active_vs_inactive.csv")
    la = la[la.scenario == "S0"]
    for r in la.itertuples():
        q = "%s and layer == %r" % (PAIR_Q, r.layer)
        for col in ("odds_ratio", "or_lo", "or_hi"):
            add("layer_%s_%s" % (r.layer, col), "Active vs Inactive among tested, %s %s" % (r.layer, col), float(getattr(r, col)), "r7",
                "r7_layer_active_vs_inactive", q, col, kind="ratio", source="reference analysis", origin="reference analysis output")
    lo = csv("c4_logit_or.csv")
    lo = lo[lo.scenario == "S0"]
    for r in lo.itertuples():
        if r.term == "const":
            continue
        q = "%s and term == %r" % (PAIR_Q, r.term)
        for col in ("odds_ratio", "or_lo", "or_hi"):
            add("logit_pair_%s_%s" % (r.term, col), "logistic model 2 %s, %s (pair-table states)" % (col, r.term), float(getattr(r, col)),
                "r7", "r7_logit_or", q, col, kind="ratio", source="reference analysis", origin="reference analysis output")
    fit = csv("c4_logit_fit.csv")
    fit = fit[fit.scenario == "S0"].iloc[0]
    add("logit_pair_n", "model 2 compounds (pair-table states)", int(fit.n), "r7", "r7_logit_fit", PAIR_Q, "n", source="reference analysis", origin="reference analysis output")
    add("logit_pair_events", "model 2 approved events", int(fit.events), "r7", "r7_logit_fit", PAIR_Q, "events", source="reference analysis", origin="reference analysis output")
    c2 = csv("c2_logit_or.csv")
    c2 = c2[(c2.model == 2) & c2.term.isin(["I_ge_L1L2L4", "I_ge_L1L3L4", "T2", "T4", "log1p_n_targets_tested"])]
    for r in c2.itertuples():
        for col in ("odds_ratio", "or_lo", "or_hi"):
            add("logit_catalog_%s_%s" % (r.term, col), "model 2 %s, %s (Catalog_v3 states, sensitivity)" % (col, r.term), float(getattr(r, col)),
                "r7", "r7_logit_or", "states == 'catalog' and term == %r" % r.term, col, kind="ratio", source="reference analysis",
                origin="reference analysis output", status="sensitivity")
    add("logit_catalog_n", "model 2 compounds (Catalog_v3 states)", 277544, "r7", "r7_logit_fit", "states == 'catalog'", "n", source="reference analysis",
        origin="reference analysis output", status="sensitivity")


def non_computable():
    """Manuscript items that have no retained generating code or an unresolved definition."""
    return [
        dict(id="sources_10", text="10 data sources and versions", reason="descriptive text; versions are not computed"),
        dict(id="raw_records_1753921", text="1,753,921 original records", reason="record definition unresolved : the Master has "
             "1,727,197 de-duplicated tuples"),
        dict(id="aripiprazole_20", text="Aripiprazole case: 20 GPCRact supplements", reason="no retained code or table located; DRD2 3.71% is entry DRD2_cond_approval_pct"),
        dict(id="moa_conflict_425", text="425 compounds excluded for MoA conflicts", reason="not located in any retained script or output"),
        dict(id="exp_assay_moa_0873", text="experimental assay MoA agreement 0.873", reason="not located; 0.873 coincides with the withoutInactives direction accuracy (0.8734) but the stated quantity differs"),
        dict(id="dois", text="Zenodo / GitHub identifiers", reason="text"),
    ]


def verify():
    """Apply every selector to the saved CSVs; returns a DataFrame (one row per entry)."""
    cache, rows = {}, []
    for e in ENTRIES:
        stem = e["output_file"]
        if stem not in cache:
            cache[stem] = pd.read_csv(C.OUT + stem)
        sel = e["selector"]
        try:
            got = C.select_value(cache[stem], sel["query"], sel["column"], sel["reduce"])
        except Exception as exc:  # noqa: BLE001 - reported in the check table
            rows.append(dict(id=e["id"], expected=e["value"], reproduced=None, match=False, error=str(exc)[:200]))
            continue
        got = float(got) * sel["scale"] if sel["scale"] != 1.0 else got
        rows.append(dict(id=e["id"], expected=e["value"], reproduced=got,
                         match=C.values_match(e["kind"], e["value"], got, e["decimals"]), error=""))
    return pd.DataFrame(rows)


def add_md5(entries):
    """Replace input path lists by {path, md5} dicts."""
    for e in entries:
        e["inputs"] = [dict(name=C.input_name(p), md5=C.md5(p)) for p in e["inputs"]]


def main():
    """Build, verify and write reproduce.yaml and the check table."""
    dataset_entries()
    pattern_entries()
    gpcract_entries()
    tier_entries()
    benchmark_entries()
    threestate_entries()
    check = verify()
    bad = check[~check.match]
    print("entries:", len(ENTRIES), "match:", int(check.match.sum()), "mismatch:", len(bad))
    if len(bad):
        print(bad.to_string(index=False))
    C.save_csv(check, "reproduce_check.csv")
    add_md5(ENTRIES)
    doc = dict(meta=dict(generated=str(datetime.date.today()), python="3.9",
                         note="value = value to reproduce; value_origin says where it comes from; manuscript_v1_value is set only where "
                              "the reproduced value differs from the submitted manuscript"),
               entries=ENTRIES, not_computable=non_computable())
    with open(C.OUT + "reproduce.yaml", "w") as fh:
        yaml.safe_dump(doc, fh, sort_keys=False, allow_unicode=True, width=120)
    print("wrote", C.OUT + "reproduce.yaml")
    return 0 if not len(bad) else 1


if __name__ == "__main__":
    sys.exit(main())
