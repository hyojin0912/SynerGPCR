"""r7 - three-state main-finding tables as a standalone script.

Main finding: approval tracks how many layers of a panel were TESTED (Active or Inactive),
not only how many were Active.  Tables produced, per panel L1+L2+L4 and L1+L3+L4:
  T1  approval by number of tested panel layers (0-3): n, approved, rate, Wilson 95% CI, Cochran-Armitage trend
      (scores 0-3, two-sided z), pre-specified robustness flag (rate_3 > rate_2, Wilson CIs disjoint, trend p < 0.05)
  T2  among compounds tested at all panel layers: approval by number of Active layers (0-3) and
      all-Active vs not-all-Active (Fisher conditional-MLE OR, exact CI)
  T3  per layer, approval of Active vs Inactive among compounds tested at that layer (Fisher OR)
  T4  logistic model 2: approved ~ A1..A4 + T1..T4 + log1p(n_targets_tested) + I(>=L1+L2+L4) + I(>=L1+L3+L4),
      on compounds with >= 1 tested layer (statsmodels Logit, Newton then BFGS fallback)
Definitions: universe = 481,240 InChIKeys of Catalog_v3; approved = max_phase == 4 (any source);
  Active_i / Tested_i = >= 1 pair of the compound with L{i}_state Active / non-empty in the CANONICAL pair table
  (b6372d1c...; equals the state rebuilt from the Master); n_targets_tested = number of the compound's
  pairs with >= 1 non-empty L1-L4 state; I(>=P) = all layers of P Active (inclusive).
  PRIMARY states = pair table (n = 276,607 in model 2).  SENSITIVITY states = Catalog_v3 L*_state
  (n = 277,544; adds 937 Catalog-only Inactive compounds); reported separately, never mixed.

Reference tables (optional, cell-level comparison at rtol 1e-7 if present in $SYNERGPCR_OUT/reference/): c4_main_cells.csv,
  c4_main_trend.csv, c4_allactive_vs_not.csv, c4_layer_active_vs_inactive.csv, c4_logit_or.csv, c4_logit_fit.csv (scenario S0),
  c2_logit_or.csv / c2_logit_fit.csv (model 2) and c2_pattern_cells.csv (pair_collapsed, union, approved).
Inputs (md5): pair table b6372d1c84f29ca8cd162259970492f4, Catalog_v3 ffaadee91609672c712a0aee1df4d49a.
Outputs ($SYNERGPCR_OUT): r7_main_cells.csv, r7_main_trend.csv, r7_active_layers_cells.csv,
  r7_allactive_vs_not.csv, r7_layer_active_vs_inactive.csv, r7_logit_or.csv, r7_logit_fit.csv
  (each with a `states` column: pair_table | catalog), r7_compare_summary.csv, r7_compare_cells.csv,
  r7_inputs.csv.

Run: python reproduce/r7_three_state_main.py
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import norm

import common as C

REF = C.OUT + "reference/"      # optional earlier reference tables (not distributed)

PANELS = {"L1+L2+L4": ["L1", "L2", "L4"], "L1+L3+L4": ["L1", "L3", "L4"]}
MIN_N = 30
RTOL = 1e-7


# ------------------------------------------------------------------ statistics
def rate_row(k, n):
    """n, events, rate, Wilson CI and small-n flag."""
    lo, hi = C.wilson(k, n)
    return dict(n=int(n), events=int(k), rate=k / n if n else np.nan, rate_lo=lo, rate_hi=hi, small_n=bool(n < MIN_N))


def trend_test(ks, ns, scores):
    """Cochran-Armitage trend test (two-sided z); positive z = rate rises with score."""
    ks, ns, s = (np.asarray(x, dtype=float) for x in (ks, ns, scores))
    keep = ns > 0
    ks, ns, s = ks[keep], ns[keep], s[keep]
    big_n, pbar = ns.sum(), ks.sum() / ns.sum()
    var = pbar * (1 - pbar) * ((ns * s ** 2).sum() - (ns * s).sum() ** 2 / big_n)
    if len(s) < 2 or var <= 0:
        return np.nan, np.nan
    z = (s * (ks - ns * pbar)).sum() / np.sqrt(var)
    return float(z), float(2 * norm.sf(abs(z)))


def robust_panel(r2, r3, p):
    """Pre-specified rule for one panel: rate3 > rate2, CIs disjoint, trend p < 0.05."""
    vals = [r2["rate"], r3["rate"], r2["rate_hi"], r3["rate_lo"], p]
    if any(v != v for v in vals):
        return False
    return bool(r3["rate"] > r2["rate"] and r3["rate_lo"] > r2["rate_hi"] and p < 0.05)


# ------------------------------------------------------------------ data
def compound_frame(pair, cat, states):
    """Compound flags a{L}, t{L}, n_targets_tested, approved over the catalog index.

    states = 'pair_table' (primary) or 'catalog' (sensitivity; n_targets_tested still from the pair table).
    """
    cf = cat[["approved"]].copy()
    st = pair[[lay + "_state" for lay in C.LAYERS]]
    key = pair.InChIKey.values
    for lay in C.LAYERS:
        if states == "catalog":
            s = cat[lay + "_state"]
            cf["a" + lay] = (s == "Active").to_numpy()
            cf["t" + lay] = s.notna().to_numpy()
        else:
            cf["a" + lay] = (st[lay + "_state"] == "Active").groupby(key).any().reindex(cf.index, fill_value=False).astype(bool)
            cf["t" + lay] = st[lay + "_state"].notna().groupby(key).any().reindex(cf.index, fill_value=False).astype(bool)
    anyt = st.notna().any(axis=1)
    cf["n_targets_tested"] = anyt.groupby(key).sum().reindex(cf.index).fillna(0).astype(int)
    return cf


# ------------------------------------------------------------------ tables
def table_main(cf, states):
    """T1: approval by number of tested panel layers + trend + robustness flag."""
    cells, tests = [], []
    for panel, layers in PANELS.items():
        nt = cf[["t" + lay for lay in layers]].sum(axis=1)
        rs = []
        for j in range(4):
            m = nt == j
            r = rate_row(int(cf.loc[m, "approved"].sum()), int(m.sum()))
            r.update(states=states, panel=panel, tested_layers=j)
            rs.append(r)
            cells.append(r)
        z, p = trend_test([r["events"] for r in rs], [r["n"] for r in rs], range(4))
        tests.append(dict(states=states, panel=panel, trend_z=z, trend_p=p, rate_2=rs[2]["rate"], rate_2_hi=rs[2]["rate_hi"],
                          rate_3=rs[3]["rate"], rate_3_lo=rs[3]["rate_lo"], n_2=rs[2]["n"], n_3=rs[3]["n"],
                          panel_robust=robust_panel(rs[2], rs[3], p)))
    return pd.DataFrame(cells), pd.DataFrame(tests)


def table_active_layers(cf, states):
    """T2a: among compounds tested at all panel layers, approval by number of Active layers."""
    rows = []
    for panel, layers in PANELS.items():
        tested = cf[["t" + lay for lay in layers]].all(axis=1)
        nact = cf[["a" + lay for lay in layers]].sum(axis=1)
        for j in range(4):
            m = tested & (nact == j)
            r = rate_row(int(cf.loc[m, "approved"].sum()), int(m.sum()))
            r.update(states=states, panel=panel, n_active_layers=j)
            rows.append(r)
    return pd.DataFrame(rows)


def table_allactive(cf, states):
    """T2b: all-Active vs not-all-Active among compounds tested at all panel layers."""
    rows = []
    for panel, layers in PANELS.items():
        tested = cf[["t" + lay for lay in layers]].all(axis=1)
        allact = cf[["a" + lay for lay in layers]].all(axis=1)
        ga, gn = cf[tested & allact], cf[tested & ~allact]
        f = C.fisher_or(ga.approved.sum(), len(ga), gn.approved.sum(), len(gn))
        ra, rn = rate_row(ga.approved.sum(), len(ga)), rate_row(gn.approved.sum(), len(gn))
        rows.append(dict(states=states, panel=panel, n_tested_all=int(tested.sum()), all_active_n=ra["n"],
                         all_active_k=ra["events"], all_active_rate=ra["rate"], all_active_lo=ra["rate_lo"],
                         all_active_hi=ra["rate_hi"], not_all_n=rn["n"], not_all_k=rn["events"],
                         not_all_rate=rn["rate"], not_all_lo=rn["rate_lo"], not_all_hi=rn["rate_hi"],
                         odds_ratio=f["odds_ratio"], or_lo=f["or_lo"], or_hi=f["or_hi"], p_value=f["p_value"]))
    return pd.DataFrame(rows)


def table_layers(cf, states):
    """T3: per layer, Active vs Inactive among Tested."""
    rows = []
    for lay in C.LAYERS:
        a = cf[cf["a" + lay]]
        i = cf[cf["t" + lay] & ~cf["a" + lay]]
        ra, ri = rate_row(a.approved.sum(), len(a)), rate_row(i.approved.sum(), len(i))
        f = C.fisher_or(ra["events"], ra["n"], ri["events"], ri["n"])
        rows.append(dict(states=states, layer=lay, active_n=ra["n"], active_k=ra["events"], active_rate=ra["rate"],
                         active_lo=ra["rate_lo"], active_hi=ra["rate_hi"], inactive_n=ri["n"], inactive_k=ri["events"],
                         inactive_rate=ri["rate"], inactive_lo=ri["rate_lo"], inactive_hi=ri["rate_hi"],
                         odds_ratio=f["odds_ratio"], or_lo=f["or_lo"], or_hi=f["or_hi"], p_value=f["p_value"]))
    return pd.DataFrame(rows)


def design_matrix(cf):
    """Model 2 design matrix (with constant) and outcome."""
    x = pd.DataFrame(index=cf.index)
    for lay in C.LAYERS:
        x["A" + lay[1]] = cf["a" + lay].astype(int)
    for lay in C.LAYERS:
        x["T" + lay[1]] = cf["t" + lay].astype(int)
    x["log1p_n_targets_tested"] = np.log1p(cf.n_targets_tested)
    x["I_ge_L1L2L4"] = (cf.aL1 & cf.aL2 & cf.aL4).astype(int)
    x["I_ge_L1L3L4"] = (cf.aL1 & cf.aL3 & cf.aL4).astype(int)
    return sm.add_constant(x), cf.approved.astype(int)


def fit_logit(x, y):
    """Fit Logit (Newton, then BFGS fallback); return (result, method, warnings)."""
    for method in ("newton", "bfgs"):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            res = sm.Logit(y, x).fit(method=method, maxiter=500, disp=0)
        msgs = sorted(set(str(i.message)[:120] for i in w))
        if res.mle_retvals.get("converged", False):
            return res, method, msgs
    return res, method, msgs


def table_logit(cf, states):
    """T4: logistic model 2 on compounds with >= 1 tested layer."""
    d = cf[cf[["t" + lay for lay in C.LAYERS]].any(axis=1)]
    x, y = design_matrix(d)
    res, method, msgs = fit_logit(x, y)
    ci = res.conf_int()
    rows = [dict(states=states, term=n, coef=float(res.params[n]), odds_ratio=float(np.exp(res.params[n])),
                 or_lo=float(np.exp(ci.loc[n, 0])), or_hi=float(np.exp(ci.loc[n, 1])), p_value=float(res.pvalues[n]))
            for n in x.columns]
    fit = dict(states=states, n=len(y), events=int(y.sum()), n_params=x.shape[1],
               converged=bool(res.mle_retvals.get("converged", False)), method=method,
               llf=float(res.llf), aic=float(res.aic), max_abs_se=float(res.bse.abs().max()), warnings="; ".join(msgs))
    return pd.DataFrame(rows), pd.DataFrame([fit])


# ------------------------------------------------------------------ comparison with earlier outputs
def compare_to(mine, path, key, scen_col=None, scen=None, filt=None, cols=None, label=""):
    """Cell-level comparison of `mine` with an earlier output CSV; returns (summary row, differing cells)."""
    ref = pd.read_csv(path)
    if scen_col is not None:
        ref = ref[ref[scen_col] == scen]
    if filt is not None:
        ref = ref.query(filt)
    cols = cols or [c for c in ref.columns if c in mine.columns and c not in key and c != scen_col]
    s, d = C.compare_frames(ref.reset_index(drop=True), mine.reset_index(drop=True), key, cols, rtol=RTOL)
    s.update(reference=os.path.basename(path), label=label, columns=len(cols))
    if len(d):
        d.insert(0, "reference", os.path.basename(path))
    return s, d


def compute():
    """All r7 tables (both state sources) keyed by output file stem (main and tests)."""
    pair = C.load_pair_table()
    cat = C.load_catalog()
    out = {k: [] for k in ("cells", "trend", "layers_cells", "allactive", "layer", "logit", "fit")}
    for states in ("pair_table", "catalog"):
        cf = compound_frame(pair, cat, states)
        c, t = table_main(cf, states)
        lo, fit = table_logit(cf, states)
        for k, v in (("cells", c), ("trend", t), ("layers_cells", table_active_layers(cf, states)),
                     ("allactive", table_allactive(cf, states)), ("layer", table_layers(cf, states)),
                     ("logit", lo), ("fit", fit)):
            out[k].append(v)
    tabs = {k: pd.concat(v, ignore_index=True) for k, v in out.items()}
    names = {"cells": "main_cells", "trend": "main_trend", "layers_cells": "active_layers_cells",
             "allactive": "allactive_vs_not", "layer": "layer_active_vs_inactive", "logit": "logit_or", "fit": "logit_fit"}
    return tabs, {"r7_" + names[k]: v for k, v in tabs.items()}


def write_tables(inputs, tabs):
    """Write the input md5 table and the seven result tables."""
    C.save_csv(inputs, "r7_inputs.csv")
    for k, name in (("cells", "main_cells"), ("trend", "main_trend"), ("layers_cells", "active_layers_cells"),
                    ("allactive", "allactive_vs_not"), ("layer", "layer_active_vs_inactive"),
                    ("logit", "logit_or"), ("fit", "logit_fit")):
        C.save_csv(tabs[k], "r7_%s.csv" % name)


def main():
    """Build primary (pair table) and sensitivity (catalog) tables, compare, write outputs."""
    C.banner("r7: three-state main-finding tables")
    inputs = C.check_inputs([C.PAIR, C.CATALOG])
    tabs, _ = compute()
    print(tabs["fit"][["states", "n", "events", "converged", "method"]].to_string(index=False))
    P = lambda k: tabs[k][tabs[k].states == "pair_table"]
    K = lambda k: tabs[k][tabs[k].states == "catalog"]
    if not os.path.isdir(REF):
        print("no reference tables in", REF, "- comparison skipped; tables written only")
        write_tables(inputs, tabs)
        return 0
    summ, cells = [], []
    checks = [
        (P("cells"), "c4_main_cells.csv", ["panel", "tested_layers"], "S0", None, "T1 cells vs reference S0"),
        (P("trend"), "c4_main_trend.csv", ["panel"], "S0", None, "T1 trend vs reference S0"),
        (P("allactive"), "c4_allactive_vs_not.csv", ["panel"], "S0", None, "T2b vs reference S0"),
        (P("layer"), "c4_layer_active_vs_inactive.csv", ["layer"], "S0", None, "T3 vs reference S0"),
        (P("logit"), "c4_logit_or.csv", ["term"], "S0", None, "T4 vs reference S0"),
        (P("fit"), "c4_logit_fit.csv", ["states"], "S0", None, "T4 fit vs reference S0"),
    ]
    for mine, ref, key, scen, filt, label in checks:
        if label == "T4 fit vs reference S0":
            mine = mine.assign(states="S0")
            ref_df = pd.read_csv(REF + ref).rename(columns={"scenario": "states"})
            ref_df = ref_df[ref_df.states == "S0"]
            s, d = C.compare_frames(ref_df, mine, ["states"], ["n", "events", "converged", "method"])
            s.update(reference=ref, label=label, columns=4)
        else:
            s, d = compare_to(mine, REF + ref, key, "scenario", scen, filt, label=label)
        summ.append(s)
        if len(d):
            cells.append(d)
    k_logit = K("logit").copy()
    s, d = compare_to(k_logit, REF + "c2_logit_or.csv", ["term"], "model", 2, None,
                      cols=["coef", "odds_ratio", "or_lo", "or_hi", "p_value"], label="T4 catalog vs reference model 2")
    summ.append(s)
    if len(d):
        cells.append(d)
    fit_k = K("fit").assign(model=2)
    s, d = compare_to(fit_k, REF + "c2_logit_fit.csv", ["model"], "model", 2, None, cols=["n", "events", "llf", "aic"],
                      label="T4 fit catalog vs reference model 2")
    summ.append(s)
    if len(d):
        cells.append(d)
    pat = pd.read_csv(REF + "c2_pattern_cells.csv")
    pat = pat[(pat.state_source == "pair_collapsed") & (pat.definition == "union") & (pat.endpoint == "approved")]
    pat = pat.rename(columns={"n_active_layers": "n_active_layers", "events": "events"})
    mine_pat = P("layers_cells")
    ref = pat[["panel", "n_active_layers", "n", "events", "rate", "rate_lo", "rate_hi", "small_n"]].reset_index(drop=True)
    s, d = C.compare_frames(ref, mine_pat.reset_index(drop=True), ["panel", "n_active_layers"],
                            ["n", "events", "rate", "rate_lo", "rate_hi", "small_n"], rtol=RTOL)
    s.update(reference="c2_pattern_cells.csv (pair_collapsed, union, approved)", label="T2a vs reference", columns=6)
    summ.append(s)
    if len(d):
        d.insert(0, "reference", s["reference"])
        cells.append(d)
    summary = pd.DataFrame(summ)
    print(summary[["label", "cells_compared", "cells_different", "rows_only_released", "rows_only_rebuilt", "exact"]].to_string(index=False))
    write_tables(inputs, tabs)
    C.save_csv(summary, "r7_compare_summary.csv")
    C.save_csv(pd.concat(cells, ignore_index=True) if cells else pd.DataFrame(), "r7_compare_cells.csv")
    return 0 if bool(summary.exact.all()) else 1


if __name__ == "__main__":
    sys.exit(main())
