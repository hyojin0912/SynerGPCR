"""Three-point GPCRact table (baseline / GPCRact / ceiling) with the binder gate.

Producer of ``gpcract_3point_si.csv`` as released (published L2 row: 3,826 compounds, 195
approved, SI 7.74, null95 7.26; L3 row: 803 / 83, SI 10.35, null95 7.36).  The original
script that wrote the released file was not retained; this module reimplements it from the
retained logic of ``04_synergy/compute_synergy.py`` (FILE 3) plus the binder gate
(``binding_prob >= config.BINDER_GATE_MIN_PROB``), and reproduces every cell of the released
table, with one exception documented below.

Definitions
  baseline pool  compounds with L1 and L4 Active and no state at the target layer (Catalog v3).
  ceiling        compounds with L1, the target layer and L4 all Active.
  scope pairs    L1 and L4 Active pairs of the L3/L4 pair catalog that are not already known at
                 L2 in the Bioassay Master (L2), or whose pair-level L3 state is empty (L3).
  upgraded(t)    baseline compound with >= 1 scope pair with confidence_raw >= t AND
                 binding_prob >= 0.5 ("gated"; ``basis="conf_only"`` omits the gate).
  GPCRact point  ceiling union upgraded; E_Bliss from the ``_only`` approval rates.
  null95         95th percentile of SI when the same number of compounds is drawn at random from
                 the baseline pool (10,000 draws, ``default_rng(0)``).
  within-pool OR Fisher (conditional MLE) odds ratio of approval, upgraded vs not-upgraded
                 baseline compounds.

Known deviation: the released L2 ``gpcract`` SI_ci_lo / SI_ci_hi (6.7473 / 8.8669) equal the
Wilson bounds divided by E_Bliss rounded to 6 decimals; every other CI cell divides by the
unrounded E_Bliss.  The plain gated table differs from the release in exactly those two cells
(6.7469 / 8.8664).  ``ci_rounded_e=(("L2", "gpcract"),)`` (CLI ``--release-patch``) applies the
inferred rounding; it is inferred from the values, not documented by the lost script.

Inputs (read-only; looked up with ``config.input_path``): Compound_Chain_Catalog_v3.csv,
Chain_Pattern_Distribution.csv, L3L4_Pair_Catalog_v1.csv, Bioassay_MoA_Master_Integrated.csv,
synergpcr_annotation_L2.csv, synergpcr_annotation_L3.csv.
Output: ``$SYNERGPCR_OUT/gpcract_3point_si.csv`` (default ``./output``).

Run: python pipeline/05_gpcract_integration/three_point_gated.py [--release-patch]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import contingency, fisher_exact
from statsmodels.stats.proportion import proportion_confint

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))   # pipeline/config.py
import config  # noqa: E402

LAYERS = config.LAYERS
# catalog-consistent MoA -> state used to decide which pairs are already known at L2
MOA_MAP = {"Agonist": "ag", "Partial Agonist": "ag", "PAM": "ag", "Antagonist": "an",
           "Inverse Agonist": "an", "NAM": "an", "Inactive": "inact"}


# ------------------------------------------------------------------ statistics
def wilson(k, n):
    """Wilson 95% CI of k/n; (nan, nan) if n == 0."""
    if n == 0:
        return (float("nan"), float("nan"))
    lo, hi = proportion_confint(int(k), int(n), 0.05, "wilson")
    return (float(lo), float(hi))


def si_of(k, n, e):
    """Bliss SI = (k/n) / E; nan if undefined."""
    return float("nan") if (n == 0 or e == 0) else (k / n) / e


def e_bliss(p_only, layers):
    """Bliss expectation 1 - prod(1 - P_only[L]) over `layers`."""
    prod = 1.0
    for lay in layers:
        prod *= 1.0 - p_only[lay]
    return 1.0 - prod


def fisher_or(k1, n1, k2, n2):
    """Fisher exact OR (group 1 vs 2): conditional-MLE OR, exact 95% CI, two-sided p."""
    out = dict(odds_ratio=np.nan, or_lo=np.nan, or_hi=np.nan, p_value=np.nan)
    if min(n1, n2) == 0:
        return out
    tab = [[int(k1), int(n1 - k1)], [int(k2), int(n2 - k2)]]
    out["p_value"] = float(fisher_exact(tab)[1])
    if (k1 + k2) == 0 or (n1 - k1 + n2 - k2) == 0:
        return out
    res = contingency.odds_ratio(tab, kind="conditional")
    ci = res.confidence_interval(0.95)
    out.update(odds_ratio=float(res.statistic), or_lo=float(ci.low), or_hi=float(ci.high))
    return out


# ------------------------------------------------------------------ inputs and pools
def p_only_from_dist(dist):
    """P_only per layer from the Chain_Pattern_Distribution `_only` rows."""
    out = {}
    for lay in LAYERS:
        r = dist[dist.chain_pattern == lay + "_only"]
        out[lay] = int(r.n_approved.iloc[0]) / int(r.n.iloc[0])
    return out


def load_inputs():
    """Read the inputs of the three-point table (read-only); returns a dict of DataFrames."""
    p = config.input_path
    cat = pd.read_csv(p("Compound_Chain_Catalog_v3.csv"), low_memory=False).drop_duplicates("InChIKey")
    cat["is_approved"] = pd.to_numeric(cat.max_phase, errors="coerce") == 4
    mast = pd.read_csv(p("Bioassay_MoA_Master_Integrated.csv"),
                       usecols=["Ligand_InChIKey", "GPCR_UniProt", "Assay_Layer", "MoA"]).rename(
        columns={"Ligand_InChIKey": "InChIKey", "GPCR_UniProt": "UniProt_AC"})
    return dict(cat=cat, dist=pd.read_csv(p("Chain_Pattern_Distribution.csv")),
                pc=pd.read_csv(p("L3L4_Pair_Catalog_v1.csv"), low_memory=False), mast=mast,
                l2=pd.read_csv(p("synergpcr_annotation_L2.csv")),
                l3=pd.read_csv(p("synergpcr_annotation_L3.csv")))


def scope_pairs(data):
    """Scope pairs per layer (compute_synergy.py FILE 3)."""
    pc, mast = data["pc"], data["mast"]
    m2 = mast[mast.Assay_Layer == "Layer 2 (Proximal)"].copy()
    m2["x"] = m2.MoA.map(MOA_MAP)
    known = set(map(tuple, m2.dropna(subset=["x"]).drop_duplicates(["InChIKey", "UniProt_AC"])[
        ["InChIKey", "UniProt_AC"]].values))
    cand = pc[(pc.L1_state == "Active") & (pc.L4_state == "Active")][["InChIKey", "UniProt_AC"]].drop_duplicates()
    scope2 = cand[[k not in known for k in map(tuple, cand.values)]]
    scope3 = pc[(pc.L1_state == "Active") & (pc.L4_state == "Active") & (pc.L3_state_pair.isna())][
        ["InChIKey", "UniProt_AC"]].drop_duplicates()
    return {"L2": scope2, "L3": scope3}


def score_baseline(base, merged):
    """Per baseline compound: approval, n scope pairs, max confidence (all pairs / gated pairs)."""
    m = merged[merged.InChIKey.isin(set(base.InChIKey))].copy()
    m["bp_ok"] = config.passes_binder_gate(m.binding_prob)
    g = m.groupby("InChIKey")
    s = pd.DataFrame({"n_pairs": g.size(), "maxconf_all": g.confidence_raw.max(),
                      "maxconf_gate": m[m.bp_ok].groupby("InChIKey").confidence_raw.max()})
    out = base[["InChIKey", "is_approved"]].set_index("InChIKey").join(s)
    out["n_pairs"] = out.n_pairs.fillna(0).astype(int)
    return out


def build_pools(data):
    """Ceiling set, baseline pool, E_Bliss and scored baseline table for L2 and L3."""
    cat, dist = data["cat"], data["dist"]
    cati = cat.set_index("InChIKey")
    p_only = p_only_from_dist(dist)
    scope = scope_pairs(data)
    act = lambda c: cat[c] == "Active"
    pools = {}
    for lay, pred in (("L2", data["l2"]), ("L3", data["l3"])):
        col = lay + "_state"
        ceil = set(cat.loc[act("L1_state") & act(col) & act("L4_state"), "InChIKey"])
        base = cat[act("L1_state") & act("L4_state") & cat[col].isna()].drop_duplicates("InChIKey")
        merged = pred.merge(scope[lay], on=["InChIKey", "UniProt_AC"])
        pools[lay] = dict(ceil=ceil, base=base, base_ik=set(base.InChIKey), cati=cati,
                          e=e_bliss(p_only, ["L1", lay, "L4"]), scored=score_baseline(base, merged))
    return pools


def upgraded(pool, t, basis):
    """Upgraded baseline compounds at threshold t; basis 'gated' or 'conf_only'."""
    s = pool["scored"]["maxconf_gate" if basis == "gated" else "maxconf_all"]
    return set(s.index[s >= t])


def stat(pool, ik):
    """(n, approved) of a compound set (catalog is_approved)."""
    ik = list(ik)
    return (len(ik), int(pool["cati"].loc[ik].is_approved.sum())) if ik else (0, 0)


def mc_null(base_df, n_up, n_ceil, k_ceil, e):
    """Mean and 95th percentile of SI over random subsets of the baseline pool (ceiling included)."""
    if n_up == 0:
        return float("nan"), float("nan")
    appr = base_df.is_approved.to_numpy().astype(int)
    rng = np.random.default_rng(config.SEED)
    n_tot = n_ceil + n_up
    idx = np.arange(len(appr))
    sis = np.empty(config.N_REPS)
    for i in range(config.N_REPS):
        sis[i] = ((k_ceil + int(appr[rng.choice(idx, n_up, replace=False)].sum())) / n_tot) / e
    return float(sis.mean()), float(np.percentile(sis, 95))


# ------------------------------------------------------------------ tables
def three_point_rows(pool, lay, thr, basis, ci_rounded_e=()):
    """Three rows (baseline, gpcract, ceiling) with the rounding of compute_synergy.py.

    `ci_rounded_e` lists (layer, point) rows whose SI CI divides the Wilson bounds by E_Bliss
    rounded to 6 decimals instead of the unrounded E (inferred release patch, see module doc).
    """
    e = pool["e"]
    up = upgraded(pool, thr, basis)
    n_c, k_c = stat(pool, pool["ceil"])
    si_ceil = si_of(k_c, n_c, e)
    _, n95 = mc_null(pool["base"], len(up), n_c, k_c, e)
    rows = []
    for point, ik, t in (("baseline", pool["base_ik"], "baseline"), ("gpcract", pool["ceil"] | up, thr),
                         ("ceiling", pool["ceil"], "ceiling")):
        n, k = stat(pool, ik)
        rate = k / n if n else float("nan")
        lo, hi = wilson(k, n)
        si = si_of(k, n, e)
        e_ci = round(e, 6) if (lay, point) in ci_rounded_e else e
        rec = (si / si_ceil * 100) if point == "gpcract" else (100.0 if point == "ceiling" else np.nan)
        rows.append(dict(layer=lay, point=point, threshold=t, n_pool=n, n_approved=k,
                         obs_rate=round(rate, 6), e_bliss=round(e, 6), SI=round(si, 4),
                         SI_ci_lo=round(lo / e_ci, 4), SI_ci_hi=round(hi / e_ci, 4),
                         null95=(round(n95, 4) if (point == "gpcract" and n95 == n95) else np.nan),
                         recovery_pct=(round(rec, 1) if rec == rec else np.nan)))
    return rows


def three_point_table(pools, basis="gated", ci_rounded_e=()):
    """Full six-row table for a basis, in the order of the release (L2 then L3)."""
    rows = []
    for lay, thr in (("L2", config.L2_T), ("L3", config.L3_T)):
        rows += three_point_rows(pools[lay], lay, thr, basis, ci_rounded_e)
    return pd.DataFrame(rows)


def decomposition_row(pool, lay, t, basis):
    """Upgraded-only metrics and within-pool ORs at threshold t."""
    e = pool["e"]
    up = upgraded(pool, t, basis)
    n_u, k_u = stat(pool, up)
    n_b, k_b = stat(pool, pool["base_ik"])
    rem_n, rem_k = n_b - n_u, k_b - k_u
    sc = pool["scored"]
    sc_rest = sc[(sc.n_pairs > 0) & ~sc.index.isin(up)]
    sc_n, sc_k = len(sc_rest), int(sc_rest.is_approved.sum())
    lo, hi = wilson(k_u, n_u)
    orr = fisher_or(k_u, n_u, rem_k, rem_n)
    ors = fisher_or(k_u, n_u, sc_k, sc_n)
    return dict(layer=lay, t=t, basis=basis, baseline_n=n_b, baseline_k=k_b, up_n=n_u, up_k=k_u,
                up_rate=k_u / n_u if n_u else np.nan, up_rate_lo=lo, up_rate_hi=hi,
                e_bliss=e, up_SI=si_of(k_u, n_u, e), up_SI_lo=lo / e, up_SI_hi=hi / e,
                rem_n=rem_n, rem_k=rem_k, rem_rate=rem_k / rem_n if rem_n else np.nan,
                OR_vs_not_upgraded=orr["odds_ratio"], OR_lo=orr["or_lo"], OR_hi=orr["or_hi"],
                OR_p=orr["p_value"], scored_not_upgraded_n=sc_n, scored_not_upgraded_k=sc_k,
                OR_vs_scored_not_upgraded=ors["odds_ratio"], ORs_lo=ors["or_lo"], ORs_hi=ors["or_hi"],
                ORs_p=ors["p_value"])


def main(argv=None):
    """Build the gated three-point table and write it to $SYNERGPCR_OUT/gpcract_3point_si.csv."""
    argv = sys.argv[1:] if argv is None else argv
    patch = (("L2", "gpcract"),) if "--release-patch" in argv else ()
    pools = build_pools(load_inputs())
    table = three_point_table(pools, "gated", ci_rounded_e=patch)
    config.OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = config.OUT_DIR / "gpcract_3point_si.csv"
    table.to_csv(out, index=False)
    print(table.to_string(index=False))
    print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
