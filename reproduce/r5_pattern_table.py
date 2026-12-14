"""r5 - regenerate synergy_stats.csv and single_layer_table.csv from the canonical pair table + Catalog_v3.

NOT from Chain_Pattern_Distribution.csv (which compute_synergy.py reads).  Released files to reproduce:
  Zenodo: synergy_stats.csv        (md5 a835668530c3b3d351584e284c6938da)
  Zenodo: single_layer_table.csv   (md5 0cebff11f18155f0eb1d6a00eea7412c)
and the other released copies.

Definitions (stated before the results):
  universe  = the 481,240 InChIKeys of Compound_Chain_Catalog_v3 (de-duplicated); approved = max_phase == 4.
  layer flag = compound has an Active state at the layer in >= 1 pair of the pair table (collapse with any();
               compounds absent from the pair table have no Active layer).
  chain_pattern membership (reverse-engineered from the released table, checked below against the
  alternatives): No_active_layer = no Active layer; L{i}_only = exactly one Active layer (i);
  every multi-layer pattern (2, 3 or 4 layers) is INCLUSIVE = all of its layers Active, other layers free
  ("L1+L2" includes compounds that also have L3/L4; Full_chain = all four).  The multi-layer rows therefore
  overlap, which is why the released n_compounds sum to 492,814 > 481,240 .
  E_Bliss = 1 - prod(1 - P_only[L]) with P_only[L] = approval rate of L{i}_only computed here.
  Wilson 95% CIs; SI = rate / E_Bliss; SI CI = Wilson bounds / E_Bliss (E fixed);
  interpretation: no layer -> baseline; single -> reference; Full_chain -> REFERENCE-ONLY (as released);
  otherwise Synergistic if SI_ci_lo > 1, Sub-additive if SI_ci_hi < 1, else Additive.
  Rounding as in compute_synergy.py (percent columns 4 dp, e_bliss 6 dp, SI columns 4 dp).

Inputs (md5): pair table b6372d1c84f29ca8cd162259970492f4, Catalog_v3 ffaadee91609672c712a0aee1df4d49a;
  Chain_Pattern_Distribution.csv only for an informational comparison.
Outputs ($SYNERGPCR_OUT): r5_synergy_stats.csv, r5_single_layer_table.csv, r5_diff_summary.csv,
  r5_diff_cells.csv, r5_pattern_membership_alternatives.csv, r5_inputs.csv.

Run: python reproduce/r5_pattern_table.py
"""
import io
import os
import sys

import numpy as np
import pandas as pd

import common as C

PATTERNS = ["No_active_layer", "L1_only", "L2_only", "L3_only", "L4_only", "L1+L2", "L1+L3", "L1+L4",
            "L2+L3", "L2+L4", "L3+L4", "L1+L2+L3", "L1+L2+L4", "L1+L3+L4", "L2+L3+L4", "Full_chain"]
RELEASED = {"synergy": [C.ZEN + "synergy_stats.csv", C.EXPORT + "synergy_stats.csv"],
            "single": [C.ZEN + "single_layer_table.csv", C.EXPORT + "single_layer_table.csv"]}
RELEASED = {k: [p for p in v if os.path.exists(p)] for k, v in RELEASED.items()}   # other copies are optional
FULL_LABEL = "REFERENCE-ONLY (L2-L3 dependent, Fisher OR=9.24)"


def layers_of(pattern):
    """Layer list of a chain_pattern name."""
    if pattern == "No_active_layer":
        return []
    if pattern == "Full_chain":
        return list(C.LAYERS)
    if pattern.endswith("_only"):
        return [pattern.replace("_only", "")]
    return pattern.split("+")


def membership(flags, pattern, multi="inclusive"):
    """Boolean mask of a pattern; multi = 'inclusive' (all layers Active) or 'exclusive' (exactly those)."""
    lays = layers_of(pattern)
    a = flags[["a" + lay for lay in C.LAYERS]]
    n_act = a.sum(axis=1)
    if pattern == "No_active_layer":
        return n_act == 0
    in_p = a[["a" + lay for lay in lays]].all(axis=1)
    if len(lays) == 1:
        return in_p & (n_act == 1)
    return in_p if multi == "inclusive" else (in_p & (n_act == len(lays)))


def pattern_counts(flags, approved, multi="inclusive"):
    """(n, n_approved) per pattern."""
    out = {}
    for p in PATTERNS:
        m = membership(flags, p, multi)
        out[p] = (int(m.sum()), int(approved[m].sum()))
    return out


def interpretation(pattern, lays, si_lo, si_hi):
    """Interpretation string as in the release."""
    if not lays:
        return "baseline (no active layer)"
    if len(lays) == 1:
        return "reference (single layer, SI=1)"
    if pattern == "Full_chain":
        return FULL_LABEL
    return "Synergistic" if si_lo > 1 else ("Sub-additive" if si_hi < 1 else "Additive")


def build_synergy(counts):
    """synergy_stats table from per-pattern counts."""
    p_only = {lay: counts[lay + "_only"][1] / counts[lay + "_only"][0] for lay in C.LAYERS}
    rows = []
    for p in PATTERNS:
        n, k = counts[p]
        lays = layers_of(p)
        e = C.e_bliss(p_only, lays) if lays else float("nan")
        rate = k / n if n else float("nan")
        lo, hi = C.wilson(k, n)
        si = C.si_of(k, n, e) if lays else float("nan")
        si_lo = lo / e if lays else float("nan")
        si_hi = hi / e if lays else float("nan")
        rows.append(dict(chain_pattern=p, layers_in_combo=",".join(lays), n_compounds=n, n_approved=k,
                         approval_rate_pct=round(rate * 100, 4), wilson_ci_lo_pct=round(lo * 100, 4),
                         wilson_ci_hi_pct=round(hi * 100, 4),
                         e_bliss=(round(e, 6) if e == e else np.nan),
                         bliss_SI=(round(si, 4) if si == si else np.nan),
                         bliss_SI_ci_lo=(round(si_lo, 4) if si_lo == si_lo else np.nan),
                         bliss_SI_ci_hi=(round(si_hi, 4) if si_hi == si_hi else np.nan),
                         bliss_interpretation=interpretation(p, lays, si_lo, si_hi)))
    return pd.DataFrame(rows), p_only


def build_single(counts, p_only):
    """single_layer_table from the four `_only` rows."""
    rows = []
    for lay in C.LAYERS:
        n, k = counts[lay + "_only"]
        lo, hi = C.wilson(k, n)
        e = C.e_bliss(p_only, [lay])
        rows.append(dict(layer=lay, n_compounds=n, n_approved=k, approval_rate_pct=round(k / n * 100, 4),
                         wilson_ci_lo_pct=round(lo * 100, 4), wilson_ci_hi_pct=round(hi * 100, 4),
                         e_bliss=round(e, 6), bliss_SI=round(C.si_of(k, n, e), 4),
                         bliss_SI_ci_lo=round(lo / e, 4), bliss_SI_ci_hi=round(hi / e, 4)))
    return pd.DataFrame(rows)


def bytes_equal(df, path):
    """True if pandas writes exactly the bytes of the released file."""
    buf = io.StringIO()
    df.to_csv(buf, index=False)
    with open(path, newline="") as fh:
        return fh.read() == buf.getvalue()


def compare(df, paths, key):
    """Cell-level comparison against each released copy."""
    summ, cells = [], []
    rt = pd.read_csv(io.StringIO(df.to_csv(index=False)))    # round trip so '' and NaN compare as in files
    for p in paths:
        rel = pd.read_csv(p)
        s, d = C.compare_frames(rel, rt, key, [c for c in rel.columns if c != key])
        s.update(released=p, md5=C.md5(p), bytes_identical=bytes_equal(df, p))
        summ.append(s)
        if len(d):
            d.insert(0, "released", p)
            cells.append(d)
    return summ, cells


def compute():
    """Rebuild both tables from the canonical inputs; returns a dict of DataFrames (main and tests)."""
    pair = C.load_pair_table()
    cat = C.load_catalog()
    flags = C.compound_flags_from_pairs(pair, cat.index)
    flags.columns = ["a" + lay for lay in C.LAYERS]
    counts = pattern_counts(flags, cat.approved, "inclusive")
    syn, p_only = build_synergy(counts)
    return {"r5_synergy_stats": syn, "r5_single_layer_table": build_single(counts, p_only)}


def main():
    """Rebuild both tables, compare with the releases, write outputs."""
    C.banner("r5: synergy_stats / single_layer_table from pair table + Catalog_v3")
    pair = C.load_pair_table()
    cat = C.load_catalog()
    inputs = C.check_inputs([C.PAIR, C.CATALOG] + RELEASED["synergy"][:1] + RELEASED["single"][:1])
    flags = C.compound_flags_from_pairs(pair, cat.index)
    flags.columns = ["a" + lay for lay in C.LAYERS]
    appr = cat.approved
    print("universe", len(flags), "approved", int(appr.sum()))
    alt = {m: pattern_counts(flags, appr, m) for m in ("inclusive", "exclusive")}
    counts = alt["inclusive"]
    syn, p_only = build_synergy(counts)
    single = build_single(counts, p_only)
    print(syn[["chain_pattern", "n_compounds", "n_approved", "bliss_SI"]].to_string(index=False))
    rel = pd.read_csv(RELEASED["synergy"][0])
    alt_rows = []
    for m, c in alt.items():
        for p in PATTERNS:
            r = rel[rel.chain_pattern == p].iloc[0]
            alt_rows.append(dict(multi_layer_membership=m, pattern=p, n=c[p][0], k=c[p][1],
                                 released_n=int(r.n_compounds), released_k=int(r.n_approved),
                                 equal=(c[p][0] == int(r.n_compounds) and c[p][1] == int(r.n_approved))))
    alt_df = pd.DataFrame(alt_rows)
    print(alt_df.groupby("multi_layer_membership").equal.agg(["sum", "count"]))
    s1, c1 = compare(syn, RELEASED["synergy"], "chain_pattern")
    s2, c2 = compare(single, RELEASED["single"], "layer")
    summ = pd.DataFrame([dict(table="synergy_stats", **s) for s in s1] + [dict(table="single_layer_table", **s) for s in s2])
    print(summ[["table", "released", "cells_compared", "cells_different", "exact", "bytes_identical"]].to_string(index=False))
    cells = pd.concat(c1 + c2, ignore_index=True) if (c1 or c2) else pd.DataFrame()
    C.save_csv(inputs, "r5_inputs.csv")
    C.save_csv(syn, "r5_synergy_stats.csv")
    C.save_csv(single, "r5_single_layer_table.csv")
    C.save_csv(summ, "r5_diff_summary.csv")
    C.save_csv(cells, "r5_diff_cells.csv")
    C.save_csv(alt_df, "r5_pattern_membership_alternatives.csv")
    return 0 if bool(summ.exact.all()) else 1


if __name__ == "__main__":
    sys.exit(main())
