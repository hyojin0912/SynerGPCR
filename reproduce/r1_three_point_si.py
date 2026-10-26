"""r1 - GPCRact three-point SI table WITH the binder gate, plus upgraded-only rows and within-pool OR.

Reproduces (cell level, rounding as in compute_synergy.py FILE 3):
  Zenodo: gpcract_3point_si.csv   (md5 0c35b5b2038c9b4a80c5883e2bd2fb55)
which equals WebExport_v2/final_export/gpcract_3point_si.csv.  The other released copy,
WebExport_v2/gpcract_3point_si.csv (conf-only values 198/3,920), is compared as well and is
reproduced by the `conf_only` basis.

Definitions (also written to the report; source of the gate: the SI-panel binder-gate analysis, report not released):
  upgraded(t) = baseline compound with >= 1 scope pair with confidence_raw >= t
                AND binding_prob >= 0.5 ("gated"; "conf_only" omits the binder gate).
  GPCRact point = ceiling U upgraded; upgraded-only = upgraded set alone.
  Within-pool OR = Fisher (conditional MLE) approval OR, upgraded vs not-upgraded baseline compounds.

Inputs (md5 checked in common.EXPECTED_MD5, printed in r1_inputs.csv):
  Compound_Chain_Catalog_v3.csv ffaadee9..., Chain_Pattern_Distribution.csv c168e1ee...,
  L3L4_Pair_Catalog_v1.csv f4bdf29e..., Bioassay_MoA_Master_Integrated.csv a8487ac1...,
  synergpcr_annotation_L2.csv d13083c3..., synergpcr_annotation_L3.csv ba734410...
Outputs ($SYNERGPCR_OUT): r1_gpcract_3point_si.csv (gated, same schema as the release),
  r1_gpcract_3point_si_release_patch.csv (gated + the inferred CI patch of the L2 gpcract row),
  r1_gpcract_3point_si_confonly.csv, r1_diff_summary.csv, r1_diff_vs_released.csv,
  r1_upgraded_only.csv, r1_inputs.csv.

Known deviation: the released L2 `gpcract` SI_ci_lo / SI_ci_hi (6.7473 / 8.8669) equal the Wilson
bounds divided by E_Bliss rounded to 6 dp (0.006586); every other CI cell divides by the unrounded
E.  The plain gated rebuild therefore differs in exactly those two cells (6.7469 / 8.8664);
the `release_patch` file applies the inferred rounding to that row only and is cell-exact.

Run: python reproduce/r1_three_point_si.py
"""
import os
import sys

import numpy as np
import pandas as pd

import common as C
import three_point_gated as TPG    # pipeline/05_gpcract_integration/

THRESHOLDS = [0.50, 0.98, 0.40, 0.97]          # 0.50 / 0.98 / 0.40 / 0.97
RELEASED = {"Zenodo release": C.ZEN + "gpcract_3point_si.csv",
            "final_export copy": C.EXPORT + "gpcract_3point_si.csv",
            "WebExport_v2 (conf-only)": C.WEBX + "gpcract_3point_si.csv"}
# values of the earlier within-pool analysis, for a consistency check: (up_k, up_n, OR) at 2 dp
C3_PRINTED = {("L2", 0.50): (29, 1229, 3.21), ("L2", 0.40): (30, 1246, 3.35),
              ("L3", 0.50): (73, 1249, 3.79), ("L3", 0.98): (35, 424, 4.65),
              ("L3", 0.97): (40, 472, 4.91)}


def load_inputs():
    """Check the md5 of the inputs of the three-point table and read them (pipeline module)."""
    paths = [C.CATALOG, C.CHAIN_DIST, C.PAIR_CATALOG, C.MASTER, C.L2_ANNOT, C.L3_ANNOT]
    inputs = C.check_inputs(paths)
    return TPG.load_inputs(), inputs


def decomposition_table(pools):
    """Upgraded-only table at 0.50 / 0.98 / 0.40 / 0.97 for both layers (gated; 0.40 also conf_only)."""
    rows = []
    for lay in ("L2", "L3"):
        for t in THRESHOLDS:
            bases = ["gated", "conf_only"] if t < 0.5 else ["gated"]   # identical for t >= 0.5
            for b in bases:
                r = TPG.decomposition_row(pools[lay], lay, t, b)
                exp = C3_PRINTED.get((lay, t))
                if exp is not None and b == "gated":
                    r["C3_printed_k_n_OR"] = "%d/%d/%.2f" % exp
                    r["matches_C3_printed"] = bool(
                        (r["up_k"], r["up_n"], round(r["OR_vs_not_upgraded"], 2)) == exp)
                rows.append(r)
    return pd.DataFrame(rows)


def read_released(path):
    """Read a released three-point file with all columns as in the file."""
    return pd.read_csv(path)


def diff_against_released(rebuilt, label_basis):
    """Cell-level comparison of a rebuilt table with each released copy; returns (summaries, diffs)."""
    summ, diffs = [], []
    rb = rebuilt.copy()
    rb["threshold"] = rb["threshold"].astype(str)
    for name, path in RELEASED.items():
        if not os.path.exists(path):          # optional comparison copy
            continue
        rel = read_released(path)
        rel["threshold"] = rel["threshold"].astype(str)
        s, d = C.compare_frames(rel, rb, ["layer", "point"], [c for c in rel.columns if c not in ("layer", "point")])
        s.update(rebuilt_basis=label_basis, released=name, path=path, md5=C.md5(path),
                 bytes_identical=bool(_bytes_equal(rebuilt, path)))
        summ.append(s)
        if len(d):
            d.insert(0, "released", name)
            d.insert(1, "rebuilt_basis", label_basis)
            diffs.append(d)
    return summ, diffs


def _bytes_equal(df, path):
    """True if df written by pandas has exactly the bytes of the released file."""
    import io
    buf = io.StringIO()
    df.to_csv(buf, index=False)
    with open(path, newline="") as fh:
        return fh.read() == buf.getvalue()


def compute():
    """Rebuild all tables from the canonical inputs; returns a dict of DataFrames (used by main and the tests)."""
    data, inputs = load_inputs()
    pools = TPG.build_pools(data)
    return dict(inputs=inputs, pools=pools,
                r1_gpcract_3point_si=TPG.three_point_table(pools, "gated"),
                r1_gpcract_3point_si_release_patch=TPG.three_point_table(
                    pools, "gated", ci_rounded_e=(("L2", "gpcract"),)),
                r1_gpcract_3point_si_confonly=TPG.three_point_table(pools, "conf_only"),
                r1_upgraded_only=decomposition_table(pools))


def main():
    """Rebuild, compare, write."""
    C.banner("r1: GPCRact three-point SI with binder gate")
    res = compute()
    inputs, pools = res["inputs"], res["pools"]
    gated = res["r1_gpcract_3point_si"]
    gated_rel = res["r1_gpcract_3point_si_release_patch"]
    conf = res["r1_gpcract_3point_si_confonly"]
    print(gated.to_string(index=False))
    summ, diffs = [], []
    for df, basis in ((gated, "gated"), (gated_rel, "gated+release_CI_patch"), (conf, "conf_only")):
        s, d = diff_against_released(df, basis)
        summ += s
        diffs += d
    summary = pd.DataFrame(summ)
    print(summary[["rebuilt_basis", "released", "cells_compared", "cells_different", "exact",
                   "bytes_identical"]].to_string(index=False))
    decomp = res["r1_upgraded_only"]
    print(decomp[["layer", "t", "basis", "up_k", "up_n", "OR_vs_not_upgraded", "OR_lo", "OR_hi"]].round(3).to_string(index=False))
    C.save_csv(inputs, "r1_inputs.csv")
    C.save_csv(gated, "r1_gpcract_3point_si.csv")
    C.save_csv(gated_rel, "r1_gpcract_3point_si_release_patch.csv")
    C.save_csv(conf, "r1_gpcract_3point_si_confonly.csv")
    C.save_csv(summary, "r1_diff_summary.csv")
    C.save_csv(pd.concat(diffs, ignore_index=True) if diffs else pd.DataFrame(
        columns=["released", "rebuilt_basis", "layer", "point", "column", "released_value", "rebuilt_value"]),
        "r1_diff_vs_released.csv")
    C.save_csv(decomp, "r1_upgraded_only.csv")
    sel = summary[(summary.rebuilt_basis == "gated+release_CI_patch") & (summary.released == "Zenodo release")]
    ok = bool(sel.exact.iloc[0])
    print("r1 gated + release CI patch == Zenodo release (cell level):", ok)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
