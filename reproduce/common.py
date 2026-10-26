"""Shared helpers for the reproduce/ scripts (r1-r8).

Paths of the input tables (resolved against SYNERGPCR_BASE through pipeline/config.py), md5
checks, Wilson / Fisher statistics, the Bliss expectation and a cell-level frame comparison.
The scripts only read input files; results are written to SYNERGPCR_OUT (default ./output).

Environment
  SYNERGPCR_BASE  directory with the Zenodo files (flat) and, optionally, the original-tree inputs
                  (see pipeline/config.py for the file names and folder layout).
  SYNERGPCR_OUT   output directory for the result tables.

Python 3.9 compatible.  Run the r-scripts with ``python reproduce/rN_*.py``.
"""
import hashlib
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import contingency, fisher_exact
from statsmodels.stats.proportion import proportion_confint

_PIPELINE = Path(__file__).resolve().parents[1] / "pipeline"
for _d in (_PIPELINE / "07_derived_views", _PIPELINE / "05_gpcract_integration", _PIPELINE):
    sys.path.insert(0, str(_d))
import config  # noqa: E402  (pipeline/config.py: operating point, binder gate, input lookup)


class MissingInput(FileNotFoundError):
    """An input file is not present under SYNERGPCR_BASE (tests skip, scripts stop)."""


def _p(name):
    """Resolved path (str) of a registered input name."""
    return str(config.input_path(name))


def resolve_name(name):
    """Path of an input name used in reproduce.yaml (file name, or path below SYNERGPCR_BASE)."""
    return _p(name)


def input_name(path):
    """Input name used in reproduce.yaml: results files keep their path below the base, others the file name."""
    if "/GPCRactDB/results/" in path and path.endswith("predictions_test.csv"):
        return "GPCRactDB/results/" + path.split("/GPCRactDB/results/")[1]
    return os.path.basename(path)


BASE = str(config.BASE) + "/"
OUT = str(config.OUT_DIR) + "/"
ZEN = BASE                                           # Zenodo files sit directly under SYNERGPCR_BASE
WEBX = BASE + "Output/NAR_DBI/WebExport_v2/"         # optional comparison copies (original tree)
EXPORT = WEBX + "final_export/"
RESULTS = BASE + "GPCRactDB/results/"                # held-out prediction files (r4)

PAIR = _p("compound_chain_summary.csv")
CATALOG = _p("Compound_Chain_Catalog_v3.csv")
CHAIN_DIST = _p("Chain_Pattern_Distribution.csv")
PAIR_CATALOG = _p("L3L4_Pair_Catalog_v1.csv")
MASTER = _p("Bioassay_MoA_Master_Integrated.csv")
HUMAN_MOA = _p("Human_MoA_Master_Integrated.csv")
L2_ANNOT = _p("synergpcr_annotation_L2.csv")
L3_ANNOT = _p("synergpcr_annotation_L3.csv")

LAYERS = list(config.LAYERS)
L2_T, L3_T = config.L2_T, config.L3_T                # published operating point
GATE_BP = config.BINDER_GATE_MIN_PROB                # binder gate: binding_prob >= 0.5

# md5 of the input files by file name (Zenodo release and the internal inputs of the reference run)
EXPECTED_MD5 = {
    "compound_chain_summary.csv": "b6372d1c84f29ca8cd162259970492f4",
    "Compound_Chain_Catalog_v3.csv": "ffaadee91609672c712a0aee1df4d49a",
    "Chain_Pattern_Distribution.csv": "c168e1ee27372cf8a046a4aa2437cb98",
    "L3L4_Pair_Catalog_v1.csv": "f4bdf29e7dab84369433fb438df36f6c",
    "Bioassay_MoA_Master_Integrated.csv": "a8487ac1814224b179dfdc6794c9bdb5",
    "synergpcr_annotation_L2.csv": "d13083c3e4f3c13e41dd0ffab55d6eac",
    "synergpcr_annotation_L3.csv": "ba7344100628ae75d97f4e018f014c14",
    "gpcract_3point_si.csv": "0c35b5b2038c9b4a80c5883e2bd2fb55",
    "gpcract_predictions.csv": "b35416fa19100a5333d74ca3db3db615",
    "synergy_stats.csv": "a835668530c3b3d351584e284c6938da",
    "single_layer_table.csv": "0cebff11f18155f0eb1d6a00eea7412c",
    "repurposing_view_crossfam.csv": "08016515da8ca2457cc54aa6737c7e10",
    "candidate_shortlist.csv": "b3c58232707ecf575adcc703894b27fa",
    "compound_lookup_final.csv": "c68372a44ab063c7a7bbaec5e76a2993",
    "drug_indication.csv": "9ac67371fb299ee1728ca70d9719092c",
    "target_clinical_enrichment.tsv": "07adb747a3595869e0ac69b5e1de69c5",
    "target_disease_enrichment.tsv": "c2f9da76dafd721b3a391dbae2d10b94",
    "target_indication.csv": "901236fb4d0572180c6719bf7934a95b",
    "target_lookup_filled.csv": "78d35e6eb26b89cd5582fd168a3dcf29",
}

_MD5_CACHE = {}


def md5(path):
    """Return the md5 hex digest of a file (cached per process)."""
    if path not in _MD5_CACHE:
        if not os.path.exists(path):
            raise MissingInput(path)
        h = hashlib.md5()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 22), b""):
                h.update(chunk)
        _MD5_CACHE[path] = h.hexdigest()
    return _MD5_CACHE[path]


def check_inputs(paths):
    """Verify md5 of every path that has an expected value; STOP on mismatch.

    Returns a DataFrame (path, md5, expected, ok) for every path in `paths`.
    """
    missing = [p for p in paths if not os.path.exists(p)]
    if missing:
        print("STOP: missing input file(s)\n" + "\n".join(missing))
        sys.exit(3)
    rows = []
    for p in paths:
        got = md5(p)
        exp = EXPECTED_MD5.get(os.path.basename(p), "")
        rows.append(dict(path=p, md5=got, expected=exp, ok=(exp == "" or exp == got)))
    df = pd.DataFrame(rows)
    bad = df[~df.ok]
    if len(bad):
        print("STOP: md5 mismatch\n" + bad.to_string(index=False))
        sys.exit(2)
    return df


def save_csv(df, name, index=False):
    """Write a DataFrame to $SYNERGPCR_OUT/<name> and print the path."""
    ensure_dir(OUT)
    path = OUT + name
    df.to_csv(path, index=index)
    print("wrote", path, "(%d rows)" % len(df))
    return path


def wilson(k, n):
    """Wilson 95% CI of k/n; (nan, nan) if n == 0."""
    if n == 0:
        return (float("nan"), float("nan"))
    lo, hi = proportion_confint(int(k), int(n), 0.05, "wilson")
    return (float(lo), float(hi))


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


def si_of(k, n, e):
    """Bliss SI = (k/n) / E; nan if undefined."""
    return float("nan") if (n == 0 or e == 0) else (k / n) / e


def e_bliss(p_only, layers):
    """Bliss expectation 1 - prod(1 - P_only[L]) over `layers`."""
    prod = 1.0
    for lay in layers:
        prod *= 1.0 - p_only[lay]
    return 1.0 - prod


def load_pair_table():
    """Canonical pair table (md5-checked) with boolean Active columns aL1..aL4."""
    check_inputs([PAIR])
    df = pd.read_csv(PAIR, low_memory=False)
    for lay in LAYERS:
        df["a" + lay] = df[lay + "_state"] == "Active"
    return df


def load_catalog():
    """Catalog_v3 (md5-checked), de-duplicated on InChIKey, with `approved` = max_phase == 4."""
    check_inputs([CATALOG])
    cat = pd.read_csv(CATALOG, low_memory=False).drop_duplicates("InChIKey")
    cat["approved"] = pd.to_numeric(cat.max_phase, errors="coerce") == 4
    assert (cat.approved == cat.is_approved.astype(bool)).all(), "is_approved != (max_phase == 4)"
    return cat.set_index("InChIKey")


def single_layer_masks(flags):
    """Exactly-one-layer-Active masks from a frame with boolean columns aL1..aL4."""
    n_act = flags[["a" + lay for lay in LAYERS]].sum(axis=1)
    return {lay: flags["a" + lay] & (n_act == 1) for lay in LAYERS}


def compound_flags_from_pairs(pair, index):
    """Collapse the pair table to compounds (any Active per layer) over a compound index."""
    comp = pair.groupby("InChIKey")[["a" + lay for lay in LAYERS]].any()
    return comp.reindex(index, fill_value=False).astype(bool)


def compare_frames(released, rebuilt, key, cols, rtol=0.0):
    """Cell-level comparison of two frames on `key`; returns (summary dict, differences frame).

    Cells are compared as equal when both are NaN, equal as values, or (numeric) within
    `rtol` relative tolerance.  The differences frame lists key, column, released_value, rebuilt_value.
    """
    r = released.set_index(key)
    b = rebuilt.set_index(key)
    only_r = r.index.difference(b.index)
    only_b = b.index.difference(r.index)
    common = r.index.intersection(b.index)
    diffs = []
    n_cells = 0
    for c in cols:
        x, y = r.loc[common, c], b.loc[common, c]
        n_cells += len(common)
        is_bool = pd.api.types.is_bool_dtype(x) or pd.api.types.is_bool_dtype(y)
        if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
            same = (x == y) | (x.isna() & y.isna())
            if rtol and not is_bool:
                same = same | (np.abs(x - y) <= rtol * np.abs(x))
        else:
            same = (x.astype(str) == y.astype(str)) | (x.isna() & y.isna())
        bad = ~same
        if bad.any():
            d = pd.DataFrame({"column": c, "released_value": x[bad], "rebuilt_value": y[bad]}).reset_index()
            diffs.append(d)
    dif = pd.concat(diffs, ignore_index=True) if diffs else pd.DataFrame(
        columns=list(np.atleast_1d(key)) + ["column", "released_value", "rebuilt_value"])
    summary = dict(rows_released=len(r), rows_rebuilt=len(b), rows_only_released=len(only_r),
                   rows_only_rebuilt=len(only_b), cells_compared=n_cells, cells_different=len(dif),
                   exact=bool(len(only_r) == 0 and len(only_b) == 0 and len(dif) == 0))
    return summary, dif


def select_value(df, query, column, reduce="value"):
    """Pick one number from a result table.

    reduce = 'value' (exactly one row after `query`, return `column`), 'count' (number of rows),
    'nunique:<col>' (distinct values of <col>) or 'sum' (sum of `column`).
    """
    d = df.query(query, engine="python") if query else df
    if reduce == "value":
        if len(d) != 1:
            raise ValueError("selector %r returned %d rows" % (query, len(d)))
        return d[column].iloc[0]
    if reduce == "count":
        return len(d)
    if reduce.startswith("nunique:"):
        return d[reduce.split(":", 1)[1]].nunique()
    if reduce == "sum":
        return d[column].sum()
    raise ValueError(reduce)


def values_match(kind, expected, got, decimals=None):
    """Compare an expected (published / earlier-output) value with a reproduced one.

    kind 'count': exact integer equality; 'bool'/'text': equality; 'p': equal at 3 significant digits;
    otherwise numbers: equal after rounding to `decimals` printed decimals, or relative 1e-6 if decimals is None.
    """
    if kind == "count":
        return int(round(float(got))) == int(expected) and float(got) == int(round(float(got)))
    if kind in ("bool", "text"):
        return str(got) == str(expected)
    got, expected = float(got), float(expected)
    if kind == "p":
        return float("%.3g" % got) == float("%.3g" % expected)
    if decimals is not None:
        return round(got, decimals) == round(expected, decimals)
    return abs(got - expected) <= 1e-6 * max(1.0, abs(expected))


def banner(text):
    """Print a section banner."""
    print("\n" + "=" * 78 + "\n" + text + "\n" + "=" * 78)


def ensure_dir(path):
    """Create a directory if missing and return it."""
    os.makedirs(path, exist_ok=True)
    return path
