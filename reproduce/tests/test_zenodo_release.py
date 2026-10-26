"""Checks of the released Zenodo tables alone (no other input needed).

Every number is read straight from a released file and compared with the value stored in
reproduce.yaml: the md5 of each Zenodo file, the size of the pair table, the retained set of
gpcract_predictions.csv, the three-point table, synergy_stats / single_layer_table and the
cross-family repurposing view.  Files that are not present under $SYNERGPCR_BASE are skipped.

Run:  SYNERGPCR_BASE=/path/to/zenodo/files python -m pytest reproduce/tests/test_zenodo_release.py
"""
import os
import sys

import pandas as pd
import yaml

REPRO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPRO)

import common as C  # noqa: E402

try:
    import pytest
except ImportError:
    pytest = None

with open(os.path.join(REPRO, "reproduce.yaml")) as _fh:
    ENTRIES = {e["id"]: e for e in yaml.safe_load(_fh)["entries"]}

ZENODO_FILES = sorted(n for n in C.EXPECTED_MD5 if n not in (
    "Compound_Chain_Catalog_v3.csv", "Chain_Pattern_Distribution.csv", "L3L4_Pair_Catalog_v1.csv",
    "Bioassay_MoA_Master_Integrated.csv", "synergpcr_annotation_L2.csv", "synergpcr_annotation_L3.csv"))
# result-table stems whose released counterpart has the same columns as the rebuilt table
RELEASED_STEM = {"r1_gpcract_3point_si_release_patch": "gpcract_3point_si.csv",
                 "r5_synergy_stats": "synergy_stats.csv", "r5_single_layer_table": "single_layer_table.csv",
                 "r6_crossfam_rebuilt": "repurposing_view_crossfam.csv"}
_CACHE = {}


class Skipped(Exception):
    """Raised by the fallback runner for a skipped test."""


_FALLBACK = []          # non-empty while the fallback runner is active


def _skip(reason):
    if pytest is not None and not _FALLBACK:
        pytest.skip(reason)
    raise Skipped(reason)


def _read(name):
    """Released table `name` (cached); skips if the file is not present."""
    path = C.ZEN + name
    if not os.path.exists(path):
        _skip("not present: " + name)
    if name not in _CACHE:
        _CACHE[name] = pd.read_csv(path, sep="\t" if name.endswith(".tsv") else ",", low_memory=False)
    return _CACHE[name]


def _check(entry_id, got):
    e = ENTRIES[entry_id]
    assert C.values_match(e["kind"], e["value"], got, e["decimals"]), "%s: expected %r, released table gives %r" % (
        entry_id, e["value"], got)


def _test_zenodo_md5(name):
    path = C.ZEN + name
    if not os.path.exists(path):
        _skip("not present: " + name)
    assert C.md5(path) == C.EXPECTED_MD5[name], name


def _test_pair_table_size():
    pair = _read("compound_chain_summary.csv")
    _check("pair_rows", len(pair))
    _check("pair_compounds", pair.InChIKey.nunique())
    _check("pair_targets", pair.UniProt_AC.nunique())


def _test_retained_predictions():
    pred = _read("gpcract_predictions.csv")
    ret = pred[pred.is_retained]
    _check("tier_rows", len(pred))
    _check("tier_retained", len(ret))
    _check("tier_retained_targets", ret.UniProt_AC.nunique())
    _check("tier_retained_compounds", ret.InChIKey.nunique())
    counts = pred.tier.value_counts()
    _check("tier_T1", counts["T1_anchored"])
    _check("tier_T2_within", counts["T2_within_family"])
    _check("tier_T2_focused", counts["T2_focused_crossfam"])
    reasons = pred.removed_reason.value_counts()
    _check("tier_removed_modality", reasons["modality_target_unanchored"])
    _check("tier_removed_hub", reasons["panfamily_hub_crossfam"])
    _check("tier_retained_L2", int((ret.layer == "L2").sum()))
    _check("tier_retained_L3", int((ret.layer == "L3").sum()))


def _released_entry_ids():
    return [i for i, e in ENTRIES.items() if os.path.splitext(e["output_file"])[0] in RELEASED_STEM]


def _test_released_entry(entry_id):
    e = ENTRIES[entry_id]
    frame = _read(RELEASED_STEM[os.path.splitext(e["output_file"])[0]])
    sel = e["selector"]
    got = C.select_value(frame, sel["query"], sel["column"], sel["reduce"])
    if sel.get("scale", 1.0) != 1.0:
        got = float(got) * sel["scale"]
    assert C.values_match(e["kind"], e["value"], got, e["decimals"]), "%s: expected %r, released table gives %r" % (
        entry_id, e["value"], got)


if pytest is not None:
    test_zenodo_md5 = pytest.mark.parametrize("name", ZENODO_FILES)(_test_zenodo_md5)
    test_pair_table_size = _test_pair_table_size
    test_retained_predictions = _test_retained_predictions
    test_released_entry = pytest.mark.parametrize("entry_id", _released_entry_ids())(_test_released_entry)


def main():
    """Fallback runner; returns the number of failures."""
    _FALLBACK.append(True)
    fails = skips = passed = 0
    jobs = [(_test_zenodo_md5, (n,)) for n in ZENODO_FILES] + [(_test_pair_table_size, ()), (_test_retained_predictions, ())]
    jobs += [(_test_released_entry, (i,)) for i in _released_entry_ids()]
    for fn, args in jobs:
        try:
            fn(*args)
            passed += 1
        except Skipped:
            skips += 1
        except AssertionError as exc:
            fails += 1
            print("FAIL", fn.__name__, args, exc)
    print("passed %d, skipped %d, failed %d" % (passed, skips, fails))
    return fails


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
