"""pytest assertions for every entry of reproduce/reproduce.yaml.

Each test recomputes one number with the scripts in reproduce/ directly from the input tables
(pair table, Catalog v3, Bioassay Master, GPCRact annotations / held-out prediction files) and the
released tables; it never reads result files written by earlier runs.  The expected value is the
`value` stored in reproduce.yaml (published value, reference output or released table).

Inputs are looked up under $SYNERGPCR_BASE (see pipeline/config.py).  An entry whose input files
are not all present is SKIPPED, not failed; with only the Zenodo files most entries are skipped
because Catalog v3, the Bioassay Master, the GPCRact annotations and the held-out prediction files
are not part of the archive (see reproduce/README.md).

Run:  SYNERGPCR_BASE=/path/to/data python -m pytest reproduce/tests
Without pytest the file runs its own minimal runner:
      SYNERGPCR_BASE=/path/to/data python reproduce/tests/test_published_counts.py
"""
import importlib
import os
import sys

import yaml

REPRO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPRO)

import common as C  # noqa: E402

try:
    import pytest
except ImportError:          # pytest not installed: fallback runner below
    pytest = None

with open(os.path.join(REPRO, "reproduce.yaml")) as _fh:
    DOC = yaml.safe_load(_fh)
ENTRIES = DOC["entries"]
RETIRED = {1179, 78.4}
_TABLES = {}


def _compute_tables(script):
    """Run the compute function of one repro script once; returns {file stem: DataFrame}."""
    if script not in _TABLES:
        mod = importlib.import_module(os.path.splitext(os.path.basename(script))[0])
        if hasattr(mod, "compute_primary"):
            res = mod.compute_primary()
        else:
            res = mod.compute()
            if isinstance(res, tuple):          # r7 returns (tabs, named tables)
                res = res[1]
        _TABLES[script] = {k: v for k, v in res.items() if hasattr(v, "columns")}
    return _TABLES[script]


def missing_inputs(entry):
    """Names of the entry's input files that are not present under SYNERGPCR_BASE."""
    return [i["name"] for i in entry["inputs"] if not os.path.exists(C.resolve_name(i["name"]))]


def check_entry(entry):
    """Recompute one entry; returns (ok, expected, got)."""
    stem = os.path.splitext(entry["output_file"])[0]
    frame = _compute_tables(entry["script"])[stem]
    sel = entry["selector"]
    got = C.select_value(frame, sel["query"], sel["column"], sel["reduce"])
    if sel.get("scale", 1.0) != 1.0:
        got = float(got) * sel["scale"]
    return C.values_match(entry["kind"], entry["value"], got, entry["decimals"]), entry["value"], got


def _ids():
    return [e["id"] for e in ENTRIES]


def _input_pairs():
    seen = {}
    for e in ENTRIES:
        for i in e["inputs"]:
            seen[i["name"]] = i["md5"]
    return sorted(seen.items())


def _by_id(entry_id):
    return next(e for e in ENTRIES if e["id"] == entry_id)


def test_yaml_ids_unique():
    """Entry ids are unique."""
    assert len(set(_ids())) == len(_ids())


def test_retired_values_only_where_flagged():
    """The retired values 1,179 and 78.4 appear only in entries flagged as informational / retired origin."""
    for e in ENTRIES:
        if e["value"] in RETIRED:
            assert e["status"] in ("informational", "retired_value_origin"), e["id"]


def test_discrepancies_documented():
    """Entries that differ from the submitted manuscript carry the manuscript value."""
    for e in ENTRIES:
        if e["status"] == "differs_from_v1":
            assert e["manuscript_v1_value"] is not None and e["manuscript_v1_value"] != e["value"], e["id"]


def _test_input_md5(name, md5):
    path = C.resolve_name(name)
    if not os.path.exists(path):
        _skip("input not present: %s" % name)
    assert C.md5(path) == md5, name


def _test_entry(entry_id):
    entry = _by_id(entry_id)
    miss = missing_inputs(entry)
    if miss:
        _skip("inputs not present: %s" % ", ".join(miss))
    ok, expected, got = check_entry(entry)
    assert ok, "%s: expected %r, reproduced %r" % (entry_id, expected, got)


class Skipped(Exception):
    """Raised by the fallback runner for a skipped test."""


_FALLBACK = []          # non-empty while the fallback runner is active


def _skip(reason):
    if pytest is not None and not _FALLBACK:
        pytest.skip(reason)
    raise Skipped(reason)


if pytest is not None:
    test_input_md5 = pytest.mark.parametrize("name,md5", _input_pairs())(_test_input_md5)
    test_entry = pytest.mark.parametrize("entry_id", _ids())(_test_entry)


def main():
    """Minimal runner used when pytest is unavailable; returns the number of failures."""
    _FALLBACK.append(True)
    fails = skips = 0
    for fn in (test_yaml_ids_unique, test_retired_values_only_where_flagged, test_discrepancies_documented):
        try:
            fn()
            print("PASS", fn.__name__)
        except AssertionError as exc:
            fails += 1
            print("FAIL", fn.__name__, exc)
    n_md5 = 0
    for name, md5 in _input_pairs():
        try:
            _test_input_md5(name, md5)
            n_md5 += 1
        except Skipped:
            skips += 1
        except AssertionError as exc:
            fails += 1
            print("FAIL md5", exc)
    print("input md5 checks passed:", n_md5, "of", len(_input_pairs()))
    n_ok = 0
    for e in ENTRIES:
        try:
            _test_entry(e["id"])
            n_ok += 1
        except Skipped:
            skips += 1
        except AssertionError as exc:
            fails += 1
            print("FAIL", e["id"], exc)
        except Exception as exc:  # noqa: BLE001 - reported as a failure
            fails += 1
            print("FAIL", e["id"], "ERROR", exc)
    print("entries: %d passed, %d total; skipped (md5 + entries): %d; failures: %d" % (n_ok, len(ENTRIES), skips, fails))
    return fails


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
