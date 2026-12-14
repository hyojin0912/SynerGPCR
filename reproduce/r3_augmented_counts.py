"""r3 - compounds with all four layers: experimental (V0) and GPCRact-augmented variants (V1-V3).

Published numbers to reproduce (published values): V0 = 228 (Full_chain), V1 = 1,022
("228 -> 1,022" in the manuscript), V2 = 1,014, V3 = 429 (same-target).
Inputs (md5): pair table WebExport_v2/compound_chain_summary.csv b6372d1c84f29ca8cd162259970492f4;
  Catalog_v3 ffaadee9... (approval only); released predictions gpcract_predictions.csv
  b35416fa19100a5333d74ca3db3db615 (is_retained = AI-active tier-filtered cells); if present,
  r2_rebuilt_tier.csv (output of r2) is used as a cross-check of the retained set.
Outputs ($SYNERGPCR_OUT): r3_augmented_counts.csv, r3_definitions.md, r3_composition.csv,
  r3_inputs.csv.

Run: python reproduce/r3_augmented_counts.py
"""
import os
import sys

import pandas as pd

import common as C

EXPECTED = {"V0": 228, "V1": 1022, "V2": 1014, "V3": 429}

DEFINITIONS = {
    "V0": ("Experimental four-layer compounds (V0). A compound is counted if, in the pair-level chain table "
           "(396,169 compound-target pairs, 277,544 compounds), it has an Active state at layer L1, at layer L2, "
           "at layer L3 and at layer L4, where each layer may be Active at a different target (compound-level union "
           "of the pair-level Active flags). No predicted state is used. This is the Full_chain pattern (n = 228)."),
    "V1": ("GPCRact-augmented four-layer compounds, compound level (V1; the manuscript's 1,022). A compound is counted if "
           "L1 and L4 are experimentally Active at some target, and L2 and L3 are each either experimentally Active at some "
           "target or covered by at least one retained GPCRact prediction (is_retained = TRUE in the released prediction "
           "table, i.e. confidence_raw >= 0.40 for L2 or >= 0.97 for L3, binding_prob >= 0.5, and the tier filter) for the "
           "same compound at some target. Experimental and predicted layers may therefore come from different targets and "
           "need not share a target; predicted layers can replace a layer that was tested and found Inactive. V1 is a "
           "compound-level coverage count, not evidence of activity at all four layers."),
    "V2": ("GPCRact fills untested layers only (V2). As V1, but a retained prediction counts for L2 (or L3) only if the "
           "compound has no experimental state of any kind (Active or Inactive) at that layer at any target; layers "
           "tested and not Active are never filled by a prediction. L1 and L4 remain experimental."),
    "V3": ("Same-target augmented four-layer compounds (V3). A compound is counted if at least one single "
           "compound-target pair has L1 Active and L4 Active experimentally, and for both L2 and L3 the same pair is "
           "either experimentally Active or has a retained GPCRact prediction for that layer. All four layers refer to "
           "one target (pair-level conjunction), so V3 is the augmented analogue of the same-target Full_chain "
           "(experimental same-target Full_chain: 163 compounds)."),
}


def load_retained():
    """Retained prediction cells by layer from the released table (+ cross-check with r2 output)."""
    pred = pd.read_csv(C.ZEN + "gpcract_predictions.csv", usecols=["InChIKey", "UniProt_AC", "layer", "is_retained"])
    ret = pred[pred.is_retained]
    note = "r2 output absent"
    r2 = C.OUT + "r2_rebuilt_tier.csv"
    if os.path.exists(r2):
        reb = pd.read_csv(r2, usecols=["InChIKey", "UniProt_AC", "layer", "is_retained"])
        a = set(zip(ret.InChIKey, ret.UniProt_AC, ret.layer))
        b = set(zip(reb[reb.is_retained].InChIKey, reb[reb.is_retained].UniProt_AC, reb[reb.is_retained].layer))
        note = "r2 retained set identical to released: %s (%d vs %d cells)" % (a == b, len(a), len(b))
    return ret, note


def compound_flags(pair):
    """Per compound: Active and Tested (Active or Inactive) flags per layer, any target."""
    act = pd.DataFrame({lay: pair["a" + lay] for lay in C.LAYERS})
    act["InChIKey"] = pair.InChIKey.values
    tst = pd.DataFrame({lay: pair[lay + "_state"].notna() for lay in C.LAYERS})
    tst["InChIKey"] = pair.InChIKey.values
    return act.groupby("InChIKey")[C.LAYERS].max(), tst.groupby("InChIKey")[C.LAYERS].max()


def ai_sets(ret):
    """Compound sets with a retained prediction at L2 / L3."""
    return {lay: set(ret.loc[ret.layer == lay, "InChIKey"]) for lay in ("L2", "L3")}


def v0_v1_v2(pair, ret):
    """Return (V0, V1, V2) boolean Series over compounds and the layer-source frame of V1."""
    act, tst = compound_flags(pair)
    ai = ai_sets(ret)
    v0 = act.all(axis=1)
    a1 = act.copy()
    a2 = act.copy()
    for lay in ("L2", "L3"):
        has_ai = a1.index.isin(ai[lay])
        a1[lay] = a1[lay] | has_ai
        a2[lay] = a2[lay] | (has_ai & ~tst[lay].to_numpy())
    return v0, a1.all(axis=1), a2.all(axis=1), act, ai


def v3(pair, ret):
    """Same-target augmented: compounds with a pair (L1, L4 Active; L2, L3 Active-or-retained AI)."""
    key = pd.MultiIndex.from_frame(pair[["InChIKey", "UniProt_AC"]])
    r2 = pd.MultiIndex.from_frame(ret.loc[ret.layer == "L2", ["InChIKey", "UniProt_AC"]])
    r3 = pd.MultiIndex.from_frame(ret.loc[ret.layer == "L3", ["InChIKey", "UniProt_AC"]])
    p2 = pair.aL2 | key.isin(r2)
    p3 = pair.aL3 | key.isin(r3)
    same = pair.aL1 & pair.aL4 & p2 & p3
    return set(pair.loc[same, "InChIKey"])


def composition_v1(v1, act, ai):
    """Source of L2 / L3 among V1 compounds (experimental Active vs prediction only)."""
    idx = v1[v1].index
    rows = []
    for lay in ("L2", "L3"):
        exp = act.loc[idx, lay]
        rows.append(dict(layer=lay, v1_compounds=len(idx), experimental_active=int(exp.sum()),
                         prediction_only=int((~exp).sum())))
    both_pred = (~act.loc[idx, "L2"]) & (~act.loc[idx, "L3"])
    rows.append(dict(layer="L2+L3 (exp = at least one of L2/L3 experimental; pred = both predicted-only)",
                     v1_compounds=len(idx), experimental_active=int((~both_pred).sum()),
                     prediction_only=int(both_pred.sum())))
    return pd.DataFrame(rows)


def compute():
    """V0-V3 table and the V1 composition from the canonical inputs (main and tests)."""
    pair = C.load_pair_table()
    cat = C.load_catalog()
    ret, note = load_retained()
    v0, v1, v2, act, ai = v0_v1_v2(pair, ret)
    sets = {"V0": set(v0[v0].index), "V1": set(v1[v1].index), "V2": set(v2[v2].index), "V3": v3(pair, ret)}
    rows = []
    for name, s in sets.items():
        n = len(s)
        k = int(cat.reindex(list(s)).approved.fillna(False).sum())
        lo, hi = C.wilson(k, n)
        rows.append(dict(variant=name, n_compounds=n, expected=EXPECTED[name], matches_expected=(n == EXPECTED[name]),
                         n_approved=k, approval_rate=k / n, approval_lo=lo, approval_hi=hi,
                         definition=DEFINITIONS[name]))
    return dict(r3_augmented_counts=pd.DataFrame(rows), r3_composition=composition_v1(v1, act, ai), note=note)


def main():
    """Compute V0-V3, compare with the published numbers, write outputs."""
    C.banner("r3: augmented four-layer counts")
    inputs = C.check_inputs([C.PAIR, C.CATALOG, C.ZEN + "gpcract_predictions.csv"])
    res = compute()
    print(res["note"])
    out = res["r3_augmented_counts"]
    for r in out.itertuples():
        print(r.variant, "reproduced", r.n_compounds, "expected", r.expected)
    C.save_csv(inputs, "r3_inputs.csv")
    C.save_csv(out, "r3_augmented_counts.csv")
    C.save_csv(res["r3_composition"], "r3_composition.csv")
    with open(C.OUT + "r3_definitions.md", "w") as fh:
        fh.write("# Exact definitions for the Methods (r3)\n\n")
        for name in ("V0", "V1", "V2", "V3"):
            fh.write("**%s.** %s\n\n" % (name, DEFINITIONS[name]))
    print("wrote", C.OUT + "r3_definitions.md")
    return 0 if out.matches_expected.all() else 1


if __name__ == "__main__":
    sys.exit(main())
