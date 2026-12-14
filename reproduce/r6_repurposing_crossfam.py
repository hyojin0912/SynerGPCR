"""r6 - attempt to regenerate repurposing_view_crossfam.csv (458 rows, 146 drugs) from repurposing_view_full.csv.

Released files compared (cell level, key = inchikey + predicted_uniprot + layer):
  Zenodo: repurposing_view_crossfam.csv   (md5 08016515da8ca2457cc54aa6737c7e10, 12 columns)
Inputs: repurposing_view_full.csv (1,771 rows = retained cells of the 496 approved drugs
  with a retained prediction; tier column), drug_indication.csv (UMLS category per drug).

Derivation (rules from STEP5e3 / STEP5e3b / STEP5e3c reports; build scripts "not released"):
  rows        = tier == T2_focused_crossfam (544 cells / 179 drugs) and evidenced_families not empty
                (web_display = visible; the 86 cells / 33 drugs with no evidenced family are hidden) -> 458 / 146
  columns     = rename preferred_name->drug_name, uniprot->predicted_uniprot, gene_name->predicted_gpcr_name,
                gpcr_family->predicted_gpcr_family; smiles, evidenced_families, predicted_moa, confidence_raw, layer
  known_indication  = sorted unique UMLS category names of the drug joined with ';'   (derived, tested)
  repurposing_class = multi-label: PEPTIDE_UNCERTAIN for the 3 named peptide drugs (Atosiban, Octreotide,
                Oxytocin); BIASED_SIGNALLING when the drug-target pair has L2 and L3 cells with different
                predicted_moa; POLYPHARMACOLOGY vs NOVEL_INDICATION needs the family->therapeutic-domain map
                (CNS / Cardiovascular / Immune / Metabolic), which is NOT retained.  The map is therefore
                INFERRED from the released labels (connected components of single-evidenced-family POLY rows)
                as a diagnostic only; it cannot reproduce the original rule independently.
  is_demo / demo_label = the six rows named in STEP5e3c (Cariprazine-HTR1A TypeA, Fingolimod-HCAR3 TypeB,
                Azilsartan-MRGPRX1 TypeC; L2 and L3 each), set by name, not computed.
  row order   = NOVEL-first then confidence_raw descending (STEP5e3b); ties cannot be resolved.

Outputs ($SYNERGPCR_OUT): r6_crossfam_rebuilt.csv, r6_diff_summary.csv, r6_diff_cells.csv,
  r6_class_diagnostic.csv, r6_inputs.csv.

Run: python reproduce/r6_repurposing_crossfam.py
"""
import sys

import pandas as pd

import common as C

KEY = ["inchikey", "predicted_uniprot", "layer"]
FULL = C.EXPORT + "repurposing_view_full.csv"
REL_FX = C.ZEN + "repurposing_view_crossfam.csv"
REL_ZN = C.ZEN + "repurposing_view_crossfam.csv"
IND = C.ZEN + "drug_indication.csv"
RENAME = {"preferred_name": "drug_name", "uniprot": "predicted_uniprot", "gene_name": "predicted_gpcr_name",
          "gpcr_family": "predicted_gpcr_family"}
OUT_COLS = ["inchikey", "drug_name", "smiles", "known_indication", "predicted_uniprot", "predicted_gpcr_name",
            "predicted_gpcr_family", "evidenced_families", "predicted_moa", "confidence_raw", "layer",
            "repurposing_class", "is_demo", "demo_label"]
PEPTIDE_DRUGS = {"Atosiban", "Octreotide", "Oxytocin"}
DEMOS = {("Cariprazine", "HTR1A"): "TypeA_polypharmacology", ("Fingolimod", "HCAR3"): "TypeB_novel_indication",
         ("Azilsartan", "MRGPRX1"): "TypeC_biased_signalling"}


def select_rows(full):
    """Rule 'rows': focused cross-family cells with an evidenced family (web_display = visible)."""
    c = full[(full.tier == "T2_focused_crossfam") & full.evidenced_families.notna()].copy()
    return c.rename(columns=RENAME)


def known_indication(inchikeys, ind):
    """Sorted unique non-null UMLS category names per InChIKey, joined with ';'."""
    d = ind.dropna(subset=["category_name"])
    cat = d.groupby("InChIKey").category_name.agg(lambda s: ";".join(sorted(set(s))))
    return inchikeys.map(cat)


def biased_pairs(full):
    """(inchikey, uniprot) pairs among the 544 focused cells whose L2 and L3 predicted_moa differ."""
    f = full[full.tier == "T2_focused_crossfam"]
    g = f.groupby(["inchikey", "uniprot"]).predicted_moa.agg(lambda s: s.nunique())
    layers = f.groupby(["inchikey", "uniprot"]).layer.nunique()
    return set(g[(g > 1) & (layers > 1)].index)


def infer_domain_components(rel):
    """Map family -> component root from released POLY rows that have a single evidenced family.

    Families never linked by such a row are absent from the map (treated as 'no known domain').
    """
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    single = rel[~rel.evidenced_families.str.contains(";")]
    for e, p, cl in zip(single.evidenced_families, single.predicted_gpcr_family, single.repurposing_class):
        if "POLYPHARMACOLOGY" in cl:
            parent[find(e)] = find(p)
    return {fam: find(fam) for fam in list(parent)}


def add_class(df, full, released_for_inference):
    """repurposing_class from the documented rules + an inferred domain relation (diagnostic)."""
    comp = infer_domain_components(released_for_inference)
    biased = biased_pairs(full)
    classes = []
    for r in df.itertuples():
        labels = []
        pred_root = comp.get(r.predicted_gpcr_family)
        same = pred_root is not None and any(comp.get(e) == pred_root for e in str(r.evidenced_families).split(";"))
        labels.append("TYPE_POLYPHARMACOLOGY" if same else "TYPE_NOVEL_INDICATION")
        if (r.inchikey, r.predicted_uniprot) in biased:
            labels.append("TYPE_BIASED_SIGNALLING")
        if r.drug_name in PEPTIDE_DRUGS:
            labels.append("TYPE_PEPTIDE_UNCERTAIN")
        classes.append(";".join(labels))
    return classes


def order_rows(df):
    """NOVEL-first then confidence_raw descending (stable)."""
    key = df.repurposing_class.str.contains("NOVEL").astype(int)
    return df.assign(_k=key).sort_values(["_k", "confidence_raw"], ascending=[False, False], kind="mergesort").drop(columns="_k")


def class_flag_diagnostic(df, rel):
    """Agreement of the deterministic class flags (BIASED, PEPTIDE) and of POLY/NOVEL with the release."""
    m = rel[KEY + ["repurposing_class"]].merge(df[KEY + ["repurposing_class"]], on=KEY, suffixes=("_rel", "_reb"))
    rows = []
    for flag in ("TYPE_BIASED_SIGNALLING", "TYPE_PEPTIDE_UNCERTAIN", "TYPE_POLYPHARMACOLOGY", "TYPE_NOVEL_INDICATION"):
        a = m.repurposing_class_rel.str.contains(flag)
        b = m.repurposing_class_reb.str.contains(flag)
        rows.append(dict(flag=flag, rows=len(m), released_true=int(a.sum()), rebuilt_true=int(b.sum()),
                         disagree=int((a != b).sum()), deterministic_rule=flag in ("TYPE_BIASED_SIGNALLING", "TYPE_PEPTIDE_UNCERTAIN")))
    return pd.DataFrame(rows)


def compute():
    """Rebuilt crossfam view from repurposing_view_full.csv (main and tests)."""
    full = pd.read_csv(FULL)
    ind = pd.read_csv(IND)
    rel_fx = pd.read_csv(REL_FX)
    df = select_rows(full)
    df["known_indication"] = known_indication(df.inchikey, ind)
    df["repurposing_class"] = add_class(df, full, rel_fx)
    df["is_demo"] = [(n, g) in DEMOS for n, g in zip(df.drug_name, df.predicted_gpcr_name)]
    df["demo_label"] = [DEMOS.get((n, g), float("nan")) for n, g in zip(df.drug_name, df.predicted_gpcr_name)]
    return {"r6_crossfam_rebuilt": order_rows(df)[OUT_COLS].reset_index(drop=True)}


def main():
    """Rebuild, compare with both releases, write outputs."""
    C.banner("r6: repurposing_view_crossfam")
    inputs = C.check_inputs([REL_ZN, FULL, IND])
    full = pd.read_csv(FULL)
    ind = pd.read_csv(IND)
    rel_fx = pd.read_csv(REL_FX)
    rel_zn = pd.read_csv(REL_ZN)
    df = select_rows(full)
    print("selected rows", len(df), "drugs", df.inchikey.nunique())
    df["known_indication"] = known_indication(df.inchikey, ind)
    df["repurposing_class"] = add_class(df, full, rel_fx)
    df["is_demo"] = [(n, g) in DEMOS for n, g in zip(df.drug_name, df.predicted_gpcr_name)]
    df["demo_label"] = [DEMOS.get((n, g), float("nan")) for n, g in zip(df.drug_name, df.predicted_gpcr_name)]
    df = order_rows(df)[OUT_COLS].reset_index(drop=True)
    summ, cells = [], []
    for name, rel in (("Zenodo release", rel_zn),):
        cols = [c for c in rel.columns if c not in KEY]
        s, d = C.compare_frames(rel, df, KEY, cols)
        s.update(released=name)
        for col in cols:
            sub = d[d.column == col] if len(d) else d
            s["diff_" + col] = len(sub)
        order_same = bool((rel[KEY].reset_index(drop=True).values == df[KEY].reset_index(drop=True).values).all())
        s["row_order_identical"] = order_same
        summ.append(s)
        if len(d):
            d.insert(0, "released", name)
            cells.append(d)
    summary = pd.DataFrame(summ)
    # order check with the released class labels (isolates the sort rule from the class inference)
    lab = rel_fx.set_index(KEY).repurposing_class
    tmp = df.copy()
    tmp["repurposing_class"] = pd.MultiIndex.from_frame(tmp[KEY]).map(lab)
    tmp = order_rows(tmp).reset_index(drop=True)
    pos_diff = int((tmp[KEY].values != rel_fx[KEY].values).any(axis=1).sum())
    summary["row_order_diffs_with_released_class"] = pos_diff
    print("row order differing positions when the released class is used:", pos_diff)
    print(summary.T.to_string())
    diag = class_flag_diagnostic(df, rel_fx)
    print(diag.to_string(index=False))
    C.save_csv(inputs, "r6_inputs.csv")
    C.save_csv(df, "r6_crossfam_rebuilt.csv")
    C.save_csv(summary, "r6_diff_summary.csv")
    C.save_csv(pd.concat(cells, ignore_index=True) if cells else pd.DataFrame(), "r6_diff_cells.csv")
    C.save_csv(diag, "r6_class_diagnostic.csv")
    return 0 if bool(summary.exact.all()) else 1


if __name__ == "__main__":
    sys.exit(main())
