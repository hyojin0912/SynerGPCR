# reproduce/ — re-computing the published numbers

`reproduce.yaml` lists every number that is checked (269 entries): the value, where it comes from,
the script and result table that produce it, a selector that picks the number out of the table,
and the md5 of every input file. The scripts re-compute the numbers from the input tables;
`tests/` compares them with the stored values.

Python 3.9; packages as in `pipeline/requirements.txt` (pandas, numpy, scipy, statsmodels, PyYAML,
pytest). Everything is read-only with respect to the inputs.

## Inputs and environment

```bash
export SYNERGPCR_BASE=/path/to/inputs        # input files (see below); default ./data
export SYNERGPCR_OUT=/path/for/results       # result tables; default ./output
```

Inputs are looked up first directly under `SYNERGPCR_BASE` (the layout of the
[Zenodo archive](https://zenodo.org/records/21943761)) and then in the folder layout of the
original working tree (`Output/DB/GPCRactDB/...`, `GPCRactDB/results/...`; the exact names are in
`pipeline/config.py`).

| Inputs | Source | Needed by |
|---|---|---|
| `compound_chain_summary.csv`, `gpcract_predictions.csv`, `gpcract_3point_si.csv`, `synergy_stats.csv`, `single_layer_table.csv`, `repurposing_view_crossfam.csv`, `drug_indication.csv`, `target_lookup_filled.csv`, `candidate_shortlist.csv`, `target_clinical_enrichment.tsv`, … | Zenodo archive | `tests/test_zenodo_release.py` (all of it); part of every other script |
| `Compound_Chain_Catalog_v3.csv` (approval, compound-level states), `Bioassay_MoA_Master_Integrated.csv`, `Human_MoA_Master_Integrated.csv`, `Chain_Pattern_Distribution.csv`, `L3L4_Pair_Catalog_v1.csv` | analysis working tree, **not in the archive** | r1, r3, r5, r7, r8 (and r2 variants) |
| `synergpcr_annotation_L2.csv`, `synergpcr_annotation_L3.csv` (GPCRact predictions, all pairs) | analysis working tree, **not in the archive** | r1, r2 |
| `GPCRactDB/results/**/predictions_test.csv` (held-out benchmark predictions) | GPCRact repository / working tree | r4 |
| `repurposing_view_full.csv` | analysis working tree, **not in the archive** | r6 |

## Running the tests

```bash
python -m pytest reproduce/tests
```

A test whose input files are not present is **skipped**, not failed.

**Which script produces the retained GPCRact predictions.** The retained set of
`gpcract_predictions.csv` (366,797 rows; 104,641 retained cells, 151 targets, 59,888 compounds) is
produced by `pipeline/07_derived_views/tier_filter.py` (checked by `r2_tier_filter.py`). Run with
`compound_chain_summary.csv`, `target_lookup_filled.csv` and the GPCRact outputs
`synergpcr_annotation_L2.csv` / `synergpcr_annotation_L3.csv`, it reproduces `is_retained`, `tier`,
`removed_reason` and `evidenced_families` for all 366,797 rows. The two annotation files (all-pair GPCRact
predictions) are **not part of the Zenodo release** and are available from the authors on request,
so this re-derivation needs them in addition to the archive; from the archive alone only the released retained set can be checked
(`tests/test_zenodo_release.py`).

* **With the Zenodo files only** (`SYNERGPCR_BASE` pointing at the unpacked archive):
  `tests/test_zenodo_release.py` runs completely — md5 of each archive file, the size of the pair
  table, the retained set of `gpcract_predictions.csv` (104,641 retained cells, 151 targets,
  59,888 compounds), and the entries that can be read straight from `gpcract_3point_si.csv`,
  `synergy_stats.csv`, `single_layer_table.csv` and `repurposing_view_crossfam.csv`. These check
  that the released tables carry the published numbers; they do not re-derive them. In
  `tests/test_published_counts.py` the structural tests run and **every re-computation entry is
  skipped**, because each of them needs at least one file that is not in the archive.
* **With the working-tree inputs as well**, `tests/test_published_counts.py` re-computes each
  entry with the scripts below and compares it with `reproduce.yaml` (counts exactly; rates, SI and
  odds ratios at the printed decimals; model estimates to a relative 1e-6; p-values to three
  significant digits).

Without pytest, `python reproduce/tests/test_published_counts.py` runs the same assertions with a
small built-in runner.

## Scripts

Each script prints expected vs reproduced values, stops on an input md5 mismatch, and writes its
tables to `SYNERGPCR_OUT`. `python reproduce/rN_*.py`.

| Script | What it re-computes | Agreement with the released table |
|---|---|---|
| `r1_three_point_si.py` | `gpcract_3point_si.csv`, upgraded-only rows, within-pool odds ratios (logic in `pipeline/05_gpcract_integration/three_point_gated.py`) | 58 of 60 cells exact; the other two (L2 `gpcract` SI CI) need one **inferred** rounding rule, applied by the `release_patch` table — see `pipeline/README.md`, Known limitations 6 |
| `r2_tier_filter.py` | `is_retained`, `tier`, `removed_reason`, `evidenced_families` of `gpcract_predictions.csv` (logic in `pipeline/07_derived_views/tier_filter.py`); 12 rule variants | exact for 366,797 of 366,797 rows with the pair-table rule set |
| `r3_augmented_counts.py` | compounds with all four layers: experimental and GPCRact-augmented variants | published counts |
| `r4_fig3_benchmark.py` | held-out benchmark metrics from the deployed models' prediction files | computed values are stored in `reproduce.yaml` |
| `r5_pattern_table.py` | `synergy_stats.csv`, `single_layer_table.csv` from the pair table and Catalog v3 | byte-identical |
| `r6_repurposing_crossfam.py` | `repurposing_view_crossfam.csv` (458 rows, 146 drugs) | **not exact**: `repurposing_class` cannot be reproduced for 20 of 458 rows, and the row order differs — the family-to-therapeutic-domain map that separates POLYPHARMACOLOGY from NOVEL_INDICATION was not retained (inferred from the released labels, diagnostic only) |
| `r7_three_state_main.py` | approval by number of tested layers, trend, all-Active vs not, per-layer Active vs Inactive, logistic model | pair-table states primary, Catalog v3 states as a labelled sensitivity; optional comparison with reference tables in `$SYNERGPCR_OUT/reference/` |
| `r8_basic_counts.py` | dataset size, layer coverage, data gap, L2–L3 dependency, MoA concordance, target enrichment | published counts |

`r6` exits with status 1 by design (not exact). `build_reproduce_yaml.py` regenerates
`reproduce.yaml` from the result tables; it also needs reference tables from earlier analyses
that are not distributed, so it is provided as a record of how the file was made, not as a
re-runnable step.

Not re-runnable at all: raw source downloads, LLM labelling, GPCRact inference (see
`pipeline/README.md`).
