# SynerGPCR — data pipeline

This directory is the archival record of the code that produced the released SynerGPCR
dataset. It contains only the scripts and notebooks that generate a number appearing in the
manuscript, in the order the pipeline ran. It is **not** a one-command rebuild: raw source
databases are not redistributable, the LLM annotation stage is non-deterministic and calls a
paid external API, and the GPCRact neural model lives in a separate repository and requires a
GPU. What this directory does provide is a complete and auditable path from each published
number back to the code and the prompt that produced it.

All input paths resolve against a configurable root:

```bash
export SYNERGPCR_BASE=/path/to/released/tables    # defaults to ./data
```

The operating point (L2 ≥ 0.40 / L3 ≥ 0.97), the binder gate (`binding_prob ≥ 0.5`) and the Monte
Carlo settings are defined once, in `config.py`. `reproduce/` (one level up) re-computes the
published numbers and tests them against the Zenodo files — see `reproduce/README.md`.

Environment: see `requirements.txt` (Python 3.9.23, pandas 2.2.2, numpy 1.26.4,
statsmodels 0.14.5, scikit-learn 1.6.1).

---

## Reproducibility tiers

| Tier | Meaning | Stages |
|---|---|---|
| **1** | Deterministic. Re-runnable from the released tables; repeated runs give identical output. | `03_chain_assembly/` (pair chains, 396,169 records) · `04_synergy/` (Bliss SI, Wilson CI, MoA concordance) · `05_gpcract_integration/` (three-point comparison, Monte Carlo null) · `06_target_enrichment/` (pooled baseline, Wilson lower bounds) · `07_derived_views/` (disease and repurposing views, tier filter) · `01_harmonisation/source_integration.py` (record counts) |
| **2** | LLM-dependent, non-deterministic. Temperature 0.0–0.1, no seed available through the API; re-running will not reproduce labels exactly. Auditable instead via the released input→output mapping tables and the verbatim prompts in `02_llm_annotation/prompts/`. | `02_llm_annotation/` (all 7 stages) · `01_harmonisation/assay_moa_integration.ipynb` and `indication_tables.ipynb`, which consume Tier-2 output |
| **3** | Not re-runnable here. | Raw source downloads (DrugBank requires account approval; ChEMBL/PubChem/BindingDB/GLASS bulk downloads) · GPCRact model training and inference (separate repository, GPU required; its predictions enter this pipeline as frozen CSVs) |

**Auditing Tier 2.** Three released tables retain the model input alongside the model output,
row by row: `ChEMBL_llm_parsed.csv` (443,285 rows, `description` column retained),
`BindingDB_llm_parsed.csv` (415,712 rows, `DESCRIPTION` retained), and
`UMLS_CUI_to_Category_v2.csv` (5,079 rows, `disease_name` retained). The PubChem equivalent
(`aid_information_llm_parsed_v2.csv`, 35,216 rows) is keyed by AID and joins back to the
assay text through `aid_information_json.csv`. Every prompt, model ID, temperature, schema
enum, retry policy and failure fallback is recorded in `02_llm_annotation/prompts/`, which is
written to stand alone without the notebooks.

---

## Claim to script

| Manuscript claim | Script | Tier |
|---|---|---|
| 1,753,921 assay + clinical MoA records across 10 source databases | `01_harmonisation/source_integration.py` | 1 |
| Source MoA harmonisation: 6-class mapping, Tier-1 > Tier-1.5 priority, conflict resolution | `01_harmonisation/assay_moa_integration.ipynb` | 2 |
| Assay layer assignment L1–L4 | `01_harmonisation/assay_moa_integration.ipynb` (`map_assay_layer`) | 2 |
| Disease terms → UMLS CUI → 12 therapeutic areas | `02_llm_annotation/indication_to_umls.ipynb`, `umls_to_category.ipynb`; `01_harmonisation/indication_tables.ipynb` | 2 |
| 396,169 compound × target pair chain records (277,544 compounds, 600 GPCRs) | `03_chain_assembly/build_pair_chains.py` → `fix_pairlevel.py` (asserts all three) | 1 |
| Full_chain n = 228 at compound level (union across targets) | `03_chain_assembly/fix_pairlevel.py`; `04_synergy/compute_synergy.py` | 1 |
| Bliss Synergy Index + Wilson 95% CI, all 15 chain patterns (L1+L2+L4 = 9.71, L1+L3+L4 = 13.01, Full_chain = 13.45) | `04_synergy/compute_synergy.py` | 1 |
| Single-layer approval-rate baselines (L1–L4) | `04_synergy/compute_synergy.py` | 1 |
| MoA concordance 123/385 (31.9%) vs 25/176 (14.2%), OR 2.84 | `04_synergy/moa_concordance.py`; concordance labels built by `04_synergy/build_catalog.py` | 1 |
| Operating point L2 ≥ 0.40 / L3 ≥ 0.97 and binder gate `binding_prob` ≥ 0.5 | `config.py` (single definition), used by `05_gpcract_integration/final_operating_point.py` and `three_point_gated.py` | 1 |
| Three-point comparison and recovery (L2 1.58 → 7.74 → 9.71, 79.7%; L3 2.20 → 10.35 → 13.01, 79.6%) | `05_gpcract_integration/three_point_gated.py` (released, binder-gated table; one inferred CI-rounding patch, see Known limitations 6); `final_operating_point.py` (confidence-only pools) | 1 |
| Monte Carlo random-assignment null (null95 7.26 L2 / 7.36 L3) | `05_gpcract_integration/three_point_gated.py`, `final_operating_point.py` | 1 |
| 104,641 retained GPCRact predictions at 151 targets (tier filter) | `07_derived_views/tier_filter.py` | 1 |
| Pooled conditional-approval baseline 1.40% over 20,145 co-active pairs across 211 targets | `06_target_enrichment/target_enrichment.py` | 1 |
| 126 analysable targets (n ≥ 5); 28 with Wilson 95% lower bound above the pooled baseline | `06_target_enrichment/target_enrichment.py` | 1 |
| High-n / zero-approved targets are a co-active coverage artefact, not absence of approved drugs | `06_target_enrichment/highn_validation.py`, `ontarget_reclass.py` | 1 |
| Disease-category views (target × 12 areas, 1,512 cells) | `07_derived_views/disease_views.py` | 1 |
| 458 cross-family repurposing records / 146 approved drugs | **producer script not retained** — see Known limitations 2 (`reproduce/r6_repurposing_crossfam.py` rebuilds the row set but not `repurposing_class` for 20 of 458 rows); derivation in `reports/STEP5e*.md`, upstream tiering in `07_derived_views/repurposing_derived.py` and `tier_filter.py` | 1 |

---

## Known limitations

**1. Two retained scripts evaluate a superseded operating point.**
`05_gpcract_integration/superseded/threshold_sweep_superseded.py` scans thresholds and
self-checks against L2 t = 0.50 and L3 t = 0.85 (SI 7.73 / 8.89), and
`superseded/null_and_si_superseded.py` computes the SI and null at the same thresholds. Those
are **not** the released values. The released operating point is L2 ≥ 0.40 / L3 ≥ 0.97
(`config.py`), and its justification is the null comparison recorded in `gpcract_3point_si.csv`
— at the released thresholds the panel SI exceeds the Monte Carlo null95 (L2 7.74 vs 7.26;
L3 10.35 vs 7.36). Both files sit in `superseded/` because they are the only retained record
of the threshold-selection procedure; no script outside that folder carries 0.50 / 0.85. Do not
quote their SI or null values.

**2. The producer script for `repurposing_view_crossfam.csv` was not retained.**
The shipped view (458 records, 146 approved drugs) was assembled by an inline script that was
never written to a file. The derivation is documented step by step in
`reports/STEP5e1_tier_canonical.md`, `STEP5e2_stat_recompute.md`, `STEP5e3_repurposing.md`,
`STEP5e3b_repurposing_final.md`, `STEP5e3c_repurposing_final.md`, `STEP5e5c_final_export.md`
and `STEP5e5e_final.md`, and all of its inputs survive. The output is released as a frozen
artefact. `07_derived_views/repurposing_derived.py` produces the *upstream* view
(`repurposing_view.csv`, 842 approved drugs), not the curated cross-family subset.
`reproduce/r6_repurposing_crossfam.py` rebuilds the subset from `repurposing_view_full.csv`: the
458 rows / 146 drugs and every column except `repurposing_class` agree with the released file,
but **`repurposing_class` cannot be reproduced for 20 of 458 rows** (13 released NOVEL_INDICATION
rebuilt as POLYPHARMACOLOGY, 7 the other way) and the row order differs. The cause is the
family-to-therapeutic-domain map that separates the two classes, which was not retained; the
rebuild infers it from the released labels and is therefore diagnostic only.

**3. Monte Carlo null: SEED = 0, 10,000 replicates, re-seeded per evaluation.**
`np.random.default_rng(SEED)` is called inside the null function, so every threshold and every
panel draws the identical replicate stream. This is a deliberate variance-reduction choice —
it makes differences between thresholds reflect the data rather than sampling noise — and it
means the per-threshold nulls are perfectly correlated by construction. Bit-level
reproducibility requires `numpy==1.26.4`; NumPy does not guarantee PCG64 stream stability
across major versions. A separate, older lineage (`analysis13_*`, not included here) used
SEED = 42 with 1,000 replicates; those values are not comparable and are not released.

**4. Tier-2 failure modes are not neutral.** Each LLM stage collapses failures to a specific
label rather than dropping the row: the assay stages to `Unknown`, the MoA stages to `binder`,
the category stage to `12 (Other / Unclassified)` for an entire failed batch of up to 30. The
size of those classes therefore mixes genuine cases with API failures and must not be read as
a biological result. Details per stage are in `02_llm_annotation/prompts/`.

**5. `01_harmonisation/source_integration.py`: the TOTAL row used to carry stale columns.**
The earlier version hardcoded `n_unique_pairs = 260,938` and read `n_compounds` / `n_targets`
from a superseded master table. The TOTAL row now takes pairs, compounds and targets from the
released pair table (`compound_chain_summary.csv`: 396,169 / 277,544 / 600). The per-source
rows are unchanged. `n_raw_records` counts de-duplicated records, not downloaded rows — see
"Data provenance" below. Table 1 files produced before this change carry the old 260,938 value.

**6. `05_gpcract_integration/three_point_gated.py` needs one inferred patch to match the release
cell for cell.** The script that wrote the released `gpcract_3point_si.csv` was not retained.
The module reproduces 58 of its 60 cells exactly; the two others are the L2 `gpcract` row's
`SI_ci_lo` / `SI_ci_hi` (released 6.7473 / 8.8669, rebuilt 6.7469 / 8.8664). The released values
equal the Wilson bounds divided by E_Bliss rounded to six decimals, which no other cell does.
`--release-patch` applies that rounding to that row; the rule is inferred from the values.
The legacy `04_synergy/compute_synergy.py` (FILE 3) and `final_operating_point.py` apply the
confidence threshold without the binder gate and therefore give the earlier, confidence-only
counts (e.g. 198 vs 195 approved in the L2 GPCRact pool); the released table is the gated one.

---

## Data provenance: which sources set a layer state

`Bioassay_MoA_Master_Integrated.csv` holds 1,727,197 records. A record is one unique
(compound, target, layer, MoA, source) tuple, so these are de-duplicated tuples, not rows as
downloaded. The 1,753,921 reported in Table 1 is these 1,727,197 assay records plus 26,724
curated clinical-MoA records (DrugBank, DrugCentral, DGIdb, GPCRdb, IUPHAR, TTD; IUPHAR is
counted once as an assay source and once as a clinical source).

Only **502,553** records can set a pair-level layer state: those with a defined layer (L1–L4)
and an Active-class or Inactive-class MoA. Counted in the panel × 600-target scope
(1,155,320 records):

| Source | Records in scope | Can set a layer state |
|---|---|---|
| ChEMBL | 386,716 | 372,165 |
| PubChem | 188,799 | 130,191 |
| BindingDB | 115,806 | 197 |
| GLASS | 462,786 | 0 |
| IUPHAR (assay records) | 1,213 | 0 |
| **Total** | **1,155,320** | **502,553** |

* **GLASS and IUPHAR assay records never set a state**: their layer is stored as `Unknown`.
* **The clinical MoA sources never set a state**: they are curated clinical pharmacology
  records, not assay outcomes, and do not enter any `L*_state`.
* In the labelled file from which the Master was built, the BindingDB assay type is `Unknown` for
  almost all records, so BindingDB contributes state for only 197 records.
* Rebuilding the pair-level states from the Master with the rules below reproduces the released
  pair table (`compound_chain_summary.csv`, 396,169 pairs, 277,544 compounds, 600 targets) with
  no difference in any of the four layers.

## Activity-call rules as implemented

The call is made once per assay record, then aggregated per compound–target–layer.

* **ChEMBL and BindingDB.** The value is converted to µM (nM ÷ 1000, µM, mM × 1000) and compared
  with a 10 µM threshold on `standard_value` (ChEMBL) or the affinity column (BindingDB). A record
  with value > 10 µM, or flagged as an explicit negation, is Inactive (Non-binder for binding-only
  assays). A record with value ≤ 10 µM and no negation is Active, with the MoA taken from the
  LLM-labelled assay (binding-only → Binder; otherwise agonist / antagonist / …; unknown assay
  type → Unknown). The **relation** (`<`, `>`, `=`) is not used, and no `standard_type` filter is
  applied (Potency, Ki, IC50, EC50, Kd, … are all used). For BindingDB only the literal `>10000`
  is mapped (to 10,001 nM); other qualifiers are stripped and the bare number is used, and the
  affinity is the **maximum** of Ki / IC50 / Kd / EC50, so an Active call needs every reported
  affinity ≤ 10 µM. (`02_llm_annotation/assay_parsing_chembl_bdb.ipynb`, `assign_main_moa`.)
* **PubChem.** There is **no potency cutoff**. The depositor outcome decides: outcome 1 →
  Inactive; any other outcome (2, 3, 4, 5) takes MoA Binder if the assay is binding-only, and
  otherwise the assay-level LLM MoA label (Unknown stays Unknown).
* **Aggregation per (compound, target, layer).** Active-class MoAs are Binder, Agonist,
  Antagonist, Inverse Agonist, Partial Agonist, PAM, NAM; Inactive-class MoAs are Inactive and
  Non-binder; Unknown and records without a defined layer set nothing. **Active dominates**: one
  Active-class record makes the pair-layer Active. (`03_chain_assembly/fix_pairlevel.py`.)

## Three-state definitions

* **Pair-layer state** (per compound, target and layer L1–L4): **Active** (≥ 1 Active-class
  record), **Inactive** (Inactive-class records only), or **untested** (empty; no record that can
  set a state).
* **Compound level**: a layer is *Active* if any pair of the compound is Active at it, and
  *tested* if any pair is Active or Inactive. The chain pattern is the set of Active layers
  (compound-level union across targets in the synergy tables; pair-level in
  `compound_chain_summary.csv`).
* **Approved** = `is_approved` of `Compound_Chain_Catalog_v3.csv`: maximum clinical phase 4, any
  source.
* Analyses use the pair-level states of `compound_chain_summary.csv`. The compound-level
  `L*_state` columns of `Compound_Chain_Catalog_v3.csv` additionally mark some compounds
  Inactive that have no state in the pair table; they are used only as a labelled sensitivity
  check in `reproduce/r7_three_state_main.py`.

## Stages that cannot be re-run

* **Raw source downloads** (DrugBank needs account approval; ChEMBL, PubChem, BindingDB and GLASS
  bulk files are not redistributed).
* **LLM labelling** (`02_llm_annotation/`): non-deterministic, calls a paid API; audit it through
  the released input → output tables and the prompts.
* **GPCRact inference and training**: separate repository, GPU; its predictions enter as frozen
  CSVs.
* **Producers that were not retained**: the cross-family repurposing view (Known limitations 2),
  the original script of the released three-point table (Known limitations 6) and the original
  tier-filter scripts. The last two are re-implemented in `three_point_gated.py` and
  `tier_filter.py` and checked against the released tables by `reproduce/`.

---

## Directory layout

```
config.py               operating point, binder gate, Monte Carlo settings, input lookup
01_harmonisation/       source integration, MoA and indication master tables
02_llm_annotation/      Gemini annotation notebooks + prompts/ (audit trail)
03_chain_assembly/      compound × target chain records, layer states
04_synergy/             Bliss SI, Wilson CI, MoA concordance, catalog build
05_gpcract_integration/ operating point, Monte Carlo null, three-point comparison (three_point_gated.py);
                        superseded/ = earlier 0.50 / 0.85 scripts (not live)
06_target_enrichment/   co-active conditional approval, enrichment, validation
07_derived_views/       disease-category and repurposing views, tier filter (tier_filter.py)
reports/                step reports documenting derivations and decisions
```

The tests that re-compute the published numbers are in `../reproduce/`.

`reports/` is copied from the analysis log. Two edits were applied for release: build-script
references were repointed from their scratch paths to the released paths in this tree (or
marked "build script not released"), and one absolute path was replaced with `<repo-root>`.
No numeric content was altered.
