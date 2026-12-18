# Reproducing the manuscript's figures, tables, and pipeline

This document is the practical companion to `README.md`. It covers (1) the
environment, (2) the fast path that reproduces every figure and table from the
shipped locked tables, (3) exactly which packaged files each script reads,
(4) the full-pipeline path from public raw data, and (5) troubleshooting.

## 1. Environment

* Python 3.11 (the reference environment is CPython 3.11.13 on Linux; macOS
  and other Linux distributions work as well).
* Install the pinned dependencies:

  ```bash
  python -m venv .venv && source .venv/bin/activate
  pip install -r requirements.txt
  ```

* Fonts: figures are typeset in **Liberation Sans**. On Linux install
  `fonts-liberation`; on macOS `brew install font-liberation` (or let
  matplotlib fall back — text metrics may shift slightly, numbers are
  unaffected).
* No internet access is needed at any point: the Fig. 2 map reads the shipped
  Natural Earth 110 m geometry (`data/assets/ne110.zip`), not a download.
* The scripts cap BLAS threading themselves; if you run them by hand in a
  shared environment, `export OMP_NUM_THREADS=1` keeps timing reproducible.

## 2. Fast path: figures and tables (no raw data)

From the package root:

```bash
./reproduce_all.sh
```

This runs, in order, `make_fig1`, `plot_fig2` … `plot_fig5`,
`plot_figS1to5`, `plot_figS6` … `plot_figS11` (12 scripts, 16 figures),
followed by the two table scripts, and finishes with two independent checks:

1. **Figure hash check** — `sha256sum -c expected_outputs/SHA256SUMS`
   compares the freshly written PNGs in `repro_output/` byte-for-byte with the
   reference figures. All 16 lines must report `OK`.
2. **Workbook cell check** — every cell of
   `repro_output/ET_C1_Supplementary_Tables.xlsx` (33 sheets: a README sheet
   plus Tables S1–S32) is compared with the reference copy in
   `expected_outputs/`. The script prints `workbook: all cells identical`.

Typical runtime is a few seconds per figure — under one minute for the whole
script in the reference environment. To reproduce a single figure, run e.g.
`python code/figures/plot_fig2.py`; outputs land in `repro_output/`.

### Environment variables (all optional)

| Variable | Default | Meaning |
|---|---|---|
| `ET_C1_REPRO` | auto-detected package root | Package root; set it if you run scripts from another directory |
| `ET_C1_REPRO_OUT` | `<package>/repro_output` | Where figures and the workbook are written |
| `ET_C1_RAW` | `<package>/raw_data` | Raw analysis pack (full pipeline only, see §4) |
| `ET_C1_WORK` | `<package>/pipeline_output` | Pipeline checkpoints and intermediate outputs (full pipeline only) |
| `ET_C1_D0` | `<package>/raw_data/D0` | Frozen sample-sheet pack used by two audit scripts |

## 3. What each figure script reads

Every input below is shipped in this package; `data/SHA256SUMS` carries a
SHA-256 checksum for each one. (One figure also reads the country-code
database bundled inside the `pycountry` dependency; that file is part of the
installed package, not of this repository.)
### Fig. 1 — `code/figures/make_fig1.py`

Reads 1 packaged file:
- `data/assets/fig1_concept_base.jpg`

### Fig. 2 — `code/figures/plot_fig2.py`

Reads 21 packaged files:
- `data/agp/stratum_0.csv`
- `data/assets/ne110.zip`
- `data/cmd_sampleMetadata.csv`
- `data/locked/audits/oof/oof_scores_40.tsv`
- `data/locked/core/agp_strata_results.tsv`
- `data/locked/core/block_verdicts.tsv`
- `data/locked/core/cmd_stratification.tsv`
- `data/locked/core/dwell_agp_sample_states.tsv`
- `data/locked/core/dwell_vp_sample_states.tsv`
- `data/locked/core/exploratory_discovery.tsv`
- `data/locked/core/exploratory_validation.tsv`
- `data/locked/core/pooling_demo.tsv`
- `data/locked/core/power_curve.tsv`
- `data/locked/core/tier2_verdicts.tsv`
- `data/locked/main/leakage_groupcv_arms.csv`
- `data/locked/panels/fig1a_country_rollup.tsv`
- `data/locked/panels/fig1b_pooled_pca.tsv`
- `data/locked/panels/fig2a_block_annotations.tsv`
- `data/locked/panels/fig2b_drivers_long.tsv`
- `data/locked/panels/fig3a_agp_scores.tsv`
- `data/locked/patch1/leakage_dedup_arms.csv`

### Fig. 3 — `code/figures/plot_fig3.py`

Reads 9 packaged files:
- `data/cmd_sampleMetadata.csv`
- `data/locked/core/agp_strata_results.tsv`
- `data/locked/deepdive/v7_copula_all40_and_agp.csv`
- `data/locked/main/block_verdicts_40_adjudicable.csv`
- `data/locked/main/dip_ashman_40.csv`
- `data/locked/main/tnull_verdicts_40.csv`
- `data/locked/patch1/anomaly_diagnostics_v51.csv`
- `data/locked/patch1/copulanull_sentinel_10.csv`
- `data/locked/patch1/tech_confounders_40.csv`

### Fig. 4 — `code/figures/plot_fig4.py`

Reads 5 packaged files:
- `data/locked/main/block_verdicts_40_adjudicable.csv`
- `data/locked/main/dwell_vp_sample_states.csv`
- `data/locked/panels/fig2b_drivers_long.tsv`
- `data/locked/patch1/tech_confounders_40.csv`
- `data/locked/patch2/cross_cohort_axis_transfer_v52.csv`

### Fig. 5 — `code/figures/plot_fig5.py`

Reads 3 packaged files:
- `data/assets/tier_model.jpg`
- `data/locked/deepdive/v7_k234_biological_hierarchy_40blocks.csv`
- `data/locked/deepdive/v7_k34_top_drivers.csv`

### Figs. S1-S5 — `code/figures/plot_figS1to5.py`

Reads 9 packaged files:
- `data/locked/core/d0x1_concordance.tsv`
- `data/locked/core/power_curve.tsv`
- `data/locked/core/tier2_verdicts.tsv`
- `data/locked/reprocessing_otu/PRJEB38948__IN.csv`
- `data/locked/reprocessing_otu/PRJEB5482__BD.csv`
- `data/locked/reprocessing_otu/PRJNA385551__unknown.csv`
- `data/locked/reprocessing_otu/PRJNA414072__unknown.csv`
- `data/locked/reprocessing_otu/PRJNA417357__DK.csv`
- `data/locked/reprocessing_otu/PRJNA673102__DE.csv`

### Fig. S6 — `code/figures/plot_figS6.py`

Reads 7 packaged files:
- `data/locked/deepdive/v7_copula_all40_and_agp.csv`
- `data/locked/main/block_verdicts_40_adjudicable.csv`
- `data/locked/main/dip_ashman_40.csv`
- `data/locked/main/ksweep_model_order_40.csv`
- `data/locked/main/leakage_groupcv_arms.csv`
- `data/locked/main/tnull_verdicts_40.csv`
- `data/locked/patch1/anomaly_diagnostics_v51.csv`

### Fig. S7 — `code/figures/plot_figS7.py`

Reads 1 packaged file:
- `data/locked/audits/techconf/tech_confounders_40.tsv`

### Fig. S8 — `code/figures/plot_figS8.py`

Reads 14 packaged files:
- `data/locked/audits/oof/oof_scores_40.tsv`
- `data/locked/core/agp_strata_results.tsv`
- `data/locked/core/block_verdicts.tsv`
- `data/locked/core/dwell_agp_sample_states.tsv`
- `data/locked/core/dwell_vp_sample_states.tsv`
- `data/locked/core/exploratory_discovery.tsv`
- `data/locked/core/exploratory_validation.tsv`
- `data/locked/core/pooling_demo.tsv`
- `data/locked/core/tier2_verdicts.tsv`
- `data/locked/panels/fig1a_country_rollup.tsv`
- `data/locked/panels/fig1b_pooled_pca.tsv`
- `data/locked/panels/fig2a_block_annotations.tsv`
- `data/locked/panels/fig2b_drivers_long.tsv`
- `data/locked/panels/fig3a_agp_scores.tsv`

### Fig. S9 — `code/figures/plot_figS9.py`

Reads 1 packaged file:
- `data/locked/core/cmd_stratification.tsv`

### Fig. S10 — `code/figures/plot_figS10.py`

Reads 2 packaged files:
- `data/locked/main/dwell_agp_sample_states.csv`
- `data/locked/main/dwell_runs.csv`

### Fig. S11 — `code/figures/plot_figS11.py`

Reads 2 packaged files:
- `data/locked/main/health_forest_validation.csv`
- `data/locked/patch1/health_forest_discovery.csv`

### Tables S1–S32 — `code/tables/build_tables.py`, then `code/tables/finalize_tables.py`

The first script assembles the draft workbook from all locked tables under
`data/locked/` (plus `data/cmd_sampleMetadata.csv`); the second applies the
placeholder-safe figure cross-reference remap and asserts that no numeric
cell changed in the process. The final workbook is checked cell-by-cell
against `expected_outputs/ET_C1_Supplementary_Tables.xlsx`.

## 4. Full pipeline: from public raw data to locked tables

The scripts in `code/pipeline/` regenerate every locked table in `data/`
from the raw analysis pack. They are **not** needed to reproduce the
manuscript's figures and tables (§2 is sufficient), and they refuse to run
without the raw pack, printing a pointer to this section.

### 4.1 Raw data sources (all public)

| Source | Used for | Access |
|---|---|---|
| MicrobeAtlas 16S profiles | 16S community blocks | microbeatlas.org |
| curatedMetagenomicData (Bioconductor) | Shotgun cohort profiles + per-sample metadata | Bioconductor package `curatedMetagenomicData` |
| Human Microbiome Project (HMP) | Shotgun cohorts, leakage audit | via curatedMetagenomicData / HMP DACC |
| American Gut Project via Qiita | AGP blocks and covariate arm | qiita.ucsd.edu |
| Vandeputte et al. cohort | Absolute-load validation, dwell analysis | via curatedMetagenomicData / SRA |
| GTDB taxonomy | Taxonomic harmonization | gtdb.ecogenomic.org |
| WorldClim rasters | Terrestrial climate covariates (land only) | worldclim.org |

The frozen sample-sheet pack derived from these sources (the project's data
foundation) is needed only by the two audit scripts that cross-check sample
inclusion; place it under `raw_data/D0/` or point `ET_C1_D0` at it.

### 4.2 Layout of the rebuilt raw pack

Place the rebuilt pack in `raw_data/` (or set `ET_C1_RAW` to it). It must
contain the per-block community matrices (`blocks/`, indexed by
`blocks/index.tsv`), the frozen aggregation constants (`freeze.json`,
`n_min.json` — small copies are shipped here for reference), per-sample
linkage files, and the derived `*.npz` score arrays. Total size is about
3.4 GB; every element is derived from the public sources in §4.1.

### 4.3 Pipeline stages

Run order (each stage skips blocks it has already completed):

1. `run_block_adjudication.py` — per-block observed two-component gain plus
   200 block-matched Gaussian null replicates → rank p → three-state verdict.
2. `run_power_grid.py` — recovery / false-discrete rates on synthetic blocks
   (fixes the locked n ≥ 1,000 adjudicability threshold).
3. `run_agp_covariate_arm.py` — AGP per-stratum gain + nulls (descriptive).
4. `run_oof_scores.py` — re-extract out-of-fold discriminant scores; anchors
   bit-exactly against the frozen scores in `data/locked/core/`.
5. Calibration and stress tests: `run_dip_test.py`,
   `run_model_order_sweep.py`, `run_student_t_null.py`,
   `run_copula_null.py`, `run_ridge_sensitivity.py`.
6. Audits: `run_leakage_audit.py`, `run_data_integrity_audit.py`,
   `run_technical_confounders.py`, `run_placeholder_spike.py`,
   `run_birthcohort_conditioning.py`, `run_agp_dedup.py`,
   `run_biology_reconcile.py`.
7. Mechanism and transfer: `run_mechanism_arms.py`, `run_axis_transfer.py`.
8. Deep dive: `run_oof_ksweep_1to8.py`, `run_multik_nulls.py`,
   `run_bio_hierarchy.py`, `run_block_predictors.py`, then
   `assemble_bio_hierarchy.py` and `assemble_copula_verdicts.py`.
   `validate_engine_fidelity.py` re-proves the engine is bit-faithful to the
   locked machinery before any new run.
9. `assemble_verified_numbers.py` and
   `assemble_verified_numbers_followup.py` — assemble the verified-numbers
   manifest and locked tables from the artifact files.

Two historical inputs are intentionally **not** shipped because they are
regenerated, not read, by a full rerun: the AGP subject-linkage table
(rebuilt from the AGP raw download) and author manuscript drafts. Everything
the pipeline *reads* beyond the raw pack is shipped.

## 5. Troubleshooting

* **`SystemExit: Full-pipeline script: requires the rebuilt raw data pack`** —
  you launched a `code/pipeline/` script without raw data. Either run the
  figure/table scripts instead (§2), or provide the raw pack (§4).
* **Missing fonts / different glyph shapes** — install Liberation Sans (§1).
  PNG hashes were produced with Liberation Sans present; without it the
  figures are still numerically identical but rendered text can differ and
  the byte-level hash check may fail. The numbers inside the figures are
  unaffected.
* **`sha256sum: command not found` (macOS)** — use `shasum -a 256 -c`
  instead; `reproduce_all.sh` tries both.
* **PDF hashes differ between runs** — expected. PDF files embed creation
  timestamps and font subsets, so only the PNGs are byte-compared; the PDFs
  carry the same plotted content.
* **Memory** — the largest figure script needs under 2 GB; pipeline stage 1
  is the most demanding step and is checkpointed per block.

## 6. Determinism notes

* Figure **PNGs** are byte-deterministic in the reference environment
  (pinned `requirements.txt`, Liberation Sans installed).
* Figure **PDFs** are not byte-deterministic (embedded timestamps); their
  plotted content is identical.
* The supplementary **workbook** is deterministic cell-by-cell; the check in
  §2 compares values, not file bytes.
* All randomness in the pipeline is seed-locked per block; null-replicate
  counts (200, or 100 for the multi-K nulls) are locked design constants.
