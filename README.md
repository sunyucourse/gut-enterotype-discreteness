# Reproducibility package

**Single-population human gut communities are predominantly organized into finite, discrete enterotypes rather than continuous gradients**

Reproducibility package accompanying the manuscript of the same title.
Author: Yu Sun

This package reproduces every figure (Fig. 1–5 and Fig. S1–S11) and every
supplementary table (Tables S1–S32) of the manuscript, starting from the locked
intermediate analysis tables that are shipped inside `data/`. It also contains
the complete analysis pipeline (`code/pipeline/`) that produced those tables
from public raw data, so reviewers can trace any number back to its source.

## Quick start (figures and tables)

```bash
python -m venv .venv && source .venv/bin/activate   # Python 3.11
pip install -r requirements.txt
./reproduce_all.sh
```

`reproduce_all.sh` runs the 12 figure scripts and the 2 table scripts, writes
everything to `repro_output/`, and then verifies the results:

* every figure PNG is checked byte-for-byte against the reference hashes in
  `expected_outputs/SHA256SUMS`;
* the supplementary workbook is checked cell-by-cell against the reference
  copy in `expected_outputs/ET_C1_Supplementary_Tables.xlsx`.

To run a single figure instead:

```bash
python code/figures/plot_fig2.py    # writes repro_output/Fig2.png and Fig2.pdf
```

No downloads, credentials, or raw data are needed for this step: the scripts
read only the files shipped under `data/`. See `REPRODUCING.md` for a guided
tour, per-figure input lists, and the full-pipeline path from raw public data.

## Package layout

| Path | Contents |
|---|---|
| `code/figures/` | One script per figure (12 scripts → 16 figures) |
| `code/tables/` | Two-step builder of the supplementary workbook (Tables S1–S32) |
| `code/pipeline/` | Complete analysis pipeline: block adjudication, null models, power grid, calibration stress tests, covariate arms, audits, deep-dive analyses, manifest assembly |
| `code/common/` | Shared modules: locked statistical engine, block I/O and verdict machinery, copula and ridge machinery, figure style |
| `data/locked/` | Locked intermediate tables read by the figure/table scripts (`data/SHA256SUMS` lists a checksum for every file) |
| `data/agp/`, `data/cmd_sampleMetadata.csv` | Locked stratum summary and public per-sample metadata used directly by panels |
| `data/assets/` | Base artwork for the Fig. 1 schematic, tier-model artwork for Fig. 5, Natural Earth 110 m map geometry for Fig. 2 |
| `raw_data/` | Locked design constants (`freeze.json`, `n_min.json`) and instructions for the full-pipeline raw pack |
| `expected_outputs/` | Reference figure hashes and the reference supplementary workbook |
| `docs/` | Pre-registered analysis specification and its addendum |

## Figure and table map

| Output | Script | What it shows |
|---|---|---|
| Fig. 1 | `code/figures/make_fig1.py` | Conceptual schematic (label overlay on shipped base artwork; no data are plotted) |
| Fig. 2 | `code/figures/plot_fig2.py` | World map of blocks, cohort-size power curve, pooling demonstration, false-discreteness positive controls |
| Fig. 3 | `code/figures/plot_fig3.py` | Calibration dashboard (dip test, Student-t and copula nulls), technical-confounder audit, covariate stratification |
| Fig. 4 | `code/figures/plot_fig4.py` | First nested axis: recurrent taxonomic signature, cross-cohort axis transfer, absolute-load validation |
| Fig. 5 | `code/figures/plot_fig5.py` | Second nested axis: resolution gap at three components, biological hierarchy, tier model |
| Figs. S1–S5 | `code/figures/plot_figS1to5.py` | Power/calibration grid, secondary tier, OTU-level reprocessing, pipeline concordance, mixture-family witness |
| Fig. S6 | `code/figures/plot_figS6.py` | Model order, tail shape and the copula boundary |
| Fig. S7 | `code/figures/plot_figS7.py` | Technical confounders, full audit |
| Fig. S8 | `code/figures/plot_figS8.py` | Discriminant-score densities across diet/BMI/age/era strata |
| Fig. S9 | `code/figures/plot_figS9.py` | Nine shotgun-cohort covariate strata |
| Fig. S10 | `code/figures/plot_figS10.py` | Repeat-sampling dwell time |
| Fig. S11 | `code/figures/plot_figS11.py` | Exploratory health-association forest |
| Tables S1–S32 | `code/tables/build_tables.py` then `code/tables/finalize_tables.py` | Supplementary workbook (32 data sheets + README sheet) |

## Raw data sources

All raw data are public. The locked intermediate tables shipped here were
derived from: 16S rRNA profiles (MicrobeAtlas), shotgun metagenomic profiles
and per-sample metadata (curatedMetagenomicData; HMP; Vandeputte et al.),
American Gut Project profiles (Qiita), the GTDB taxonomy, and WorldClim
climate rasters. Accession-level detail and the rebuild procedure are in
`REPRODUCING.md` ("Full pipeline"). No restricted-access or identifying
fields are included in this package.

## License and citation

Released under the MIT License (see `LICENSE`). If you use this package,
please cite the manuscript and this repository.
