<p align="center">
  <img src="app/www/logo.png" alt="Triascade: Immune Cascade Index" width="460">
</p>

<p align="center">
  <a href="https://kishaz.github.io/Triascade/"><img src="https://img.shields.io/badge/Open%20Triascade-runs%20in%20your%20browser-6A2C5A?style=for-the-badge" alt="Open Triascade (runs in your browser)" height="34"></a>
</p>

[![tests](https://github.com/Kishaz/Triascade/actions/workflows/tests.yml/badge.svg?branch=master)](https://github.com/Kishaz/Triascade/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Triascade** is an R/Shiny application that scores tumor RNA with the **Immune Cascade Index
(ICI)**, one patient or one cohort at a time. It reports which stage of the antitumor immune
response reads weakest relative to tumors profiled the same way. Triascade is for research use
only. It is not a validated clinical test.

This repository holds Triascade and the analysis code of the study that developed the ICI. It
shows how to run the analysis. It does not contain the study's data, results, tables or figures,
which are unpublished. A worked example on simulated data runs every step of the workflow.

<p align="center">
  <img src="schematic/triascade_overview.png" alt="How Triascade works. (a) Each tumor's RNA-seq is ranked within its own transcriptome, the 98-gene panel is split into Sensory, Integration and Execution layers of activating and suppressive genes, and signed singscore gives one score per layer. (b) Against a comparison set of at least 30 tumors profiled the same way, each layer is standardized and the lowest layer below -0.5 SD names the archetype: cold, blocked, execution-impaired or immune-intact. (c) Triascade's output for the bundled example cohort: the layer gauge and cascade view of one tumor called Blocked, and the archetype breakdown of the cohort." width="900">
</p>
<p align="center"><sub>Panels a and b are schematic. Panel c is Triascade's own output for the bundled example cohort (a public IMvigor210 subset), as shown after "Try example cohort". Silhouettes and organs: <a href="https://smart.servier.com">Servier Medical Art</a>, <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>. Script: <a href="schematic/make_overview.R"><code>schematic/make_overview.R</code></a>.</sub></p>

## Quick start

Triascade runs in the browser, with no installation, at **https://kishaz.github.io/Triascade/**.
Uploaded data stay on your computer, because the app runs inside the browser (webR). The first
load downloads the R packages and is slow once, then cached. Excel files cannot be read in the
browser version, so use CSV or TSV there.

To run it locally instead:

Requirements: R (tested with R 4.5). The launcher installs any missing CRAN packages (`shiny`, `bslib`,
`plotly`, `DT`, `ggplot2`, `patchwork`, `readxl`, `openxlsx`).

```bash
git clone https://github.com/Kishaz/Triascade.git
cd Triascade/app && Rscript run.R
```

In the app, click **Try example cohort** to score the bundled public example (60 IMvigor210
tumors). To check an installation, run the tests from the repository root:

```bash
Rscript -e 'testthat::test_dir("tests/testthat")'
```

## The Immune Cascade Index

The ICI is a 98-gene transcriptomic framework that reads the antitumor immune response to immune
checkpoint blockade (ICB) as three layers:

- **Sensory**: antigen presentation and interferon signaling.
- **Integration**: T-cell trafficking and infiltration, set against stromal and regulatory
  exclusion.
- **Execution**: cytotoxic effector output, set against exhaustion and checkpoint signaling.

Layer scores are computed from pre-treatment tumor RNA. The study uses two scoring schemes:

- **Binary cohort-median scoring** for cohort-level analyses. Each panel gene is coded high when
  its expression is at or above the cohort median.
- **Reference-free signed singscore** for individual-level analyses. Each panel gene is ranked
  within the transcriptome of a single sample, so a sample is scored without reference to others.

## Using Triascade

Input is a whole-transcriptome RNA-seq table (genes by samples; TPM, log-TPM or counts; CSV, TSV
or Excel; first column gene symbols or Ensembl IDs). Triascade scores each layer by signed
singscore. It calls an immune archetype (Immune-intact, Cold, Blocked or Execution-impaired) only
against a comparison set of at least 30 tumors from the same platform and pipeline, either the
upload itself or a matched reference set. It produces a patient report, a 98-gene cascade view
and a cohort explorer. See [`app/README.md`](app/README.md) for the input format, the
interpretation of each read-out and reproducibility.

## Worked example (simulated data)

[`example/`](example/) runs the analysis workflow on three simulated cohorts. The data are drawn
from a random model and carry no information about real tumors or study results.

```bash
Rscript example/simulate_data.R   # writes example/data/
Rscript example/run_example.R     # writes example/output/
```

The example scores each tumor by both schemes, calls archetypes, computes per-cohort response AUCs
with DeLong 95% confidence intervals, pools them by random-effects meta-analysis and draws a forest
plot. It needs the R packages `data.table`, `pROC` and `ggplot2`, and runs in under a minute.

## Repository layout

```
├── analysis/          analysis and figure scripts
│   ├── assets/icons/  Servier Medical Art and Bioicons artwork used in figures
│   ├── *.R            scoring, validation and figure scripts
│   ├── *.csv          98-gene panel and module assignment
│   └── svg_join_text.py   post-processes saved SVGs so each label is one editable text object
├── app/               Triascade R/Shiny application
├── example/           simulated data and a script that runs the workflow on it
├── schematic/         overview figure (PNG, editable SVG) and the script that draws it
├── tests/testthat/    unit tests of the scoring code and the app
└── .github/           tests and example on every push, browser build of the app, issue template
```

See [`analysis/README.md`](analysis/README.md) for the scoring module and the script behind each
figure.

## What is not in this repository

The following stay local and are excluded by `.gitignore`:

- `analysis/data/`: cohort expression and clinical data. All cohorts are public. The accessions
  and original publications will be listed in the study's Supplementary Table S1.
- `results/`: result tables, supplementary tables and figures, and the intermediate `.rds`
  result files in `analysis/`.
- `manuscript/`, `archive/`, `review/`, `docs/`: manuscript files, archived material, the
  systematic-review tooling and the reference list.
- `example/data/`, `example/output/`: regenerated by the example scripts.

## Running the study analysis

With the cohort data in `analysis/data/`, scripts are run from `analysis/`. They write tables to
`results/tables/` and figures to `results/figures/` (`panels/` for single plots, `composite/` for
assembled figures). Run order:

```bash
Rscript run_pancancer_validation.R # -> analysis/pancancer_validation.rds (first cohorts)
Rscript run_pancancer_geo.R        #    adds the GEO cohorts to the same file
Rscript run_pancancer_extra.R      #    adds the remaining cohorts
Rscript run_pooled_auc.R           #    per-cohort and pooled AUCs
Rscript make_fig1_full.R           #    then the figure scripts listed in analysis/README.md
```

`save_fig()` in `analysis/ici_theme.R` writes a 600-dpi PNG and an SVG. The SVG is
post-processed by `svg_join_text.py` so that each sentence is one text object with no fixed
`textLength`. A re-run overwrites the outputs, so save hand-edited copies under another name.

## Testing

`tests/testthat/` checks the panel definition, both scoring schemes and the properties the app
relies on. These are that a tumor's score does not depend on the other tumors, that scores are
unchanged by monotone transforms of expression, that archetypes are called only against at least
30 matched tumors, and that the app builds and reads CSV and TSV input. The tests and the worked
example run on every push and pull request.

## Contributing and support

Report problems as GitHub issues, using the bug report template. See
[`CONTRIBUTING.md`](CONTRIBUTING.md) before opening a pull request.

## Citation

A manuscript describing the ICI is in preparation. Until it is published, please cite the software
using [`CITATION.cff`](CITATION.cff) (GitHub shows it as "Cite this repository").

## Versions

The software, the gene panel and the scoring method are versioned separately, and every report
records all three. The current software is Triascade 2.0.0 (in development). It scores
ICI panel v1 (98 genes) by signed singscore. Release 1.0.0 scored the same panel against a frozen
reference. Changes are listed in [`CHANGELOG.md`](CHANGELOG.md).

## Attribution

Organ, cell and vessel illustrations in `analysis/assets/icons/` are from **Servier Medical Art
(smart.servier.com), licensed under CC BY 4.0**. Other icons are from Bioicons (CC0).

## Authors

Samuel Mwamburi, Deepa Bedi, Fengyuan Huang and Clayton Yates.

## License

The code is released under the [MIT License](LICENSE).
