<p align="center">
  <img src="www/logo.png" alt="Triascade: Immune Cascade Index" width="460">
</p>

<p align="center">
  <a href="https://kishaz.github.io/Triascade/"><img src="https://img.shields.io/badge/Open%20Triascade-runs%20in%20your%20browser-6A2C5A?style=for-the-badge" alt="Open Triascade (runs in your browser)" height="34"></a>
</p>

<p align="center">
  <b>Triascade</b> scores tumor RNA with the <b>Immune Cascade Index (ICI)</b> and reports which
  layer of the antitumor immune response reads weakest, for a single patient or a cohort.
</p>

<p align="center">
  <em>Research use only: investigational biomarker, not a validated clinical test.</em>
</p>

---

## Overview

<p align="center">
  <img src="../schematic/triascade_overview.png" alt="How Triascade works. (a) Each tumor's RNA-seq is ranked within its own transcriptome, the 98-gene panel is split into Sensory, Integration and Execution layers of activating and suppressive genes, and signed singscore gives one score per layer. (b) Against a comparison set of at least 30 tumors profiled the same way, each layer is standardized and the lowest layer below -0.5 SD names the archetype: cold, blocked, execution-impaired or immune-intact. (c) Triascade's output for the bundled example cohort: the layer gauge and cascade view of one tumor called Blocked, and the archetype breakdown of the cohort." width="900">
</p>
<p align="center"><sub>Panels a and b are schematic. Panel c is Triascade's own output for the bundled example cohort (a public IMvigor210 subset), as shown after "Try example cohort". Silhouettes and organs: <a href="https://smart.servier.com">Servier Medical Art</a>, <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>. Script: <a href="../schematic/make_overview.R"><code>schematic/make_overview.R</code></a>.</sub></p>

- The **Immune Cascade Index (ICI)** is the method: a 98-gene, three-layer transcriptomic framework
  for reading the antitumor immune response to checkpoint blockade, developed in the accompanying
  study (manuscript in preparation).
- **Triascade** is the software: a self-contained R/Shiny application that computes and displays
  the ICI for a single patient or a cohort. All computation runs locally, and uploaded data are not
  transmitted.

The ICI reads the immune response as a three-stage **cascade** and scores each stage from the
tumor's own transcriptome with reference-free signed singscore:

| Layer | Biology | Question |
|-------|---------|----------|
| **Sensory** | antigen presentation, IFN signaling | Is the tumor recognized? |
| **Integration** | T-cell trafficking vs stromal and Treg exclusion | Do immune cells infiltrate the tumor? |
| **Execution** | cytotoxic effector output (CD8 T and NK cells) vs exhaustion | Do infiltrating cells kill? |

Raw layer scores need no reference. Score levels, however, shift between sequencing platforms
and pipelines. Every standardized read-out (gauge, archetype, sub-modules, genes) is
therefore made against tumors profiled the same way:

- a **matched reference set** uploaded by the user (at least 30 tumors from the same platform and
  pipeline), which also allows a single patient to be called; or
- the **upload itself**, when it holds at least 30 tumors (the within-cohort definition used in the manuscript).

With neither, the app reports the raw layer scores and calls no archetype. The lowest layer, below
−0.5 SD of the comparison set, is flagged. It marks where the cascade reads weakest. It is not
evidence of a causal bottleneck.

## How it works

The overview figure above shows each step.

1. **Input:** a tumor RNA-seq gene × sample table (TPM, log-TPM, or counts) covering the **whole
   transcriptome** (at least 10,000 genes, not only the panel genes).
2. **Score:** each panel gene is ranked among all genes in that sample (signed singscore; Foroutan
   et al. 2018), so a single patient is scored independently of any cohort, with no gene-level reference.
3. **Compare:** genes roll up into 5 sub-modules and 3 layers; each layer is standardized against the
   comparison set (matched reference, or the upload when it has at least 30 tumors), and the lowest
   layer names the archetype (**intact · cold · blocked · execution-impaired**).
4. **Read-outs:** patient report, 98-gene cascade view and cohort explorer, with PDF and CSV export.

## Features

- **Patient report:** the archetype call, a standardized-score gauge with the lowest layer starred,
  the cascade drill-down (which sub-module is furthest from the comparison set), the lowest-layer biology
  (investigational), and a one-page **PDF** export.
- **Gene drivers:** a per-patient **cascade tree** (98 genes → sub-modules → layers) and a
  side-by-side **layer-heatmap** view, each on its own scale.
- **Cohort explorer:** archetype proportions, layer-score distributions, a per-patient beeswarm
  (click a point or a table row to open that patient), and a cohort **PDF** report.
- **About:** the method, the scale, the archetypes, and the research-use-only notice.
- A color-blind-safe palette by default, with three alternatives. Downloads in CSV, TSV or Excel format.

## Install

Requires **R ≥ 4.1** (tested on R 4.5.1). From R, install the runtime packages (all on CRAN):

```r
install.packages(c("shiny", "bslib", "plotly", "DT",
                   "ggplot2", "patchwork", "readxl", "openxlsx"))
```

<details>
<summary>Package versions Triascade 2.0.0-dev was tested with</summary>

```
R 4.5.1
shiny 1.13.0 · bslib 0.10.0 · plotly 4.12.0 · DT 0.34.0 · ggplot2 4.0.2
patchwork 1.3.2 · readxl 1.4.5 · openxlsx 4.2.8.1
```
For an exact, locked environment use [`renv`](https://rstudio.github.io/renv/):
`renv::init()` then `renv::snapshot()`.
</details>

## Run

With one command (installs missing packages, then launches the app):

```bash
Rscript run.R
```

Or from R, pointing at this folder:

```r
shiny::runApp("path/to/app")   # or shiny::runApp(".") from inside it
```

**Load example cohort** in the sidebar loads the bundled public data, so no input file is needed.

## Input format

A **gene × sample** table: first column = gene symbol, remaining columns = samples.

- Formats: **CSV, TSV, or Excel** (`.xlsx` / `.xls`); the delimiter is auto-detected for text files.
- Values: **TPM, log-TPM, or counts**; linear data is auto-log2-transformed.
- A **single patient** is simply a one-column file.
- Coverage of the 98 panel genes is reported; gene **aliases / Ensembl IDs** are mapped automatically.

Download a ready-made template from the sidebar (**Download an input template**), or see
[`example_cohort.csv`](example_cohort.csv) (a public IMvigor210 subset, 60 samples).

## Reproducibility

- **Reference-free scoring.** Scores are signed singscore within each sample. The panel and alias
  map are in [`references/ICI_panel_v1.rds`](references/ICI_panel_v1.rds). Given the same
  input, the output is deterministic.
- **Cohort-independent scores, matched comparisons.** Each sample is ranked against its own
  transcriptome, so a patient's raw scores are identical alone or in a cohort. The archetype is
  relative to the comparison set by definition. The minimum of 30 tumors is the smallest upload
  size at which at most 10% of calls differ from the full-cohort call. When a
  reference set is used, upload and reference are scored on their shared genes, and the app warns
  if they share fewer than 90%.
- **Versioned registry.** Every report is stamped with the Triascade version, the panel version, the comparison set, gene coverage,
  and build date. A new `references/*.rds` file placed in the folder appears in the selector without code changes.
- **Self-contained.** This folder has everything needed to run (app code, scoring engine, panel,
  example data, assets). No internet or external database is required at run time.

## Repository layout

```
app/
├── app.R                   user interface and server (tabs, panel registry, optional matched reference set, plot and report builders)
├── ici_locked_reference.R  scoring engine (singscore and the other scorers used in the study)
├── score_cohort.R          preprocessing, score_uploaded(), per-gene / sub-module detail
├── run.R                   launcher (installs missing packages, starts the app)
├── references/
│   └── ICI_panel_v1.rds    98-gene panel (v1) and alias map
├── example_cohort.csv      example upload (public IMvigor210 subset)
├── www/                    logo and favicon (icon.svg/png, logo.svg/png)
├── README.md               this file
├── SHARING.md              deployment as a static in-browser bundle or on shinyapps.io
└── LICENSE                 MIT License
```

## Sharing

Deployment as a static in-browser bundle or as a hosted application is described in
[`SHARING.md`](SHARING.md).

## Citation and license

A manuscript describing the ICI is in preparation. Until it is published, please cite the
software using the metadata in [`CITATION.cff`](../CITATION.cff) (GitHub shows it as "Cite this
repository").

Source code: **https://github.com/Kishaz/Triascade**

Released under the [MIT License](LICENSE). The bundled example data are a public IMvigor210 subset.

## Authors

- Samuel Mwamburi
- Deepa Bedi ([@deepabedi](https://github.com/deepabedi))
- Fengyuan Huang
- Clayton Yates

## Research use only

Triascade is an **investigational** research tool. It is **not** a validated clinical test, does
not replace approved biomarkers (PD-L1, TMB, MSI) or clinical judgment, and its mechanistic rationale
is hypothesis-generating, not a treatment recommendation.
