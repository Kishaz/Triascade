<p align="center">
  <img src="../app/www/logo.png" alt="Triascade: Immune Cascade Index" width="300">
</p>

<p align="center">
  <a href="https://kishaz.github.io/Triascade/"><img src="https://img.shields.io/badge/Open%20Triascade-runs%20in%20your%20browser-6A2C5A?style=for-the-badge" alt="Open Triascade (runs in your browser)" height="34"></a>
</p>

# Analysis code

This folder holds the scoring code, the analysis scripts and the figure scripts for the Immune
Cascade Index (ICI). Run every script from this folder (`Rscript <script>.R`). Scripts read cohort
data from `analysis/data/` and write to `../results/tables/` and `../results/figures/`. Neither the
input data nor the results are distributed with this repository (see the root
[README](../README.md#what-is-not-in-this-repository)).

- `run_*.R`: analyses. They write result tables and intermediate `.rds` files.
- `make_*.R`: figures and figure panels. They save through `save_fig()` in `ici_theme.R`.
- `svg_join_text.py`: joins the text of saved SVGs so that each label is one editable object.

## Panel and scoring rule

`ICI_98gene_panel.csv` lists each gene with its layer and direction. `ICI_98_module_assignment.csv`
assigns genes to the six co-expression modules.

| Layer | Activating genes | Suppressive genes |
|---|---|---|
| Sensory | 21 | 0 |
| Integration | 21 | 20 |
| Execution | 19 | 19 |

IFNG and TGFB1 sit in two layers and count in both, giving 98 distinct genes. A gene absent from an
expression matrix is dropped from its layer. The Composite score is the mean of the three layer
scores, each z-scored.

Two scoring schemes are used:

- **Binary cohort-median scoring** (cohort-level analyses). A gene is coded 1 when its expression is
  at or above the cohort median. Sensory is the number of its genes coded 1. Integration and
  Execution are the number of activating genes coded 1 minus the number of suppressive genes
  coded 1. The score is relative to the cohort, so it requires a cohort.
- **Signed singscore** (individual-level analyses). Each gene is ranked among all genes in the
  sample. For each gene set, the mean rank is scaled to its theoretical range and centered at
  zero. Activating sets add this value and suppressive sets subtract it. The score depends on one sample only and is invariant to any monotone transformation
  of expression.

## Scoring module: `ici_locked_reference.R`

The module defines functions only (`source("ici_locked_reference.R")`). Expression matrices are
genes (rows) by samples (columns).

| Function | Purpose |
|---|---|
| `load_panel()` | Reads the 98-gene panel. |
| `score_cohort_median(expr, PANEL)` | Binary cohort-median layer scores. |
| `score_singscore(expr, PANEL)` | Signed singscore layer scores, one sample at a time. |
| `score_panelz(expr, PANEL)` | Within-sample panel z-score contrast. Continuous and single-sample, but not rank based, so it depends on the expression scale. |
| `fit_locked_reference(expr_ref, PANEL)` | Fixes per-gene thresholds and layer z-score statistics on a reference set. |
| `score_locked(expr_new, ref, mode)` | Scores samples against a fixed reference. Modes: `quantile` (per-gene rank against the reference; default), `direct` (value against the reference median; same platform and normalization), `selfnorm` (per-sample z-score across the panel, then a fixed standardized threshold). |
| `concordance()`, `archetype_agreement()` | Agreement between two sets of scores. |

A copy of this module ships with the application in `app/ici_locked_reference.R`.

Example:

```r
source("ici_locked_reference.R")
PANEL <- load_panel("ICI_98gene_panel.csv")
cm <- score_cohort_median(expr, PANEL)   # cohort-level scores
ss <- score_singscore(expr, PANEL)       # single-sample scores
```

A complete worked example on simulated data is in [`../example/`](../example/).

## Figure scripts

Outputs are written to `results/figures/` when the scripts are run locally. Working file names
differ from the figure numbers for the supplementary figures.

| Figure | Script | Output file |
|---|---|---|
| Figure 1 | `make_fig1_full.R` | `composite/Fig1` |
| Figure 2 | `make_fig2_combined.R` | `composite/Fig2` |
| Figure 3 | Panels: `make_fig3_flow.R` (A), `make_fig3_atlas.R` (B), `make_fig3b_separation.R` (C), `make_fig3c_doseresponse.R` (D), `make_fig_archetypes.R` (E). Assembly: `make_fig3_composite.R` (PNG) and `../results/figures/compose_svgs.py` (SVG) | `composite/Fig3` (panels `panels/Fig3a_flow`, `Fig3b_atlas`, `Fig3c_separation`, `Fig3d_doseresponse`, `Fig3e_alluvial`) |
| Figure 4 | `make_fig4_composite.R` (panels and PNG) and `../results/figures/compose_svgs.py` (SVG) | `composite/Fig4` (panels `panels/Fig4a_ranking`, `Fig4b_heatmap`, `Fig4c_grids`) |
| Figure 5 | `make_fig_predictive.R` | `composite/Fig5` |
| Figure 6 | `make_fig_cascade_biology.R` | `composite/Fig6` |
| Figure 7 | `make_fig_archetype_biology.R` | `composite/Fig7` |
| Figure S1 | None (hand-drawn PRISMA study-selection flow) | `composite/FigS2` |
| Figure S2 | `make_supp_coexpression.R` | `composite/FigS1` |
| Figure S3 | `make_supp_concordance.R` | `composite/FigS3` |
| Figure S4 | `make_fig_io_landscape.R` | `panels/FigS8` |
| Figure S5 | `make_fig3b_auc.R` | `panels/FigS4` |
| Figure S6 | `make_fig3b_separation.R` | `composite/FigS5` |
| Figure S7 | `make_fig_addedvalue.R` | `composite/FigS6` |
| Figure S8 | `run_su2c_mark_validation.R`, then `make_supp_su2c_mark.R` | `composite/FigS10` |
| Figure S9 | `run_stability.R`, then `make_supp_stability.R` | `panels/FigS7` |
| Figure S10 | `make_supp_triascade_tool.R` | `panels/FigS9` |
| Figure S11 | `make_fig_s11_app_io.R` (run from the repository root) | `composite/FigS11_app_io` |

Figures are finished for print with `../results/figures/apply_margins.py` (uniform margins) and
`../results/figures/fit_cell.py` (Arial, Cell Press page size). Each output is written as `.png` and `.svg`.
