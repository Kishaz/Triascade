# Changelog

Triascade versions its software, its gene panel and its scoring method separately. Every report
records all three.

## 2.0.0 (in development)

Panel: ICI panel v1 (98 genes, unchanged). Scoring: signed singscore.

### Changed

- The app is named Triascade (released as CascadeScope in 1.0.0).
- Scoring is reference-free. Each tumor is scored by signed singscore against its own
  transcriptome, so its layer scores do not depend on any other sample. Release 1.0.0 scored each
  tumor against a frozen per-gene reference.
- Archetypes and standardized read-outs are made only against tumors profiled the same way: the
  upload itself when it holds at least 30 tumors, or a matched reference set of at least 30 tumors
  supplied with the upload. Otherwise only raw layer scores are reported.
- Uploads must contain the whole transcriptome (at least 10,000 genes), because each gene is ranked
  against all genes in the sample.
- The panel file is `references/ICI_panel_v1.rds`. It holds the panel and the gene alias map only.
- Reports record the Triascade version, the panel version and the comparison set.
- The app's example cohort is simulated (`example/simulate_app_example.R`). It replaces the
  public IMvigor210 subset.

### Added

- Unit tests of the scoring code and the app (`tests/testthat/`), run on every push.
- A worked example of the analysis workflow on simulated data (`example/`).

## 1.0.0 (2026-11-05)

First release, as CascadeScope. Scores ICI panel v1 against a frozen per-gene reference.
Archived on Zenodo (DOI 10.5281/zenodo.23980406).
