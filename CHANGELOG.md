# Changelog

Triascade versions its software, its gene panel and its scoring method separately. Every report
records all three.

## 1.0.0

First release. Panel: ICI panel v1 (98 genes). Scoring: signed singscore.

- Each tumor is scored by signed singscore against its own transcriptome, so its layer scores do
  not depend on any other sample.
- Archetypes and standardized read-outs are made only against tumors profiled the same way: the
  upload itself when it holds at least 30 tumors, or a matched reference set of at least 30 tumors
  supplied with the upload. Otherwise only raw layer scores are reported.
- Uploads must contain the whole transcriptome (at least 10,000 genes), because each gene is ranked
  against all genes in the sample.
- The panel file is `references/ICI_panel_v1.rds`. It holds the panel and the gene alias map.
- Reports record the Triascade version, the panel version and the comparison set.
- The app's example cohort is simulated (`example/simulate_app_example.R`).
- Unit tests of the scoring code and the app (`tests/testthat/`) and a worked example of the
  analysis workflow on simulated data (`example/`) run on every push.
