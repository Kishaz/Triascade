# Contributing

Bug reports and suggestions are welcome as GitHub issues. Use the bug report template and
reproduce the problem with the bundled example cohort (`app/example_cohort.csv`) or the
simulated data in `example/`. Please do not post patient-level data.

## Before opening a pull request

1. Run the tests from the repository root:

   ```r
   testthat::test_dir("tests/testthat")
   ```

2. Run the worked example:

   ```bash
   Rscript example/simulate_data.R
   Rscript example/run_example.R
   ```

3. Keep the scoring module in step. `analysis/ici_locked_reference.R` and
   `app/ici_locked_reference.R` must stay identical.

The same checks run automatically on every pull request.

Triascade is a research tool. Changes that alter scores must say so in the pull request and
explain why.
