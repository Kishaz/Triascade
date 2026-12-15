# =============================================================================
# Joint layer-state configurations (Fig 6b; Supplementary Table 10): observed vs
# expected-under-independence frequencies for the eight Sensory/Integration/
# Execution high-low combinations, with standardized residuals (multinomial), so the
# specific configurations driving the significant chi-square can be identified.
# Concordant = all three layers high (111) or all low (000); every other state is
# discordant (high and low layers mixed). The type column is read from
# ICI_cascade_patterns.csv (make_fig_cascade_biology.R, Fig 6b grouping).
# Output: results/tables/ICI_SuppTable_layer_configs.csv
# Run from analysis/:  Rscript make_supp_layer_configs.R
# =============================================================================
D <- read.csv("../results/tables/ICI_cascade_patterns.csv", stringsAsFactors = FALSE)
D$pattern <- sprintf("%03d", as.integer(D$pattern))         # keep SIE bit order
# standardized residual for a multinomial goodness-of-fit test, the same formula as
# make_fig_cascade_biology.R (Fig 6b and the Results text)
D$std_residual <- round((D$observed - D$expected) / sqrt(D$expected * (1 - D$expected / sum(D$expected))), 2)
D$expected <- round(D$expected, 1)
D <- D[order(-D$std_residual), c("pattern","type","observed","expected","std_residual")]
names(D)[1] <- "SIE_pattern"
out <- "../results/tables/ICI_SuppTable_layer_configs.csv"
write.csv(D, out, row.names = FALSE)
cat("wrote", out, "  (chi-square total =", round(sum((D$observed-D$expected)^2/D$expected),1), ")\n\n")
print(D, row.names = FALSE)
cat("\nEnriched (observed > expected):", paste(D$SIE_pattern[D$observed > D$expected], collapse = ", "),
    "\nDepleted (observed < expected):", paste(D$SIE_pattern[D$observed < D$expected], collapse = ", "), "\n")
