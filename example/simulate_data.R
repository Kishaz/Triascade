# =============================================================================
# Simulated example data for the ICI workflow.
#
# Writes three small simulated cohorts (gene x sample log2 expression, plus a
# binary response label) to example/data/. The data are synthetic: every value
# is drawn from the random model below and carries no information about any
# real tumor or any study result.
#
# Model, per cohort:
#   - each tumor has three latent layer states (Sensory, Integration, Execution),
#     correlated with one another;
#   - activating panel genes follow their layer state, suppressive panel genes
#     follow its negative, with gene-level noise;
#   - background genes are noise, so singscore has a transcriptome to rank against;
#   - a cohort-specific offset mimics a platform or pipeline shift;
#   - response is drawn from a logistic model on the latent states.
#
# Input:  analysis/ICI_98gene_panel.csv (gene names and layer membership only)
# Output: example/data/cohort_<A|B|C>_expression.csv, example/data/cohort_<A|B|C>_response.csv
# Run from the repository root:  Rscript example/simulate_data.R
# =============================================================================
set.seed(20261215)
panel <- read.csv("analysis/ICI_98gene_panel.csv", stringsAsFactors = FALSE)
genes <- unique(panel$gene)
dir.create("example/data", showWarnings = FALSE, recursive = TRUE)

N_BACKGROUND <- 1900                     # background genes per sample
background <- sprintf("BG%04d", seq_len(N_BACKGROUND))

# layer state that drives each panel gene, and its sign
gene_layer <- function(layer) sub("_(positive|negative)$", "", layer)
drive <- data.frame(gene = panel$gene, layer = gene_layer(panel$layer),
                    sign = ifelse(panel$direction == "suppresses", -1, 1))

simulate_cohort <- function(id, n, offset) {
  # correlated latent layer states
  common <- rnorm(n)
  L <- cbind(Sensory     = 0.6 * common + rnorm(n, sd = 0.8),
             Integration = 0.6 * common + rnorm(n, sd = 0.8),
             Execution   = 0.6 * common + rnorm(n, sd = 0.8))
  samples <- sprintf("%s_%03d", id, seq_len(n))

  # panel genes: a gene in two layers follows the mean of its drivers
  panel_expr <- t(sapply(genes, function(g) {
    d <- drive[drive$gene == g, ]
    signal <- rowMeans(sapply(seq_len(nrow(d)), function(i) d$sign[i] * L[, d$layer[i]]))
    6 + offset + signal + rnorm(n, sd = 0.9)
  }))
  bg_expr <- matrix(rnorm(N_BACKGROUND * n, mean = 6 + offset, sd = 1.5), nrow = N_BACKGROUND)
  expr <- rbind(panel_expr, bg_expr)
  dimnames(expr) <- list(c(genes, background), samples)

  # response from the latent states
  eta <- -0.8 + 0.4 * L[, "Sensory"] + 0.9 * L[, "Integration"] + 0.5 * L[, "Execution"]
  response <- rbinom(n, 1, plogis(eta))

  write.csv(data.frame(gene = rownames(expr), round(expr, 4), check.names = FALSE),
            sprintf("example/data/cohort_%s_expression.csv", id), row.names = FALSE)
  write.csv(data.frame(sample = samples, response = response),
            sprintf("example/data/cohort_%s_response.csv", id), row.names = FALSE)
}

simulate_cohort("A", n = 60, offset = 0.0)
simulate_cohort("B", n = 50, offset = 0.7)
simulate_cohort("C", n = 40, offset = -0.5)
cat("Simulated cohorts written to example/data/\n")
