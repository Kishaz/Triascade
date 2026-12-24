# =============================================================================
# Simulated example cohort for the Triascade app ("Try example cohort").
# Writes app/example_cohort.csv: 60 simulated tumors x (98 panel genes + 10,000
# background genes), log2-scale expression. Every value is simulated; no study
# or patient data are used.
#   - three correlated latent layer states (Sensory, Integration, Execution) per tumor;
#   - activating panel genes follow their layer state, suppressive panel genes
#     follow its negative, with gene-level noise;
#   - background genes have their own mean level and noise, so singscore has a
#     whole transcriptome to rank against (the app expects >= 10,000 genes).
# Input:  analysis/ICI_98gene_panel.csv (gene names and layer membership only)
# Output: app/example_cohort.csv
# Run from the repository root:  Rscript example/simulate_app_example.R
# =============================================================================
set.seed(20261216)
panel <- read.csv("analysis/ICI_98gene_panel.csv", stringsAsFactors = FALSE)
genes <- unique(panel$gene)

N <- 60                                   # tumors
N_BACKGROUND <- 10000                     # background genes
background <- sprintf("BG%05d", seq_len(N_BACKGROUND))
samples <- sprintf("SIM_%03d", seq_len(N))

# layer state that drives each panel gene, and its sign
gene_layer <- function(layer) sub("_(positive|negative)$", "", layer)
drive <- data.frame(gene = panel$gene, layer = gene_layer(panel$layer),
                    sign = ifelse(panel$direction == "suppresses", -1, 1))

# correlated latent layer states
common <- rnorm(N)
L <- cbind(Sensory     = 0.6 * common + rnorm(N, sd = 0.8),
           Integration = 0.6 * common + rnorm(N, sd = 0.8),
           Execution   = 0.6 * common + rnorm(N, sd = 0.8))

# panel genes: a gene in two layers follows the mean of its drivers
panel_expr <- t(sapply(genes, function(g) {
  d <- drive[drive$gene == g, ]
  signal <- rowMeans(sapply(seq_len(nrow(d)), function(i) d$sign[i] * L[, d$layer[i]]))
  runif(1, 4, 9) + signal + rnorm(N, sd = 0.9)
}))

# background genes: each with its own mean level
bg_mean <- runif(N_BACKGROUND, 0.5, 11)
bg_expr <- matrix(rnorm(N_BACKGROUND * N, mean = rep(bg_mean, N), sd = 1.2), nrow = N_BACKGROUND)
expr <- pmax(rbind(panel_expr, bg_expr), 0)
dimnames(expr) <- list(c(genes, background), samples)

write.csv(data.frame(gene = rownames(expr), round(expr, 3), check.names = FALSE),
          "app/example_cohort.csv", row.names = FALSE)
cat(sprintf("Simulated app example: %d genes x %d tumors -> app/example_cohort.csv\n", nrow(expr), ncol(expr)))
