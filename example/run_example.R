# =============================================================================
# Worked example of the ICI analysis workflow on simulated data.
#
# Runs the same steps as the study analyses, on the three simulated cohorts in
# example/data/ (see simulate_data.R):
#   1. layer scores by binary cohort-median scoring (cohort level) and by signed
#      singscore (single sample), using the scoring module of the analysis;
#   2. archetype calls: layer scores standardized within each cohort; immune-intact
#      when the lowest standardized layer is >= -0.5 SD, otherwise the lowest layer
#      names the archetype (Sensory = cold, Integration = blocked,
#      Execution = execution-impaired);
#   3. per-cohort response AUC for each layer with DeLong 95% CIs;
#   4. random-effects (DerSimonian-Laird) pooling of the per-cohort AUCs on the
#      logit scale, as in analysis/run_pooled_auc.R;
#   5. one figure of the per-cohort and pooled Integration AUC.
#
# Input:  example/data/ (run simulate_data.R first), analysis/ICI_98gene_panel.csv,
#         analysis/ici_locked_reference.R
# Output: example/output/ (scores, archetypes, AUC tables and the figure). The
#         output folder is not tracked by git.
# Run from the repository root:
#   Rscript example/simulate_data.R
#   Rscript example/run_example.R
# Packages: data.table, pROC, ggplot2
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(pROC); library(ggplot2) })
source("analysis/ici_locked_reference.R")
PANEL <- load_panel("analysis/ICI_98gene_panel.csv")
OUT <- "example/output"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LAYERS <- c("Sensory", "Integration", "Execution")
FLOOR <- -0.5

read_cohort <- function(id) {
  e <- fread(sprintf("example/data/cohort_%s_expression.csv", id), data.table = FALSE)
  expr <- as.matrix(e[, -1]); rownames(expr) <- toupper(e$gene)
  y <- fread(sprintf("example/data/cohort_%s_response.csv", id), data.table = FALSE)
  stopifnot(identical(y$sample, colnames(expr)))
  list(expr = expr, y = y$response)
}

call_archetype <- function(sc) {
  z <- scale(as.matrix(sc[, LAYERS]))                   # standardized within the cohort
  lowest <- LAYERS[apply(z, 1, which.min)]
  name <- c(Sensory = "cold", Integration = "blocked", Execution = "execution-impaired")
  ifelse(apply(z, 1, min) >= FLOOR, "immune-intact", name[lowest])
}

auc_ci <- function(y, s) {
  r <- roc(y, s, quiet = TRUE, direction = "<")         # direction fixed: higher score = responder
  ci <- ci.auc(r, method = "delong")
  c(auc = as.numeric(r$auc), lo = ci[1], hi = ci[3])
}

pool_dl <- function(auc, lo, hi) {                       # DerSimonian-Laird on logit(AUC)
  lg <- function(a) log(a / (1 - a)); ilg <- function(x) 1 / (1 + exp(-x))
  cap <- function(a) pmin(pmax(a, 1e-3), 1 - 1e-3)
  y <- lg(cap(auc)); s2 <- ((lg(cap(hi)) - lg(cap(lo))) / (2 * 1.96))^2; k <- length(y)
  w <- 1 / s2; yf <- sum(w * y) / sum(w); Q <- sum(w * (y - yf)^2)
  t2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
  wr <- 1 / (s2 + t2); yr <- sum(wr * y) / sum(wr); se <- sqrt(1 / sum(wr))
  c(auc = ilg(yr), lo = ilg(yr - 1.96 * se), hi = ilg(yr + 1.96 * se),
    I2 = if (Q > k - 1) 100 * (Q - (k - 1)) / Q else 0, k = k)
}

scores <- list(); aucs <- list()
for (id in c("A", "B", "C")) {
  d <- read_cohort(id)
  cm <- score_cohort_median(d$expr, PANEL)               # cohort-level scheme
  ss <- score_singscore(d$expr, PANEL)                   # single-sample scheme
  cm <- cm[match(colnames(d$expr), cm$sample), ]; ss <- ss[match(colnames(d$expr), ss$sample), ]
  scores[[id]] <- data.frame(cohort = id, sample = cm$sample, response = d$y,
                             setNames(cm[, LAYERS], paste0(LAYERS, "_cohort_median")),
                             setNames(ss[, LAYERS], paste0(LAYERS, "_singscore")),
                             archetype = call_archetype(cm), check.names = FALSE)
  for (L in LAYERS) for (sch in c("cohort_median", "singscore")) {
    s <- if (sch == "cohort_median") cm[[L]] else ss[[L]]
    aucs[[length(aucs) + 1]] <- data.frame(cohort = id, layer = L, scoring = sch,
                                           n = length(d$y), responders = sum(d$y), t(auc_ci(d$y, s)))
  }
}
S <- do.call(rbind, scores); A <- do.call(rbind, aucs)
P <- do.call(rbind, lapply(split(A, list(A$layer, A$scoring)), function(x)
  data.frame(layer = x$layer[1], scoring = x$scoring[1], t(pool_dl(x$auc, x$lo, x$hi)))))

write.csv(S, file.path(OUT, "scores_and_archetypes.csv"), row.names = FALSE)
write.csv(A, file.path(OUT, "auc_by_cohort.csv"), row.names = FALSE)
write.csv(P, file.path(OUT, "auc_pooled.csv"), row.names = FALSE)

# data-to-viz: Num & Cat > one num (AUC with CI), one cat (cohort), one value per group
#   -> lollipop / barplot; dot-and-interval (forest) chosen, the standard display for
#   effect sizes with CIs; caveats checked: cohorts ordered, chance line at 0.5 shown.
FI <- rbind(transform(A[A$layer == "Integration" & A$scoring == "cohort_median", c("cohort", "auc", "lo", "hi")],
                      label = paste("Cohort", cohort)),
            data.frame(cohort = "pooled", P[P$layer == "Integration" & P$scoring == "cohort_median", c("auc", "lo", "hi")],
                       label = "Pooled (random effects)"))
FI$label <- factor(FI$label, levels = rev(FI$label))
p <- ggplot(FI, aes(auc, label)) +
  geom_vline(xintercept = 0.5, linetype = 2) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, orientation = "y") +
  geom_point(aes(shape = cohort == "pooled"), size = 3, show.legend = FALSE) +
  scale_shape_manual(values = c(16, 18)) +
  scale_x_continuous("Integration AUC (cohort-median scoring), 95% CI", limits = c(0, 1)) +
  labs(y = NULL) + theme_classic(base_size = 11) +
  theme(panel.grid = element_blank(), axis.text = element_text(colour = "black"))
ggsave(file.path(OUT, "integration_auc_forest.png"), p, width = 5.5, height = 2.6, dpi = 300, bg = "white")

cat("Example finished. Outputs in example/output/:\n")
cat(paste0("  ", list.files(OUT), collapse = "\n"), "\n")
