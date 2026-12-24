# =============================================================================
# Which comparison population can a deployed archetype call use?
#
# Triascade scores each tumor by singscore (reference-free), but the archetype is a
# standardized, population-relative call. This script tests the two candidate comparison
# populations on the 15 public cohorts (1,052 pretreatment tumors; Friedrich excluded):
#   (1) a FIXED pan-cohort scale (built leaving the tested cohort out), versus
#   (2) the cohort itself (the within-cohort definition used in the study).
# and how large a within-upload comparison set must be for stable calls.
#
# Reads analysis/pancancer_validation.rds READ-ONLY (singscore layer scores sens_ss,
# integ_ss, exec_ss and response y per tumor) and checks that it is unchanged.
# Writes two result tables to results/tables/:
#   ICI_comparison_population_by_cohort.csv   per cohort (Table S20)
#   ICI_comparison_population_summary.csv     pooled tests and the upload-size simulation (Table S21)
# Run from analysis/:  Rscript run_comparison_population_check.R
# =============================================================================
suppressPackageStartupMessages(library(data.table))
RDS <- "pancancer_validation.rds"; md5_before <- tools::md5sum(RDS)
X <- readRDS(RDS)
POOL <- setdiff(names(X), "Friedrich")
D <- rbindlist(lapply(POOL, function(k) data.table(cohort = k, cancer = X[[k]]$cancer,
                                                   X[[k]]$scores[, c("sample", "y", "sens_ss", "integ_ss", "exec_ss")])))
LAY <- c(Sensory = "sens_ss", Integration = "integ_ss", Execution = "exec_ss")
CUT <- -0.5

call <- function(Z) { w <- c("cold", "blocked", "Execution-impaired")[max.col(-Z, ties.method = "first")]
  ifelse(apply(Z, 1, min) >= CUT, "immune-intact", w) }
zs <- function(M, mu, s) sweep(sweep(M, 2, mu, "-"), 2, s, "/")
kappa <- function(a, b) { l <- union(a, b); t <- table(factor(a, l), factor(b, l))
  po <- sum(diag(t)) / sum(t); pe <- sum(rowSums(t) * colSums(t)) / sum(t)^2; (po - pe) / (1 - pe) }

## within-cohort calls (as in the study) and fixed-scale calls (scale built without the cohort)
D[, within := call(zs(as.matrix(.SD), colMeans(.SD), apply(.SD, 2, sd))), by = cohort, .SDcols = LAY]
D[, fixed := { R <- D[cohort != .BY$cohort, ..LAY]; call(zs(as.matrix(.SD), colMeans(R), apply(R, 2, sd))) },
  by = cohort, .SDcols = LAY]

## ---- Table S20: per cohort ----
C <- D[, .(n = .N,
           sens_mean = mean(sens_ss), integ_mean = mean(integ_ss), exec_mean = mean(exec_ss),
           intact_within_pct = 100 * mean(within == "immune-intact"), intact_fixed_pct = 100 * mean(fixed == "immune-intact"),
           cold_within_pct = 100 * mean(within == "cold"), cold_fixed_pct = 100 * mean(fixed == "cold"),
           agreement_pct = 100 * mean(within == fixed), kappa = kappa(within, fixed)), by = .(cohort, cancer)]
C <- rbind(C, D[, .(cohort = "All cohorts", cancer = "", n = .N,
           sens_mean = mean(sens_ss), integ_mean = mean(integ_ss), exec_mean = mean(exec_ss),
           intact_within_pct = 100 * mean(within == "immune-intact"), intact_fixed_pct = 100 * mean(fixed == "immune-intact"),
           cold_within_pct = 100 * mean(within == "cold"), cold_fixed_pct = 100 * mean(fixed == "cold"),
           agreement_pct = 100 * mean(within == fixed), kappa = kappa(within, fixed))])
fwrite(C, "../results/tables/ICI_comparison_population_by_cohort.csv")

## ---- Table S21: pooled tests ----
S <- list()
for (l in names(LAY)) { f <- summary(lm(D[[LAY[[l]]]] ~ D$cohort)); m <- D[, mean(get(LAY[[l]])), by = cohort]$V1
  S[[length(S) + 1]] <- data.table(analysis = "Platform dependence", comparison = "", group = l, n = nrow(D),
    measure = "Variance in raw singscore explained by cohort (R2)", value = f$r.squared, lo = NA_real_, hi = NA_real_)
  S[[length(S) + 1]] <- data.table(analysis = "Platform dependence", comparison = "", group = l, n = nrow(D),
    measure = "Range of cohort means (pooled SD units)", value = diff(range(m)) / sd(D[[LAY[[l]]]]), lo = NA_real_, hi = NA_real_) }
for (v in c("within", "fixed")) {
  lab <- c(within = "Within cohort", fixed = "Fixed pan-cohort scale")[[v]]
  r <- mantelhaen.test(xtabs(~ factor(get(v) == "immune-intact", c(TRUE, FALSE)) + factor(y, c(1, 0)) + cohort, D))
  S[[length(S) + 1]] <- data.table(analysis = "Response association", comparison = lab, group = "immune-intact vs other archetypes",
    n = nrow(D), measure = "Mantel-Haenszel odds ratio, stratified by cohort", value = unname(r$estimate), lo = r$conf.int[1], hi = r$conf.int[2])
  for (a in c("immune-intact", "cold", "blocked", "Execution-impaired")) { i <- D[[v]] == a
    S[[length(S) + 1]] <- data.table(analysis = "Response association", comparison = lab, group = a, n = sum(i),
      measure = "Response rate (%)", value = 100 * mean(D$y[i]), lo = NA_real_, hi = NA_real_) } }
## upload-size simulation: random uploads of m tumors drawn from one cohort, 200 draws per cohort and
## size; share of calls that differ from the full-cohort call. The SAME cohorts are used at every size
## (the four with >= 60 tumors, so even the largest upload is at most half the cohort), so the curve
## reflects upload size and not a change in which cohorts contribute.
set.seed(1); BIG <- D[, .N, by = cohort][N >= 60, cohort]
for (m in c(10, 15, 20, 25, 30)) { fl <- c(); nco <- 0
  for (k in BIG) { d <- D[cohort == k]; nco <- nco + 1
    for (b in 1:200) { i <- sample(nrow(d), m); M <- as.matrix(d[i, ..LAY])
      fl <- c(fl, mean(call(zs(M, colMeans(M), apply(M, 2, sd))) != d$within[i])) } }
  S[[length(S) + 1]] <- data.table(analysis = "Comparison-set size", comparison = "Within upload",
    group = sprintf("%d tumors per upload (%d cohorts, 200 draws each)", m, nco), n = m,
    measure = "Calls that differ from the full-cohort call (%)", value = 100 * mean(fl), lo = NA_real_, hi = NA_real_) }
S <- rbindlist(S)
fwrite(S, "../results/tables/ICI_comparison_population_summary.csv")

stopifnot(identical(md5_before, tools::md5sum(RDS)))
print(C[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 2) else v)])
print(S[, lapply(.SD, function(v) if (is.numeric(v)) round(v, 3) else v)])
