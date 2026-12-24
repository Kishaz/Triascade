# =====================================================================
# Leave-one-gene-out stability of the Integration x treatment result
#     in I-SPY2 (is the signal driven by any single gene?)
# Output: results/tables/stability_leavegeneout.csv
# Run from analysis/:  Rscript run_stability.R
# =====================================================================
suppressPackageStartupMessages({ library(data.table); library(pROC) })
source("ici_locked_reference.R")
PANEL <- load_panel("ICI_98gene_panel.csv")

auc1 <- function(y, s) as.numeric(auc(y, s, quiet = TRUE, direction = "<"))

## ---- load I-SPY2 ----
parse_sm <- function(f) { ln <- readLines(gzfile(f), warn = FALSE); ln <- ln[grepl("^!Sample_", ln)]; out <- list()
  for (r in strsplit(ln, "\t")) { k <- sub("^!Sample_", "", r[1]); v <- gsub('"', '', r[-1])
    if (grepl("^characteristics", k)) { i <- which(grepl(":", v))[1]; if (is.na(i)) next
      nm <- make.names(trimws(sub(":.*$", "", v[i]))); v <- trimws(sub("^[^:]*: *", "", v)) } else nm <- make.names(k)
    while (nm %in% names(out)) nm <- paste0(nm, ".x"); out[[nm]] <- v }
  n <- max(lengths(out)); as.data.frame(lapply(out, function(x){length(x)<-n; x}), stringsAsFactors = FALSE) }
md <- rbind(parse_sm("data/ISPY2_GPL20078_series.txt.gz")[,c("patient.id","arm","her2","pcr")],
            parse_sm("data/ISPY2_GPL30493_series.txt.gz")[,c("patient.id","arm","her2","pcr")])
n01 <- function(v) ifelse(grepl("pos|[+]|yes|^1$", v, TRUE), 1L, ifelse(grepl("neg|[-]|no|^0$", v, TRUE), 0L, NA))
md$.id <- as.character(md$patient.id); md$.her2 <- n01(md$her2); md$.pcr <- n01(md$pcr)
md$.arm2 <- ifelse(grepl("Pembrolizumab", md$arm), "pembro", ifelse(md$arm == "Paclitaxel", "control", NA))
ex <- as.data.frame(fread("data/ISPY2_geneExp_n988.txt.gz")); rownames(ex) <- toupper(ex[[1]]); ex[[1]] <- NULL
ex <- as.matrix(ex); colnames(ex) <- as.character(colnames(ex))
elig <- subset(md, .arm2 %in% c("pembro","control") & .her2 == 0 & !is.na(.pcr) & .id %in% colnames(ex))
elig <- elig[!duplicated(elig$.id), ]; E <- ex[, elig$.id]
y <- elig$.pcr; arm <- factor(elig$.arm2, c("control","pembro"))
z <- function(v) scale(v)[,1]
int_p <- function(sc) anova(glm(y~z(sc)+arm, binomial), glm(y~z(sc)*arm, binomial), test="LRT")[2,"Pr(>Chi)"]

## ---- leave-one-gene-out stability, primary singscore analysis ----
# The primary predictive analysis uses signed singscore (Fig 5), and the I-SPY2
# interaction is exploratory. This asks whether any single Integration gene drives
# the interaction OR or the pembrolizumab-arm AUC.
int_or <- function(sc){ f <- glm(y~z(sc)*arm, binomial); exp(coef(f)[["z(sc):armpembro"]]) }
ssI <- function(P) { s <- score_singscore(E, P); s[match(elig$.id, s$sample), "Integration"] }
full <- ssI(PANEL)
intgenes <- c(PANEL$INTPOS, PANEL$INTNEG)
loo <- do.call(rbind, lapply(intgenes, function(drop) {
  P2 <- PANEL; P2$INTPOS <- setdiff(PANEL$INTPOS, drop); P2$INTNEG <- setdiff(PANEL$INTNEG, drop)
  s <- ssI(P2)
  data.frame(dropped = drop, interaction_OR = int_or(s), interaction_p = int_p(s),
             AUC_pembro = auc1(y[arm=="pembro"], s[arm=="pembro"])) }))
full_row <- data.frame(dropped = "(full panel)", interaction_OR = int_or(full), interaction_p = int_p(full),
                       AUC_pembro = auc1(y[arm=="pembro"], full[arm=="pembro"]))
cat(sprintf("full panel: OR %.2f, P %.3f, AUC %.3f\n", full_row$interaction_OR, full_row$interaction_p, full_row$AUC_pembro))
cat(sprintf("LOO (%d genes): OR %.2f-%.2f | P %.3f-%.3f | AUC %.3f-%.3f\n", nrow(loo),
  min(loo$interaction_OR), max(loo$interaction_OR), min(loo$interaction_p), max(loo$interaction_p),
  min(loo$AUC_pembro), max(loo$AUC_pembro)))
write.csv(rbind(full_row, loo), "../results/tables/stability_leavegeneout.csv", row.names = FALSE)
