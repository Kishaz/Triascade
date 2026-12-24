# =============================================================================
# Scoring sensitivity analysis (gene dropout).
# In IMvigor210 (full transcriptomes available): random gene dropout of 10% and
# 20% of the 98-gene panel -> Pearson correlation of the Integration score vs full
# coverage, response AUC, and archetype concordance.
# The continuous score and AUC use reference-free singscore (individual level);
# archetype concordance uses binary cohort-median, the scorer of the archetype
# analyses (Fig 7).
# Inputs: ICI_98gene_panel.csv, data/imvigor210/imvigor210_clean.rds.
# Output: results/tables/ICI_SuppTable_scoring_sensitivity.csv
# Run from analysis/:  Rscript make_supp_scoring_sensitivity.R
# =============================================================================
suppressPackageStartupMessages({ library(pROC); library(data.table) })
source("ici_locked_reference.R")
PANEL <- load_panel("ICI_98gene_panel.csv"); PG_ALL <- unique(toupper(unlist(PANEL)))
o <- readRDS("data/imvigor210/imvigor210_clean.rds"); E <- as.matrix(o$E); rownames(E) <- toupper(rownames(o$E))
y01 <- ifelse(o$pd$binaryResponse=="CR/PR",1L, ifelse(o$pd$binaryResponse=="SD/PD",0L,NA))
keep <- !is.na(y01); E <- E[, keep]; y <- y01[keep]
PG <- intersect(PG_ALL, rownames(E))                        # panel genes present
cat(sprintf("IMvigor210: %d samples with response (R %d / NR %d); %d/%d panel genes present\n",
            ncol(E), sum(y), sum(y==0), length(PG), length(PG_ALL)))

ord <- function(sc, Emat) sc[match(colnames(Emat), sc$sample), ]
layers_of <- function(Emat) ord(score_singscore(Emat, PANEL), Emat)        # continuous score, AUC
arch_of   <- function(Emat) ord(score_cohort_median(Emat, PANEL), Emat)    # archetypes (as Fig 7)
auc1 <- function(s) as.numeric(auc(y, s, direction="<", quiet=TRUE, levels=c(0,1)))
arch <- function(sc){ Z <- apply(sc[,c("Sensory","Integration","Execution")], 2, function(v) (v-mean(v))/sd(v))
  w <- c("Sensory","Integration","Execution")[max.col(-Z, ties.method="first")]
  ifelse(apply(Z,1,min) >= -0.5, "intact",
    ifelse(w=="Sensory","cold", ifelse(w=="Integration","blocked","execution-impaired"))) }

full <- layers_of(E); int_full <- full$Integration; arch_full <- arch(arch_of(E))
cat(sprintf("Full coverage: Integration AUC = %.3f\n\n", auc1(int_full)))

# ---- (i) random gene dropout (mean over 25 seeds) ---------------------------
dropout <- function(frac, nseed=25){
  st <- t(sapply(seq_len(nseed), function(s){ set.seed(s)
    drop <- sample(PG, round(frac*length(PG)))
    Ed <- E[setdiff(rownames(E), drop), , drop=FALSE]
    sc <- layers_of(Ed)
    c(r = cor(int_full, sc$Integration, use="complete.obs"),
      auc = auc1(sc$Integration),
      conc = mean(arch(arch_of(Ed)) == arch_full)) }))
  colMeans(st) }
d10 <- dropout(0.10); d20 <- dropout(0.20)

TAB <- data.frame(
  analysis = c("10% gene dropout","20% gene dropout"),
  Integration_r = round(c(d10["r"], d20["r"]), 2),
  response_AUC  = round(c(d10["auc"], d20["auc"]), 3),
  archetype_concordance_pct = round(100*c(d10["conc"], d20["conc"])),
  note = sprintf("singscore Integration; full-coverage AUC %.3f; archetypes by cohort-median", auc1(int_full)))
out <- "../results/tables/ICI_SuppTable_scoring_sensitivity.csv"
write.csv(TAB, out, row.names=FALSE)
cat("wrote", out, "\n\n"); print(TAB[,1:4], row.names=FALSE)
cat(sprintf("\nFull-coverage Integration AUC = %.3f\n", auc1(int_full)))
