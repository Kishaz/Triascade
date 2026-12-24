# =====================================================================
# Independent individual-level test of the ICI framework on SU2C-MARK NSCLC
# (Ravi et al., Nat Genet 2023; open processed data, Zenodo 10.5281/zenodo.7625517).
# This cohort is not part of the 16-cohort pool. The script does not read or write
# pancancer_validation.rds.
#
# Pre-specified analysis plan:
#   Data     : Harmonized rnaseqc TPM (gene symbols), log2(TPM+1).
#   Samples  : pretreatment RNA, Table S1 "Pre-treatment_RNA_Sample_QC" == "Keep".
#   Response : Harmonized_Confirmed_BOR CR/PR = 1, SD/PD = 0; NE / missing excluded.
#   Direction: higher score = responder, pre-specified and never flipped.
#   1. n=1 invariance: score each patient alone and in the full batch
#      (singscore). Expected max |diff| = 0.
#      Contrast: cohort-median Integration call re-derived inside random
#      20-patient subsets, to show its dependence on the surrounding cohort.
#   2. Primary endpoint: Integration AUC under singscore, DeLong 95% CI.
#   3. Secondary: Sensory/Execution; cohort-median;
#      GEP / IFN-g / CYT / CD274 on the same patients (paired DeLong vs
#      singscore Integration); sensitivity = anti-PD-(L)1 monotherapy only.
#   4. Context: compared with the 12-cohort pooled estimate, not pooled into it.
# Numbers are computed here, never typed.
#
# Inputs : data/su2c_mark/SU2C-MARK_Harmonized_rnaseqc_tpm_v1.gct,
#          data/su2c_mark/Table_S1_Clinical_Annotations.xlsx, ICI_98gene_panel.csv,
#          ici_locked_reference.R, ../results/tables/pooled_integration_auc.csv (context only)
# Outputs: ../results/tables/ICI_su2c_mark_{auc,paired_delong,n1_invariance,scores,
#          flip_by_patient}.csv
# Run    : from analysis/, Rscript run_su2c_mark_validation.R
# =====================================================================
suppressPackageStartupMessages({ library(data.table); library(pROC); library(readxl) })
source("ici_locked_reference.R")
PANEL <- load_panel("ICI_98gene_panel.csv"); PANEL_GENES <- unique(unlist(PANEL))
DIR <- "data/su2c_mark"
set.seed(20261213)

# ---- comparator biomarkers (identical definitions to run_pancancer_validation.R) ----
BENCH_SETS <- list(
  GEP  = c("CCL5","CD27","CD274","CD276","CD8A","CMKLR1","CXCL9","CXCR6",
           "HLA-DQA1","HLA-DRB1","HLA-E","IDO1","LAG3","NKG7","PDCD1LG2","PSMB10","STAT1","TIGIT"),
  IFNG = c("IDO1","CXCL10","CXCL9","HLA-DRA","STAT1","IFNG"),
  CYT  = c("GZMA","PRF1"),
  CD274= c("CD274"))
zmean <- function(E, genes){ g <- intersect(toupper(genes), rownames(E))
  Z <- t(apply(E[g,,drop=FALSE], 1, function(v){ s<-sd(v); if(is.na(s)||s==0) v*0 else (v-mean(v))/s }))
  colMeans(Z, na.rm=TRUE) }

# ---- load expression ----
tpm <- fread(file.path(DIR, "SU2C-MARK_Harmonized_rnaseqc_tpm_v1.gct"), skip = 2)
sym <- toupper(tpm$Description)
E <- as.matrix(tpm[, -(1:2)]); rownames(E) <- sym
E <- E[!duplicated(rownames(E)) & rownames(E) != "", , drop = FALSE]
E <- log2(E + 1)

# ---- clinical ----
cl <- as.data.frame(suppressMessages(read_excel(file.path(DIR, "Table_S1_Clinical_Annotations.xlsx"), skip = 2)))
cl <- cl[!is.na(cl$RNA_All) & cl$RNA_All == 1, ]
cl$y <- ifelse(cl$Harmonized_Confirmed_BOR %in% c("CR","PR"), 1L,
          ifelse(cl$Harmonized_Confirmed_BOR %in% c("SD","PD"), 0L, NA_integer_))
cl <- cl[cl$`Pre-treatment_RNA_Sample_QC` == "Keep" & !is.na(cl$y), ]
sid <- cl$Harmonized_SU2C_RNA_Tumor_Sample_ID_v2
stopifnot(all(sid %in% colnames(E)))
E <- E[, sid, drop = FALSE]; y <- cl$y
mono <- cl$Agent_PD1_Category == "PD(L)1"
cat(sprintf("SU2C-MARK: n=%d (R %d / NR %d), monotherapy %d; panel genes present %d/98\n",
            length(y), sum(y), sum(y == 0), sum(mono, na.rm = TRUE),
            length(intersect(PANEL_GENES, rownames(E)))))

# =====================================================================
# 1. n=1 invariance
# =====================================================================
layers <- c("Sensory","Integration","Execution")
ss_batch <- score_singscore(E, PANEL)
ss_alone <- do.call(rbind, lapply(colnames(E), function(s) score_singscore(E[, s, drop = FALSE], PANEL)))
maxdiff <- function(a, b) max(sapply(layers, function(L) max(abs(a[[L]] - b[[L]]))))
inv <- data.frame(method = "singscore", max_abs_diff_alone_vs_batch = maxdiff(ss_alone, ss_batch))

# contrast: cohort-median Integration high/low call inside random 20-patient subsets
cm_full <- score_cohort_median(E, PANEL)
call_full <- cm_full$Integration >= median(cm_full$Integration)
B <- 50; K <- 20
flip <- sapply(seq_len(ncol(E)), function(i) {
  mean(replicate(B, {
    idx <- c(i, sample(setdiff(seq_len(ncol(E)), i), K - 1))
    sc <- score_cohort_median(E[, idx, drop = FALSE], PANEL)
    (sc$Integration[1] >= median(sc$Integration)) != call_full[i]
  }))
})
inv_cm <- data.frame(method = "cohort_median (20-patient subsets)",
                     mean_call_flip_rate = mean(flip),
                     pct_patients_flipping_in_any_subset = 100 * mean(flip > 0))

# =====================================================================
# 2-3. discrimination
# =====================================================================
cm <- cm_full
rocf <- function(s, yy) roc(yy, s, quiet = TRUE, direction = "<")
ci3  <- function(r) c(auc = as.numeric(r$auc), lo = ci.auc(r)[1], hi = ci.auc(r)[3])
score_sets <- list(singscore = ss_batch, cohort_median = cm)
bench <- lapply(BENCH_SETS, function(g) zmean(E, g))

run_disc <- function(keep, tag) {
  yy <- y[keep]
  rows <- list()
  for (m in names(score_sets)) for (L in layers)
    rows[[length(rows) + 1]] <- data.frame(subset = tag, method = m, score = L, t(ci3(rocf(score_sets[[m]][[L]][keep], yy))))
  for (b in names(bench))
    rows[[length(rows) + 1]] <- data.frame(subset = tag, method = "comparator", score = b, t(ci3(rocf(bench[[b]][keep], yy))))
  out <- do.call(rbind, rows)
  # paired DeLong: singscore Integration vs each comparator (same patients)
  r0 <- rocf(ss_batch$Integration[keep], yy)
  pd <- do.call(rbind, lapply(names(bench), function(b) {
    t <- roc.test(r0, rocf(bench[[b]][keep], yy), method = "delong", paired = TRUE)
    data.frame(subset = tag, comparison = paste("singscore Integration vs", b),
               delta_auc = as.numeric(r0$auc) - as.numeric(rocf(bench[[b]][keep], yy)$auc), p = t$p.value) }))
  pd$p_BH <- p.adjust(pd$p, "BH")
  list(auc = out, paired = pd, n = length(yy), nR = sum(yy))
}
all_res  <- run_disc(rep(TRUE, length(y)), "all")
mono_res <- run_disc(mono & !is.na(mono), "PD(L)1 monotherapy")

# ---- context: pooled 12-cohort estimate (read, not recomputed) ----
pooled <- tryCatch(fread("../results/tables/pooled_integration_auc.csv"), error = function(e) NULL)

# ---- outputs ----
AUC <- rbind(all_res$auc, mono_res$auc); AUC[, c("auc","lo","hi")] <- round(AUC[, c("auc","lo","hi")], 3)
PAIR <- rbind(all_res$paired, mono_res$paired); PAIR[, c("delta_auc","p","p_BH")] <- signif(PAIR[, c("delta_auc","p","p_BH")], 3)
fwrite(AUC,  "../results/tables/ICI_su2c_mark_auc.csv")
fwrite(PAIR, "../results/tables/ICI_su2c_mark_paired_delong.csv")
fwrite(rbind(cbind(inv, mean_call_flip_rate = NA, pct_patients_flipping_in_any_subset = NA),
             cbind(method = inv_cm$method, max_abs_diff_alone_vs_batch = NA, inv_cm[, -1])),
       "../results/tables/ICI_su2c_mark_n1_invariance.csv")
fwrite(data.frame(sample = sid, y = y, monotherapy = mono,
                  sens_ss = ss_batch$Sensory, integ_ss = ss_batch$Integration, exec_ss = ss_batch$Execution,
                  sens_cm = cm$Sensory, integ_cm = cm$Integration, exec_cm = cm$Execution,
                  GEP = bench$GEP, IFNG = bench$IFNG, CYT = bench$CYT, CD274 = bench$CD274),
       "../results/tables/ICI_su2c_mark_scores.csv")
fwrite(data.frame(sample = sid, cm_call_flip_rate = flip),
       "../results/tables/ICI_su2c_mark_flip_by_patient.csv")   # per-patient, for Figure S8 (file FigS10)

cat("\n== 1. n=1 invariance ==\n"); print(inv); print(inv_cm)
cat(sprintf("\n== 2-3. AUC (all n=%d, R %d) ==\n", all_res$n, all_res$nR)); print(all_res$auc, row.names = FALSE)
cat("\npaired DeLong (all):\n"); print(all_res$paired, row.names = FALSE)
cat(sprintf("\n== sensitivity: PD(L)1 monotherapy n=%d, R %d ==\n", mono_res$n, mono_res$nR))
print(mono_res$auc[mono_res$auc$score == "Integration" | mono_res$auc$method == "comparator", ], row.names = FALSE)
cat("\n== context: pooled 12-cohort estimate ==\n"); if (!is.null(pooled)) print(pooled)
