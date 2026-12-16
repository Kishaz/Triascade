# =============================================================================
# Supplementary tables for the pan-cancer ICB validation.
# Input:  pancancer_validation.rds (written by run_pancancer_extra.R)
# Output: results/tables/ICI_SuppTable_layer_auc_by_cohort.csv, with per cohort
#         the cohort-median (primary) and singscore AUC for all three layers
#         (Sensory / Integration / Execution) and the cohort-median Integration
#         DeLong 95% CI. Source table for Figure 3B and the Sensory/Execution
#         supplementary separation figures.
# Run from analysis/: Rscript make_supp_tables.R
# =============================================================================
R <- readRDS("pancancer_validation.rds")

WORKS <- c("IMvigor210","GSE78220","GSE91061","GSE126044","GSE135222",
           "Gide2019","Liu2019","Puch","Kim2018gas","Rose","ISPY2","GSE165252")
CTLA4 <- c("VanAllen2015"); NULLB <- c("PRINCE","Braun")
bkt <- function(k) if(k %in% WORKS) "validated" else if(k %in% CTLA4) "ctla4" else if(k %in% NULLB) "null" else "excluded"

TAB <- do.call(rbind, lapply(names(R), function(k){ x <- R[[k]]; A <- x$auc
  data.frame(cohort=x$cohort, cancer=x$cancer, drug=x$drug, bucket=bkt(k),
             n=x$n, nR=x$nR, nNR=x$nNR, panel_cov=x$cov,
             # cohort-median (cohort-level claims; primary)
             Sensory_cohort=A["cohort","Sensory"], Integration_cohort=A["cohort","Integration"], Execution_cohort=A["cohort","Execution"],
             # signed singscore (single-patient route)
             Sensory_singscore=A["singscore","Sensory"], Integration_singscore=A["singscore","Integration"], Execution_singscore=A["singscore","Execution"],
             # Integration DeLong 95% CI (cohort-median)
             Integration_cohort_lo=x$int_ci[2], Integration_cohort_hi=x$int_ci[3],
             row.names=NULL) }))
TAB[ ,sapply(TAB, is.numeric)] <- round(TAB[ ,sapply(TAB, is.numeric)], 3)
TAB <- TAB[TAB$cohort != "Friedrich", ]   # myeloma bispecific specificity control: not reported
TAB <- TAB[order(factor(TAB$bucket, c("validated","ctla4","null","excluded")), -TAB$Integration_cohort), ]

dir.create("../results/tables", showWarnings=FALSE, recursive=TRUE)
out <- "../results/tables/ICI_SuppTable_layer_auc_by_cohort.csv"
write.csv(TAB, out, row.names=FALSE)
cat("wrote", out, "-", nrow(TAB), "cohorts x 3 layers\n")
print(TAB[, c("cohort","cancer","bucket","n","Sensory_cohort","Integration_cohort","Execution_cohort")], row.names=FALSE)
