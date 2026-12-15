# =====================================================================
# Frozen pan-cancer reference test.
# Builds one cohort-independent reference by pooling panel-gene baseline
# profiles across solid-tumor cohorts, then scores every cohort against it
# with leave-one-cohort-out (LOCO): a cohort is never scored against a
# reference that contains its own samples. selfnorm mode, so cross-platform
# pooling is on the within-sample-standardized scale.
# Reports per-cohort and random-effects pooled AUCs for the three layers and
# compares Integration with the stored RNA-biomarker AUCs.
# Input:  pancancer_validation.rds, ICI_98gene_panel.csv
# Output: results/tables/ICI_pancancer_ref_compare.csv, pancancer_ref.rds
# Run from analysis/: Rscript run_pancancer_ref.R
# =====================================================================
suppressPackageStartupMessages({ library(pROC) })
source("ici_locked_reference.R")
PANEL <- load_panel("ICI_98gene_panel.csv"); PGENES <- unique(unlist(PANEL))
R <- readRDS("pancancer_validation.rds")

# reference pool: all cohorts except the Friedrich myeloma specificity control
POOL <- setdiff(names(R), "Friedrich")
WORKS <- c("IMvigor210","GSE78220","GSE91061","GSE126044","GSE135222",
           "Gide2019","Liu2019","Puch","Kim2018gas","Rose","ISPY2")   # 11 anti-PD-(L)1 cohorts (RDS keys)

# build a panel x pooled-samples matrix (NA where a gene is absent in a cohort)
pooled_mat <- function(cohorts){
  mats <- lapply(cohorts, function(k){ m <- R[[k]]$Epanel
    full <- matrix(NA_real_, length(PGENES), ncol(m), dimnames=list(PGENES, colnames(m)))
    full[rownames(m), ] <- m; full })
  do.call(cbind, mats)
}
build_ref <- function(cohorts, label="panc") fit_locked_reference(pooled_mat(cohorts), PANEL, label)

auc_ci <- function(y, s){ r <- roc(y, s, quiet=TRUE, direction="<"); c(as.numeric(r$auc), ci.auc(r)[1], ci.auc(r)[3]) }

# ---- LOCO scoring of each cohort against the pooled pan-cancer reference ----
rows <- lapply(WORKS, function(k){
  ref <- build_ref(setdiff(POOL, k), paste0("panc_minus_", k))   # leave this cohort out
  sc  <- score_locked(R[[k]]$Epanel, ref, mode="selfnorm")
  sc  <- sc[match(colnames(R[[k]]$Epanel), sc$sample), ]
  y   <- R[[k]]$scores$y
  data.frame(cohort=k, cancer=R[[k]]$cancer, n=R[[k]]$n,
             S =auc_ci(y, sc$Sensory)[1],
             I =auc_ci(y, sc$Integration)[1], I_lo=auc_ci(y, sc$Integration)[2], I_hi=auc_ci(y, sc$Integration)[3],
             E =auc_ci(y, sc$Execution)[1],
             # comparators (reference-independent) straight from the stored benchmark:
             GEP=R[[k]]$bench["GEP","auc"], IFNG=R[[k]]$bench["IFNG","auc"],
             CYT=R[[k]]$bench["CYT","auc"], CD274=R[[k]]$bench["CD274","auc"],
             stringsAsFactors=FALSE) })
D <- do.call(rbind, rows)

# ---- random-effects pool (logit-AUC, DerSimonian-Laird), matching run_pooled_auc ----
lg<-function(a)log(a/(1-a)); ilg<-function(x)1/(1+exp(-x))
pool_re <- function(auc,lo,hi){
  y<-lg(auc); se<-(lg(hi)-lg(lo))/(2*1.96); w<-1/se^2
  yf<-sum(w*y)/sum(w); Q<-sum(w*(y-yf)^2); k<-length(y)
  tau2<-max(0,(Q-(k-1))/(sum(w)-sum(w^2)/sum(w))); wr<-1/(se^2+tau2); yr<-sum(wr*y)/sum(wr); ser<-sqrt(1/sum(wr))
  c(auc=ilg(yr), lo=ilg(yr-1.96*ser), hi=ilg(yr+1.96*ser), I2=100*max(0,(Q-(k-1))/Q)) }
P <- pool_re(D$I, D$I_lo, D$I_hi)

cat("=== FROZEN PAN-CANCER reference (pooled, leave-one-cohort-out) ===\n")
cat("Per-cohort single-patient Integration AUC (11 validated):\n")
print(D[,c("cohort","cancer","n","S","I","E","GEP","IFNG","CYT","CD274")], row.names=FALSE, digits=3)
cat(sprintf("\nPOOLED Integration AUC (random effects): %.3f [%.3f-%.3f]  I2=%.0f%%\n", P["auc"],P["lo"],P["hi"],P["I2"]))

# three-layer pooled AUC (per-cohort layer CIs recomputed via LOCO)
layer_pool <- function(layer){
  rr <- do.call(rbind, lapply(WORKS, function(k){
    ref <- build_ref(setdiff(POOL,k)); sc <- score_locked(R[[k]]$Epanel, ref, "selfnorm")
    sc <- sc[match(colnames(R[[k]]$Epanel), sc$sample), ]; y <- R[[k]]$scores$y
    ci <- auc_ci(y, sc[[layer]]); data.frame(a=ci[1],lo=ci[2],hi=ci[3]) }))
  pool_re(rr$a, rr$lo, rr$hi) }
cat("\nThree-layer pooled (pan-cancer ref):\n")
for(L in c("Sensory","Integration","Execution")){ q<-layer_pool(L)
  cat(sprintf("  %-12s %.3f [%.3f-%.3f]\n", L, q["auc"],q["lo"],q["hi"])) }

# benchmark: Integration (pan-cancer) vs each comparator, per-cohort wins + pooled
cat("\n=== Benchmark vs comparators (pan-cancer Integration) ===\n")
for(b in c("GEP","IFNG","CYT","CD274")){
  d <- D$I - D[[b]]; cat(sprintf("  ICI vs %-6s win %d / loss %d   mean dAUC %+.3f\n",
     b, sum(d>0), sum(d<0), mean(d))) }
cat(sprintf("  pooled comparator AUCs: GEP %.3f  IFNG %.3f  CYT %.3f  CD274 %.3f\n",
  pool_re(D$GEP,pmax(D$GEP-.1,.01),pmin(D$GEP+.1,.99))["auc"],  # GEP pooled with an approximate +/-0.1 CI (no stored CI); other comparators are plain means
  mean(D$IFNG), mean(D$CYT), mean(D$CD274)))

write.csv(D, "../results/tables/ICI_pancancer_ref_compare.csv", row.names=FALSE)

# save the full pooled pan-cancer reference (all POOL cohorts)
saveRDS(list(ref=build_ref(POOL, "pancancer_pooled"), panel=PANEL, pool=POOL),
        "pancancer_ref.rds")
cat("\nwrote ICI_pancancer_ref_compare.csv + pancancer_ref.rds\n")
