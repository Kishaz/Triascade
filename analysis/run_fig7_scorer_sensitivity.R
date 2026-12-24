# =====================================================================
# Figure 7 archetype biology: scoring sensitivity (IMvigor210).
# Figure 7 assigns archetypes from binary cohort-median layer scores, because an
# archetype is a within-cohort relative call. This script repeats every Figure 7
# statistic with archetypes assigned from reference-free singscore layer scores.
# TGF-beta signature comparisons use two-sided Wilcoxon rank-sum tests with
# Cliff's delta (2U / (n1 n2) - 1) as the effect size.
# Inputs: data/imvigor210/imvigor210_clean.rds, ICI_98gene_panel.csv, ici_locked_reference.R
# Output: results/tables/ICI_SuppTable_fig7_scorer_sensitivity.csv
# Run   : from analysis/, Rscript run_fig7_scorer_sensitivity.R
# =====================================================================
suppressPackageStartupMessages({ library(data.table) })
source("ici_locked_reference.R"); PANEL <- load_panel("ICI_98gene_panel.csv")
obj <- readRDS("data/imvigor210/imvigor210_clean.rds"); E <- obj$E; pd <- obj$pd
rownames(E) <- toupper(rownames(E))
Z  <- function(v){ s<-sd(v,na.rm=TRUE); if(is.na(s)||s==0) v*0 else (v-mean(v,na.rm=TRUE))/s }
modmean <- function(gs){   # mean within-cohort z of a gene set
  g<-intersect(toupper(gs),rownames(E)); colMeans(t(apply(E[g,,drop=FALSE],1,Z))) }
PG <- unique(toupper(unlist(PANEL)))
tgfb_g <- setdiff(toupper(c("ACTA2","ACTG2","ADAM12","CNN1","COL4A1","COL5A1","COL5A2","COL6A3","COMP","CTGF","FAP","FBN1","FN1","LRRC15","POSTN","PDGFRB","TAGLN","TGFB1","TGFBR2","VCAN","THBS2","SPARC")), PG)
tgfb <- modmean(tgfb_g); tex <- modmean(setdiff(c("LAYN","TNFRSF9","TOX","CXCL13"), PG)); effM <- modmean(PANEL$EXECPOS)
S3 <- list(cohort_median = score_cohort_median(E, PANEL),
           singscore = score_singscore(E, PANEL))
ph <- pd[["Immune phenotype"]]; keep <- !is.na(ph)
cliff <- function(a,b){ w<-wilcox.test(a,b); c(p=w$p.value, d=as.numeric(2*w$statistic/(length(a)*length(b))-1)) }
out <- do.call(rbind, lapply(names(S3), function(m){
  cm <- S3[[m]]; cm <- cm[match(colnames(E), cm$sample),]
  S <- Z(cm$Sensory); I <- Z(cm$Integration); X <- Z(cm$Execution); ti <- cbind(S,I,X)
  wmin <- c("cold","blocked","execution-impaired")[apply(ti,1,which.min)]; mz <- apply(ti,1,min)
  arch <- ifelse(mz>=-0.5,"intact",wmin)
  tc <- cliff(tgfb[arch=="cold"], tgfb[arch!="cold"]); tb <- cliff(tgfb[arch=="blocked"], tgfb[arch!="blocked"])
  nk <- arch=="execution-impaired"; flav <- ifelse(effM[nk] < median(effM), "ea", "pbe")
  data.frame(scorer=m, n_cold=sum(arch=="cold"), n_blocked=sum(arch=="blocked"), n_exec=sum(nk), n_intact=sum(arch=="intact"),
    phenotype_chi2_p=signif(chisq.test(table(arch[keep], ph[keep]))$p.value,2),
    tgfb_r_Sensory=round(cor(tgfb,S),2), tgfb_r_Integ=round(cor(tgfb,I),2),
    tgfb_cold_vs_rest_p=signif(tc["p"],2), tgfb_cold_delta=round(tc["d"],2),
    tgfb_blocked_vs_rest_p=signif(tb["p"],2), tgfb_blocked_delta=round(tb["d"],2),
    exec_ea=sum(flav=="ea"), exec_pbe=sum(flav=="pbe"), exhaust_p=signif(wilcox.test(tex[nk]~flav)$p.value,2))
}))
write.csv(out, "../results/tables/ICI_SuppTable_fig7_scorer_sensitivity.csv", row.names=FALSE)
print(t(out))
