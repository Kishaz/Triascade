# =============================================================================
# Predictive tables for Figure 5 (signed singscore, reference-free).
# Three randomized trials, reported separately (I-SPY2 arms are not pooled):
#   (1) I-SPY2 pembrolizumab + paclitaxel vs paclitaxel                (anti-PD-1)
#   (2) NeoTRIP  atezolizumab + chemo     vs chemo        (GSE319641)  (anti-PD-L1)
#   (3) I-SPY2 durvalumab + olaparib arm vs paclitaxel    (GSE173839)  (anti-PD-L1)
# Each layer scored by signed singscore on the tumor's own transcriptome.
# Inputs: ICI_98gene_panel.csv, pancancer_validation.rds, trial expression and
#         clinical files under analysis/data/, NeoTRIP per-patient source data.
# Writes (results/tables/): ICI_predictive_rates_ss.csv,
#         ICI_predictive_interaction_ss.csv, ICI_predictive_patients_ss.csv,
#         ICI_predictive_crosscontext_ss.csv
# Run from analysis/:  Rscript run_predictive_tables.R
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(pROC) })
source("ici_locked_reference.R"); PANEL <- load_panel("ICI_98gene_panel.csv")
OUT <- "../results/tables"; dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
z <- function(v) scale(v)[,1]
auc1 <- function(y,s) tryCatch(as.numeric(auc(y,s,quiet=TRUE,direction="<")), error=function(e) NA_real_)
# interaction OR per SD of the within-trial z score, Wald 95% CI (Supp Table 6)
int_or <- function(sc,y,arm){ f<-glm(y~z(sc)*arm,binomial); e<-coef(f)[["z(sc):armicb"]]
  se<-sqrt(diag(vcov(f)))[["z(sc):armicb"]]; exp(c(e, e-1.96*se, e+1.96*se)) }
int_p <- function(sc,y,arm) anova(glm(y~z(sc)+arm,binomial), glm(y~z(sc)*arm,binomial), test="LRT")[2,"Pr(>Chi)"]
ssI <- function(E){ s<-score_singscore(E,PANEL); s<-s[match(colnames(E),s$sample),]; s }
wilson <- function(k,n){ if(n==0) return(c(NA,NA)); zc<-1.96; p<-k/n; d<-1+zc^2/n
  c(100*((p+zc^2/(2*n))/d - zc*sqrt(p*(1-p)/n+zc^2/(4*n^2))/d),
    100*((p+zc^2/(2*n))/d + zc*sqrt(p*(1-p)/n+zc^2/(4*n^2))/d)) }

rates_block <- function(trial, sc, y, arm){           # per-arm pCR rate by within-trial median split
  split <- ifelse(sc > median(sc), "High", "Low")
  do.call(rbind, lapply(c("ctrl","icb"), function(a) do.call(rbind, lapply(c("Low","High"), function(g){
    sel <- arm==a & split==g; k<-sum(y[sel]); n<-sum(sel); ci<-wilson(k,n)
    data.frame(trial=trial, arm=ifelse(a=="icb","ICB arm","Control arm"),
               integ=g, k=k, n=n, pct=100*k/n, lo=ci[1], hi=ci[2], row.names=NULL) })))) }
# per-arm OR per SD of the same within-trial z score (Wald P), as quoted in the Results
arm_or <- function(sc,y,arm,a){ zs<-z(sc); g<-glm(y[arm==a]~zs[arm==a],binomial)
  c(exp(coef(g)[2]), summary(g)$coef[2,4]) }
inter_block <- function(trial, S, y, arm){
  B <- do.call(rbind, Map(function(sc,tag) data.frame(trial=trial, layer=tag,
      n_icb=sum(arm=="icb"), n_ctrl=sum(arm=="ctrl"), interaction_p=int_p(sc,y,arm),
      interaction_OR=int_or(sc,y,arm)[1], OR_lo=int_or(sc,y,arm)[2], OR_hi=int_or(sc,y,arm)[3],
      AUC_icb=auc1(y[arm=="icb"],sc[arm=="icb"]), AUC_ctrl=auc1(y[arm=="ctrl"],sc[arm=="ctrl"]),
      OR_icb_arm=arm_or(sc,y,arm,"icb")[1], P_icb_arm=arm_or(sc,y,arm,"icb")[2],
      OR_ctrl_arm=arm_or(sc,y,arm,"ctrl")[1], P_ctrl_arm=arm_or(sc,y,arm,"ctrl")[2], row.names=NULL),
    list(S$Sensory,S$Integration,S$Execution), c("Sensory","Integration","Execution")))
  B$interaction_q_BH_layers <- p.adjust(B$interaction_p, "BH")   # across the three layers within the trial
  B }

## ---- (1) I-SPY2 pembrolizumab ----------------------------------------------
parse_sm <- function(f){ ln<-readLines(gzfile(f),warn=FALSE); ln<-ln[grepl("^!Sample_",ln)]; out<-list()
  for(r in strsplit(ln,"\t")){ k<-sub("^!Sample_","",r[1]); v<-gsub('"','',r[-1])
    if(grepl("^characteristics",k)){ i<-which(grepl(":",v))[1]; if(is.na(i)) next
      nm<-make.names(trimws(sub(":.*$","",v[i]))); v<-trimws(sub("^[^:]*: *","",v)) } else nm<-make.names(k)
    while(nm%in%names(out)) nm<-paste0(nm,".x"); out[[nm]]<-v }
  n<-max(lengths(out)); as.data.frame(lapply(out,function(x){length(x)<-n;x}),stringsAsFactors=FALSE) }
md <- rbind(parse_sm("data/ISPY2_GPL20078_series.txt.gz")[,c("patient.id","arm","her2","pcr")],
            parse_sm("data/ISPY2_GPL30493_series.txt.gz")[,c("patient.id","arm","her2","pcr")])
n01 <- function(v) ifelse(grepl("pos|[+]|yes|^1$",v,TRUE),1L,ifelse(grepl("neg|[-]|no|^0$",v,TRUE),0L,NA))
md$.id<-as.character(md$patient.id); md$.her2<-n01(md$her2); md$.pcr<-n01(md$pcr)
md$.arm<-ifelse(grepl("Pembro",md$arm),"icb",ifelse(md$arm=="Paclitaxel","ctrl",NA))
ex <- as.data.frame(fread("data/ISPY2_geneExp_n988.txt.gz")); rownames(ex)<-toupper(ex[[1]]); ex[[1]]<-NULL
ex <- as.matrix(ex); colnames(ex)<-as.character(colnames(ex))
el <- subset(md,.arm%in%c("icb","ctrl") & .her2==0 & !is.na(.pcr) & .id%in%colnames(ex)); el<-el[!duplicated(el$.id),]
S1 <- ssI(ex[,el$.id]); a1 <- factor(el$.arm,c("ctrl","icb")); y1 <- el$.pcr

## ---- (2) NeoTRIP atezolizumab (GSE319641) ----------------------------------
nt <- as.data.frame(fread("data/NeoTRIP_expr.txt.gz")); rownames(nt)<-toupper(nt$HGNC_approved_symbol)
ntE <- as.matrix(nt[,grep("_Baseline$",colnames(nt))])
src <- fread("data/NeoTRIP_source_data_per_patient.csv")
src <- src[match(colnames(ntE), src$sample_id),]
a2 <- factor(ifelse(src$arm=="atezolizumab","icb","ctrl"),c("ctrl","icb")); y2 <- as.integer(src$pCR)
S2 <- ssI(ntE)

## ---- (3) I-SPY2 durvalumab + olaparib arm (GSE173839) ----------------------
G <- "data/ISPY2_durvalumab_GSE173839"; gx<-as.data.frame(fread(file.path(G,"G9173839_expr.txt.gz"),header=TRUE))
gg<-toupper(gx[[1]]); gx[[1]]<-NULL; GE<-rowsum(as.matrix(gx),gg); colnames(GE)<-as.character(colnames(GE))
bm<-as.data.frame(fread(file.path(G,"G9173839_biomarkers.csv.gz"))); bm$ResearchID<-as.character(bm$ResearchID)
bm<-bm[bm$ResearchID%in%colnames(GE) & bm$pCR.status%in%c(0,1),]; GE<-GE[,bm$ResearchID]
y3<-as.integer(bm$pCR.status); a3<-factor(ifelse(bm$Arm=="control","ctrl","icb"),c("ctrl","icb")); S3<-ssI(GE)

TR <- c(t1="I-SPY2 (pembro vs pac)", t2="NeoTRIP (atezo vs chemo)", t3="I-SPY2 durva+olaparib (vs pac)")
RT <- rbind(rates_block(TR["t1"],S1$Integration,y1,a1),
            rates_block(TR["t2"],S2$Integration,y2,a2),
            rates_block(TR["t3"],S3$Integration,y3,a3))
RT[,c("pct","lo","hi")] <- round(RT[,c("pct","lo","hi")],1)
write.csv(RT, file.path(OUT,"ICI_predictive_rates_ss.csv"), row.names=FALSE)

IA <- rbind(inter_block(TR["t1"],S1,y1,a1), inter_block(TR["t2"],S2,y2,a2), inter_block(TR["t3"],S3,y3,a3))
IA[,c("interaction_p","interaction_OR","OR_lo","OR_hi","AUC_icb","AUC_ctrl")] <- round(IA[,c("interaction_p","interaction_OR","OR_lo","OR_hi","AUC_icb","AUC_ctrl")],6)
nc <- c("OR_icb_arm","P_icb_arm","OR_ctrl_arm","P_ctrl_arm","interaction_q_BH_layers"); IA[,nc] <- round(IA[,nc],6)
write.csv(IA, file.path(OUT,"ICI_predictive_interaction_ss.csv"), row.names=FALSE)

## ---- per-patient Integration (singscore) for the continuous interaction panel
PP <- rbind(
  data.frame(trial=TR["t1"], Integration=S1$Integration, y=y1, arm=as.character(a1)),
  data.frame(trial=TR["t2"], Integration=S2$Integration, y=y2, arm=as.character(a2)),
  data.frame(trial=TR["t3"], Integration=S3$Integration, y=y3, arm=as.character(a3)))
PP <- PP[!is.na(PP$y) & !is.na(PP$Integration), ]
write.csv(PP, file.path(OUT,"ICI_predictive_patients_ss.csv"), row.names=FALSE)

## ---- cross-class context (singscore int_ci_ss) -----------------------------
R <- readRDS("pancancer_validation.rds")
cc <- do.call(rbind, lapply(names(R), function(k){ x<-R[[k]]; ci<-x$int_ci_ss
  if(is.null(ci)) return(NULL)
  data.frame(cohort=k, cancer=x$cancer, drug=x$drug, n=x$n,
             AUC=as.numeric(ci[1]), lo=as.numeric(ci[2]), hi=as.numeric(ci[3])) }))
# Friedrich (BCMAxCD3 bispecific specificity control, myeloma, n=9) is not a checkpoint
# cohort and is excluded, as in the Methods.
cc <- cc[!grepl("spec-ctrl|bispecific", cc$drug, TRUE), ]
cc$context <- "anti-PD-(L)1"
cc$context[grepl("CTLA4|ipi", cc$drug, TRUE) & !grepl("PD", cc$drug, TRUE)] <- "anti-CTLA-4"
cc$context[grepl("neg-ctrl",  cc$drug)] <- "negative / resistant"
cc$context[grepl("CD40|PRINCE", cc$drug, TRUE)] <- "negative / resistant"
cc[,c("AUC","lo","hi")] <- round(cc[,c("AUC","lo","hi")],3)
cc <- cc[order(factor(cc$context, levels=c("anti-PD-(L)1","anti-CTLA-4","negative / resistant")), -cc$AUC),]
write.csv(cc, file.path(OUT,"ICI_predictive_crosscontext_ss.csv"), row.names=FALSE)

cat("=== per-trial interaction (singscore, Integration) ===\n")
print(IA[IA$layer=="Integration", c("trial","interaction_p","AUC_icb","AUC_ctrl","n_icb","n_ctrl")], row.names=FALSE)
cat("\n=== cross-class mean Integration AUC by context ===\n")
print(round(tapply(cc$AUC, cc$context, mean),3))
cat("\nwrote predictive tables (singscore)\n")
