# =====================================================================
# Singscore analyses (reference-free signed singscore as the scorer):
#   1. pooled random-effects Integration AUC under two cohort sets
#      (11 anti-PD-(L)1 cohorts, and the same plus PERFECT/GSE165252);
#   2. paired DeLong AUC comparisons, Integration vs Sensory and vs Execution,
#      with BH correction and win/tie/loss counts;
#   3. likelihood-ratio test of Sensory + Execution added to Integration;
#   4. paired DeLong benchmark of Integration vs RNA markers (GEP, IFNG, CYT, CD274);
#   5. Integration x arm interaction in three randomized trials, analyzed
#      separately (I-SPY2 pembrolizumab, I-SPY2 durvalumab + olaparib GSE173839,
#      NeoTRIP atezolizumab GSE319641); no pooled interaction p.
# Input:  pancancer_validation.rds, ICI_98gene_panel.csv, I-SPY2, GSE173839 and
#         NeoTRIP expression and clinical files (paths below).
# Output: CSV tables written to OUT; summaries printed to the console.
#         Does not modify figures.
# Run from analysis/:  Rscript run_singscore_analyses.R
# =====================================================================
suppressPackageStartupMessages({ library(data.table); library(pROC) })
source("ici_locked_reference.R"); PANEL <- load_panel("ICI_98gene_panel.csv")
OUT <- "../results/tables/singscore_checks"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
R <- readRDS("pancancer_validation.rds")

PD1  <- c("IMvigor210","GSE78220","GSE91061","GSE126044","GSE135222",
          "Gide2019","Liu2019","Puch","Kim2018gas","Rose","ISPY2")  # 11 anti-PD-(L)1, response data
PDP  <- c(PD1, "GSE165252")                                          # + PERFECT (atezolizumab + chemoradiotherapy)
lg<-function(a)log(a/(1-a)); ilg<-function(x)1/(1+exp(-x))
aci<-function(y,s){ if(length(unique(s[!is.na(s)]))<2) return(c(NA,NA,NA)); r<-roc(y,s,quiet=TRUE,direction="<")
  a<-as.numeric(r$auc); ci<-as.numeric(ci.auc(r)); c(a,max(ci[1],1e-3),min(ci[3],1-1e-3)) }
pool_re<-function(auc,lo,hi){ ok<-is.finite(auc)&is.finite(lo)&is.finite(hi); auc<-auc[ok];lo<-lo[ok];hi<-hi[ok]
  y<-lg(auc);se<-(lg(hi)-lg(lo))/(2*1.96);w<-1/se^2; yf<-sum(w*y)/sum(w);Q<-sum(w*(y-yf)^2);k<-length(y)
  tau2<-max(0,(Q-(k-1))/(sum(w)-sum(w^2)/sum(w)));wr<-1/(se^2+tau2);yr<-sum(wr*y)/sum(wr);ser<-sqrt(1/sum(wr))
  c(auc=ilg(yr),lo=ilg(yr-1.96*ser),hi=ilg(yr+1.96*ser),I2=100*max(0,(Q-(k-1))/Q),k=k) }

cat("################# 1. POOLED Integration AUC (singscore) under cohort rules #################\n")
for(nm in c("PD1 (current 11)","PD1 + PERFECT (12)")){
  set<-if(grepl("PERFECT",nm)) PDP else PD1
  M<-t(sapply(set,function(k){d<-R[[k]]$scores; aci(d$y,d$integ_ss)})); p<-pool_re(M[,1],M[,2],M[,3])
  cat(sprintf("  %-20s Integration %.3f [%.3f-%.3f]  I2=%2.0f%%  k=%d\n",nm,p["auc"],p["lo"],p["hi"],p["I2"],p["k"])) }
cat("  (PERFECT/GSE165252 single-cohort Integration AUC = ",
    sprintf("%.3f",aci(R$GSE165252$scores$y, R$GSE165252$scores$integ_ss)[1]),")\n")

cat("\n################# 2. THREE LAYERS + PAIRED DeLong (singscore, 11 cohorts) #################\n")
# per-cohort paired DeLong: Integration vs Sensory, Integration vs Execution
paired <- function(set, a, b){
  do.call(rbind, lapply(set, function(k){ d<-R[[k]]$scores
    ra<-roc(d$y,d[[a]],quiet=TRUE,direction="<"); rb<-roc(d$y,d[[b]],quiet=TRUE,direction="<")
    tt<-roc.test(ra,rb,method="delong",paired=TRUE)
    data.frame(cohort=k, auc_a=as.numeric(ra$auc), auc_b=as.numeric(rb$auc),
               dAUC=as.numeric(ra$auc-rb$auc), p=tt$p.value) })) }
for(cmp in list(c("integ_ss","sens_ss","Integration vs Sensory"),
                c("integ_ss","exec_ss","Integration vs Execution"))){
  D<-paired(PD1,cmp[1],cmp[2]); D$BH<-p.adjust(D$p,"BH")
  cat(sprintf("\n  %s:  win(Int>) %d / tie %d / loss %d ; median dAUC %+.3f\n",
      cmp[3], sum(D$dAUC>0), sum(D$dAUC==0), sum(D$dAUC<0), median(D$dAUC)))
  cat(sprintf("    cohorts BH-sig (q<0.05): %d/%d ; Fisher-combined p=%.1e\n",
      sum(D$BH<0.05), nrow(D), pchisq(-2*sum(log(pmax(D$p,1e-12))),2*nrow(D),lower.tail=FALSE)))
  write.csv(D, file.path(OUT, paste0("paired_",gsub(" ","_",cmp[3]),".csv")), row.names=FALSE) }

cat("\n################# 3. THREE-LAYER COMBINED vs INTEGRATION alone#################\n")
# within-cohort added-value LRT: does {Sensory+Execution} add beyond Integration? and reverse
z<-function(v) scale(v)[,1]
av<-function(set, full, base){ ps<-sapply(set,function(k){ d<-R[[k]]$scores
  f<-glm(reformulate(full,"y"),binomial,d); b<-glm(reformulate(base,"y"),binomial,d)
  anova(b,f,test="LRT")[2,"Pr(>Chi)"] }); ps }
p_SE <- av(PD1, c("integ_ss","sens_ss","exec_ss"), "integ_ss")       # S+E beyond Integration
cat(sprintf("  Sensory+Execution add beyond Integration: Fisher p=%.3f ; cohorts p<0.05 = %d/11\n",
    pchisq(-2*sum(log(pmax(p_SE,1e-12))),2*11,lower.tail=FALSE), sum(p_SE<0.05)))

cat("\n################# 4. BENCHMARK Integration vs RNA markers, PAIRED DeLong + BH #################\n")
for(b in c("GEP","IFNG","CYT","CD274")){
  D<-paired(PD1,"integ_ss",b); D$BH<-p.adjust(D$p,"BH")
  cat(sprintf("  vs %-6s win %2d / tie %d / loss %2d ; median dAUC %+.3f ; BH-sig %d/11 ; Fisher p=%.1e\n",
      b, sum(D$dAUC>0,na.rm=T), sum(D$dAUC==0,na.rm=T), sum(D$dAUC<0,na.rm=T),
      median(D$dAUC,na.rm=T), sum(D$BH<0.05,na.rm=T), pchisq(-2*sum(log(pmax(D$p,1e-12)),na.rm=T),2*sum(!is.na(D$p)),lower.tail=FALSE))) }

cat("\n################# 5. PREDICTIVE: three randomized trials SEPARATELY (singscore) #################\n")
int_p<-function(sc,y,arm) anova(glm(y~z(sc)+arm,binomial), glm(y~z(sc)*arm,binomial), test="LRT")[2,"Pr(>Chi)"]
auc1<-function(yy,s) tryCatch(as.numeric(auc(yy,s,quiet=TRUE,direction="<")),error=function(e)NA)
trial_row<-function(trial,E,y,arm){ ss<-score_singscore(E,PANEL); ss<-ss[match(colnames(E),ss$sample),]
  sc<-ss$Integration
  data.frame(trial=trial,n_icb=sum(arm=="icb"),n_ctrl=sum(arm=="ctrl"),
    AUC_icb=auc1(y[arm=="icb"],sc[arm=="icb"]), AUC_ctrl=auc1(y[arm=="ctrl"],sc[arm=="ctrl"]),
    interaction_p=int_p(sc,y,arm)) }
PR<-list()
# (a) I-SPY2 pembrolizumab vs paclitaxel (HER2-neg)
parse_sm<-function(f){ ln<-readLines(gzfile(f),warn=FALSE); ln<-ln[grepl("^!Sample_",ln)]; out<-list()
  for(r in strsplit(ln,"\t")){ k<-sub("^!Sample_","",r[1]); v<-gsub('"','',r[-1])
    if(grepl("^characteristics",k)){ i<-which(grepl(":",v))[1]; if(is.na(i)) next
      nm<-make.names(trimws(sub(":.*$","",v[i]))); v<-trimws(sub("^[^:]*: *","",v)) } else nm<-make.names(k)
    while(nm%in%names(out)) nm<-paste0(nm,".x"); out[[nm]]<-v }
  n<-max(lengths(out)); as.data.frame(lapply(out,function(x){length(x)<-n;x}),stringsAsFactors=FALSE) }
md<-rbind(parse_sm("data/ISPY2_GPL20078_series.txt.gz")[,c("patient.id","arm","her2","hr","pcr")],
          parse_sm("data/ISPY2_GPL30493_series.txt.gz")[,c("patient.id","arm","her2","hr","pcr")])
n01<-function(v) ifelse(grepl("pos|[+]|yes|^1$",v,TRUE),1L,ifelse(grepl("neg|[-]|no|^0$",v,TRUE),0L,NA))
md$.id<-as.character(md$patient.id); md$.her2<-n01(md$her2); md$.pcr<-n01(md$pcr)
md$.arm<-ifelse(grepl("Pembrolizumab",md$arm),"icb",ifelse(md$arm=="Paclitaxel","ctrl",NA))
ex<-as.data.frame(fread("data/ISPY2_geneExp_n988.txt.gz")); rownames(ex)<-toupper(ex[[1]]); ex[[1]]<-NULL
ex<-as.matrix(ex); colnames(ex)<-as.character(colnames(ex))
el<-subset(md,.arm%in%c("icb","ctrl") & .her2==0 & !is.na(.pcr) & .id%in%colnames(ex)); el<-el[!duplicated(el$.id),]
PR$ispy<-trial_row("I-SPY2 pembrolizumab (vs paclitaxel)", ex[,el$.id], el$.pcr, factor(el$.arm,c("ctrl","icb")))
# (b) I-SPY2 durvalumab+olaparib vs paclitaxel (GSE173839)
G<-"data/ISPY2_durvalumab_GSE173839"; gx<-as.data.frame(fread(file.path(G,"G9173839_expr.txt.gz"),header=TRUE))
gg<-toupper(gx[[1]]); gx[[1]]<-NULL; GE<-rowsum(as.matrix(gx),gg); colnames(GE)<-as.character(colnames(GE))
bm<-as.data.frame(fread(file.path(G,"G9173839_biomarkers.csv.gz"))); bm$ResearchID<-as.character(bm$ResearchID)
bm<-bm[bm$ResearchID%in%colnames(GE) & bm$pCR.status%in%c(0,1),]; GE<-GE[,bm$ResearchID]
garm<-factor(ifelse(bm$Arm=="control","ctrl","icb"),c("ctrl","icb"))
PR$durva<-trial_row("I-SPY2 durvalumab+olaparib (GSE173839)", GE, as.integer(bm$pCR.status), garm)
# (c) NeoTRIP atezolizumab+chemo vs chemo (GSE319641)
nt<-as.data.frame(fread("data/NeoTRIP_expr.txt.gz")); rownames(nt)<-toupper(nt$HGNC_approved_symbol)
ntE<-as.matrix(nt[,grep("_Baseline$",colnames(nt))])
srcfile<-"data/NeoTRIP_source_data_per_patient.csv"
src<-fread(srcfile); src<-src[match(colnames(ntE),src$sample_id),]
ntarm<-factor(ifelse(src$arm=="atezolizumab","icb","ctrl"),c("ctrl","icb"))
PR$neo<-trial_row("NeoTRIP atezolizumab+chemo (GSE319641)", ntE, as.integer(src$pCR), ntarm)
PRED<-do.call(rbind,PR); PRED$interaction_BH<-p.adjust(PRED$interaction_p,"BH")
print(PRED,row.names=FALSE,digits=3)
write.csv(PRED, file.path(OUT,"predictive_three_trials_singscore.csv"), row.names=FALSE)
cat("\n  NOTE: no pooled interaction p across trials (two are I-SPY2 arms; controls may overlap).\n")
cat("\ndone\n")
