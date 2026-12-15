# =====================================================================
# Additional public ICB cohorts for the pan-cancer validation, scored with the
# same evaluator (icb_eval) as run_pancancer_geo.R. Baseline (pre-treatment)
# samples only.
#   GSE165252  PERFECT (van den Ende 2021), esophageal adenocarcinoma (EAC),
#              neoadjuvant atezolizumab + chemoradiotherapy (chemo+ICB, not ICB alone,
#              as for I-SPY2/NeoTRIP). Expression = Ensembl normalized counts; sample
#              codes in Sample_description, timepoint in Sample_title, response =
#              responder/non-responder from the GEO SOFT file.
# Also: five xmuyulab processed cohorts, PRINCE, Braun, Rose, Friedrich, I-SPY2.
# Input:  files under data/_dl/, data/paper_cohorts_nov2/ and data/ISPY2_*
# Output: pancancer_validation.rds (all cohorts); prints an AUC summary.
# Run from analysis/: Rscript run_pancancer_extra.R (sources run_pancancer_geo.R first).
# =====================================================================
source("run_pancancer_geo.R")                 # RES = cohorts from run_pancancer_geo.R (IMvigor,Hugo,Riaz,Cho,Jung)

## ---- GSE165252 EAC (PERFECT), baseline only ----
parse_perfect <- function(f){
  ln<-readLines(f); idx<-cumsum(grepl("^\\^SAMPLE",ln))
  do.call(rbind, lapply(split(ln,idx), function(b){
    ti<-sub("^!Sample_title = ","",grep("^!Sample_title ",b,value=TRUE))[1]
    de<-sub("^!Sample_description = ","",grep("^!Sample_description ",b,value=TRUE))[1]
    rs<-sub(".*response: *","",grep("response:",b,value=TRUE)[1])
    data.frame(code=de, title=ti, resp=rs, stringsAsFactors=FALSE) }))
}
pf <- parse_perfect("data/_dl/GSE165252_full.txt")
pf <- pf[!is.na(pf$code) & pf$code!="NONE", ]
base <- pf[grepl("baseline", pf$title, ignore.case=TRUE) & pf$resp %in% c("responder","non-responder"), ]
Eac <- to_symbol(read_mat("data/_dl/GSE165252_norm.txt.gz"), "ENSEMBL")
Eac <- Eac[, intersect(colnames(Eac), base$code), drop=FALSE]
yac <- setNames(ifelse(base$resp=="responder",1L,0L), base$code)[colnames(Eac)]
RES$GSE165252 <- icb_eval(Eac, yac, "GSE165252","EAC","atezo+CRT(neoadj)")

## ---- xmuyulab/ims_gene_signature processed ICB cohorts --------------------
# Gene symbols; quantile-normalized log2, which preserves within-sample ranks and
# medians as required by cohort-median and single-patient selfnorm scoring.
# response: 1 = CR/PR (responder); 0 = PD and -1 = SD (non-responder). The coding was
# checked against overall survival (1 longest, 0 shortest, -1 intermediate).
# Pre-treatment biopsies only. cli/exp files in data/_dl/<stem>_*.
xmu <- function(stem, key, cancer, drug){
  cli <- read.csv(sprintf("data/_dl/%s_cli.csv", stem), row.names=1)
  exp <- read_mat(sprintf("data/_dl/%s_exp.csv", stem))
  pre <- rownames(cli)[cli$treatment=="pre"]
  E   <- exp[, intersect(colnames(exp), pre), drop=FALSE]
  y   <- setNames(ifelse(cli$response==1, 1L, 0L), rownames(cli))[colnames(E)]
  icb_eval(E, y, key, cancer, drug)
}
RES$Gide2019     <- xmu("gide",       "Gide2019",    "melanoma", "aPD1/ipi+pembro(Pre)")  # PRJEB23709
RES$Liu2019      <- xmu("mel_liu19",  "Liu2019",     "melanoma", "aPD1(Pre)")
RES$VanAllen2015 <- xmu("mel_van",    "VanAllen2015","melanoma", "ipi/aCTLA4(Pre)")        # CTLA4
RES$Puch         <- xmu("mel_puch",   "Puch",        "melanoma", "aPD1(Pre)")
RES$Kim2018gas   <- xmu("gas_korean", "Kim2018",     "gastric",  "pembro(Pre)")            # gastric cancer

## ---- PRINCE / PICI0002 (pancreatic; gem/nab-paclitaxel + nivolumab +/- CD40), baseline ----
# Source: ParkerICI/prince-trial-data (public). Per-sample TPM reports merged across the
# nivolumab-containing arms only (A1 chemo+nivo, C2 chemo+nivo+CD40); arm B2 (CD40 only, no
# checkpoint inhibitor) excluded. response = RECIST best overall response CR/PR=1 vs SD/PD=0.
# Chemo+ICB in an ICB-resistant tumor type, so it is interpreted separately, as for EAC.
pr_gx <- read.csv("data/_dl/prince/gx_meta.csv", check.names=FALSE)
pr_cl <- read.csv("data/_dl/prince/clinical.csv", check.names=FALSE)
pr_cl$y <- ifelse(toupper(pr_cl$`Best Overall Response`) %in% c("COMPLETE RESPONSE","PARTIAL RESPONSE"),1L,
            ifelse(toupper(pr_cl$`Best Overall Response`) %in% c("STABLE DISEASE","PROGRESSIVE DISEASE"),0L,NA))
g <- merge(pr_gx[pr_gx$timepoint.id=="Baseline",], pr_cl[,c("Deidentified.ID","Actual Arm","y")], by="Deidentified.ID")
g <- g[g$`Actual Arm` %in% c("A1","C2") & !is.na(g$y), ]
g <- g[!duplicated(g$Deidentified.ID), ]
rd <- lapply(g$Filename, function(f){ d<-read.delim(file.path("data/_dl/prince/Data",f), check.names=FALSE)
             d<-d[!duplicated(d$`Gene Symbol`),]; setNames(d$TPM, d$`Gene Symbol`) })
genes <- Reduce(intersect, lapply(rd, names))
Epr <- sapply(rd, function(v) v[genes]); rownames(Epr) <- genes; colnames(Epr) <- g$Deidentified.ID
ypr <- setNames(g$y, g$Deidentified.ID)
RES$PRINCE <- icb_eval(Epr, ypr, "PRINCE","pancreatic","chemo+nivo±CD40")

## =====================================================================
## Published-archive cohorts: gene symbols, no ID mapping needed.
## Files under data/paper_cohorts_nov2/ (not tracked in git). Same evaluator.
## =====================================================================
PCN <- "data/paper_cohorts_nov2"

## ---- Braun ccRCC (CheckMate-025 nivolumab arm), prespecified negative control ----
# Expression = Braun et al. Suppl Table 4A normalized matrix (row 1 is a title -> skip=1),
# genes x RNA_ID. Response = RECIST ORR from the cohort metadata, nivolumab arm only:
# CR/PR = responder, SD/PD = non-responder, NE dropped. RECIST ORR is used rather than the
# CheckMate clinical-benefit endpoint, for consistency with the other cohorts.
# RCC responds to ICB clinically, but the ICI panel is not expected to rank it (negative control).
Ebr  <- as.matrix(fread(file.path(PCN,"expression/Braun_ccRCC/Braun_S4A_expression.csv"), skip=1), rownames=1)
brm  <- fread(file.path(PCN,"expression/Braun_ccRCC/Braun_ICI_FULL_results/Braun_FULL_ICI_scores_all.csv"))
brm  <- brm[Arm=="NIVOLUMAB"]
orr  <- toupper(gsub('"','',brm$ORR))
ybr  <- ifelse(grepl("CR|PR", orr), 1L, ifelse(orr %in% c("PD","SD"), 0L, NA_integer_))
names(ybr) <- brm$RNA_ID; ybr <- ybr[!is.na(ybr)]
Ebr  <- Ebr[, intersect(colnames(Ebr), names(ybr)), drop=FALSE]; ybr <- ybr[colnames(Ebr)]
RES$Braun <- icb_eval(Ebr, ybr, "Braun","ccRCC","nivolumab(neg-ctrl)")

## ---- Rose BLCA (GSE176307, PD-1/PD-L1 urothelial) ----
# Expression = log-transformed normalized RNA-seq, samples x genes -> transposed to genes x samples.
# Response = response_bin (RECIST coding from the archive), baseline, all ICB-treated.
ro   <- fread(file.path(PCN,"expression/Rose_BLCA_GSE176307/GSE176307_BACI_log_trans_normalized_RNAseq.csv.gz"))
Ero  <- t(as.matrix(ro[,-1])); colnames(Ero) <- ro[[1]]          # genes x samples
rob  <- fread(file.path(PCN,"scores/ICI_binary_rose_scores.csv"))
yro  <- setNames(as.integer(rob$response_bin), rob$sample_id)
Ero  <- Ero[, intersect(colnames(Ero), names(yro)), drop=FALSE]; yro <- yro[colnames(Ero)]
RES$Rose <- icb_eval(Ero, yro, "Rose","urothelial","aPD(L)1")

## ---- Friedrich myeloma (GSE217245), specificity control (not checkpoint blockade) ----
# BCMAxCD3 T-cell bispecific; pseudobulk log2CPM (genes x patient), pre-treatment per patient.
# Not ICB, so the panel is not expected to separate responders. Very small cohort: read as a
# specificity check, not as an AUC estimate.
Efr  <- readRDS(file.path(PCN,"expression/Friedrich_GSE217245/friedrich_pseudobulk_log2cpm.rds"))
frl  <- fread(file.path(PCN,"clinical/friedrich_response_labels.csv")); frl <- frl[timepoint=="pre"]
yfr  <- setNames(as.integer(frl$response), frl$patient_id)
Efr  <- Efr[, intersect(colnames(Efr), names(yfr)), drop=FALSE]; yfr <- yfr[colnames(Efr)]
RES$Friedrich <- icb_eval(Efr, yfr, "Friedrich","myeloma","BCMAxCD3-bispecific(spec-ctrl)")

## ---- I-SPY2 (GSE194040) pembrolizumab arm, HER2-negative, pCR --------------
# Breast neoadjuvant pembrolizumab + paclitaxel. Arm and pCR parsed from the two GEO
# series matrices; gene-level expression (n988 file). Pembrolizumab arm only, HER2-, baseline.
# Chemo+ICB in breast cancer, in contrast to the chemo+ICB EAC and PRINCE cohorts.
.parse_sm <- function(f){ ln<-readLines(gzfile(f),warn=FALSE); ln<-ln[grepl("^!Sample_",ln)]; out<-list()
  for(r in strsplit(ln,"\t")){ k<-sub("^!Sample_","",r[1]); v<-gsub('"','',r[-1])
    if(grepl("^characteristics",k)){ i<-which(grepl(":",v))[1]; if(is.na(i)) next
      nm<-make.names(trimws(sub(":.*$","",v[i]))); v<-trimws(sub("^[^:]*: *","",v)) } else nm<-make.names(k)
    while(nm %in% names(out)) nm<-paste0(nm,".x"); out[[nm]]<-v }
  n<-max(lengths(out)); as.data.frame(lapply(out,function(x){length(x)<-n;x}),stringsAsFactors=FALSE) }
isp <- rbind(.parse_sm("data/ISPY2_GPL20078_series.txt.gz")[,c("patient.id","arm","her2","pcr")],
             .parse_sm("data/ISPY2_GPL30493_series.txt.gz")[,c("patient.id","arm","her2","pcr")])
.n01 <- function(v) ifelse(grepl("pos|[+]|yes|^1$",v,TRUE),1L,ifelse(grepl("neg|[-]|no|^0$",v,TRUE),0L,NA))
isp$.id<-as.character(isp$patient.id); isp$.her2<-.n01(isp$her2); isp$.pcr<-.n01(isp$pcr)
isp$.arm<-ifelse(grepl("Pembrolizumab",isp$arm),"pembro",NA)
iex <- as.data.frame(fread("data/ISPY2_geneExp_n988.txt.gz")); rownames(iex)<-toupper(iex[[1]]); iex[[1]]<-NULL
iex <- as.matrix(iex)
iel <- subset(isp, .arm=="pembro" & .her2==0 & !is.na(.pcr) & .id %in% colnames(iex)); iel<-iel[!duplicated(iel$.id),]
Eisp <- iex[, iel$.id]; yisp <- setNames(iel$.pcr, iel$.id)
RES$ISPY2 <- icb_eval(Eisp, yisp, "ISPY2","breast","pembro+paclitaxel(neoadj)")

saveRDS(RES, "pancancer_validation.rds")
cat("\n=== SUMMARY: Integration AUC across cohorts ===\n")
cat(sprintf("%-11s %-10s %-18s n   R/NR   cohort  single(self)\n","cohort","cancer","drug"))
for(r in RES) cat(sprintf("%-11s %-10s %-18s %-4d %d/%-4d %.3f   %.3f\n",
  r$cohort, r$cancer, r$drug, r$n, r$nR, r$nNR, r$auc["cohort","Integration"], r$auc["ref_neotrip","Integration"]))
cat("\ndone\n")
