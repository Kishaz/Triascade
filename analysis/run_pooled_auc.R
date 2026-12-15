# =====================================================================
# Pooled layer AUCs across the pan-cancer ICB validation cohorts.
# Reads pancancer_validation.rds (per-sample scores; nothing recomputed upstream).
#
# Dual-method rule: cohort-level claims use the binary COHORT-MEDIAN layer scores
# (primary); signed singscore is reported alongside as the single-patient route.
# The *_single and int_ci_single fields of the RDS are not used.
#
# 12 validation cohorts (11 anti-PD-(L)1 + GSE165252 PERFECT, atezolizumab+CRT;
# GSE165252 is treated as a validation cohort, not a negative control).
# Contrast cohorts reported apart: VanAllen2015 (anti-CTLA-4); PRINCE, Braun (null).
# Friedrich (BCMAxCD3 bispecific, n=9) excluded.
#
# Pooling follows the benchmark method (run_benchmark.R): per-cohort DeLong 95% CI,
# capped off 0/1, SE on the logit scale = (logit hi - logit lo)/(2*1.96),
# DerSimonian-Laird random effects (primary) + REML sensitivity + 95% prediction interval.
#
# Writes:
#   ICI_SuppTable4_pooled_layer_auc.csv   per-cohort + pooled AUC, 3 layers, cohort-median
#   ICI_SuppTable_reml_prediction.csv     DL vs REML + prediction interval (Integration)
#   pooled_integration_auc.csv            pooled Integration AUC, cohort-median and singscore
#   pancancer_cohort_table.csv            per-cohort Integration AUC, 15 reported cohorts (Friedrich excluded)
# Numbers computed here, never typed.
# Run: from analysis/, Rscript run_pooled_auc.R
# =====================================================================
suppressPackageStartupMessages(library(pROC))
R <- readRDS("pancancer_validation.rds")

WORKS <- c("IMvigor210","GSE78220","GSE91061","GSE126044","GSE135222",
           "Gide2019","Liu2019","Puch","Kim2018gas","Rose","ISPY2","GSE165252")
CTLA4 <- c("VanAllen2015"); NULLB <- c("PRINCE","Braun"); EXCL <- c("Friedrich")
DISP <- c(IMvigor210="IMvigor210", GSE78220="Hugo 2016", GSE91061="Riaz 2017",
          GSE126044="Cho 2020", GSE135222="Jung 2019", Gide2019="Gide 2019",
          Liu2019="Liu 2019", Puch="Puch", Kim2018gas="Kim 2018", Rose="Rose",
          ISPY2="I-SPY2 (breast)", GSE165252="PERFECT (esophageal)",
          VanAllen2015="Van Allen 2015", PRINCE="PRINCE", Braun="Braun 2020", Friedrich="Friedrich")
LAYERS <- c(Sensory="sens", Integration="integ", Execution="exec")
FLD <- c(cohort="_cohort", singscore="_ss")

lg <- function(a) log(a/(1-a)); ilg <- function(x) 1/(1+exp(-x))
cap <- function(v) pmin(pmax(v, 1e-3), 1-1e-3)
auc_ci <- function(k, layer, scorer){ s <- R[[k]]$scores
  r <- roc(s$y, s[[paste0(LAYERS[[layer]], FLD[[scorer]])]], direction="<", quiet=TRUE, levels=c(0,1))
  ci <- as.numeric(ci.auc(r, method="delong")); c(auc=ci[2], lo=ci[1], hi=ci[3]) }

# sanity: Integration cohort-median CI must equal the stored int_ci used by the benchmark
chk <- sapply(WORKS, function(k) max(abs(auc_ci(k,"Integration","cohort") - R[[k]]$int_ci)))
stopifnot(all(chk < 1e-8))

meta <- function(d){
  y <- lg(cap(d$auc)); s2 <- ((lg(cap(d$hi)) - lg(cap(d$lo)))/(2*1.96))^2; k <- length(y)
  w <- 1/s2; yf <- sum(w*y)/sum(w); Q <- sum(w*(y-yf)^2); C <- sum(w)-sum(w^2)/sum(w)
  I2 <- if (Q > k-1) 100*(Q-(k-1))/Q else 0
  re <- function(t2){ wr <- 1/(s2+t2); yr <- sum(wr*y)/sum(wr); list(yr=yr, se=sqrt(1/sum(wr)), t2=t2) }
  dl <- re(max(0, (Q-(k-1))/C))
  t2 <- dl$t2                                  # REML by fixed-point iteration
  for (it in 1:500){ wr <- 1/(s2+t2); yr <- sum(wr*y)/sum(wr)
    t2n <- max(0, sum(wr^2*((y-yr)^2 - s2))/sum(wr^2) + 1/sum(wr))
    if (abs(t2n-t2) < 1e-10) break; t2 <- t2n }
  rm <- re(t2); tc <- qt(0.975, df=k-2)
  out <- function(m) c(auc=ilg(m$yr), lo=ilg(m$yr-1.96*m$se), hi=ilg(m$yr+1.96*m$se), tau2=m$t2,
                       pi_lo=ilg(m$yr - tc*sqrt(m$t2+m$se^2)), pi_hi=ilg(m$yr + tc*sqrt(m$t2+m$se^2)))
  list(DL=out(dl), REML=out(rm), I2=I2, k=k) }

per <- function(layer, scorer) do.call(rbind, lapply(WORKS, function(k)
  data.frame(key=k, t(auc_ci(k, layer, scorer)))))

# ---- Supp Table 4: per-cohort + pooled, 3 layers, cohort-median (primary) ----
f <- function(a, lo, hi) sprintf("%.2f [%.2f-%.2f]", a, lo, hi)
P <- lapply(names(LAYERS), function(L) per(L, "cohort")); names(P) <- names(LAYERS)
M <- lapply(P, meta)
T4 <- do.call(rbind, lapply(WORKS, function(k){ x <- R[[k]]
  data.frame(cohort=DISP[[k]], cancer=x$cancer, n=x$n, nR=x$nR, nNR=x$nNR,
    Sensory_AUC     = with(P$Sensory[P$Sensory$key==k,], f(auc,lo,hi)),
    Integration_AUC = with(P$Integration[P$Integration$key==k,], f(auc,lo,hi)),
    Execution_AUC   = with(P$Execution[P$Execution$key==k,], f(auc,lo,hi))) }))
T4 <- T4[order(-P$Integration$auc[match(WORKS, P$Integration$key)]), ]
T4 <- rbind(T4,
  data.frame(cohort=sprintf("Pooled (%d cohorts, random-effects, cohort-median)", length(WORKS)), cancer="-",
    n=sum(T4$n), nR=sum(T4$nR), nNR=sum(T4$nNR),
    Sensory_AUC=f(M$Sensory$DL["auc"], M$Sensory$DL["lo"], M$Sensory$DL["hi"]),
    Integration_AUC=f(M$Integration$DL["auc"], M$Integration$DL["lo"], M$Integration$DL["hi"]),
    Execution_AUC=f(M$Execution$DL["auc"], M$Execution$DL["lo"], M$Execution$DL["hi"])),
  data.frame(cohort="I-squared (%)", cancer="-", n=NA, nR=NA, nNR=NA,
    Sensory_AUC=sprintf("%.0f", M$Sensory$I2), Integration_AUC=sprintf("%.0f", M$Integration$I2),
    Execution_AUC=sprintf("%.0f", M$Execution$I2)))
rownames(T4) <- NULL
write.csv(T4, "../results/tables/ICI_SuppTable4_pooled_layer_auc.csv", row.names=FALSE)

# ---- Supp Table 11: DL vs REML + prediction interval (Integration, cohort-median) ----
mi <- M$Integration
T11 <- data.frame(model=c("DerSimonian-Laird (primary)","REML (sensitivity)"),
  scorer="cohort-median", k=mi$k,
  tau2=round(c(mi$DL["tau2"], mi$REML["tau2"]), 4),
  pooled_AUC=round(c(mi$DL["auc"], mi$REML["auc"]), 3),
  CI_low=round(c(mi$DL["lo"], mi$REML["lo"]), 3), CI_high=round(c(mi$DL["hi"], mi$REML["hi"]), 3),
  PI_low=round(c(mi$DL["pi_lo"], mi$REML["pi_lo"]), 3), PI_high=round(c(mi$DL["pi_hi"], mi$REML["pi_hi"]), 3),
  I2_pct=round(mi$I2, 0), row.names=NULL)
write.csv(T11, "../results/tables/ICI_SuppTable_reml_prediction.csv", row.names=FALSE)

# ---- pooled Integration, both scorers ----
ms <- meta(per("Integration", "singscore"))
nn <- sapply(WORKS, function(k) c(R[[k]]$n, R[[k]]$nR, R[[k]]$nNR))
PI <- data.frame(bucket="validation_pooled", scorer=c("cohort-median (primary)","singscore"),
  k=length(WORKS), n=sum(nn[1,]), nR=sum(nn[2,]), nNR=sum(nn[3,]),
  auc_random=c(mi$DL["auc"], ms$DL["auc"]), random_lo=c(mi$DL["lo"], ms$DL["lo"]),
  random_hi=c(mi$DL["hi"], ms$DL["hi"]), I2=c(mi$I2, ms$I2), row.names=NULL)
write.csv(PI, "../results/tables/pooled_integration_auc.csv", row.names=FALSE)

# ---- per-cohort Integration table, all cohorts ----
bucket_of <- function(k) if (k %in% WORKS) "validation" else if (k %in% CTLA4) "ctla4" else if (k %in% NULLB) "null" else "excluded"
TAB <- do.call(rbind, lapply(setdiff(names(R), EXCL), function(k){ x <- R[[k]]   # Friedrich not reported
  a <- auc_ci(k, "Integration", "cohort"); b <- auc_ci(k, "Integration", "singscore")
  data.frame(cohort=x$cohort, cancer=x$cancer, drug=x$drug, bucket=bucket_of(k), n=x$n, nR=x$nR, nNR=x$nNR,
             integ_cohort=a[["auc"]], cohort_lo=a[["lo"]], cohort_hi=a[["hi"]],
             integ_singscore=b[["auc"]], singscore_lo=b[["lo"]], singscore_hi=b[["hi"]], row.names=NULL) }))
write.csv(TAB, "../results/tables/pancancer_cohort_table.csv", row.names=FALSE)

cat(sprintf("Pooled Integration (cohort-median, k=%d, n=%d): DL %.3f [%.3f-%.3f] I2=%.0f%%; REML %.3f [%.3f-%.3f]; PI %.2f-%.2f\n",
  mi$k, sum(nn[1,]), mi$DL["auc"], mi$DL["lo"], mi$DL["hi"], mi$I2, mi$REML["auc"], mi$REML["lo"], mi$REML["hi"],
  mi$REML["pi_lo"], mi$REML["pi_hi"]))
cat(sprintf("Pooled Integration (singscore): %.3f [%.3f-%.3f] I2=%.0f%%\n", ms$DL["auc"], ms$DL["lo"], ms$DL["hi"], ms$I2))
for (L in c("Sensory","Execution")) cat(sprintf("Pooled %s (cohort-median): %.3f [%.3f-%.3f] I2=%.0f%%\n",
  L, M[[L]]$DL["auc"], M[[L]]$DL["lo"], M[[L]]$DL["hi"], M[[L]]$I2))
cat(sprintf("per-cohort Integration (cohort-median) range %.2f-%.2f; >0.5 in %d of %d\n",
  min(P$Integration$auc), max(P$Integration$auc), sum(P$Integration$auc > 0.5), length(WORKS)))
