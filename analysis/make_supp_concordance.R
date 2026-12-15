# =============================================================================
# Figure S3: concordance of the two scoring schemes.
# Cohort-level analyses use binary cohort-median scores; single-patient analyses
# use reference-free singscore. This figure tests whether the two agree across the
# 12 validation cohorts, so that cohort-level findings carry over to the
# single-patient score.
#   (a) per-patient Integration: cohort-median z vs singscore z (pooled, within-cohort z)
#   (b) per-cohort Pearson r (ordered), with the median r
# Input : pancancer_validation.rds, ici_theme.R
# Output: results/figures/composite/FigS3 via save_fig() (PNG + editable SVG).
# Run   : from analysis/, Rscript make_supp_concordance.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
source("ici_theme.R")
R <- readRDS("pancancer_validation.rds")
WORKS <- c("IMvigor210","GSE78220","GSE91061","GSE126044","GSE135222",
           "Gide2019","Liu2019","Puch","Kim2018gas","Rose","ISPY2","GSE165252")
z <- function(v) (v - mean(v, na.rm=TRUE)) / sd(v, na.rm=TRUE)

# per-patient pooled frame (both layers z-scored WITHIN each cohort so the two
# schemes are on a common scale before pooling)
D <- do.call(rbind, lapply(WORKS, function(k){ s <- R[[k]]$scores
  data.frame(coh=k, cm=z(s$integ_cohort), ss=z(s$integ_ss)) }))
r_all <- cor(D$cm, D$ss)

# per-cohort concordance
PC <- do.call(rbind, lapply(WORKS, function(k){ s <- R[[k]]$scores
  data.frame(coh=k, r=cor(s$integ_cohort, s$integ_ss),
             agree=mean((s$integ_cohort>=median(s$integ_cohort))==(s$integ_ss>=median(s$integ_ss)))) }))
DISP <- c(IMvigor210="IMvigor210", GSE78220="Hugo 2016", GSE91061="Riaz 2017", GSE126044="Cho 2020",
  GSE135222="Jung 2019", Gide2019="Gide 2019", Liu2019="Liu 2019", Puch="PUCH 2021", Kim2018gas="Kim 2018",
  Rose="Rose 2021", ISPY2="I-SPY2", GSE165252="PERFECT")          # same display names as Fig 3c
## cancer type in front of the study, as in Figure S5 and Figure S6
CANC <- c(melanoma="Melanoma", urothelial="Urothelial", NSCLC="NSCLC", gastric="Gastric",
          breast="Breast", EAC="Esophageal", pancreatic="Pancreatic", ccRCC="Renal")
PC$coh <- paste(CANC[sapply(PC$coh, function(k) R[[k]]$cancer)], "\u00b7", DISP[PC$coh])
stopifnot(!any(grepl("^NA", PC$coh)))
minus <- function(b) sub("^-", "\u2212", format(b, trim=TRUE))   # true minus sign on the axes
PC <- PC[order(PC$r), ]; PC$coh <- factor(PC$coh, levels=PC$coh)
med_r <- median(PC$r)

# data-to-viz: Numeric > two numeric variables, many observations (n=800) ->
#   scatter / 2D-density / hexbin; chose scatter with low alpha + identity line
#   (direct read of agreement); caveat: overplotting -> alpha 0.25, small points.
pa <- ggplot(D, aes(cm, ss)) +
  geom_abline(slope=1, intercept=0, linetype=2, linewidth=0.3, colour=ACCENT) +
  geom_point(size=0.8, alpha=0.25, colour=PLUM) +
  annotate("text", x=-Inf, y=Inf, hjust=-0.08, vjust=1.4,
           label=sprintf("r = %.2f  (n = %d)", r_all, nrow(D)),
           family=PUB_FONT, size=PT_ANNOT/.pt, colour=INK) +
  scale_x_continuous(labels=minus) + scale_y_continuous(labels=minus) +
  labs(x="Integration, cohort-median (z)", y="Integration, singscore (z)", tag="a") +
  coord_equal() + theme_publication(grid="none")

# data-to-viz: Num & Cat > one numeric per group (12 cohorts) -> lollipop / bar;
#   chose ordered lollipop (ranking of a single value per cohort, few groups);
#   caveat: order the data (sorted by r); median line for the pooled summary.
pb <- ggplot(PC, aes(r, coh)) +
  geom_vline(xintercept=med_r, linetype=2, linewidth=0.3, colour=ACCENT) +
  geom_segment(aes(x=0, xend=r, yend=coh), linewidth=0.4, colour=MUTED) +
  geom_point(size=2, colour=PLUM) +
  annotate("text", x=med_r, y=nrow(PC)+0.6, label=sprintf("median r = %.2f", med_r),
           family=PUB_FONT, size=PT_ANNOT/.pt, colour=INK, hjust=1.05, vjust=0) +
  scale_x_continuous("Per-cohort Pearson r", limits=c(0,1), breaks=seq(0,1,0.25)) +
  scale_y_discrete(expand=expansion(add=c(0.6, 1.2))) +
  labs(y=NULL, tag="b") + theme_publication(grid="none")

fig <- pa + pb + plot_layout(widths=c(1, 1.1)) &
  theme(plot.tag=element_text(face="bold", size=PT_PANEL_TAG, family=PUB_FONT, colour=INK))
save_fig(fig, "FigS3", width_mm=174, height_mm=84, dir="../results/figures/composite")
cat(sprintf("done: pooled r=%.3f (n=%d); per-cohort r median=%.2f range %.2f-%.2f; median-split agreement median=%.0f%%\n",
            r_all, nrow(D), med_r, min(PC$r), max(PC$r), 100*median(PC$agree)))
