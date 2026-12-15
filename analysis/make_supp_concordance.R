# =============================================================================
# Figure S3 (files FigS3 and FigS3_alt): concordance of the two scoring schemes.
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

# =============================================================================
# Layout used for Figure S3 (saved as FigS3_alt; FigS3 above is the earlier layout)
# =============================================================================
PC2 <- do.call(rbind, lapply(WORKS, function(k){ s <- R[[k]]$scores; n <- nrow(s)
  r <- cor(s$integ_cohort, s$integ_ss); zr <- atanh(r); se <- 1/sqrt(n - 3)
  data.frame(key=k, n=n, r=r, lo=tanh(zr - 1.96*se), hi=tanh(zr + 1.96*se),
             agree=mean((s$integ_cohort>=median(s$integ_cohort))==(s$integ_ss>=median(s$integ_ss)))) }))
PC2$lab <- sprintf("%s · %s", CANC[sapply(PC2$key, function(k) R[[k]]$cancer)], DISP[PC2$key])
PC2 <- PC2[order(PC2$r), ]; PC2$lab <- factor(PC2$lab, levels=PC2$lab)
# per-patient median-split call agreement, pooled over cohorts (cohort's own medians)
agree_all <- mean(unlist(lapply(WORKS, function(k){ s <- R[[k]]$scores
  (s$integ_cohort>=median(s$integ_cohort))==(s$integ_ss>=median(s$integ_ss)) })))

# data-to-viz: Numeric > two numeric variables, not ordered, several hundred points (near the
#   many-points branch) -> scatter / 2D density / hexbin; chose points under 2D
#   density contours, so the bulk of the cloud reads despite overlap; identity line
#   for direct agreement. Caveat checked: overplotting (small points, alpha, contours).
pa2 <- ggplot(D, aes(cm, ss)) +
  geom_abline(slope=1, intercept=0, linetype=2, linewidth=0.35, colour=INK) +
  geom_point(size=0.7, alpha=0.30, colour=PLUM, stroke=0) +
  geom_density_2d(colour=PLUM, linewidth=0.35, bins=6) +
  annotate("text", x=Inf, y=-Inf, hjust=1, vjust=-0.25, lineheight=1.05,
           label=sprintf("r = %.2f\nn = %d", r_all, nrow(D)),   # call agreement goes in the legend (console line below)
           family=PUB_FONT, size=PT_ANNOT/.pt, colour=INK) +
  scale_x_continuous(labels=minus, breaks=-3:3) + scale_y_continuous(labels=minus, breaks=-3:4) +
  labs(x="Integration, cohort-median (z)", y="Integration, singscore (z)", tag="a") +
  coord_equal() + theme_publication(grid="none")

# data-to-viz: Num & Cat > one value per group (12 cohorts) -> lollipop / barplot /
#   dot; chose an ordered dot with its 95% CI (Fisher z) instead of a lollipop, since
#   stems from 0 carry no information here and n differs widely between cohorts;
#   no side columns. Caveats checked:
#   ordered by r; no bars, so the axis need not start at 0.
xr <- c(0.2, 1)
pb2 <- ggplot(PC2, aes(r, lab)) +
  geom_vline(xintercept=med_r, linetype=2, linewidth=0.35, colour=INK) +
  geom_errorbar(aes(xmin=lo, xmax=hi), width=0, linewidth=0.5, colour=MUTED, orientation="y") +
  geom_point(size=2.1, colour=PLUM) +
  annotate("text", x=med_r - 0.01, y=nrow(PC2)+0.9, label=sprintf("median r = %.2f", med_r), hjust=1, vjust=0,
           family=PUB_FONT, size=PT_ANNOT/.pt, colour=INK) +
  scale_x_continuous("Per-cohort Pearson r (95% CI)", breaks=seq(0.2, 1, 0.2)) +
  scale_y_discrete(expand=expansion(add=c(0.6, 1.3))) +
  coord_cartesian(xlim=xr, clip="off") +
  labs(y=NULL, tag="b") + theme_publication(grid="none") +
  theme(plot.margin=margin(2, 4, 2, 2, "mm"))

fig2 <- pa2 + pb2 + plot_layout(widths=c(1, 1)) &
  theme(plot.tag=element_text(face="bold", size=PT_PANEL_TAG, family=PUB_FONT, colour=INK))
save_fig(fig2, "FigS3_alt", width_mm=174, height_mm=88, dir="../results/figures/composite")
cat(sprintf("alt: pooled median-split call agreement %.1f%%; per-cohort CI widest %s\n",
            100*agree_all, PC2$lab[which.max(PC2$hi-PC2$lo)]))
