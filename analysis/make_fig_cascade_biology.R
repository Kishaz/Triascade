# =============================================================================
# Figure 6: Sensory, Integration and Execution form a coordinated immune program
# (12 pooled anti-PD-(L)1 cohorts, cohort-median layer scores z-scored within cohort).
#   (A) Coordination: pairwise correlation of the three layers, with a linear trend.
#   (B) Layer states: observed counts of the eight high/low S/I/E states against the
#       counts expected under independence of the layers within each cohort
#       (chi-squared goodness of fit, standardized residuals).
#   (C) Cascade completion: ICB response rate by the number of high layers, with
#       Wilson 95% CIs and a logistic trend test.
# Input  : pancancer_validation.rds, ici_theme.R
# Outputs: results/tables/ICI_cascade_{dissociability,patterns,completion}.csv,
#          results/figures/composite/Fig6 via save_fig().
# Run    : from analysis/, Rscript make_fig_cascade_biology.R
# Options: FIG6B_GROUPING = "concordance" (default; all-high and all-low states vs mixed)
#          or "cascade" (forward-concordant states 000, 100, 110, 111 vs the rest).
#          FIG6_PROPOSAL_DIR, when set, receives the figure (as Fig6_proposed) and tables.
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
source("ici_theme.R"); .pt <- 2.845276
R <- readRDS("pancancer_validation.rds")
WORKS <- c("IMvigor210","GSE78220","GSE91061","GSE126044","GSE135222",
           "Gide2019","Liu2019","Puch","Kim2018gas","Rose","ISPY2","GSE165252")
OUT <- "../results/tables"; dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
# Figure 6B grouping: "concordance" (all-high / all-low vs mixed) or "cascade"
# (forward-concordant states vs the rest).
FIG6B_GROUPING <- Sys.getenv("FIG6B_GROUPING", "concordance")
PROP_DIR <- Sys.getenv("FIG6_PROPOSAL_DIR", "")
if (nzchar(PROP_DIR)) OUT <- PROP_DIR
z <- function(v){ s<-sd(v,na.rm=TRUE); if(is.na(s)||s==0) v*0 else (v-mean(v,na.rm=TRUE))/s }
# data-to-viz: Num & Num, many points per pair -> scatter / 2D density / hexbin / bubble;
#   2D histogram (square bins) + linear trend chosen: it shows where tumors concentrate;
#   caveat: overplotting (solved by binning); bin size checked (0.3 z units) so the
#   bands of tied scores stay visible.
D <- do.call(rbind, lapply(WORKS, function(k){ s<-R[[k]]$scores
  data.frame(coh=k, y=s$y, S=z(s$sens_cohort), I=z(s$integ_cohort), X=z(s$exec_cohort)) }))
hib <- function(v) as.integer(v > median(v))
D$Sb<-ave(D$S,D$coh,FUN=hib); D$Ib<-ave(D$I,D$coh,FUN=hib); D$Xb<-ave(D$X,D$coh,FUN=hib)

## ---- (A) dissociability ----------------------------------------------------
rr <- c(`Sensory vs Integration`=cor(D$S,D$I), `Sensory vs Execution`=cor(D$S,D$X),
        `Integration vs Execution`=cor(D$I,D$X))
indep <- 100*(1 - mean(rr^2))
write.csv(data.frame(pair=names(rr), r=round(rr,3)), file.path(OUT,"ICI_cascade_dissociability.csv"), row.names=FALSE)
PA <- rbind(data.frame(pair=names(rr)[1], x=D$S, y=D$I),
            data.frame(pair=names(rr)[2], x=D$S, y=D$X),
            data.frame(pair=names(rr)[3], x=D$I, y=D$X))
PA$pair <- factor(PA$pair, levels=names(rr))
rlab <- data.frame(pair=factor(names(rr),levels=names(rr)), r=sprintf("r = %.2f", rr))
# Figure 6A data layer, set by FIG6A_STYLE:
#   "bin2d" (default): tumors counted in square bins, cream to plum;
#   "points": translucent points; "points_strong": larger, more opaque points;
#   "count": one point per position, area proportional to the number of tumors there.
# All show the same data and the same trend line.
FIG6A_STYLE <- Sys.getenv("FIG6A_STYLE", "bin2d")
pts <- switch(FIG6A_STYLE,
  points        = list(geom_point(colour=PLUM, alpha=0.12, size=0.5, stroke=0)),
  points_strong = list(geom_point(colour=PLUM, alpha=0.35, size=0.9, stroke=0)),
  count         = list(geom_count(colour=PLUM, alpha=0.55, stroke=0),
                       scale_size_area("Tumors", max_size=2.2, breaks=c(1,5,10))),
  bin2d         = list(geom_bin_2d(binwidth=c(0.3,0.3)),
                       scale_fill_gradient("Tumors", low=CREAM, high=PLUM)),
  stop("unknown FIG6A_STYLE: ", FIG6A_STYLE))
pa <- ggplot(PA, aes(x,y)) +
  pts +
  geom_smooth(method="lm", se=FALSE, colour=INK, linewidth=0.6, formula=y~x) +
  geom_text(data=rlab, aes(x=-2.7, y=2.9, label=r), hjust=0, vjust=1, inherit.aes=FALSE,
            family=PUB_FONT, size=(PT_BASE-1)/.pt, fontface=2, colour=INK) +
  facet_wrap(~pair, nrow=1) +
  coord_cartesian(xlim=c(-3,3), ylim=c(-3,3)) +
  scale_x_continuous("Layer score (z)", breaks=seq(-2,2,2)) +
  scale_y_continuous("Layer score (z)", breaks=seq(-2,2,2)) +
  theme_publication(grid="both") +
  theme(axis.text=element_text(size=PT_BASE-1, colour=INK),
        axis.title=element_text(size=PT_AXIS_TITLE-0.5, colour=INK),
        strip.text=element_text(size=PT_BASE-0.5, face=2, colour=INK),
        panel.spacing=unit(3,"mm"), plot.margin=margin(2,3,1,2,"mm"))

## ---- (B) layer states, observed vs expected ---------------------------------
valid <- c("000","100","110","111")
pat <- paste0(D$Sb,D$Ib,D$Xb)
lv  <- c("000","100","110","111","010","001","011","101")
tab <- table(factor(pat, levels=lv))
exp_cnt <- setNames(rep(0,8), lv)
for(k in WORKS){ d<-D[D$coh==k,]; ps<-mean(d$Sb); pi<-mean(d$Ib); px<-mean(d$Xb); n<-nrow(d)
  pr<-c("000"=(1-ps)*(1-pi)*(1-px),"100"=ps*(1-pi)*(1-px),"110"=ps*pi*(1-px),"111"=ps*pi*px,
        "010"=(1-ps)*pi*(1-px),"001"=(1-ps)*(1-pi)*px,"011"=(1-ps)*pi*px,"101"=ps*(1-pi)*px)
  exp_cnt <- exp_cnt + n*pr[lv] }
if (FIG6B_GROUPING == "concordance") {
  grp <- ifelse(lv %in% c("000","111"), "concordant", "discordant")
  grp_lv <- c("concordant", "discordant")
  x_lv <- c("000","111","100","010","001","110","101","011")      # concordant first, then mixed by number of high layers
} else {
  grp <- ifelse(lv %in% valid, "forward-concordant", "discordant")
  grp_lv <- c("forward-concordant", "discordant"); x_lv <- lv }
PB <- data.frame(pattern=lv, type=grp, observed=as.integer(tab), expected=as.numeric(exp_cnt))
PB$type <- factor(PB$type, grp_lv)
PB$pattern <- factor(PB$pattern, levels=x_lv)
write.csv(transform(PB, expected=round(expected,1)), file.path(OUT,"ICI_cascade_patterns.csv"), row.names=FALSE)
.cs <- chisq.test(PB$observed, p=PB$expected/sum(PB$expected))
chip <- .cs$p.value
.sr <- setNames((PB$observed-PB$expected)/sqrt(PB$expected*(1-PB$expected/sum(PB$expected))), PB$pattern)
cat(sprintf("Fig6b residuals: all-low(000) %+.1f ; all-high(111) %+.1f\n", .sr["000"], .sr["111"]))
# data-to-viz: Num & Cat > one num (tumor count), one cat (8 layer-state patterns), one value per group
#   -> barplot / lollipop; barplot with the expected count marked on each bar chosen, so observed and
#   expected are read on one axis; caveats checked: patterns ordered, y-axis starts at zero.
pb <- ggplot(PB, aes(pattern, observed, fill=type)) +
  geom_col(width=0.72, colour="white", linewidth=0.3) +
  geom_errorbar(aes(ymin=expected, ymax=expected, linetype="Expected under independence"),
                width=0.52, colour=INK, linewidth=0.55) +
  scale_fill_manual(values=setNames(c(PLUM, SAND_DEEP), grp_lv), name=NULL,
    labels=if (FIG6B_GROUPING == "concordance")
      c(concordant="Concordant (all three layers high or all low)", discordant="Discordant (high and low layers mixed)")
    else waiver()) +
  scale_linetype_manual(values="solid", name=NULL) +
  guides(fill=guide_legend(order=1, ncol=1), linetype=guide_legend(order=2, override.aes=list(linewidth=0.7))) +
  scale_y_continuous("Number of tumors", expand=expansion(mult=c(0,0.08))) +
  scale_x_discrete("Layer state (Sensory, Integration, Execution)\n1 = high, 0 = low") +
  theme_publication(grid="y") +
  theme(axis.text.x=element_text(size=PT_BASE-1, colour=INK, family="mono"),
        axis.text.y=element_text(size=PT_BASE-1, colour=INK),
        axis.title=element_text(size=PT_AXIS_TITLE-0.5, colour=INK),
        legend.position="top", legend.justification="right", legend.box="vertical", legend.box.just="left",
        legend.spacing.y=unit(0,"mm"), legend.key.spacing.y=unit(0.6,"mm"), legend.margin=margin(0,0,0,0), legend.box.spacing=unit(0.5,"mm"),
        legend.text=element_text(size=PT_BASE-1.5, colour=INK), plot.margin=margin(2,3,2,2,"mm"))

## ---- (C) cascade completion dose-response ----------------------------------
wilson <- function(k,n){ zc<-1.96; p<-k/n; d<-1+zc^2/n
  c(100*((p+zc^2/(2*n))/d - zc*sqrt(p*(1-p)/n+zc^2/(4*n^2))/d),
    100*((p+zc^2/(2*n))/d + zc*sqrt(p*(1-p)/n+zc^2/(4*n^2))/d)) }
D$nhigh <- D$Sb + D$Ib + D$Xb
PC <- do.call(rbind, lapply(0:3, function(k){ v<-D$y[D$nhigh==k]; ci<-wilson(sum(v),length(v))
  data.frame(nhigh=k, k=sum(v), n=length(v), pct=100*mean(v), lo=ci[1], hi=ci[2]) }))
write.csv(PC, file.path(OUT,"ICI_cascade_completion.csv"), row.names=FALSE)
g <- glm(y~nhigh, binomial, D); orT <- exp(coef(g)[2]); pT <- summary(g)$coef[2,4]
# data-to-viz: Num & Cat > one num (response rate), one ordered cat (number of high layers, 0-3),
#   one value per group -> barplot / lollipop; barplot with Wilson 95% CIs chosen; caveat checked
#   (error bars on barplots): each bar is a proportion, so the interval is the binomial CI, not a spread.
pc <- ggplot(PC, aes(factor(nhigh), pct, fill=nhigh)) +
  geom_col(width=0.68, colour="white", linewidth=0.3) +
  geom_errorbar(aes(ymin=lo, ymax=hi), width=0.18, linewidth=0.45, colour=INK) +
  geom_text(aes(label=sprintf("%.0f%%", pct), y=hi+2.5), family=PUB_FONT, size=(PT_BASE-0.5)/.pt, fontface=2, colour=INK) +
  scale_fill_gradient(low="#E7D7E2", high=PLUM, guide="none") +
  scale_y_continuous("ICB response rate (%)", limits=c(0,NA), expand=expansion(mult=c(0,0.12))) +
  scale_x_discrete("Number of high-scoring layers") +
  theme_publication(grid="y") +
  theme(axis.text=element_text(size=PT_BASE-1, colour=INK),
        axis.title=element_text(size=PT_AXIS_TITLE-0.5, colour=INK), plot.margin=margin(2,2,2,2,"mm"))

tag_th <- theme(plot.tag=element_text(size=PT_PANEL_TAG, face="bold", family=PUB_FONT, colour=INK, hjust=0, vjust=1))
pa<-pa+labs(tag="A")+tag_th; pb<-pb+labs(tag="B")+tag_th; pc<-pc+labs(tag="C")+tag_th
fig <- wrap_elements(full=pa) / (wrap_elements(full=pb) + wrap_elements(full=pc) + plot_layout(widths=c(1.25,1))) +
  plot_layout(heights=c(1, 1.1)) & theme(plot.margin=margin(2,2,2,2,"mm"))
save_fig(fig, if (nzchar(PROP_DIR)) "Fig6_proposed" else "Fig6", width_mm=174, height_mm=135,
         dir=if (nzchar(PROP_DIR)) PROP_DIR else "../results/figures/composite")
cat(sprintf("done. independent=%.0f%%; staircase chi-sq p=%.1e; completion OR=%.2f p=%.1e\n", indep, chip, orT, pT))
