# =============================================================================
# Added-value figure (incremental predictive value). For each established RNA
# biomarker, two cohort-stratified logistic ORs per SD:
#   plum  = cohort-median ICI Integration added on top of that biomarker
#   sand  = that biomarker added on top of ICI Integration
# The pair sits on one row; dashed line at OR = 1 = no added value. P values are
# likelihood-ratio tests.
# Input:  results/tables/ICI_added_value.csv (written by run_added_value.R)
# Output: results/figures/panels/FigS6a_addedvalue and
#         results/figures/composite/FigS6 (PNG + editable SVG)
# Run from analysis/: Rscript make_fig_addedvalue.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2) })
source("ici_theme.R"); .pt <- 2.845276
AV <- read.csv("../results/tables/ICI_added_value.csv", check.names=FALSE)

ICI_ON <- AV[AV$added_key=="ICI", ]                       # ICI added on top of each competitor
CMP_ON <- AV[AV$added_key!="ICI", ]                       # competitor added on top of ICI
CMP_ON$marker <- CMP_ON$added                             # the competitor name
ICI_ON$marker <- ICI_ON$base

ord <- ICI_ON$marker[order(ICI_ON$OR)]                    # weakest ICI-gain at bottom
lev <- ord
ICI_ON$marker <- factor(ICI_ON$marker, levels=lev)
CMP_ON$marker <- factor(CMP_ON$marker, levels=lev)
ICI_ON$plab <- vapply(ICI_ON$p, p_lab, "")
CMP_ON$plab <- vapply(CMP_ON$p, p_lab, "")

DB <- merge(data.frame(marker=ICI_ON$marker, x_ici=ICI_ON$OR),
            data.frame(marker=CMP_ON$marker, x_cmp=CMP_ON$OR), by="marker")
S_ICI <- "+ ICI Integration beyond marker"; S_CMP <- "+ marker beyond ICI Integration"
ICI_ON$series <- factor(S_ICI, levels=c(S_ICI, S_CMP))
CMP_ON$series <- factor(S_CMP, levels=c(S_ICI, S_CMP))

# data-to-viz: Num & Cat > one num (OR + CI), one cat (marker), two series -> dumbbell / forest
#   (dot-and-interval); dot-and-interval with both series on one row chosen; caveat checked: reference line at OR = 1 labeled,
#   intervals shown for both series.
p <- ggplot() +
  geom_vline(xintercept=1, linetype="22", colour=RULE, linewidth=0.4) +
  annotate("text", x=1.012, y=4.72, label="no added value", family=PUB_FONT,
           size=(PT_BASE-1)/.pt, colour=INK, hjust=0, vjust=0) +
  ## competitor-added-on-top-of-ICI (sand) then ICI-added (plum), with CI
  geom_errorbarh(data=CMP_ON, aes(xmin=lo, xmax=hi, y=marker, colour=series), height=0.16, linewidth=0.9) +
  geom_errorbarh(data=ICI_ON, aes(xmin=lo, xmax=hi, y=marker, colour=series), height=0.16, linewidth=1.1) +
  geom_point(data=CMP_ON, aes(x=OR, y=marker, colour=series), size=4.0) +
  geom_point(data=ICI_ON, aes(x=OR, y=marker, colour=series), size=4.6) +
  ## printed P (likelihood-ratio test): ICI-added above its point, marker-added below,
  ## so the two labels do not collide when the points overlap
  geom_text(data=ICI_ON, aes(x=OR, y=marker, label=plab), vjust=-0.9, parse=TRUE,
            family=PUB_FONT, size=(PT_BASE-1.5)/.pt, colour=PLUM) +
  geom_text(data=CMP_ON, aes(x=OR, y=marker, label=plab), vjust=1.9, parse=TRUE,
            family=PUB_FONT, size=(PT_BASE-1.5)/.pt, colour=SAND_DEEP) +
  scale_colour_manual(values=setNames(c(PLUM, SAND_DEEP), c(S_ICI, S_CMP)), name=NULL,
                      guide=guide_legend(override.aes=list(linewidth=0, size=4.4))) +
  ## axis ends just past the largest upper CI
  scale_x_continuous(sprintf("Adjusted odds ratio of ICB response per SD (cohort-stratified, n = %d)", AV$n[1]),
                     limits=c(0.8, 2.3), breaks=seq(1, 2, 0.5), expand=expansion(mult=0)) +
  scale_y_discrete(expand=expansion(add=c(0.55,0.95))) +
  coord_cartesian(clip="off") +
  theme_publication(grid="x") +
  theme(axis.title.y=element_blank(),
        # right-aligned so the long title stays within the page
        axis.title.x=element_text(size=PT_AXIS_TITLE+1, colour=INK, hjust=1),
        axis.text.x=element_text(size=PT_BASE+1, colour=INK),
        axis.text.y=element_text(size=PT_BASE+2.5, colour=INK),
        legend.position="top", legend.justification="right", legend.box.spacing=unit(1,"mm"),
        legend.text=element_text(size=PT_BASE+0.5, colour=INK),
        plot.margin=margin(3,6,3,3,"mm"))

dir.create("../results/figures/panels", showWarnings=FALSE, recursive=TRUE)
save_fig(p, "FigS6a_addedvalue", width_mm=174, height_mm=100, dir="../results/figures/panels")
## The composite supplementary figure (numbered Figure S7) is this single panel, without a panel letter.
save_fig(p, "FigS6", width_mm=174, height_mm=100, dir="../results/figures/composite")
cat("done: added-value dumbbell figure\n")
