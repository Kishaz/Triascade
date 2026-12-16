# =============================================================================
# Figure S9 (file FigS7): leave-one-gene-out stability of the predictive signal.
# Each of the 41 Integration-layer genes is dropped in turn; the I-SPY2
# singscore Integration x treatment interaction OR and the pembrolizumab-arm AUC
# are recomputed. Tests whether a single gene drives the exploratory predictive signal.
# Inputs : results/tables/stability_leavegeneout.csv (from run_stability.R),
#          results/tables/ICI_predictive_interaction_ss.csv, ici_theme.R.
#          Full-panel reference values are the "(full panel)" row of the stability
#          table (never typed).
# Output : results/figures/panels/FigS7 via save_fig().
# Run    : Rscript analysis/make_supp_stability.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
source("ici_theme.R"); .pt <- 2.845276

# Singscore is the primary analysis (as in Figure 5). Panel A shows the interaction OR
#   rather than a P-value threshold, because the exploratory I-SPY2 interaction is not
#   significant.
S <- read.csv("../results/tables/stability_leavegeneout.csv", stringsAsFactors=FALSE)
F <- S[S$dropped=="(full panel)", ]; S <- S[S$dropped!="(full panel)", ]
full_or <- F$interaction_OR; full_auc <- F$AUC_pembro; full_p <- F$interaction_p

S <- S[order(S$interaction_OR), ]
S$dropped <- factor(S$dropped, levels=S$dropped)          # shared gene order (ascending OR)
ng <- nrow(S)

# Bold panel letters A and B and no in-figure titles; gene symbols italic.
ytheme <- theme(axis.text.y=element_text(size=PT_BASE-3.5, colour=INK, face="italic"),
                axis.text.x=element_text(size=PT_BASE-2, colour=INK),
                axis.title.x=element_text(size=PT_AXIS_TITLE-1, colour=INK, margin=margin(t=2)),
                plot.title=element_text(size=PT_BASE, face=2, colour=INK, margin=margin(b=3)),
                plot.margin=margin(3,4,3,3,"mm"))
lsz <- (PT_BASE-3)/.pt
## data-to-viz: Num & Cat > one value per removed gene (41) -> lollipop / dot plot; dot plot
##   chosen because neither axis starts at a meaningful zero, so a stem length would carry no
##   information. Each removal is read against the full panel (dotted line; its OR and 95% CI in
##   the note). Caveat checked: order the data (by OR), with a shared gene order across panels.
I <- read.csv("../results/tables/ICI_predictive_interaction_ss.csv", stringsAsFactors=FALSE)
I <- I[I$layer=="Integration" & I$trial=="I-SPY2 (pembro vs pac)", ]; stopifnot(nrow(I)==1)
stopifnot(abs(I$interaction_OR - full_or) < 1e-4)          # same full-panel fit as the stability table
## The axis spans the 41 recomputed ORs so each gene is readable. The full-panel 95% CI covers
## the whole axis, so it is stated in the note rather than drawn; the check below enforces this.
xl <- c(1.70, 2.00); stopifnot(I$OR_lo < xl[1], I$OR_hi > xl[2], all(S$interaction_OR > xl[1] & S$interaction_OR < xl[2]))
pA <- ggplot(S, aes(interaction_OR, dropped)) +
  annotate("segment", x=full_or, xend=full_or, y=0.4, yend=ng+0.6, linetype="dotted", colour=INK, linewidth=0.5) +
  geom_point(colour=PLUM, size=1.6) +
  annotate("text", x=full_or, y=ng+1.3, hjust=0.5, vjust=0, family=PUB_FONT, size=lsz, colour=INK,
           label=sprintf("Full panel: OR %.2f (95%% CI %.2f\u2013%.2f)", full_or, I$OR_lo, I$OR_hi)) +
  scale_x_continuous("Integration × treatment interaction OR per SD", breaks=seq(1.7, 2.0, 0.05), expand=c(0, 0)) +
  scale_y_discrete(NULL, expand=expansion(add=c(0.6, 2.2))) +
  coord_cartesian(xlim=xl, clip="off") +
  theme_publication(grid="none") + ytheme

pB <- ggplot(S, aes(AUC_pembro, dropped)) +
  annotate("segment", x=full_auc, xend=full_auc, y=0.4, yend=ng+0.6, linetype="dotted", colour=INK, linewidth=0.5) +
  geom_point(colour=SAND_DEEP, size=1.6) +
  annotate("text", x=full_auc, y=ng+1.3, hjust=0.5, vjust=0, family=PUB_FONT, size=lsz, colour=INK,
           label=sprintf("Full panel: AUC %.3f", full_auc)) +
  scale_x_continuous("Pembrolizumab-arm Integration AUC") +
  scale_y_discrete(NULL, expand=expansion(add=c(0.6, 2.2))) +
  coord_cartesian(clip="off") +
  theme_publication(grid="none") +
  theme(axis.text.y=element_blank(), axis.ticks.y=element_blank(),
        axis.text.x=element_text(size=PT_BASE-2, colour=INK),
        axis.title.x=element_text(size=PT_AXIS_TITLE-1, colour=INK, margin=margin(t=2)),
        plot.margin=margin(3,4,3,2,"mm"))

p <- pA + pB + plot_layout(widths=c(1.15, 1)) + plot_annotation(tag_levels="A") &
  theme(plot.tag=element_text(size=PT_PANEL_TAG, face="bold", family=PUB_FONT, colour=INK))
save_fig(p, "FigS7", width_mm=174, height_mm=190, dir="../results/figures/panels")
cat(sprintf("done - FigS7: %d genes, interaction OR %.2f-%.2f (full %.2f, P %.3f), AUC %.3f-%.3f (full %.3f)\n",
            ng, min(S$interaction_OR), max(S$interaction_OR), full_or, full_p,
            min(S$AUC_pembro), max(S$AUC_pembro), full_auc))
