# =============================================================================
# Figure S8 (file FigS10): independent individual-level test in
# SU2C-MARK NSCLC (Ravi et al., Nat Genet 2023; public Zenodo TPM; run_su2c_mark_validation.R).
#   (a) per-patient rate at which the cohort-median Integration call flips when the
#       patient is re-scored inside random 20-patient cohorts (singscore: 0 by design)
#   (b) AUC with DeLong 95% CI, all patients, for the three ICI layers under both scorers
#       and the four established biomarkers. The monotherapy subset, the paired DeLong
#       tests and the 12-cohort prediction interval are in Table S13 and the text.
# Every number is read from the result tables.
# Input:  results/tables/ICI_su2c_mark_{auc,flip_by_patient,n1_invariance,scores}.csv.
# Output: results/figures/composite/FigS10 (save_fig() in ici_theme.R; editable SVG).
# Run from analysis/: Rscript make_supp_su2c_mark.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(data.table) })
source("ici_theme.R")
TB <- "../results/tables/"
A  <- fread(paste0(TB, "ICI_su2c_mark_auc.csv"))[subset == "all"]
FL <- fread(paste0(TB, "ICI_su2c_mark_flip_by_patient.csv"))
IV <- fread(paste0(TB, "ICI_su2c_mark_n1_invariance.csv"))
SC <- fread(paste0(TB, "ICI_su2c_mark_scores.csv"))
n_all <- nrow(SC); r_all <- sum(SC$y)
stopifnot(IV[method == "singscore", max_abs_diff_alone_vs_batch] == 0, nrow(A) == 10)
pct_any <- IV[grepl("cohort_median", method), pct_patients_flipping_in_any_subset]
mean_fr <- IV[grepl("cohort_median", method), mean_call_flip_rate]

# data-to-viz: Numeric > one variable (per-patient flip rate, n = 123, discrete steps of 1/50)
#   -> histogram / density; chose histogram (many exact zeros, which a density would smear);
#   caveat: bin width matched to the data step (0.04 = 2 of 50 draws).
pa <- ggplot(FL, aes(cm_call_flip_rate)) +
  geom_histogram(binwidth = 0.04, boundary = 0, closed = "left", fill = PLUM, colour = "white", linewidth = 0.2) +
  scale_x_continuous("Integration call flip rate", limits = c(0, NA), expand = expansion(mult = c(0, 0.02))) +
  scale_y_continuous("Patients", expand = expansion(mult = c(0, 0.05))) +
  theme_publication(grid = "none")

# data-to-viz: Num & Cat > one value with an interval per category (10 scores) ->
#   barplot / lollipop / dot-and-interval (forest); chose forest (the CI is the message);
#   one patient set only and groups named by headers, not color/shape keys;
#   caveat: fixed order within groups, axis not cut below 0.4.
LAB <- c(Sensory = "Sensory", Integration = "Integration", Execution = "Execution", GEP = "T-cell-inflamed GEP",
         IFNG = "IFN-γ signature", CYT = "Cytolytic activity", CD274 = "PD-L1 mRNA (CD274)")
A[, grp := factor(method, levels = c("singscore", "cohort_median", "comparator"),
                  labels = c("Singscore", "Cohort-\nmedian", "Established\nbiomarkers"))]
stopifnot(!any(is.na(A$grp)), !any(is.na(LAB[A$score])))
A[, lab := factor(LAB[score], levels = rev(LAB))]
pb <- ggplot(A, aes(auc, lab, colour = method == "comparator")) +
  geom_vline(xintercept = 0.5, linetype = "22", linewidth = 0.35, colour = RULE) +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.35, linewidth = 0.45) +
  scale_colour_manual(values = c(`FALSE` = PLUM, `TRUE` = SAND_DEEP), guide = "none") +
  scale_x_continuous("AUC", limits = c(0.4, 0.8), breaks = seq(0.4, 0.8, 0.1)) +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(y = NULL) + theme_publication(grid = "none") +
  theme(strip.text.y.left = element_text(angle = 90, face = "bold", size = PT_BASE - 2, family = PUB_FONT,
                                         colour = INK, lineheight = 0.9),
        strip.placement = "outside", strip.background = element_blank(), panel.spacing.y = unit(2.5, "mm"),
        plot.margin = margin(2, 4, 2, 1, "mm"))

# panel order follows the text: the call flips (a) are cited before the AUCs (b).
# Each panel keeps its own geometry (aligning a faceted forest with a histogram pushed
# a's axis away from its bars); letters added per panel, top-left.
tg <- function(p, l) wrap_elements(full = p) + labs(tag = l) +
  theme(plot.tag = element_text(face = "bold", size = PT_PANEL_TAG, family = PUB_FONT, colour = INK),
        plot.tag.position = c(0.01, 0.99))
fig <- tg(pa, "a") + tg(pb, "b") + plot_layout(widths = c(1, 1.45))
save_fig(fig, "FigS10", width_mm = 174, height_mm = 95, dir = "../results/figures/composite")
cat(sprintf("done: n=%d (R %d); flips any %.1f%%, mean %.3f\n", n_all, r_all, pct_any, mean_fr))
