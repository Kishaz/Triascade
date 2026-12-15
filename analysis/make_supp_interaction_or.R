# =============================================================================
# Supplementary table: trial-specific layer-by-treatment interaction ODDS RATIOS
# from the primary singscore analysis.
#
# Three randomized comparisons, reported SEPARATELY (never pooled):
#   I-SPY2 pembrolizumab + paclitaxel vs paclitaxel
#   NeoTRIP atezolizumab + chemotherapy vs chemotherapy (GSE319641)
#   I-SPY2 durvalumab + olaparib + paclitaxel vs paclitaxel (GSE173839)
# Model per trial and layer: glm(pCR ~ z(layer) * arm, binomial), layer z-scored
# within the trial, so the interaction OR is per SD. OR with Wald 95% CI; P is the
# likelihood-ratio test of the interaction term (the value cited in the text).
# Input:  results/tables/ICI_predictive_interaction_ss.csv
#         (written by run_predictive_tables.R).
# Output: results/tables/ICI_SuppTable_interaction_OR.csv.
# Run from analysis/: Rscript make_supp_interaction_or.R
# =============================================================================
IA <- read.csv("../results/tables/ICI_predictive_interaction_ss.csv", stringsAsFactors = FALSE)
TRIAL <- c("I-SPY2 (pembro vs pac)"         = "I-SPY2, pembrolizumab + paclitaxel vs paclitaxel",
           "NeoTRIP (atezo vs chemo)"       = "NeoTRIP, atezolizumab + chemotherapy vs chemotherapy",
           "I-SPY2 durva+olaparib (vs pac)" = "I-SPY2, durvalumab + olaparib + paclitaxel vs paclitaxel")
stopifnot(all(IA$trial %in% names(TRIAL)))
fp <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.2f", p))
fp2 <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), ifelse(p < 0.01, sprintf("%.3f", p), sprintf("%.2f", p)))
OUT <- data.frame(
  trial = unname(TRIAL[IA$trial]), layer = IA$layer,
  n_checkpoint_arm = IA$n_icb, n_control_arm = IA$n_ctrl,
  interaction_OR_per_SD = sprintf("%.2f", IA$interaction_OR),
  CI_95 = sprintf("%.2f-%.2f", IA$OR_lo, IA$OR_hi),
  LRT_P = fp(IA$interaction_p),
  AUC_checkpoint_arm = sprintf("%.2f", IA$AUC_icb), AUC_control_arm = sprintf("%.2f", IA$AUC_ctrl),
  OR_per_SD_checkpoint_arm = sprintf("%.2f", IA$OR_icb_arm), P_checkpoint_arm = fp2(IA$P_icb_arm),
  OR_per_SD_control_arm = sprintf("%.2f", IA$OR_ctrl_arm), P_control_arm = fp2(IA$P_ctrl_arm),
  interaction_q_BH_across_layers = fp(IA$interaction_q_BH_layers))
OUT <- OUT[order(match(OUT$trial, TRIAL), match(OUT$layer, c("Sensory","Integration","Execution"))), ]
write.csv(OUT, "../results/tables/ICI_SuppTable_interaction_OR.csv", row.names = FALSE)
print(OUT, row.names = FALSE)
