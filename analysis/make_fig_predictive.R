# =============================================================================
# Fig 5 - Integration and checkpoint-blockade benefit in randomized trials.
#  (a) Randomized interaction, RATE view: pCR rate for Integration Low vs High
#      within each arm of THREE randomized trials, reported SEPARATELY (the two
#      I-SPY2 arms share a control population, so they are NOT pooled):
#        I-SPY2 pembrolizumab | NeoTRIP atezolizumab | I-SPY2 durvalumab+olaparib.
#  (b) Randomized interaction, CONTINUOUS view: fitted P(pCR) vs Integration in
#      each arm, shown SEPARATELY per trial (not pooled). Per-trial Integration x
#      arm interaction p (singscore).
#  (c) Cross-class context: Integration single-patient (singscore) AUC by
#      treatment class. Integration discriminates response across checkpoint
#      classes (anti-PD-(L)1 and anti-CTLA-4) and is null in negative / resistant
#      cohorts, consistent with ICB response rather than a PD-(L)1-specific signal.
# Scorer: singscore (primary).
# Input:  results/tables/ICI_predictive_{rates,interaction,patients,crosscontext}_ss.csv
#         (written by run_predictive_tables.R).
# Output: results/figures/composite/Fig5 (save_fig() in ici_theme.R; editable SVG).
# Run from analysis/: Rscript make_fig_predictive.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
source("ici_theme.R"); .pt <- 2.845276
T  <- "../results/tables"
RT <- read.csv(file.path(T,"ICI_predictive_rates_ss.csv"), check.names=FALSE)
IA <- read.csv(file.path(T,"ICI_predictive_interaction_ss.csv"), check.names=FALSE)
PP <- read.csv(file.path(T,"ICI_predictive_patients_ss.csv"), check.names=FALSE)
CC <- read.csv(file.path(T,"ICI_predictive_crosscontext_ss.csv"), check.names=FALSE)

trial_lv  <- c("I-SPY2 (pembro vs pac)","NeoTRIP (atezo vs chemo)","I-SPY2 durva+olaparib (vs pac)")
trial_lab <- c("I-SPY2 (pembro vs pac)"="I-SPY2\npembrolizumab",
               "NeoTRIP (atezo vs chemo)"="NeoTRIP\natezolizumab",
               "I-SPY2 durva+olaparib (vs pac)"="I-SPY2\ndurvalumab + olaparib")
cmp_lab   <- c("I-SPY2 (pembro vs pac)"="pembrolizumab vs paclitaxel",
               "NeoTRIP (atezo vs chemo)"="atezolizumab vs chemotherapy",
               "I-SPY2 durva+olaparib (vs pac)"="durva + olaparib vs paclitaxel")
IAint <- IA[IA$layer=="Integration", c("trial","interaction_p")]

## ---- panel a: randomized interaction, rate view (3 trials) ------------------
# data-to-viz: Num & Cat (rate per arm x Integration group, few groups) -> grouped
#   bar with CIs; caveat: error bars shown, groups dodged.
RT$trialf <- factor(trial_lab[RT$trial], levels=unname(trial_lab[trial_lv]))
RT$arm    <- factor(RT$arm, levels=c("Control arm","ICB arm"))
RT$integ  <- factor(RT$integ, levels=c("Low","High"))
pint <- data.frame(trial=trial_lv)
pint$trialf <- factor(trial_lab[pint$trial], levels=unname(trial_lab[trial_lv]))
pint$lab  <- cmp_lab[pint$trial]
pint$plab <- vapply(IAint$interaction_p[match(pint$trial, IAint$trial)],
                    function(p) p_lab(p, prefix = "interaction"), "")

pa <- ggplot(RT, aes(arm, pct, fill=integ)) +
  geom_col(position=position_dodge(width=0.72), width=0.62, colour="white", linewidth=0.3) +
  geom_errorbar(aes(ymin=lo, ymax=hi), position=position_dodge(width=0.72),
                width=0.16, linewidth=0.45, colour=INK) +
  geom_text(aes(label=sprintf("%.0f%%", pct), y=hi+6), position=position_dodge(width=0.72),
            family=PUB_FONT, size=(PT_BASE-1.5)/.pt, fontface=2, colour=INK) +
  geom_text(aes(label=sprintf("%d/%d", k, n), y=4), position=position_dodge(width=0.72),
            family=PUB_FONT, size=(PT_BASE-4)/.pt, colour="white") +
  geom_text(data=pint, aes(x=0.5, y=99, label=lab), inherit.aes=FALSE, hjust=0, vjust=1,
            family=PUB_FONT, size=(PT_BASE-2.5)/.pt, fontface=3, colour=INK, lineheight=0.95) +
  geom_text(data=pint, aes(x=0.5, y=91, label=plab), inherit.aes=FALSE, hjust=0, vjust=1, parse=TRUE,
            family=PUB_FONT, size=(PT_BASE-2.5)/.pt, colour=INK) +
  facet_wrap(~trialf, nrow=1) +
  scale_fill_manual(values=c(Low=SAND, High=PLUM), name="Integration score",
                    labels=c("Low (≤ median)","High (> median)")) +
  scale_y_continuous("pCR rate (%)", limits=c(0,102), breaks=seq(0,100,25),
                     expand=expansion(mult=c(0,0.02))) +
  scale_x_discrete(NULL) +
  theme_publication(grid="y") +
  theme(axis.text=element_text(size=PT_BASE-1, colour=INK),
        axis.title.y=element_text(size=PT_AXIS_TITLE-0.5, colour=INK, margin=margin(r=1)),
        strip.text=element_text(size=PT_BASE-0.5, face=2, colour=INK, lineheight=0.95),
        legend.position="top", legend.justification="right", legend.box.spacing=unit(1,"mm"),
        legend.title=element_text(size=PT_BASE-0.5, colour=INK),
        legend.text=element_text(size=PT_BASE-1, colour=INK),
        panel.spacing=unit(4,"mm"), plot.margin=margin(2,4,2,3,"mm"))

## ---- panel b: randomized interaction, continuous view (per trial, NOT pooled)
# data-to-viz: binary outcome over a continuous predictor, 2 groups -> fitted
#   logistic curves per group; caveat: CI ribbons shown, trials
#   faceted separately so no cross-trial pooling is implied.
PP$trialf <- factor(trial_lab[PP$trial], levels=unname(trial_lab[trial_lv]))
PP$arm    <- factor(PP$arm, c("ctrl","icb"))
PP$Iz     <- ave(PP$Integration, PP$trial, FUN=function(v) as.numeric(scale(v)))
curve <- do.call(rbind, lapply(trial_lv, function(tr){
  d <- PP[PP$trial==tr, ]; m <- glm(y ~ Iz*arm, binomial, d)
  gr <- expand.grid(Iz=seq(min(d$Iz), max(d$Iz), length.out=60),
                    arm=factor(c("ctrl","icb"), c("ctrl","icb")))
  pr <- predict(m, gr, type="link", se.fit=TRUE)
  gr$p <- plogis(pr$fit); gr$lo <- plogis(pr$fit-1.96*pr$se.fit); gr$hi <- plogis(pr$fit+1.96*pr$se.fit)
  gr$trial <- tr; gr }))
curve$trialf <- factor(trial_lab[curve$trial], levels=unname(trial_lab[trial_lv]))
pintb <- data.frame(trial=trial_lv)
pintb$trialf <- factor(trial_lab[pintb$trial], levels=unname(trial_lab[trial_lv]))
pintb$lab <- vapply(IAint$interaction_p[match(pintb$trial, IAint$trial)], function(p) p_lab(p, prefix = "interaction"), "")
rug <- transform(PP, yv=ifelse(y==1, 0.98, 0.02))

pb <- ggplot(curve, aes(Iz, p, colour=arm, fill=arm)) +
  geom_ribbon(aes(ymin=lo, ymax=hi), alpha=0.13, colour=NA) +
  geom_line(linewidth=0.9) +
  geom_point(data=rug, aes(Iz, yv), position=position_jitter(height=0.015, width=0),
             size=0.5, alpha=0.4, show.legend=FALSE) +
  geom_text(data=pintb, aes(x=-Inf, y=1.19, label=lab), inherit.aes=FALSE, hjust=-0.07, vjust=1, parse=TRUE,
            family=PUB_FONT, size=(PT_BASE-2.5)/.pt, colour=INK) +
  facet_wrap(~trialf, nrow=1) +
  scale_colour_manual(values=c(ctrl=SAND_DEEP, icb=PLUM), name=NULL, labels=c("Control arm","ICB arm")) +
  scale_fill_manual(values=c(ctrl=SAND_DEEP, icb=PLUM), guide="none") +
  scale_y_continuous("P(pCR)", limits=c(0,1.21), breaks=seq(0,1,0.5), expand=expansion(mult=0)) +
  scale_x_continuous("Integration score (within-trial z)", breaks=seq(-2,2,2)) +
  theme_publication(grid="y") +
  theme(axis.text=element_text(size=PT_BASE-1, colour=INK),
        axis.title=element_text(size=PT_AXIS_TITLE-0.5, colour=INK, margin=margin(r=1)),
        strip.text=element_text(size=PT_BASE-0.5, face=2, colour=INK, lineheight=0.95),
        legend.position="top", legend.justification="right", legend.box.spacing=unit(1,"mm"),
        legend.text=element_text(size=PT_BASE-1, colour=INK),
        panel.spacing=unit(4,"mm"), plot.margin=margin(2,4,2,3,"mm"))

## ---- panel c: cross-class context gradient ---------------------------------
# data-to-viz: Num & Cat (one AUC + CI per cohort, grouped by class) -> dot-and-
#   interval (forest) grouped by context; ordered within class; caveat: show CI.
ctx_lv <- c("anti-PD-(L)1","anti-CTLA-4","negative / resistant")
AUTH <- c(IMvigor210="IMvigor210", GSE78220="Hugo 2016", GSE91061="Riaz 2017", GSE126044="Cho 2020",
  GSE135222="Jung 2019", Gide2019="Gide 2019", Liu2019="Liu 2019", Puch="PUCH 2021", Kim2018gas="Kim 2018",
  Rose="Rose 2021", ISPY2="I-SPY2", GSE165252="PERFECT", VanAllen2015="Van Allen 2015",
  PRINCE="PRINCE", Braun="Braun 2020", Friedrich="Friedrich", Puch2="PUCH")
CC <- CC[CC$context %in% ctx_lv, ]
CC$context <- factor(CC$context, levels=ctx_lv)
CC <- CC[order(CC$context, CC$AUC), ]
CC$lab <- ifelse(is.na(AUTH[CC$cohort]), CC$cohort, AUTH[CC$cohort])
CC$lab <- factor(CC$lab, levels=CC$lab)
CC$side <- ifelse(CC$AUC >= 0.5, "at/above chance", "below chance")

pc <- ggplot(CC, aes(AUC, lab, colour=side)) +
  geom_vline(xintercept=0.5, linetype="22", colour=RULE, linewidth=0.4) +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=0.5, linewidth=0.6) +
  geom_point(size=2.3) +
  facet_grid(context~., scales="free_y", space="free_y", switch="y") +
  scale_colour_manual(values=c(`at/above chance`=PLUM, `below chance`=SAND_DEEP), guide="none") +
  scale_x_continuous("Integration single-patient AUC (ICB response)",
                     limits=c(0,1.02), breaks=seq(0,1,0.25), expand=expansion(mult=0)) +
  scale_y_discrete(NULL) +
  theme_publication(grid="x") +
  theme(axis.text.y=element_text(size=PT_BASE-1, colour=INK),
        axis.text.x=element_text(size=PT_BASE-0.5, colour=INK),
        strip.placement="outside",
        strip.text.y.left=element_text(size=PT_BASE-1, face=2, colour=INK, angle=0, hjust=1),
        panel.spacing=unit(1.6,"mm"), plot.margin=margin(2,5,2,2,"mm"))

tag_th <- theme(plot.tag=element_text(size=PT_PANEL_TAG, face="bold", family=PUB_FONT,
                                      colour=INK, hjust=0, vjust=1))
pa <- pa + labs(tag="a") + tag_th
pb <- pb + labs(tag="b") + tag_th
pc <- pc + labs(tag="c") + tag_th
fig <- wrap_elements(full=pa) / wrap_elements(full=pb) / wrap_elements(full=pc) +
  plot_layout(heights=c(1, 1, 1.25)) & theme(plot.margin=margin(2,2,2,2,"mm"))

save_fig(fig, "Fig5", width_mm=174, height_mm=212, dir="../results/figures/composite")
cat("done - Fig5 (a rates / b continuous / c cross-class; 3 trials, not pooled); panel c singscore,", nrow(CC), "cohorts\n")
