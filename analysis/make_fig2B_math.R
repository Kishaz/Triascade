# =============================================================================
# Figure 2B - HOW the layer scores are calculated (PRIMARY = reference-free
# singscore; Foroutan 2018).
#   Step 1  rank each panel gene within the tumor's OWN transcriptome:
#             r_g = rank(x_g) among all measured genes       (no reference, no cohort)
#   Step 2  each layer = centered, size-normalized mean rank of its up-set minus
#           that of its down-set:
#             U(G) = ( mean_rank(G) - r_lo ) / ( r_hi - r_lo ) - 1/2
#             S = U(Sensory)
#             I = U(activating) - U(suppressive)
#             E = U(effector)   - U(exhaustion)
#   three scores read SEPARATELY -> no composite.  S in [-0.5,0.5]; I,E in [-1,+1].
# Reference-free: identical whether a tumor is scored alone or in any cohort, and
# invariant to monotone transforms of expression.
# Input:  none (schematic; theme and save_fig() from ici_theme.R).
# Output: results/figures/panels/Fig2b_math (PNG and editable SVG).
# Run from analysis/: Rscript make_fig2B_math.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2) })
source("ici_theme.R")
.pt <- 2.845276
col <- pal_layer    # Sense / Integration / Execution deep tokens

# step badges
badge <- data.frame(x=c(4,96), y=c(74,74), n=c("1","2"))

# ---- ranking schematic (left): genes placed along a within-tumor rank axis ----
axy <- 56; ax0 <- 10; ax1 <- 70
set.seed(3)
# up-set panel genes tend to sit at higher ranks in a responder; show mean marker
upx  <- c(31,38,46,53,60,66)        # ranks of this layer's up-set genes (illustrative)
meanx <- mean(upx)

lab_U <- "U(G)==frac(bar(r)[G]-r[lo], r[hi]-r[lo]) - frac(1,2)"
forms <- data.frame(
  x = 100, y = c(58, 42, 26),
  col = unname(col[c("Sense","Integration","Execution")]),
  lab = c(
    "bold(S)==U('Sensory')",
    "bold(I)==U('activating') - U('suppressive')",
    "bold(E)==U('effector') - U('exhaustion')"))

p <- ggplot() +
  # panel tag
  annotate("text", x = 1, y = 79, label = "B", family = PUB_FONT, size = PT_PANEL_TAG/.pt, fontface = 2, hjust = 0) +
  # step badges + headers
  geom_point(data = badge, aes(x = x, y = y), shape = 21, size = 5.4, fill = INK, colour = INK) +
  geom_text(data = badge, aes(x = x, y = y, label = n), family = PUB_FONT, size = 8/.pt, fontface = 2, colour = "white") +
  annotate("text", x = 9,  y = 74, hjust = 0, family = PUB_FONT, size = 10.5/.pt, fontface = 2, colour = INK,
           label = "Rank genes within the tumor's own transcriptome") +
  annotate("text", x = 101, y = 74, hjust = 0, family = PUB_FONT, size = 10.5/.pt, fontface = 2, colour = INK,
           label = "Combine within each layer (up minus down)") +

  # --- rank axis schematic ---
  annotate("segment", x = ax0, xend = ax1, y = axy, yend = axy, colour = INK, linewidth = 0.4,
           arrow = arrow(length = unit(1.4,"mm"), type = "closed")) +
  annotate("text", x = ax0-0.5, y = axy-4.5, hjust = 0.5, family = PUB_FONT, size = 7.3/.pt, colour = INK, label = "low") +
  annotate("text", x = ax1-2.5, y = axy-4.5, hjust = 0.5, family = PUB_FONT, size = 7.3/.pt, colour = INK, label = "high") +
  annotate("text", x = ax1+1.5, y = axy, hjust = 0, family = PUB_FONT, size = 8/.pt, colour = INK, label = "rank r[g]", parse = TRUE) +
  # faint background genes (whole transcriptome) + this layer's up-set genes highlighted
  geom_point(data = data.frame(x=seq(12,68,by=3)), aes(x=x, y=axy), shape=21, size=2.0, fill="white", colour="grey70", stroke=0.4) +
  geom_point(data = data.frame(x=upx), aes(x=x, y=axy), shape=21, size=3.1, fill=PLUM, colour=INK, stroke=0.5) +
  # mean rank marker
  annotate("segment", x = meanx, xend = meanx, y = axy-6, yend = axy+6, colour = ACCENT, linewidth = 0.5, linetype = "22") +
  annotate("text", x = meanx, y = axy+8.5, family = PUB_FONT, size = 8.5/.pt, colour = ACCENT, label = "bar(r)[G]", parse = TRUE) +
  annotate("text", x = meanx, y = axy+12, family = PUB_FONT, size = 7.0/.pt, colour = INK, label = "mean rank of set") +
  annotate("text", x = 40, y = axy-8, family = PUB_FONT, size = 7.3/.pt, colour = PLUM, label = "panel genes (this layer)") +
  # U definition
  annotate("text", x = 40, y = 32, family = PUB_FONT, size = 12/.pt, colour = INK, label = lab_U, parse = TRUE) +
  # symbol legend
  annotate("text", x = 4, y = 19, hjust = 0, family = PUB_FONT, size = 8.5/.pt, colour = INK, parse = TRUE,
           label = "r[g]*' = rank of gene g among all genes in the tumor'") +
  annotate("text", x = 4, y = 14.5, hjust = 0, family = PUB_FONT, size = 8.5/.pt, colour = INK, parse = TRUE,
           label = "r[lo]*', '*r[hi]*' = theoretical min / max mean rank for the set size'") +

  # --- divider ---
  annotate("segment", x = 91, xend = 91, y = 10, yend = 70, colour = "grey80", linewidth = 0.4) +

  # --- layer-score formulas ---
  geom_text(data = forms, aes(x = x, y = y, label = lab), parse = TRUE, hjust = 0,
            family = PUB_FONT, size = 12/.pt, colour = forms$col) +

  # footer: ranges + reference-free note (right col)
  annotate("text", x = 101, y = 15.5, hjust = 0, family = PUB_FONT, size = 8.0/.pt, colour = INK, parse = TRUE,
           label = "S %in% group('[',list(-0.5,0.5),']')*';   '*I*','~E %in% group('[',list(-1,+1),']')*'.   No reference, no cohort.'") +

  coord_fixed(ratio = 1, xlim = c(0, 185), ylim = c(9, 82), expand = FALSE, clip = "off") +
  theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA),
                       plot.margin = margin(1,1,1,1,"mm"))

save_fig(p, "Fig2b_math", width_mm = 174, height_mm = 174*73/185)
cat("done - Fig2b singscore formula\n")
