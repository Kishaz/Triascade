# =============================================================================
# Figure 2: panel A overview (left) and panel B scoring routes (right), drawn on
# one shared canvas so the coordinate scale is identical in both panels.
#   a occupies local x 0-186 (sourced from make_fig2A_overview.R).
#   b occupies local x OFF..OFF+88: route 1 cohort-median (top), route 2
#     singscore (bottom), converging on the three layer scores.
# Text helpers (txt/rect), fonts and palette come from make_fig2A_overview.R.
# All text is black (INK) except layer-colored labels.
# Output: results/figures/composite/Fig2 (PNG + editable SVG)
# Run from analysis/: Rscript make_fig2_combined.R
# =============================================================================
FIG2_NOSAVE <- TRUE                     # source 2A for pA without re-saving it
source("make_fig2A_overview.R")         # -> pA, and helpers txt()/rect()/col/.pt ...

OFF <- 188                              # x-offset of the panel B column
tb  <- function(x, y, ...) txt(x + OFF, y, ...)

# ---- geometry: two scoring routes in the panel B column, converging to S/I/E ------
# Route 1 (top): cohort-level binary cohort-median. Route 2 (bottom): single-patient singscore.
axy  <- 72                                  # route-2 singscore rank number-line y
bgx  <- seq(14,70,by=3) + OFF               # faint whole-transcriptome genes (route 2)
upx2 <- c(26,34,42,50,58,66) + OFF          # route-2 up-set genes (illustrative ranks)
meanx2 <- mean(c(26,34,42,50,58,66)) + OFF
cmed <- 41 + OFF                            # route-1 cohort-median divider x
lo1  <- c(16,22,28,34) + OFF                # route-1 genes below their cohort median (= 0)
hi1  <- c(48,54,60,66) + OFF                # route-1 genes at/above their cohort median (= 1)

U_def <- "U(G)==frac(bar(r)[G]-r[lo], r[hi]-r[lo]) - frac(1,2)"

b2 <- list(
  # panel tag + panel title
  annotate("text", x = OFF, y = 146, label = "B", family = PUB_FONT, size = PT_PANEL_TAG/.pt, fontface = 2, hjust = 0),
  tb(45, 146, "Two scoring routes, three layer scores", size = 9.4, face = 2),

  # ========== ROUTE 1 : cohort-level binary cohort-median ==========
  annotate("point", x = 5+OFF, y = 135, size = 5.2, colour = INK),
  tb(5, 135, "1", size = 7.8, face = 2, colour = "white"),
  tb(10, 135.3, "Cohort level: binary cohort-median", size = 9, face = 2, hjust = 0),
  annotate("segment", x = 12+OFF, xend = 72+OFF, y = 124, yend = 124, colour = INK, linewidth = 0.4),
  annotate("segment", x = cmed, xend = cmed, y = 120, yend = 128, colour = ACCENT, linewidth = 0.5, linetype = "22"),
  tb(41, 130.6, "cohort median", size = 6.6, colour = ACCENT),
  geom_point(data = data.frame(x = lo1, y = 124), aes(x = x, y = y), shape = 21, size = 2.7, fill = "white", colour = INK, stroke = 0.5),
  geom_point(data = data.frame(x = hi1, y = 124), aes(x = x, y = y), shape = 21, size = 2.7, fill = PLUM, colour = INK, stroke = 0.5),
  tb(25, 119.2, "0", size = 6.6), tb(57, 119.2, "1", size = 6.6),
  tb(10, 112, "gene = 1 if ≥ its cohort median, else 0", size = 7.2, hjust = 0),
  tb(10, 105, "L = (count of up = 1) - (count of down = 1),", size = 7.8, hjust = 0),
  tb(10, 99.5, "z-scored across the cohort", size = 7.2, hjust = 0),

  # divider
  annotate("segment", x = 2+OFF, xend = 86+OFF, y = 91, yend = 91, colour = "grey80", linewidth = 0.4),

  # ========== ROUTE 2 : single-patient singscore ==========
  annotate("point", x = 5+OFF, y = 83, size = 5.2, colour = INK),
  tb(5, 83, "2", size = 7.8, face = 2, colour = "white"),
  tb(10, 83.3, "Single patient: singscore", size = 9, face = 2, hjust = 0),
  annotate("segment", x = 12+OFF, xend = 74+OFF, y = axy, yend = axy, colour = INK, linewidth = 0.4,
           arrow = arrow(length = unit(1.2,"mm"), type = "closed")),
  tb(11, axy-4, "low", size = 6.6), tb(71, axy-4, "high", size = 6.6),
  geom_point(data = data.frame(x = bgx, y = axy), aes(x = x, y = y), shape = 21, size = 1.8, fill = "white", colour = "grey70", stroke = 0.35),
  geom_point(data = data.frame(x = upx2, y = axy), aes(x = x, y = y), shape = 21, size = 2.7, fill = PLUM, colour = INK, stroke = 0.5),
  annotate("segment", x = meanx2, xend = meanx2, y = axy-4, yend = axy+4, colour = ACCENT, linewidth = 0.5, linetype = "22"),
  tb(46, axy+6.4, "bar(r)[G]", size = 7.6, colour = ACCENT, parse = TRUE),
  tb(10, 60, U_def, size = 8.8, hjust = 0, parse = TRUE),
  tb(10, 51.5, "L = U(up-set) - U(down-set), from within-tumor ranks", size = 7.4, hjust = 0),

  # ========== convergence to the three layer scores ==========
  annotate("segment", x = 45+OFF, xend = 45+OFF, y = 43, yend = 36, colour = INK, linewidth = 0.5,
           arrow = arrow(length = unit(1.3,"mm"), type = "closed")),
  tb(45, 30, "both routes yield the three layer scores", size = 8, face = 2),
  tb(16, 21, "S  Sensory", size = 9, colour = unname(col["Sense"])),
  tb(45, 21, "I  Integration", size = 9, colour = unname(col["Integration"])),
  tb(76, 21, "E  Execution", size = 9, colour = unname(col["Execution"])))

# ---- per-panel frames: a | b, separated by a gutter
frames <- list(
  annotate("rect", xmin =  -2, xmax = 184.5, ymin = 1.5, ymax = 150, fill = NA, colour = INK, linewidth = 0.7),  # A
  annotate("rect", xmin = 186.5, xmax = 276, ymin = 1.5, ymax = 150, fill = NA, colour = INK, linewidth = 0.7))  # B

fig2 <- pA + b2 + frames +
  coord_fixed(ratio = 1, xlim = c(-4, 278), ylim = c(-1, 152), expand = FALSE, clip = "off")

# Two-panel figure; the width exceeds save_fig's double-column cap, so the cap is
# raised for this figure only.
FIG_W_DOUBLE <- 320
save_fig(fig2, "Fig2", width_mm = 282*174/186, height_mm = 153*174/186, dir = "../results/figures/composite")
cat("done\n")
