# =============================================================================
# Figure 2: panel A overview (top) and panel B scoring routes (bottom), drawn on
# one shared canvas so the coordinate scale is identical in both panels.
#   A occupies y 1.5-150 (sourced from make_fig2A_overview.R).
#   B occupies y -71 to -0.5: route 1 cohort-median (left) and route 2 singscore
#     (right), converging on the three layer scores.
# Sized for Cell Press: 174 mm wide with margins, text at 6-8 pt (fs() in
# make_fig2A_overview.R).
# Text helpers (txt/rect), fonts and palette come from make_fig2A_overview.R.
# All text is black (INK) except layer-colored labels.
# Output: results/figures/composite/Fig2 (PNG + editable SVG)
# Run from analysis/: Rscript make_fig2_combined.R
# =============================================================================
FIG2_NOSAVE <- TRUE                     # source 2A for pA without re-saving it
source("make_fig2A_overview.R")         # -> pA, and helpers txt()/rect()/col/.pt ...

# ---- panel B frame of reference ---------------------------------------------------
# Each route is drawn in its own local coordinates (x 0-88; route 1 starts at y 135,
# route 2 at y 83) and shifted into place: route 1 to the left half, route 2 to the right.
RT <- -12                               # y of the two route titles
X1 <- 2;  D1 <- RT - 135                # route 1 shift
X2 <- 96; D2 <- RT - 83                 # route 2 shift
t1 <- function(x, y, ...) txt(x + X1, y + D1, ...)
t2 <- function(x, y, ...) txt(x + X2, y + D2, ...)

axy  <- 72                              # route-2 singscore rank number-line y (local)
bgx  <- seq(14,70,by=3)                 # faint whole-transcriptome genes (route 2)
upx2 <- c(26,34,42,50,58,66)            # route-2 up-set genes (illustrative ranks)
meanx2 <- mean(upx2)
cmed <- 41                              # route-1 cohort-median divider x
lo1  <- c(16,22,28,34)                  # route-1 genes below their cohort median (= 0)
hi1  <- c(48,54,60,66)                  # route-1 genes at/above their cohort median (= 1)

U_def <- "U(G)==frac(bar(r)[G]-r[lo], r[hi]-r[lo]) - frac(1,2)"
dots <- function(x, y, ...) geom_point(data = data.frame(x = x, y = y), aes(x = x, y = y), ...)

b2 <- list(
  # panel tag + panel title
  annotate("text", x = 1.2, y = -5.3, label = "B", family = PUB_FONT, size = PT_PANEL_TAG/.pt, fontface = 2, hjust = 0),
  txt(93, -4.5, "Two scoring routes, three layer scores", size = 9.4, face = 2),

  # ========== ROUTE 1 (left): cohort-level binary cohort-median ==========
  annotate("point", x = 5+X1, y = 135+D1, size = 4.4, colour = INK),
  t1(5, 135, "1", size = 7.8, face = 2, colour = "white"),
  t1(10, 135.3, "Cohort level: binary cohort-median", size = 9, face = 2, hjust = 0),
  annotate("segment", x = 12+X1, xend = 72+X1, y = 124+D1, yend = 124+D1, colour = INK, linewidth = 0.4),
  annotate("segment", x = cmed+X1, xend = cmed+X1, y = 120+D1, yend = 128+D1, colour = ACCENT, linewidth = 0.5, linetype = "22"),
  t1(41, 130.6, "cohort median", size = 6.6, colour = ACCENT),
  dots(lo1+X1, 124+D1, shape = 21, size = 2.4, fill = "white", colour = INK, stroke = 0.5),
  dots(hi1+X1, 124+D1, shape = 21, size = 2.4, fill = PLUM, colour = INK, stroke = 0.5),
  t1(25, 119.2, "0", size = 6.6), t1(57, 119.2, "1", size = 6.6),
  t1(10, 112, "gene = 1 if ≥ its cohort median, else 0", size = 7.2, hjust = 0),
  t1(10, 106, "L = (count of up = 1) - (count of down = 1),", size = 7.8, hjust = 0),
  t1(10, 101, "z-scored across the cohort", size = 7.2, hjust = 0),

  # divider between the routes
  annotate("segment", x = 93, xend = 93, y = -9, yend = -49, colour = "grey80", linewidth = 0.4),

  # ========== ROUTE 2 (right): single-patient singscore ==========
  annotate("point", x = 5+X2, y = 83+D2, size = 4.4, colour = INK),
  t2(5, 83, "2", size = 7.8, face = 2, colour = "white"),
  t2(10, 83.3, "Single patient: singscore", size = 9, face = 2, hjust = 0),
  annotate("segment", x = 12+X2, xend = 74+X2, y = axy+D2, yend = axy+D2, colour = INK, linewidth = 0.4,
           arrow = arrow(length = unit(1.2,"mm"), type = "closed")),
  t2(11, axy-4, "low", size = 6.6), t2(71, axy-4, "high", size = 6.6),
  dots(bgx+X2, axy+D2, shape = 21, size = 1.6, fill = "white", colour = "grey70", stroke = 0.35),
  dots(upx2+X2, axy+D2, shape = 21, size = 2.4, fill = PLUM, colour = INK, stroke = 0.5),
  annotate("segment", x = meanx2+X2, xend = meanx2+X2, y = axy-4+D2, yend = axy+4+D2, colour = ACCENT, linewidth = 0.5, linetype = "22"),
  t2(46, axy+6.4, "bar(r)[G]", size = 7.6, colour = ACCENT, parse = TRUE),
  t2(10, 60, U_def, size = 8.8, hjust = 0, parse = TRUE),
  t2(10, 51.5, "L = U(up-set) - U(down-set), from within-tumor ranks", size = 7.4, hjust = 0),

  # ========== convergence to the three layer scores (one square-cornered path) ==========
  geom_path(data = data.frame(x = c(45+X1, 45+X1, 45+X2, 45+X2), y = c(-50.5, -53.5, -53.5, -50.5)),
            aes(x = x, y = y), colour = INK, linewidth = 0.5),
  annotate("segment", x = 93, xend = 93, y = -53.5, yend = -57.5, colour = INK, linewidth = 0.5,
           arrow = arrow(length = unit(1.2,"mm"), type = "closed")),
  txt(93, -61, "both routes yield the three layer scores", size = 8, face = 2),
  txt(60, -67, "S  Sensory", size = 9, colour = unname(col["Sense"])),
  txt(93, -67, "I  Integration", size = 9, colour = unname(col["Integration"])),
  txt(126, -67, "E  Execution", size = 9, colour = unname(col["Execution"])))

# ---- per-panel frames: A above B, separated by a gutter
frames <- list(
  annotate("rect", xmin = -2, xmax = 184.5, ymin = 1.5, ymax = 150, fill = NA, colour = INK, linewidth = 0.7),    # A
  annotate("rect", xmin = -2, xmax = 184.5, ymin = -71, ymax = -0.5, fill = NA, colour = INK, linewidth = 0.7))  # B

fig2 <- pA + b2 + frames +
  coord_fixed(ratio = 1, xlim = c(-4, 188), ylim = c(-73, 152), expand = FALSE, clip = "off")

# 1 coordinate unit = K mm, so the framed content (186.5 units) plus the standard
# margins (11 mm, apply_margins.py) is 174 mm wide.
K <- 163 / 186.5
save_fig(fig2, "Fig2", width_mm = 192*K, height_mm = 225*K, dir = "../results/figures/composite")
cat("done\n")
