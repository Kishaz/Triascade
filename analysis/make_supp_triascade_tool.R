# =============================================================================
# Figure S10 (file FigS9): the Triascade tool as a data-flow schematic, from tumor
# RNA-seq to per-patient cascade read-outs. Boxes with square-cornered black
# connectors, read left to right: INPUT -> HARMONIZE -> SCORE (reference-free signed
# singscore) -> CALL the archetype (against a platform-matched comparison set) ->
# three OUTPUTS. Style: black ink, plum/sand/rose palette, editable SVG text
# (no textLength). No results are drawn; the figure shows what the software does.
# Drawing helpers are adapted from fig_design_helpers.R and recolored to the ICI theme.
# Inputs: ici_theme.R; MIN_COMPARE_N is read from app/score_cohort.R.
# Output: results/figures/panels/FigS9 (via save_fig).
# Run from analysis/:  Rscript make_supp_triascade_tool.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2) })
source("ici_theme.R")
MINN <- local({ e <- new.env(); sys.source("../app/score_cohort.R", e); e$MIN_COMPARE_N })   # read from the app, not typed
.pt <- 2.845276                              # geom_text size (mm) = pt / .pt

# ---- canvas (millimetres; 1 x-unit == 1 y-unit so corners stay round) --------
W <- 174; H <- 104; YB <- 3; ASP <- 1   # canvas stops above the pipeline band
PTS <- 9.5; SM <- 8; TINY <- 7; HEAD <- 10; TITLE <- 13

# ---- ported drawing helpers (house kit, ICI palette) -------------------------
L <- list(); add <- function(g) L[[length(L) + 1]] <<- g
rr <- function(x0, x1, y0, y1, r = 2, n = 10) {          # rounded-rectangle outline
  ry <- r * ASP; a <- seq(0, pi/2, length.out = n)
  data.frame(x = c(x1-r + r*cos(a), x0+r - r*sin(a), x0+r - r*cos(a), x1-r + r*sin(a)),
             y = c(y1-ry + ry*sin(a), y1-ry + ry*cos(a), y0+ry - ry*sin(a), y0+ry - ry*cos(a)))
}
dbox <- function(x0, x1, y0, y1, fill = "white", col = INK, lwd = 0.5, r = 2.2)
  add(geom_polygon(data = rr(x0, x1, y0, y1, r), aes(x, y), fill = fill, colour = col,
                   linewidth = lwd, inherit.aes = FALSE))
dlab <- function(x, y, txt, size = PTS, hj = 0.5, vj = 0.5, col = INK, face = 1, lh = 1.14)
  add(annotate("text", x = x, y = y, label = txt, size = size/.pt, hjust = hj, vjust = vj,
               colour = col, family = PUB_FONT, fontface = face, lineheight = lh))
darw <- function(x0, x1, y0, y1 = y0, col = INK, lwd = 0.6, len = 1.7)              # straight arrow
  add(annotate("segment", x = x0, xend = x1, y = y0, yend = y1, colour = col, linewidth = lwd,
               arrow = arrow(type = "closed", length = unit(len, "mm")), lineend = "butt", linejoin = "mitre"))
dpath <- function(x, y, col = INK, lwd = 0.6, ends = "last", len = 1.7)             # ONE mitred path, arrow at `ends`
  add(annotate("path", x = x, y = y, colour = col, linewidth = lwd, linejoin = "mitre", lineend = "butt",
               arrow = arrow(type = "closed", length = unit(len, "mm"), ends = ends)))
dseg <- function(x0, x1, y0, y1 = y0, col = INK, lwd = 0.6)
  add(annotate("segment", x = x0, xend = x1, y = y0, yend = y1, colour = col, linewidth = lwd, lineend = "round"))
dpt <- function(x, y, size = 2, col = INK, fill = col, shape = 21, stroke = 0.3)
  add(annotate("point", x = x, y = y, size = size, colour = "white", fill = fill, shape = shape, stroke = stroke))
ell <- function(x, y, rx, ry, fill = NA, col = INK, lwd = 0.45) {
  a <- seq(0, 2*pi, length.out = 60)
  add(geom_polygon(data = data.frame(x = x + rx*cos(a), y = y + ry*sin(a)), aes(x, y),
                   fill = fill, colour = col, linewidth = lwd, inherit.aes = FALSE))
}
# a database cylinder (the classic data-store icon): top ellipse, two sides, a
# front bottom arc, and one platter line below the top.
dbcyl <- function(xc, y0, y1, rx, fill = "white", col = INK, lwd = 0.6) {
  ry <- rx * 0.34; a <- seq(0, pi, length.out = 30)
  add(geom_polygon(data = data.frame(x = c(xc-rx, xc+rx, xc+rx, xc-rx), y = c(y0, y0, y1, y1)),
                   aes(x, y), fill = fill, colour = NA, inherit.aes = FALSE))   # body
  ell(xc, y0, rx, ry, fill = fill, col = NA, lwd = 0); ell(xc, y1, rx, ry, fill = fill, col = NA, lwd = 0)
  dseg(xc-rx, xc-rx, y0, y1, col = col, lwd = lwd); dseg(xc+rx, xc+rx, y0, y1, col = col, lwd = lwd)
  ell(xc, y1, rx, ry, fill = NA, col = col, lwd = lwd)                          # top ellipse (full)
  add(geom_path(data = data.frame(x = xc+rx*cos(a), y = y0 - ry*sin(a)), aes(x, y), colour = col, linewidth = lwd, inherit.aes = FALSE))             # front bottom arc
  add(geom_path(data = data.frame(x = xc+rx*cos(a), y = (y1 - (y1-y0)*0.3) - ry*sin(a)), aes(x, y), colour = col, linewidth = lwd*0.85, inherit.aes = FALSE))  # platter line
}
# a chip: small rounded square with a white letter (used for the three layers)
chip <- function(xc, yc, s, fill, letter) { dbox(xc-s, xc+s, yc-s, yc+s, fill = fill, col = "white", lwd = 0.4, r = 0.7)
  dlab(xc, yc, letter, TINY, col = "white", face = 2) }
# a titled box: bold title (one line) with body hanging below it, top-anchored
boxlab <- function(cx, y1, title, body, tcol = INK) {
  dlab(cx, y1-4.2, title, HEAD, col = tcol, face = 2)
  dlab(cx, y1-8.6, body, SM, vj = 1)
}

# ---- palette roles -----------------------------------------------------------
BORDER <- PLUM_DEEP                                    # box outline
FILL_STEP <- "white"; FILL_REF <- "#F4ECDB"; FILL_OUT <- CREAM_LT
ARCH <- c(intact = "#5E9C86", cold = SAND_DEEP,   # same four colors as Fig. 7
          blocked = PLUM, "execution-impaired" = ROSE)  # archetype = its floor layer; intact = none

# =============================================================================

# ---- the pipeline band (4 steps, left -> right; equal widths) -----------------
PY0 <- 74; PY1 <- 102
bw <- 38.5; gp <- 4; x0 <- 4
B <- list(); for (k in 0:3) B[[c("input","harm","score","call")[k+1]]] <- x0 + k*(bw+gp) + c(0, bw)
for (nm in names(B)) dbox(B[[nm]][1], B[[nm]][2], PY0, PY1, fill = FILL_STEP, col = BORDER, lwd = 0.6)
ctr <- function(b) mean(B[[b]]); PYM <- (PY0 + PY1)/2

boxlab(ctr("input"), PY1, "Tumor RNA-seq", "gene × sample matrix\nwhole transcriptome\n1 patient = 1 column")
boxlab(ctr("harm"),  PY1, "Harmonize",     "map IDs to gene symbols\nrank-based, any scale\n98-gene coverage")
boxlab(ctr("score"), PY1, "Score the cascade", "reference-free singscore\ngenes ranked within each\ntumor's own transcriptome")
chip(ctr("score")-9, PY0+4, 2.3, SAND_DEEP, "S"); chip(ctr("score"), PY0+4, 2.3, PLUM, "I"); chip(ctr("score")+9, PY0+4, 2.3, ROSE, "E")
boxlab(ctr("call"),  PY1, "Call the archetype", "weakest layer below\n−0.5 SD of the\ncomparison set")
# 2 x 2 key (dot, then name) so the full archetype names fit inside the box
ALAB2 <- c(intact = "immune-intact", cold = "cold", blocked = "blocked", "execution-impaired" = "execution-impaired")
KX <- ctr("call") + c(intact = -17.5, "execution-impaired" = -17.5, cold = 6.8, blocked = 6.8)
KY <- PY0 + c(intact = 7.3, "execution-impaired" = 3.2, cold = 7.3, blocked = 3.2)
for (a in names(ARCH)) { dpt(KX[[a]], KY[[a]], 3.0, fill = ARCH[[a]])
  dlab(KX[[a]] + 2.0, KY[[a]], ALAB2[[a]], TINY-0.8, hj = 0) }

darw(B$input[2], B$harm[1], PYM); darw(B$harm[2], B$score[1], PYM); darw(B$score[2], B$call[1], PYM)

# ---- comparison set (data store) feeding the CALL step -------------------------
# Score levels are platform-dependent (Tables S20-S21), so standardized read-outs use tumors
# profiled the same way: the upload itself or a matched reference set of at least MINN tumors
# (app/score_cohort.R).
RX <- c(4, 98); RY0 <- 44; RY1 <- 64
dbox(RX[1], RX[2], RY0, RY1, fill = FILL_REF, col = SAND_DEEP, lwd = 0.6)
dbcyl(RX[1] + 11, RY0 + 4, RY1 - 4, 5, fill = "white", col = SAND_DEEP, lwd = 0.6)   # database icon
TXc <- (RX[1] + 19 + RX[2]) / 2                                     # center of the text, right of the icon
dlab(TXc, RY1-4.2, "Comparison set", HEAD, col = SAND_DEEP, face = 2)
dlab(TXc, RY1-8.6, sprintf("%d or more tumors profiled the same way\nthe upload itself, or a matched reference set\nwith neither, raw scores only and no archetype", MINN), SM, vj = 1)
dpath(c(RX[2], ctr("call")-8, ctr("call")-8), c((RY0+RY1)/2, (RY0+RY1)/2, PY0))   # one square-cornered path up into CALL

# ---- outputs band (fan out from CALL) ---------------------------------------
OY0 <- 8; OY1 <- 34
O <- list(report = c(4, 56), cohort = c(61, 113), export = c(118, 170))
for (nm in names(O)) dbox(O[[nm]][1], O[[nm]][2], OY0, OY1, fill = FILL_OUT, col = BORDER, lwd = 0.6)
octr <- function(o) mean(O[[o]])
boxlab(octr("report"), OY1, "Patient report",  "archetype call + gauge\ncascade drill-down, 98-gene tree\none-page PDF")
boxlab(octr("cohort"), OY1, "Cohort explorer", "archetype proportions\nlayer distributions, beeswarm\nclick a point for that patient")
boxlab(octr("export"), OY1, "Exports",         "scores: CSV / TSV / Excel\nPDF reports\nversion-stamped output")

# fan: trunk down from CALL, a bus, an arrow into each output (no arrow past the last step)
BUS <- 38; trunk <- ctr("call")
dseg(trunk, trunk, PY0, BUS); dseg(octr("report"), trunk, BUS, BUS)
for (o in c("report","cohort","export")) darw(octr(o), octr(o), BUS, OY1)

# =============================================================================
p <- ggplot() + L +
  coord_cartesian(xlim = c(0, W), ylim = c(YB, H), expand = FALSE, clip = "off") +
  theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA),
                       plot.margin = margin(1,1,1,1))
save_fig(p, "FigS9", width_mm = W, height_mm = H - YB,
         dir = "../results/figures/panels")
cat("done - Triascade tool schematic\n")
