# =============================================================================
# Builds supplementary composite figures by stacking panel PNGs at full width
# (174 mm), with bold panel letters drawn at the composite stage, not in the panels.
# stack_fig(stems, name) reads results/figures/panels/<stem>.png and writes
# results/figures/composite/<name>.png. The editable SVG of a composite layout comes
# from results/figures/compose_svgs.py.
# No figure is stacked at present: Figure S7 (file FigS6) is a single panel saved directly by
# make_fig_addedvalue.R.
# Assembly only: no data are read, so there is no chart choice here (see the panel scripts).
# Run: from analysis/, Rscript make_supp_composites.R
# =============================================================================
suppressPackageStartupMessages({ library(grid); library(png) })
source("ici_theme.R")
D <- "../results/figures/panels/"; OUT <- "../results/figures/composite/"
rd <- function(f){ a <- readPNG(paste0(D, f, ".png"))
  list(g=rasterGrob(a, interpolate=TRUE, width=unit(1,"npc"), height=unit(1,"npc")), asp=dim(a)[2]/dim(a)[1]) }

place <- function(p, leftx, topy, w, h, lab){
  pushViewport(viewport(x=unit(leftx,"mm"), y=unit(topy,"mm"), width=unit(w,"mm"), height=unit(h,"mm"),
                        just=c("left","top")))
  grid.draw(p$g)
  grid.text(lab, x=unit(1.5,"mm"), y=unit(1,"npc")-unit(1.5,"mm"), just=c("left","top"),
            gp=gpar(fontface="bold", fontsize=PT_PANEL_TAG + 1, fontfamily=PUB_FONT))
  popViewport() }

stack_fig <- function(stems, name, W=FIG_W_DOUBLE, gap=3){
  P <- lapply(stems, rd); hs <- vapply(P, function(p) W/p$asp, 0)
  H <- sum(hs) + gap*(length(P)-1); stopifnot(H <= FIG_H_MAX)
  png_dev <- if (requireNamespace("ragg", quietly=TRUE)) ragg::agg_png else png
  png_dev(paste0(OUT, name, ".png"), width=W*MM_TO_IN, height=H*MM_TO_IN, units="in", res=600, background="white")
  grid.newpage(); top <- H
  for (i in seq_along(P)) { place(P[[i]], 0, top, W, hs[i], letters[i]); top <- top - hs[i] - gap }
  invisible(dev.off())
  cat(sprintf("done - %s.png (%.0f x %.0f mm)\n", name, W, H))
}
