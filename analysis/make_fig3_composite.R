# =============================================================================
# Figure 3 raster composite (layout preview):
#   banner: a flow (transcriptome -> scoring -> prediction + pooled separation), full width
#   row 1:  b atlas            |  d dose-response
#   row 2:  c violin           |  e alluvial
# Input:  panel PNGs in results/figures/panels (Fig3a-e)
# Output: results/figures/composite/Fig3.png. The editable figure is assembled
#         in Illustrator/Inkscape from the panel SVGs.
# Run from analysis/: Rscript make_fig3_composite.R
# =============================================================================
suppressPackageStartupMessages({ library(grid); library(png) })
D  <- "../results/figures/panels/"
rd <- function(f){ a<-readPNG(paste0(D,f,".png"))
  list(g=rasterGrob(a, interpolate=TRUE, width=unit(1,"npc"), height=unit(1,"npc")), asp=dim(a)[2]/dim(a)[1]) }
fl <- rd("Fig3a_flow")                      # a banner
a  <- rd("Fig3b_atlas"); b <- rd("Fig3c_separation")   # b atlas, c violin
cc <- rd("Fig3d_doseresponse"); dd <- rd("Fig3e_alluvial")  # d dose-response, e alluvial

W <- 234; gap <- 4                             # composite width and gap (mm)
wa <- 128; wc <- W-gap-wa                       # row 1:  b atlas | d dose-response
wb <- 146; wd <- W-gap-wb                       # row 2:  c violin (wider) | e alluvial
dim <- function(p, cw) c(cw, cw/p$asp)          # display w,h (fit by width)
bh  <- W/fl$asp                                 # banner height (full width)
dA<-dim(a,wa); dC<-dim(cc,wc); dB<-dim(b,wb); dD<-dim(dd,wd)
row1 <- max(dA[2], dC[2]); row2 <- max(dB[2], dD[2]); H <- bh + gap + row1 + gap + row2

## panel letters are drawn at the composite stage, not inside the panels
place <- function(p, leftx, topy, d, lab=NULL){
  pushViewport(viewport(x=unit(leftx,"mm"), y=unit(topy,"mm"),
                        width=unit(d[1],"mm"), height=unit(d[2],"mm"), just=c("left","top")))
  grid.draw(p$g)
  if (!is.null(lab)) grid.text(lab, x=unit(1.5,"mm"), y=unit(1,"npc")-unit(1.5,"mm"),
                               just=c("left","top"), gp=gpar(fontface="bold", fontsize=13))
  popViewport() }

png_dev <- if (requireNamespace("ragg", quietly=TRUE)) ragg::agg_png else png
MM <- 1/25.4
png_dev("../results/figures/composite/Fig3.png", width=W*MM, height=H*MM, units="in", res=300, background="white")
grid.newpage()
topgrid <- H - bh - gap
place(fl, 0,       H,                  c(W, bh), "a") # a flow banner (full width)
place(a,  0,       topgrid,            dA, "b")       # b atlas top-left
place(cc, W-dC[1], topgrid,            dC, "d")       # d dose-response top-right
place(b,  0,       topgrid-row1-gap,   dB, "c")       # c violin bottom-left (wider)
place(dd, W-dD[1], topgrid-row1-gap,   dD, "e")       # e alluvial bottom-right
invisible(dev.off())
cat(sprintf("done: Fig3.png  (%.0f x %.0f mm)  banner %.0f mm\n", W, H, bh))
