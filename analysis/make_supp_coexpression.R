# =============================================================================
# Figure S2 (files FigS1 and FigS1_alt): co-expression structure of the 98-gene ICI panel.
# Empirical co-expression of the panel genes in IMvigor210 (n=348).
# Spearman gene-gene correlation; (a) positive co-expression network (igraph, edges
# at r >= 0.40) and (b) correlation heatmap. Produced in two colorings:
#   ICI_SuppFig_coexpression : nodes colored by signed direction (activating / suppressive)
#   FigS1                    : nodes colored by the 6 modules (M1-M6)
# Expression resolves two coarse programs (immune-activating vs stromal /
# suppressive); the 6 modules are a finer, literature-defined partition.
# Input:  data/imvigor210/imvigor210_clean.rds, ICI_98gene_panel.csv,
#         ICI_98_module_assignment.csv
# Output: results/figures/composite/FigS1, results/figures/panels/ICI_SuppFig_coexpression,
#         results/tables/ICI_coexpression_modules.csv
# Run from analysis/: Rscript make_supp_coexpression.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(igraph); library(ggraph); library(patchwork) })
source("ici_theme.R"); source("ici_locked_reference.R"); .pt <- 2.845276
PANEL <- load_panel("ICI_98gene_panel.csv")
asg <- read.csv("ICI_98_module_assignment.csv", stringsAsFactors=FALSE); asg$gene <- toupper(asg$gene)
asg <- asg[!duplicated(asg$gene), ]
asg$Layer <- c(Sense="Sensory", Integration="Integration", Execution="Execution")[asg$layer]
asg$dir <- ifelse(asg$direction=="positive", "activating (+)", "suppressive (−)")
obj <- readRDS("data/imvigor210/imvigor210_clean.rds"); E <- obj$E; rownames(E) <- toupper(rownames(E))
g98 <- intersect(asg$gene, rownames(E)); asg <- asg[match(g98, asg$gene), ]
M <- E[g98, ]; M <- M[apply(M,1,sd)>0, ]; g98 <- rownames(M); asg <- asg[match(g98, asg$gene), ]
C <- cor(t(M), method="spearman")

DIRCOL <- c(`activating (+)`=PLUM, `suppressive (−)`=SAND_DEEP)
MODCOL <- c(M1="#C9A66B", M2="#6A2C5A", M3="#8A6D30", M4="#E79FC4", M5="#C44E6E", M6="#2B1C33")
MODSH  <- c(M1="M1 antigen", M2="M2 trafficking", M3="M3 stroma",
            M4="M4 angiogenic", M5="M5 effector", M6="M6 exhaustion")

## shared network graph + layout (independent of coloring) ---------------------
thr <- 0.40; A <- C; A[A < thr] <- 0; diag(A) <- 0
gr <- graph_from_adjacency_matrix(A, mode="undirected", weighted=TRUE)
V(gr)$name <- asg$gene; V(gr)$dir <- asg$dir; V(gr)$module <- asg$module; V(gr)$deg <- degree(gr)
## Genes with no edge at r >= thr carry no network information and would stretch the layout.
## They are dropped from panel a only (they remain in the heatmap, panel b) and are named in
## the figure legend.
ISO <- V(gr)$name[V(gr)$deg == 0]; cat("no edge at r >=", thr, ":", ISO, "\n")
gr <- induced_subgraph(gr, V(gr)$deg > 0)
set.seed(11); lay <- create_layout(gr, layout="fr")
MARK <- c("HLA-A","B2M","STAT1","TAP1","CXCL9","CXCL10","CXCR3","CCL5","CD8A","GZMB","PRF1","IFNG",
          "PDCD1","LAG3","CTLA4","TOX","IDO1","TGFB1","FAP","COL1A1","VEGFA","MMP9")
# The label layer includes all nodes (blank label for unmarked ones) so ggrepel pushes the
# marker labels off every node, not only off the labeled ones.
labdat <- as.data.frame(lay[, c("x","y","name","deg")]); labdat$lab <- ifelse(labdat$name %in% MARK, labdat$name, "")
labdat$psz <- scales::rescale(sqrt(labdat$deg), to=c(0.7,2.6))   # same mapping as scale_size(range=c(0.7,2.6))

## centered bottom legend (manually placed) ---------------------------------
make_leg <- function(items, cols, ncol){
  n <- length(items); nrow <- ceiling(n/ncol)
  xs <- seq(0.5 - (ncol-1)*0.16/1, 0.5 + (ncol-1)*0.16/1, length.out=ncol)  # column centers (dot)
  if(ncol==2) xs <- c(0.40, 0.56); if(ncol==3) xs <- c(0.17, 0.44, 0.71)
  ys <- if(nrow==1) 0.5 else seq(0.72, 0.28, length.out=nrow)
  df <- data.frame(lab=names(items), fill=unname(items),
                   col=xs[((seq_len(n)-1) %% ncol)+1], row=ys[((seq_len(n)-1) %/% ncol)+1])
  ggplot(df) + xlim(0,1) + ylim(0,1) + theme_void() +
    geom_point(aes(col, row), shape=21, size=3.2, fill=df$fill, colour="white", stroke=0.3) +
    geom_text(aes(col+0.03, row, label=lab), hjust=0, family=PUB_FONT, size=(PT_BASE-1.5)/.pt, colour=INK) +
    theme(plot.margin=margin(0,0,0,0,"mm"))
}

build <- function(scheme){
  if(scheme=="dir"){ fillvar<-asg$dir; cmap<-DIRCOL; items<-DIRCOL; lcol<-2
    ordf <- order(factor(asg$dir,names(DIRCOL)), factor(asg$Layer,c("Sensory","Integration","Execution")), asg$module, asg$gene)
    barcol <- function(go) DIRCOL[asg$dir[match(go,asg$gene)]]; nm<-"ICI_SuppFig_coexpression"
  } else { fillvar<-asg$module; cmap<-MODCOL; items<-setNames(MODCOL, MODSH[names(MODCOL)]); lcol<-3
    ordf <- order(factor(asg$module,paste0("M",1:6)), asg$gene)
    barcol <- function(go) MODCOL[asg$module[match(go,asg$gene)]]; nm<-"FigS1" }
  fillvar <- fillvar[match(lay$name, asg$gene)]
  pa <- ggraph(lay) +
    geom_edge_link(aes(alpha=weight), edge_colour=MUTED, edge_width=0.25, show.legend=FALSE) +
    geom_node_point(aes(fill=I(cmap[fillvar]), size=deg), shape=21, colour="white", stroke=0.2) +
    # data-to-viz: Network > nodes + edges -> network graph; italic gene symbols repelled off
    #   all nodes and each other; caveat checked: overplotting of labels on nodes.
    ggrepel::geom_text_repel(data=labdat, aes(x=x, y=y, label=lab, point.size=psz), size=4.2/.pt, family=PUB_FONT,
              colour=INK, fontface="bold.italic", max.overlaps=Inf, segment.size=0.15, segment.colour=MUTED,
              box.padding=0.45, point.padding=0.25, min.segment.length=0, force=3, force_pull=0.5,
              max.time=5, max.iter=1e5, seed=11) +
    scale_continuous_identity(aesthetics="point.size") +
    scale_edge_alpha(range=c(0.04,0.4)) + scale_size(range=c(0.7,2.6), guide="none") +
    coord_equal(clip="off") + theme_void() + theme(legend.position="none", plot.margin=margin(1,2,1,2,"mm"))
  go <- g98[ordf]; HC <- C[go,go]
  HD <- data.frame(gi=factor(rep(go,each=length(go)),levels=go), gj=factor(rep(go,times=length(go)),levels=rev(go)), r=as.vector(HC))
  bar <- data.frame(g=factor(go,levels=go))
  pb <- ggplot(HD, aes(gi,gj,fill=r)) + geom_tile() +
    scale_fill_gradient2(low=SAND_DEEP, mid="white", high=PLUM, midpoint=0, limits=c(-1,1),
      labels=function(b) sub("^-", "\u2212", sprintf("%.1f", b)),
      name="Spearman r", guide=guide_colourbar(barheight=unit(20,"mm"), barwidth=unit(2.4,"mm"))) +
    geom_tile(data=bar, aes(x=g,y=-1.5,fill=NULL), fill=barcol(go), height=3, inherit.aes=FALSE) +
    (if (scheme != "dir") { mpos <- tapply(seq_along(go), asg$module[match(go, asg$gene)], mean)
      annotate("text", x=mpos, y=-5.2, label=names(mpos), family=PUB_FONT, size=(PT_BASE-2)/.pt, colour=INK) }) +
    coord_equal(clip="off") + scale_x_discrete(NULL,breaks=NULL) + scale_y_discrete(NULL,breaks=NULL) +
    theme_void() + theme(legend.title=element_text(size=PT_BASE-1,colour=INK,family=PUB_FONT),
      legend.text=element_text(size=PT_BASE-2,colour=INK,family=PUB_FONT), plot.margin=margin(1,1,1,4,"mm"))
  ## both panel letters drawn at the same height, top-left of each half
  tg <- function(p, l) wrap_elements(full=p) + labs(tag=l) +
    theme(plot.tag=element_text(size=PT_PANEL_TAG,face="bold",family=PUB_FONT,colour=INK,hjust=0,vjust=1),
          plot.tag.position=c(0.01, 0.99))
  leg <- make_leg(items, cmap, lcol)
  top <- tg(pa, "a") + tg(pb, "b") + plot_layout(widths=c(1.05,1))
  fig <- top / leg + plot_layout(heights=c(1, if(lcol==3) 0.12 else 0.08)) & theme(plot.margin=margin(2,2,2,2,"mm"))
  # Module coloring is the supplementary figure (Figure S2 uses the FigS1_alt layout below); the direction coloring is an alternative view
  save_fig(fig, nm, width_mm=174, height_mm=if(lcol==3) 104 else 100,
           dir=if(nm=="FigS1") "../results/figures/composite" else "../results/figures/panels")
  if (scheme == "module") {
    ## Layout used for Figure S2 (saved as FigS1_alt; FigS1 above is the earlier layout). Panel b redrawn.
    # data-to-viz: Network/Numeric > several numeric, correlation matrix (98 x 98) ->
    #   heatmap / correlogram; kept the heatmap but ordered genes by average-linkage
    #   clustering WITHIN each module (module order unchanged), drew the lower triangle only
    #   (the matrix is symmetric) and outlined each module's triangular diagonal block, so the
    #   module structure reads at print size. Caveats checked: order your data; diverging
    #   palette centered on 0 with fixed limits -1 to 1.
    mods <- asg$module[match(go, asg$gene)]
    go2 <- unlist(lapply(paste0("M",1:6), function(m){ g <- go[mods==m]
      if (length(g) < 3) return(g); h <- hclust(as.dist(1 - C[g,g]), method="average"); g[h$order] }))
    n <- length(go2); ix <- setNames(seq_len(n), go2)
    HD2 <- data.frame(gi=rep(go2, each=n), gj=rep(go2, times=n), r=as.vector(C[go2,go2]))
    HD2 <- HD2[ix[HD2$gj] >= ix[HD2$gi], ]
    HD2$x <- ix[HD2$gi]; HD2$y <- n - ix[HD2$gj] + 1
    m2 <- asg$module[match(go2, asg$gene)]
    blk <- do.call(rbind, lapply(paste0("M",1:6), function(m){ p <- which(m2==m)
      data.frame(m=m, s=min(p), e=max(p)) }))
    pb2 <- ggplot(HD2, aes(x, y, fill=r)) + geom_tile() +
      scale_fill_gradient2(low=SAND_DEEP, mid="white", high=PLUM, midpoint=0, limits=c(-1,1),
        labels=function(b) sub("^-", "\u2212", sprintf("%.1f", b)),
        name="Spearman r", guide=guide_colourbar(barheight=unit(20,"mm"), barwidth=unit(2.4,"mm"))) +
      geom_polygon(data=do.call(rbind, lapply(seq_len(nrow(blk)), function(i){ s <- blk$s[i]; e <- blk$e[i]
                     data.frame(m=blk$m[i], px=c(s-0.5, s-0.5, e+0.5), py=c(n-s+1.5, n-e+0.5, n-e+0.5)) })),
                   aes(px, py, group=m), inherit.aes=FALSE, fill=NA, colour=INK, linewidth=0.35, linejoin="mitre") +
      annotate("tile", x=seq_len(n), y=-1.5, height=3, fill=MODCOL[m2]) +
      annotate("text", x=(blk$s+blk$e)/2, y=-5.2, label=blk$m, family=PUB_FONT, size=(PT_BASE-2)/.pt, colour=INK) +
      coord_equal(clip="off") + theme_void() +
      theme(legend.title=element_text(size=PT_BASE-1,colour=INK,family=PUB_FONT),
            legend.text=element_text(size=PT_BASE-2,colour=INK,family=PUB_FONT), plot.margin=margin(1,1,1,4,"mm"))
    top2 <- tg(pa, "a") + tg(pb2, "b") + plot_layout(widths=c(1.05,1))
    fig2 <- top2 / leg + plot_layout(heights=c(1, 0.12)) & theme(plot.margin=margin(2,2,2,2,"mm"))
    save_fig(fig2, "FigS1_alt", width_mm=174, height_mm=104, dir="../results/figures/composite")
  }
}
build("dir"); build("module")
# Supplementary module-membership table: the full 98-gene assignment (all 100 layer
# assignments, including the IFNG/TGFB1 dual-layer rows). It does not depend on the
# co-expression network above, which is restricted to genes measured and variable in
# IMvigor210.
full <- read.csv("ICI_98_module_assignment.csv", stringsAsFactors=FALSE); full$gene <- toupper(full$gene)
write.csv(data.frame(gene=full$gene, module=full$module,
                     layer=c(Sense="Sensory", Integration="Integration", Execution="Execution")[full$layer],
                     direction=ifelse(full$direction=="positive", "activating (+)", "suppressive (−)")),
          "../results/tables/ICI_coexpression_modules.csv", row.names=FALSE)
cat("done - co-expression figures (direction + 6-module), ref IMvigor210 n=", ncol(E), "\n")
