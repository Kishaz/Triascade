# =============================================================================
# Figure S11: what Triascade takes in and what it returns, for one public cohort.
#
# The Rose 2021 urothelial cohort (GSE176307, log-normalized RNA-seq, gene symbols)
# is passed through the app's own code path, unchanged except for a transpose to the
# app's gene-by-tumor layout:
#   read_expr_file() -> score_uploaded() -> the app's table and plot builders.
#   (A) the uploaded table (top-left corner: three panel genes, five tumors)
#   (B) the upload checks the app reports (genes, panel coverage per layer, basis)
#   (C) the downloadable score table (first rows)
#   (D) patient report for one tumor: layer gauge and cascade tree (app plots)
#   (E) cohort explorer: archetype mix and layer scores of every tumor (app plots)
# Panels D and E are the app's own ggplot output, rendered at screen size and placed
# as images, as a screenshot would be. Panels A to C are drawn here as editable text.
#
# Input : analysis/data/paper_cohorts_nov2/expression/Rose_BLCA_GSE176307/
#         GSE176307_BACI_log_trans_normalized_RNAseq.csv.gz; app/app.R, app/score_cohort.R,
#         app/references/ICI_panel_v1.rds
# Output: results/figures/composite/FigS11_app_io.{png,svg} (local only, not in the repo)
# Run   : from the repository root, Rscript analysis/make_fig_s11_app_io.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(png) })
FONT <- "Helvetica"; PT <- 1 / .pt
B9 <- 8 * PT; B8 <- 7.5 * PT

# ---- run the app's own code ---------------------------------------------------
appenv <- new.env()
local({ owd <- setwd("app"); on.exit(setwd(owd)); suppressMessages(sys.source("app.R", envir = appenv)) })
src <- "analysis/data/paper_cohorts_nov2/expression/Rose_BLCA_GSE176307/GSE176307_BACI_log_trans_normalized_RNAseq.csv.gz"
x <- read.csv(gzfile(src), row.names = 1, check.names = FALSE)        # tumors x genes as deposited
up <- tempfile(fileext = ".csv")
write.csv(data.frame(gene = colnames(x), t(x), check.names = FALSE), up, row.names = FALSE)   # gene x tumor, as uploaded
out <- with(appenv, {
  a  <- readRDS("app/references/ICI_panel_v1.rds")
  df <- read_expr_file(up, basename(up))                                # the app's reader
  r  <- score_uploaded(as.matrix(df), a); sc <- r$scores
  pt <- sc[which(sc$archetype == "blocked")[1], ]; sid <- pt$sample
  gd <- r$gene
  rows <- do.call(rbind, lapply(SM_ORD, function(m) { g <- intersect(toupper(a$panel[[m]]), rownames(gd$dev))
    if (!length(g)) return(NULL)
    data.frame(module = m, module_ord = match(m, SM_ORD), gene = g, dev = as.numeric(gd$dev[g, sid]),
               on = as.integer(gd$on[g, sid]), stringsAsFactors = FALSE) }))
  rows$layer <- unname(SM_LAYER[rows$module]); rows$sign <- unname(SM_SIGN[rows$module])
  rows$lane <- unname(LANE_LAB[rows$module]); rows$module_name <- unname(SM_LAB[rows$module])
  list(df = df, r = r, sc = sc, sid = sid, a = a,
       gauge = build_gauge(pt), tree = build_cascade_tree(rows, pt, r$submod[sid, ]),
       bar = build_archetype_bar(sc), vio = build_layer_violin(sc))
})
r <- out$r; sc <- out$sc
cat(sprintf("upload: %d genes x %d tumors; coverage %d/%d; basis: %s; example tumor %s\n",
            nrow(out$df), ncol(out$df), r$coverage, r$n_panel, r$basis_label, out$sid))

# ---- helpers: a text table drawn as ggplot text (editable in the SVG) -----------
title_of <- function(letter, txt) ggplot() + theme_void() + xlim(0, 1) + ylim(0, 1) +   # one text object per title
  annotate("text", 0, 0.5, label = paste0(letter, "   ", txt), hjust = 0, fontface = 2, size = 9.5 * PT, family = FONT)
text_table <- function(M, hjust, header = TRUE, bold_rows = integer(0), widths = NULL, size = B8) {
  nr <- nrow(M); nc <- ncol(M)
  if (is.null(widths)) widths <- rep(1, nc)
  xs <- c(0, cumsum(widths))[seq_len(nc)] / sum(widths)
  d <- expand.grid(i = seq_len(nr), j = seq_len(nc))
  d$lab <- M[cbind(d$i, d$j)]; d$y <- nr - d$i + 1
  d$x <- xs[d$j] + ifelse(hjust[d$j] == 1, widths[d$j] / sum(widths) * 0.86, 0)
  d$hj <- hjust[d$j]; d$face <- ifelse((header & d$i == 1) | d$i %in% bold_rows, 2, 1)
  p <- ggplot(d) + geom_text(aes(x, y, label = lab, hjust = hj, fontface = face), size = size, family = FONT) +
    scale_x_continuous(limits = c(-0.01, 1.01), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.4, nr + 0.6), expand = c(0, 0)) + theme_void()
  if (header) p <- p + annotate("segment", x = 0, xend = 1, y = nr - 0.5, yend = nr - 0.5, linewidth = 0.3)
  p
}
f2 <- function(v) sub("^-", "−", sprintf("%.2f", v))

# data-to-viz: not a chart. Panels A to C are tables (few exact values to read, so a table is
#   the right form); panels D and E reproduce the app's own plots unchanged, so their chart
#   types are the app's (lollipop gauge, cascade tree, barplot, violin + points).

# ---- a. uploaded table ----------------------------------------------------------
show_g <- c("CXCL9", "TGFB1", "GZMB"); show_t <- colnames(out$df)[1:5]
A <- rbind(c("gene", show_t, "…"),
           cbind(show_g, matrix(f2(as.matrix(out$df[show_g, show_t])), 3), "…"),
           c("⋮", rep("⋮", 5), ""))
pa <- text_table(A, c(0, rep(1, 6)), widths = c(1.1, rep(1, 5), 0.4))
pa_note <- ggplot() + theme_void() + xlim(0, 1) + ylim(0, 1) +
  annotate("text", 0, 0.5, hjust = 0, size = B8, family = FONT,
           label = sprintf("%s genes × %d tumors, one column per tumor (CSV)",
                           format(nrow(out$df), big.mark = ","), ncol(out$df)))

# ---- b. upload checks -------------------------------------------------------------
lc <- r$layer_cov
Bt <- rbind(c("check", "result"),
  c("genes uploaded", sprintf("%s (at least 10,000 needed)", format(r$background, big.mark = ","))),
  c("panel coverage", sprintf("%d / %d genes", r$coverage, r$n_panel)),
  c("  Sensory", sprintf("%d / %d", lc["have", "Sensory"], lc["total", "Sensory"])),
  c("  Integration", sprintf("%d / %d", lc["have", "Integration"], lc["total", "Integration"])),
  c("  Execution", sprintf("%d / %d", lc["have", "Execution"], lc["total", "Execution"])),
  c("identifiers mapped", sprintf("%d", r$mapped)),
  c("comparison set", sub("^compared within this upload of ", "this upload, ", r$basis_label)))
pb <- text_table(Bt, c(0, 0), widths = c(0.8, 1.6))

# ---- c. score table (first rows of the download) ---------------------------------
k <- 6; s <- sc[seq_len(k), ]
Ct <- rbind(c("tumor", "Sensory raw", "Integration raw", "Execution raw", "Sensory z", "Integration z", "Execution z", "lowest layer", "archetype"),
  cbind(s$sample, sprintf("%.3f", s$Sensory_raw), sub("^-", "−", sprintf("%.3f", s$Integration_raw)),
        sub("^-", "−", sprintf("%.3f", s$Execution_raw)), f2(s$Sensory), f2(s$Integration), f2(s$Execution),
        s$floor_layer, s$archetype),
  c("⋮", rep("", 8)))
pc <- text_table(Ct, c(0, rep(1, 6), 0, 0), widths = c(0.95, 1.2, 1.4, 1.35, 1.1, 1.25, 1.2, 1.25, 1.75), size = 7 * PT)
pc_note <- ggplot() + theme_void() + xlim(0, 1) + ylim(0, 1) +
  annotate("text", 0, 0.5, hjust = 0, size = B8, family = FONT,
           label = sprintf("one row per tumor (%d rows), downloadable as CSV, TSV or Excel", nrow(sc)))

# ---- d, e. the app's own plots, rendered at screen size and placed as images -------
shot <- function(p, w_in, h_in) { f <- tempfile(fileext = ".png")
  ggsave(f, p, width = w_in, height = h_in, dpi = 600, bg = "white"); wrap_elements(full = grid::rasterGrob(readPNG(f), interpolate = TRUE)) }
pd1 <- shot(out$gauge, 5.6, 3.3); pd2 <- shot(out$tree, 8.6, 5.0)
pe1 <- shot(out$bar, 5.2, 3.0);   pe2 <- shot(out$vio, 5.6, 3.6)
sub_lab <- function(txt) ggplot() + theme_void() + xlim(0, 1) + ylim(0, 1) +
  annotate("text", 0, 0.5, label = txt, hjust = 0, size = B9, family = FONT)

# ---- layout ------------------------------------------------------------------------
top <- (title_of("A", "Input: the uploaded expression table") / pa / pa_note + plot_layout(heights = c(0.5, 2.4, 0.5))) |
       (title_of("B", "Upload checks reported by the app") / pb + plot_layout(heights = c(0.5, 2.9)))
top <- top + plot_layout(widths = c(1.05, 1))
mid <- title_of("C", "Output: score table") / pc / pc_note + plot_layout(heights = c(0.5, 2.7, 0.45))
row_d <- title_of("D", sprintf("Patient report for one tumor (%s, called blocked)", out$sid)) /
  ((sub_lab("layer scores") / pd1 + plot_layout(heights = c(0.15, 2))) |
   (sub_lab("cascade tree: genes to sub-modules to layers") / pd2 + plot_layout(heights = c(0.15, 2)))) +
  plot_layout(heights = c(0.3, 2.6))
row_e <- title_of("E", sprintf("Cohort explorer for all %d tumors", nrow(sc))) /
  ((sub_lab("archetype mix") / pe1 + plot_layout(heights = c(0.15, 2))) |
   (sub_lab("layer scores of every tumor") / pe2 + plot_layout(heights = c(0.15, 2)))) +
  plot_layout(heights = c(0.3, 2.6))
fig <- top / mid / row_d / row_e + plot_layout(heights = c(1.0, 0.95, 1.55, 1.45)) &
  theme(plot.margin = margin(1, 1.5, 1, 1.5, "mm"))

source("analysis/ici_theme.R", chdir = TRUE)
save_fig(fig, "FigS11_app_io", width_mm = 174, height_mm = 225, dir = "results/figures/composite")
cat("done\n")
