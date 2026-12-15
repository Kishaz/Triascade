# Triascade scoring module.
#
# 1. SCORE (reference-free). Each tumor's 98 panel genes are ranked within that tumor's
#    own transcriptome (signed singscore, Foroutan et al. 2018). A tumor's raw layer
#    scores never depend on any other sample.
#
# 2. COMPARE (platform-matched). Archetypes, gauges, sub-module and gene read-outs are
#    standardized scores, so they need a comparison population. Score LEVELS shift
#    between platforms and pipelines, so a fixed pan-cohort scale cannot calibrate
#    archetypes (analysis/run_comparison_population_check.R). The comparison
#    population is always tumors profiled the same way:
#      (a) a matched reference set supplied with the upload (>= MIN_COMPARE_N tumors from
#          the same platform and pipeline), which also allows single-patient calls; or
#      (b) the upload itself, when it holds >= MIN_COMPARE_N tumors (the within-cohort
#          definition used in the study).
#    Otherwise only the raw layer scores are reported and no archetype is called.
#
# MIN_COMPARE_N = 30 is the smallest upload size at which at most 10% of archetype calls
# differ from the call made in the full cohort, estimated by random subsampling of public
# cohorts (analysis/run_comparison_population_check.R).

MIN_BACKGROUND <- 10000   # singscore needs a whole-transcriptome background to rank against
MIN_COMPARE_N  <- 30      # smallest comparison population for standardized read-outs
ARCH_CUT       <- -0.5    # a layer below -0.5 SD of the comparison population is "low"
LAYERS <- c("Sensory","Integration","Execution")

# genes x samples -> numeric, upper-cased, first occurrence kept (as score_singscore does)
ss_prep <- function(E){
  E <- as.matrix(E); storage.mode(E) <- "numeric"
  rownames(E) <- toupper(rownames(E)); E[!duplicated(rownames(E)), , drop = FALSE]
}
ss_ranks <- function(E){
  R <- apply(E, 2, function(v) rank(v, ties.method = "average", na.last = "keep"))
  if (is.null(dim(R))) R <- matrix(R, ncol = ncol(E), dimnames = dimnames(E))
  list(R = R, n = colSums(!is.na(R)))
}
# centered up-score of a gene set in [-0.5, 0.5] (identical formula to score_singscore)
ss_up <- function(rk, genes){
  g <- intersect(toupper(genes), rownames(rk$R)); k <- length(g)
  if (!k) return(rep(NA_real_, ncol(rk$R)))
  mu <- colMeans(rk$R[g, , drop = FALSE], na.rm = TRUE)
  lo <- (k + 1) / 2; hi <- rk$n - (k - 1) / 2
  (mu - lo) / (hi - lo) - 0.5
}
# per-sample sub-module activity = centered up-score of each signed sub-module
submod_scores <- function(E, PANEL){
  rk <- ss_ranks(ss_prep(E))
  SM <- sapply(names(PANEL), function(nm) ss_up(rk, PANEL[[nm]]))
  if (is.null(dim(SM))) SM <- matrix(SM, nrow = 1, dimnames = list(NULL, names(PANEL)))
  rownames(SM) <- colnames(rk$R); SM
}
# per-gene position in the tumor's own transcriptome, centered: 0 = middle rank,
# +0.5 = highest-expressed gene, -0.5 = lowest. genes x samples.
gene_position <- function(E, genes){
  rk <- ss_ranks(ss_prep(E)); g <- intersect(toupper(genes), rownames(rk$R))
  sweep(rk$R[g, , drop = FALSE] - 1, 2, pmax(rk$n - 1, 1), "/") - 0.5
}
sdz <- function(s){ s[is.na(s) | s == 0] <- 1; s }
# standardize columns of X (samples x features) against columns of B (samples x features)
zcols <- function(X, B) sweep(sweep(X, 2, colMeans(B, na.rm = TRUE), "-"), 2, sdz(apply(B, 2, sd, na.rm = TRUE)), "/")
# standardize rows of X (features x samples) against rows of B (features x samples)
zrows <- function(X, B){ B <- B[rownames(X), , drop = FALSE]
  sweep(sweep(X, 1, rowMeans(B, na.rm = TRUE), "-"), 1, sdz(apply(B, 1, sd, na.rm = TRUE)), "/") }

# Map identifiers onto panel symbols and drop duplicate rows. Never chooses rows using
# other samples, so a tumor's score cannot depend on what is uploaded with it.
harmonize <- function(E, assets){
  PG <- assets$panel_genes; amap <- assets$alias_map
  E <- as.matrix(E); storage.mode(E) <- "numeric"
  rn <- toupper(rownames(E))
  cov_direct <- length(intersect(PG, rn))
  ens <- grepl("^ENSG[0-9]+\\.[0-9]+$", rn); rn[ens] <- sub("\\.[0-9]+$", "", rn[ens])  # strip Ensembl version
  hit <- rep(FALSE, length(rn))
  if (!is.null(amap)) {   # alias/Ensembl -> symbol, ONLY to recover a panel gene absent by its own symbol
    tgt <- unname(amap[rn]); hit <- !(rn %in% PG) & !is.na(tgt) & !(tgt %in% rn)
    rn[hit] <- tgt[hit] }
  rownames(E) <- rn
  if (any(duplicated(rn))) { o <- order(hit, seq_along(rn)); E <- E[o, , drop = FALSE]
                             E <- E[!duplicated(rownames(E)), , drop = FALSE] }
  cov_n <- length(intersect(PG, rownames(E)))
  list(E = E, coverage = cov_n, mapped = max(0, cov_n - cov_direct))
}

# Score an uploaded expression matrix (genes x samples). `ref` is an optional matched
# reference set (genes x samples) from the same platform and pipeline.
# Returns raw layer scores for every tumor and, when a comparison population exists,
# standardized layer / sub-module / gene read-outs and the archetype.
score_uploaded <- function(E, assets, ref = NULL){
  PANEL <- assets$panel; PG <- assets$panel_genes
  h <- harmonize(E, assets); E <- h$E
  background <- min(colSums(!is.na(E)))
  raw <- score_singscore(E, PANEL)                              # own transcriptome only

  # ---- choose the comparison population ------------------------------------------
  basis <- "none"; basis_n <- 0L; overlap <- NA_real_; R <- NULL
  if (!is.null(ref)) {
    R <- harmonize(ref, assets)$E
    if (ncol(R) >= MIN_COMPARE_N) { basis <- "reference"; basis_n <- ncol(R) }
  } else if (ncol(E) >= MIN_COMPARE_N) { basis <- "upload"; basis_n <- ncol(E) }

  Z <- data.frame(sample = as.character(raw$sample), stringsAsFactors = FALSE)
  for (L in LAYERS) Z[[paste0(L, "_raw")]] <- raw[[L]]
  submod <- NULL; gene <- NULL

  if (basis != "none") {
    if (basis == "reference") {
      # score upload and reference on their SHARED genes, so both rank against the same
      # background (the reported raw scores above stay on the upload's own genes)
      common <- intersect(rownames(E), rownames(R))
      overlap <- length(common) / max(nrow(E), nrow(R))
      Eu <- E[common, , drop = FALSE]; Bu <- R[common, , drop = FALSE]
    } else { Eu <- E; Bu <- E }
    Lx <- as.matrix(score_singscore(Eu, PANEL)[, LAYERS]); Lb <- as.matrix(score_singscore(Bu, PANEL)[, LAYERS])
    mat <- zcols(Lx, Lb)
    for (L in LAYERS) Z[[L]] <- mat[, L]
    wmin <- LAYERS[max.col(-mat, ties.method = "first")]; mz <- apply(mat, 1, min)
    Z$floor_layer <- ifelse(mz >= ARCH_CUT, "none", wmin)
    Z$archetype   <- ifelse(mz >= ARCH_CUT, "intact",
                       ifelse(wmin == "Sensory", "cold", ifelse(wmin == "Integration", "blocked", "execution-impaired")))
    SMx <- submod_scores(Eu, PANEL); SMb <- submod_scores(Bu, PANEL)
    submod <- zcols(SMx, SMb); rownames(submod) <- Z$sample
    gene <- tryCatch({
      Px <- gene_position(Eu, PG); Pb <- gene_position(Bu, rownames(Px))
      dev <- zrows(Px, Pb)
      list(dev = dev, on = (dev >= 0) * 1L, genes = rownames(Px))
    }, error = function(e) NULL)
  } else {
    for (L in LAYERS) Z[[L]] <- NA_real_
    Z$floor_layer <- NA_character_; Z$archetype <- NA_character_
  }

  basis_label <- switch(basis,
    reference = sprintf("compared with a matched reference set of %d tumors", basis_n),
    upload    = sprintf("compared within this upload of %d tumors", basis_n),
    none      = "no comparison population: archetype not called")
  basis_note <- if (basis != "none") NULL else if (!is.null(ref))
    sprintf("The matched reference set has %d tumors. At least %d tumors profiled with the same platform and pipeline are needed to call archetypes.", ncol(R), MIN_COMPARE_N)
  else sprintf("This upload has %d tumor%s. Archetypes and standardized read-outs need at least %d tumors profiled with the same platform and pipeline, either in the upload or as a matched reference set. Raw singscore layer scores are reported below.",
               ncol(E), if (ncol(E) == 1) "" else "s", MIN_COMPARE_N)

  lg <- list(Sensory = unique(toupper(PANEL$SENSORY)),          # per-layer coverage (QC strip)
             Integration = unique(toupper(c(PANEL$INTPOS, PANEL$INTNEG))),
             Execution = unique(toupper(c(PANEL$EXECPOS, PANEL$EXECNEG))))
  layer_cov <- sapply(lg, function(g) c(have = length(intersect(g, rownames(E))), total = length(g)))
  list(scores = Z, coverage = h$coverage, n_panel = length(PG), n_samples = ncol(E),
       logged = FALSE, mapped = h$mapped, submod = submod, gene = gene,
       basis = basis, basis_n = basis_n, basis_label = basis_label, basis_note = basis_note,
       ref_overlap = overlap, layer_cov = layer_cov, background = background,
       background_ok = background >= MIN_BACKGROUND)
}
