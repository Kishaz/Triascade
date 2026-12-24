# =====================================================================
# ICI scoring functions: cohort-median, locked-reference and single-sample
# =====================================================================
# The cohort-median ICI layer scores binarize each gene at the cohort
# median (gene = 1 if expr >= median across the cohort), so a single
# patient cannot be scored without a cohort around them.
#
# This module freezes a per-gene reference distribution from a locked
# reference set and scores any new sample, one patient at a time, against
# that frozen reference. It also implements the cohort-median scoring so
# the two can be compared, and two reference-free single-sample scorers
# (signed singscore and within-sample panel-z).
#
# Usage: source("ici_locked_reference.R"); PANEL <- load_panel(csv).
# Defines functions only; reads the panel CSV and writes nothing.
#
# Scoring rule (cohort-median):
#   Sensory     = sum of its 21 genes coded 1
#   Integration = (21 positive coded 1) - (20 negative coded 1)
#   Execution   = (19 positive coded 1) - (19 negative coded 1)
#   Composite   = mean of the three layer scores, each z-scored
#   IFNG and TGFB1 sit in two layers and count in both (98 distinct genes)
#
# Expression matrices are genes (rows) x samples (columns), as in the
# pipeline's score_ici(). A gene absent from a matrix is dropped from
# that layer's counts, exactly as in the cohort-median code.
# =====================================================================

suppressPackageStartupMessages({ library(data.table) })

# ---- panel ----------------------------------------------------------
load_panel <- function(csv = "ICI_98gene_panel.csv") {
  p <- fread(csv, data.table = FALSE)
  comp <- function(layer, dir) p$gene[p$layer == layer & p$direction == dir]
  PANEL <- list(
    SENSORY = p$gene[p$layer == "Sensory"],
    INTPOS  = comp("Integration_positive", "promotes"),
    INTNEG  = comp("Integration_negative", "suppresses"),
    EXECPOS = comp("Execution_positive",   "promotes"),
    EXECNEG = comp("Execution_negative",   "suppresses"))
  stopifnot(identical(unname(lengths(PANEL)), c(21L, 21L, 20L, 19L, 19L)),
            length(unique(unlist(PANEL))) == 98L)
  PANEL
}

# ---- layer scores from a binary gene x sample matrix ----------------
.layer_scores <- function(binlist) {
  # binlist: named list of binary matrices for SENSORY/INTPOS/.../EXECNEG
  csum <- function(b) if (is.null(b) || !nrow(b)) rep(0, 0) else colSums(b, na.rm = TRUE)
  S  <- csum(binlist$SENSORY)
  I  <- csum(binlist$INTPOS) - csum(binlist$INTNEG)
  E  <- csum(binlist$EXECPOS) - csum(binlist$EXECNEG)
  data.frame(sample = names(S), Sensory = as.numeric(S),
             Integration = as.numeric(I), Execution = as.numeric(E),
             row.names = NULL, stringsAsFactors = FALSE)
}

# =====================================================================
# 1. Cohort-median scoring (reproduces score_ici)
# =====================================================================
score_cohort_median <- function(expr, PANEL) {
  binset <- function(gs) {
    g <- intersect(gs, rownames(expr))
    if (!length(g)) return(NULL)
    t(apply(expr[g, , drop = FALSE], 1,
            function(v) as.integer(v >= median(v, na.rm = TRUE))))
  }
  bl <- lapply(PANEL, binset)
  for (k in names(bl)) if (!is.null(bl[[k]])) colnames(bl[[k]]) <- colnames(expr)
  sc <- .layer_scores(bl)
  z <- function(x) { s <- sd(x, na.rm = TRUE); if (is.na(s) || s == 0) x * 0 else (x - mean(x, na.rm = TRUE)) / s }
  sc$Composite <- rowMeans(cbind(z(sc$Sensory), z(sc$Integration), z(sc$Execution)))
  sc$scoring <- "cohort_median"
  sc
}

# =====================================================================
# 2. LOCKED reference: freeze per-gene thresholds + layer z-score stats
# =====================================================================
fit_locked_reference <- function(expr_ref, PANEL, label = "reference") {
  genes <- intersect(unique(unlist(PANEL)), rownames(expr_ref))
  # store the sorted reference values (for quantile mapping) and median
  ref_sorted <- lapply(genes, function(g) sort(as.numeric(expr_ref[g, ]), na.last = NA))
  names(ref_sorted) <- genes
  ref_median <- vapply(ref_sorted, function(v) median(v), numeric(1))
  # per-sample-standardized per-gene median (for the affine-robust selfnorm mode):
  # z-score each reference sample ACROSS the panel genes, then take each gene's median
  M <- as.matrix(expr_ref[genes, , drop = FALSE])
  Z <- apply(M, 2, function(col) { s <- sd(col, na.rm = TRUE)
             if (is.na(s) || s == 0) col * 0 else (col - mean(col, na.rm = TRUE)) / s })
  std_median <- apply(Z, 1, median, na.rm = TRUE); names(std_median) <- genes
  # freeze the layer-score mean/sd on the reference (for Composite z-scoring)
  ref_scores <- score_cohort_median(expr_ref, PANEL)   # ref is its own cohort
  zstats <- lapply(c("Sensory", "Integration", "Execution"),
                   function(L) c(mean = mean(ref_scores[[L]]), sd = sd(ref_scores[[L]])))
  names(zstats) <- c("Sensory", "Integration", "Execution")
  structure(list(label = label, genes = genes, ref_sorted = ref_sorted,
                 ref_median = ref_median, std_median = std_median,
                 zstats = zstats, PANEL = PANEL),
            class = "ici_locked_ref")
}

# quantile of x within a sorted reference vector (fraction of ref <= x)
.ref_quantile <- function(x, sorted_ref) {
  if (is.na(x)) return(NA_real_)
  (findInterval(x, sorted_ref) ) / length(sorted_ref)
}

# Score any sample(s) against a locked reference. Works on one column
# (single patient) or a matrix. mode:
#   "quantile" (default): code 1 if the value's quantile in the frozen reference
#                         is >= 0.5  (rank-aligned; same expression platform)
#   "direct"            : code 1 if value >= frozen reference median
#                         (same platform AND same normalization only)
#   "selfnorm"          : z-score the sample ACROSS the panel genes, then code 1
#                         if that standardized value >= the frozen standardized
#                         reference median. Removes per-sample affine (platform)
#                         shifts, so it is the most portable single-patient mode.
score_locked <- function(expr_new, ref, mode = c("quantile", "direct", "selfnorm")) {
  mode <- match.arg(mode)
  if (is.null(dim(expr_new))) expr_new <- matrix(expr_new, ncol = 1,
      dimnames = list(names(expr_new), "patient"))
  PANEL <- ref$PANEL
  # for selfnorm: standardize each new sample across the panel genes present
  if (mode == "selfnorm") {
    gp <- intersect(ref$genes, rownames(expr_new))
    sub <- as.matrix(expr_new[gp, , drop = FALSE])
    expr_new[gp, ] <- apply(sub, 2, function(col) { s <- sd(col, na.rm = TRUE)
                        if (is.na(s) || s == 0) col * 0 else (col - mean(col, na.rm = TRUE)) / s })
  }
  call_gene <- function(g, vals) {
    if (!(g %in% ref$genes)) return(rep(NA_integer_, length(vals)))
    if (mode == "direct")   return(as.integer(vals >= ref$ref_median[[g]]))
    if (mode == "selfnorm") return(as.integer(vals >= ref$std_median[[g]]))
    as.integer(vapply(vals, .ref_quantile, numeric(1), sorted_ref = ref$ref_sorted[[g]]) >= 0.5)
  }
  binset <- function(gs) {
    g <- intersect(gs, rownames(expr_new))
    g <- intersect(g, ref$genes)
    if (!length(g)) return(NULL)
    ns <- ncol(expr_new)
    res <- vapply(g, function(gi) call_gene(gi, as.numeric(expr_new[gi, ])), numeric(ns))
    b <- if (ns == 1) matrix(res, nrow = length(g), ncol = 1) else t(res)   # genes x samples
    rownames(b) <- g; colnames(b) <- colnames(expr_new); b
  }
  bl <- lapply(PANEL, binset)
  sc <- .layer_scores(bl)
  zf <- function(x, L) { m <- ref$zstats[[L]]["mean"]; s <- ref$zstats[[L]]["sd"]
                         if (is.na(s) || s == 0) x * 0 else (x - m) / s }
  sc$Composite <- rowMeans(cbind(zf(sc$Sensory, "Sensory"),
                                 zf(sc$Integration, "Integration"),
                                 zf(sc$Execution, "Execution")))
  sc$scoring <- paste0("locked_", mode)
  sc
}

# =====================================================================
# 3. Concordance between two score tables on the SAME samples
# =====================================================================
concordance <- function(sc_a, sc_b) {
  m <- merge(sc_a, sc_b, by = "sample", suffixes = c("_a", "_b"))
  layers <- c("Sensory", "Integration", "Execution", "Composite")
  out <- lapply(layers, function(L) {
    a <- m[[paste0(L, "_a")]]; b <- m[[paste0(L, "_b")]]
    hi_a <- a >= median(a); hi_b <- b >= median(b)   # median split per scoring
    data.frame(layer = L,
               pearson = cor(a, b, use = "complete.obs"),
               spearman = cor(a, b, method = "spearman", use = "complete.obs"),
               hi_lo_agreement = mean(hi_a == hi_b))
  })
  do.call(rbind, out)
}

# 3-bit archetype (S/I/E high-low) agreement between two scorings
archetype_agreement <- function(sc_a, sc_b) {
  m <- merge(sc_a, sc_b, by = "sample", suffixes = c("_a", "_b"))
  code <- function(df, s) paste0(
    ifelse(df[[paste0("Sensory", s)]]     >= median(df[[paste0("Sensory", s)]]),     "S+", "S-"),
    ifelse(df[[paste0("Integration", s)]] >= median(df[[paste0("Integration", s)]]), "I+", "I-"),
    ifelse(df[[paste0("Execution", s)]]   >= median(df[[paste0("Execution", s)]]),   "E+", "E-"))
  mean(code(m, "_a") == code(m, "_b"))
}

# =====================================================================
# 4. Reference-free single-sample scorers
#    Each patient's score depends only on that patient's own expression
#    vector, with no cohort, reference or refitting.
# =====================================================================

# ---- 4a. signed singscore (Foroutan et al. 2018) --------------------
# Ranks the patient's panel genes against their OWN full transcriptome.
# An up-set scores high when its genes sit at high ranks; a down-set
# scores high when its genes sit at low ranks. Layers:
#   Sensory     = up(21 'promotes')                       range [-0.5, 0.5]
#   Integration = up(INTPOS 21) + down(INTNEG 20)         range [-1,   1  ]
#   Execution   = up(EXECPOS 19) + down(EXECNEG 19)       range [-1,   1  ]
# Invariant to any monotone transform of expression (ranks unchanged), so
# log/linear/TPM/FPKM do not move the score. It is NOT invariant to platform: the
# measured gene universe and quantification pipeline shift score LEVELS between
# datasets, so levels are compared only within tumors profiled the same way
# (score_cohort.R).
score_singscore <- function(expr, PANEL) {
  expr <- as.matrix(expr); storage.mode(expr) <- "numeric"
  rownames(expr) <- toupper(rownames(expr))
  expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
  R <- apply(expr, 2, function(v) rank(v, ties.method = "average", na.last = "keep"))
  if (is.null(dim(R))) R <- matrix(R, ncol = ncol(expr), dimnames = dimnames(expr))
  nValid <- colSums(!is.na(R))                       # background size per sample
  up_component <- function(genes) {                  # centered up-score in [-0.5, 0.5]
    g <- intersect(toupper(genes), rownames(R)); n <- length(g)
    if (n == 0) return(rep(NA_real_, ncol(R)))
    mu <- colMeans(R[g, , drop = FALSE], na.rm = TRUE)
    lo <- (n + 1) / 2; hi <- nValid - (n - 1) / 2    # theoretical min/max mean rank
    (mu - lo) / (hi - lo) - 0.5
  }
  down_component <- function(genes) -up_component(genes)  # high when lowly ranked
  S <- up_component(PANEL$SENSORY)
  I <- up_component(PANEL$INTPOS)  + down_component(PANEL$INTNEG)
  E <- up_component(PANEL$EXECPOS) + down_component(PANEL$EXECNEG)
  data.frame(sample = colnames(expr), Sensory = as.numeric(S),
             Integration = as.numeric(I), Execution = as.numeric(E),
             row.names = NULL, stringsAsFactors = FALSE)
}

# ---- 4b. within-sample panel-z contrast (continuous) ----------------
# Standardize each sample ACROSS the panel genes it carries, then take the
# signed mean-z contrast per layer. Cohort-independent and single-sample
# (depends only on the panel genes within that one sample); continuous, so
# it isolates the gain from dropping the per-gene binarization. NOT rank
# based, so unlike singscore it is affected by log-vs-linear scaling.
score_panelz <- function(expr, PANEL) {
  expr <- as.matrix(expr); storage.mode(expr) <- "numeric"
  rownames(expr) <- toupper(rownames(expr))
  expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
  pg <- intersect(toupper(unique(unlist(PANEL))), rownames(expr))
  M <- expr[pg, , drop = FALSE]
  Zc <- apply(M, 2, function(col) { s <- sd(col, na.rm = TRUE)
              if (is.na(s) || s == 0) col * 0 else (col - mean(col, na.rm = TRUE)) / s })
  rownames(Zc) <- rownames(M); colnames(Zc) <- colnames(M)
  mz <- function(gs) { g <- intersect(toupper(gs), rownames(Zc))
                       if (!length(g)) return(rep(0, ncol(Zc)))
                       colMeans(Zc[g, , drop = FALSE], na.rm = TRUE) }
  S <- mz(PANEL$SENSORY)
  I <- mz(PANEL$INTPOS)  - mz(PANEL$INTNEG)
  E <- mz(PANEL$EXECPOS) - mz(PANEL$EXECNEG)
  data.frame(sample = colnames(expr), Sensory = as.numeric(S),
             Integration = as.numeric(I), Execution = as.numeric(E),
             row.names = NULL, stringsAsFactors = FALSE)
}
