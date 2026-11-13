# =====================================================================
# TetonFlow :: R/02_analysis.R
#
# Normalisation, dimension reduction, graph clustering and embedding.
# Pure functions: nothing here knows about Shiny, so every routine is
# callable from a script, from the test suite and from the figure
# generator as well as from the two tabs that drive it.
#
# WHY THE NORMALISATION IS NOT scRNA-seq's
# ----------------------------------------
# A Teton cytoprofiling run does not measure one library per cell. Each
# target belongs to a hybridisation batch (.B01, .P01, .CP01), and the
# detection efficiency of a batch varies from cell to cell with how well
# that round of probes went in on that cell. Dividing a cell's counts by
# its GRAND total -- the scRNA-seq reflex -- mixes the batches together
# and lets a poorly hybridised RNA round depress the protein readout of
# the same cell. So the per-cell size factor is computed WITHIN each
# batch, against the batch's own median.
#
# That handles the cell. It does not handle the well: two wells imaged
# at different points in a run differ in a way that is common to all
# their cells, and a per-cell factor cannot see it (it is divided out
# identically everywhere). The second stage is therefore a well-level
# median-of-ratios factor, computed on per-well pseudobulk exactly as
# DESeq2 computes it on samples -- robust to the minority of targets
# that genuinely change between wells, which is the whole point of using
# the median of the ratios rather than their mean.
#
# WHAT IS DELIBERATELY NOT DONE
# -----------------------------
# No cross-well "integration" is applied by default. Well IS the
# experimental unit in this design (a condition occupies a well), so
# regressing it out removes the signal along with the batch. Harmony is
# offered on the clustering tab as an explicit, off-by-default choice
# for the case where the same condition is replicated across wells and
# the user wants the embedding to stop separating replicates.
# =====================================================================

CD_ASSAY_LABELS <- c(rna = "RNA", protein = "Protein",
                     phospho = "Phospho", cellpaint = "Cell painting")

CD_NORM_METHODS <- c(
  "Batch total, then well median-of-ratios" = "batch_mor",
  "Batch total only"                        = "batch",
  "CLR within each cell"                    = "clr",
  "SCTransform (Pearson residuals)"         = "sct",
  "Log1p of raw counts"                     = "none")

# Method notes shown next to the chooser, so the user is picking on
# substance rather than on the name.
CD_NORM_NOTES <- c(
  batch_mor = paste("Per-cell size factor within each hybridisation batch,",
                    "then a per-well median-of-ratios factor on pseudobulk.",
                    "The default: corrects cell-level hybridisation",
                    "efficiency and well-level loading separately."),
  batch     = paste("Per-cell size factor within each batch only. Use when",
                    "wells are technical replicates of one another and a",
                    "well-level factor would be fitting noise."),
  clr       = paste("Centred log-ratio across the targets of a cell.",
                    "Compositional; the convention for antibody panels,",
                    "where total protein per cell is not interpretable."),
  sct       = paste("Variance-stabilising regression, returning Pearson",
                    "residuals. Needs enough targets to regularise over;",
                    "falls back to the batch-total method if it cannot fit."),
  none      = paste("log1p of the raw counts, with no size factor at all.",
                    "For diagnosis -- it leaves depth in the data, which",
                    "shows up as a depth gradient across the embedding."))

# Every value from 0.1 to 1.0, then 1.2 to 2.0 in steps of 0.2: the old
# eight values (0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 1.4, 2.0) skipped the odd
# tenths, so 0.3, 0.5, 0.7 and 0.9 could not be chosen. Each value is one
# community detection on the same graph, about 0.4 s on the example.
CD_DEFAULT_RESOLUTIONS <- round(c(seq(0.1, 1.0, by = 0.1), seq(1.2, 2.0, by = 0.2)), 2)
CD_DEFAULT_RESOLUTION  <- 0.5   # the value a Leiden or Louvain run uses unless told otherwise


# ---------------------------------------------------------------------
# 1. Assay inventory
# ---------------------------------------------------------------------

# Which measurement classes this run actually carries, with how many
# targets and batches each. `cellpaint` is included: its intensities
# normalise and cluster like any other channel.
#' The assays a run holds and the ones it does not, for the Data input
#' summary: list(have = "Protein (51 targets)", ..., missing = "RNA").
cd_assay_note <- function(cd) {
  a <- cd_assays(cd)
  have <- if (NROW(a)) sprintf("%s (%d target%s)", a$label, a$targets,
                               ifelse(a$targets == 1L, "", "s")) else character(0)
  list(have = have,
       missing = unname(CD_ASSAY_LABELS[setdiff(names(CD_ASSAY_LABELS), a$assay %||% character(0))]))
}

cd_assays <- function(cd, min_targets = 2L) {
  if (is.null(cd) || is.null(cd$cls)) return(data.frame())
  cls <- cd$cls
  ks  <- intersect(names(CD_ASSAY_LABELS), unique(cls$class))
  out <- lapply(ks, function(k) {
    cc <- cd_assay_cols(cd, k)
    if (length(cc) < min_targets) return(NULL)
    sub <- cls[match(cc, cls$col), , drop = FALSE]
    data.frame(assay   = k,
               label   = unname(CD_ASSAY_LABELS[[k]]),
               targets = length(cc),
               batches = length(unique(na.omit(sub$batch))),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  if (is.null(out)) data.frame() else out
}

# The columns of one assay. Whole-cell compartment only: the nuclear
# copy of a target is the same molecule counted in a sub-region, and
# including both would give it two votes in the distance metric.
cd_assay_cols <- function(cd, assay, compartment = "cell") {
  if (is.null(cd) || is.null(cd$cls)) return(character(0))
  cls <- cd$cls
  keep <- cls$class == assay
  if (!is.null(compartment)) keep <- keep & cls$compartment %in% compartment
  cc <- cls$col[keep]
  intersect(cc, names(cd$dt))
}

# Cells x targets numeric matrix of raw values for one assay.
# `cells` is a row index into cd$dt; NULL means the QC-retained set.
cd_assay_matrix <- function(cd, assay, cells = NULL, cols = NULL) {
  if (is.null(cols)) cols <- cd_assay_cols(cd, assay)
  if (!length(cols)) return(NULL)
  if (is.null(cells)) cells <- cd_cell_index(cd)
  m <- as.matrix(cd$dt[cells, cols, with = FALSE])
  storage.mode(m) <- "double"
  m[!is.finite(m)] <- 0
  colnames(m) <- cols
  m
}

# Row indices of the cells the rest of the app is working on.
cd_cell_index <- function(cd) {
  if (is.null(cd) || is.null(cd$dt)) return(integer(0))
  if (is.null(cd$keep)) seq_len(nrow(cd$dt)) else which(cd$keep)
}

# Per-cell well labels for a given cell index.
cd_cell_wells <- function(cd, cells = NULL) {
  if (is.null(cells)) cells <- cd_cell_index(cd)
  as.character(cd$dt$Well[cells])
}


# ---------------------------------------------------------------------
# 2. Size factors
# ---------------------------------------------------------------------

# Per-cell, per-batch size factor. Returns the rescaled matrix plus the
# factors themselves (cells x batches), which the Normalisation tab
# plots: a batch whose factors are bimodal across cells had a partial
# hybridisation failure, and that is worth seeing before clustering.
.cd_batch_scale <- function(m, batch) {
  b  <- ifelse(is.na(batch) | batch == "", "all", batch)
  bs <- split(seq_len(ncol(m)), b)
  sf <- matrix(1, nrow(m), length(bs), dimnames = list(NULL, names(bs)))
  for (i in seq_along(bs)) {
    cc  <- bs[[i]]
    tot <- rowSums(m[, cc, drop = FALSE])
    med <- stats::median(tot[tot > 0])
    if (!is.finite(med) || med <= 0) med <- 1
    f <- tot / med
    # A cell with no counts in this batch keeps its zeros rather than
    # becoming NaN; it is an empty measurement, not a missing one.
    f[!is.finite(f) | f <= 0] <- 1
    m[, cc] <- m[, cc, drop = FALSE] / f
    sf[, i] <- f
  }
  list(mat = m, sf = sf)
}

# Well-level median-of-ratios on per-well pseudobulk (DESeq2's estimator,
# applied with wells in the role of samples). Geometric-mean reference,
# so a target absent from any well drops out of the median instead of
# taking the factor to zero.
.cd_well_mor <- function(m, well) {
  wl <- split(seq_len(nrow(m)), well)
  pb <- t(vapply(wl, function(i) colMeans(m[i, , drop = FALSE]),
                 numeric(ncol(m))))
  lg <- log(pb)
  lg[!is.finite(lg)] <- NA_real_
  ref <- colMeans(lg, na.rm = TRUE)
  ok  <- is.finite(ref) & colSums(!is.na(lg)) == nrow(lg)
  if (!any(ok)) return(stats::setNames(rep(1, length(wl)), names(wl)))
  d  <- sweep(lg[, ok, drop = FALSE], 2, ref[ok], "-")
  sf <- exp(apply(d, 1, stats::median, na.rm = TRUE))
  sf[!is.finite(sf) | sf <= 0] <- 1
  sf / exp(mean(log(sf)))             # centred on 1 so scale is preserved
}

# Centred log-ratio within a cell, vectorised (the apply() form costs a
# closure call per cell and is minutes on a large run).
.cd_clr <- function(m) {
  l <- log1p(m)
  l[m <= 0] <- NA_real_
  g <- exp(rowMeans(l, na.rm = TRUE))
  g[!is.finite(g) | g <= 0] <- 1
  log1p(m / g)
}

# SCTransform. Small panels are the awkward case -- vst regularises
# across genes and a 40-target panel gives it little to work with -- so
# a failure is reported and handled by the caller, never silently
# swallowed.
.cd_sct <- function(m) {
  if (!requireNamespace("sctransform", quietly = TRUE))
    stop("sctransform is not installed")
  # vst regresses on log(total counts), so a cell with no counts at all
  # gives it -Inf and takes the whole fit down. Such cells are dropped
  # for the fit and returned as zero residuals -- which is what a cell
  # with nothing measured should be, not a missing value.
  cnt <- round(m)
  tot <- rowSums(cnt)
  use <- which(tot > 0)
  if (length(use) < 30L)
    stop("fewer than 30 cells carry any counts in this assay")
  umi <- Matrix::Matrix(t(cnt[use, , drop = FALSE]), sparse = TRUE)
  dimnames(umi) <- list(colnames(m), as.character(use))
  v <- sctransform::vst(umi, n_genes = NULL,
                        n_cells = min(5000L, ncol(umi)),
                        return_corrected_umi = FALSE, verbosity = 0)
  y <- t(as.matrix(v$y))
  # vst also drops targets seen in too few cells; put them back as zeros
  # so the matrix keeps the panel's shape and downstream column indexing
  # by target name stays valid.
  out <- matrix(0, nrow(m), ncol(m), dimnames = list(NULL, colnames(m)))
  out[use, colnames(y)] <- y
  attr(out, "dropped") <- setdiff(colnames(m), colnames(y))
  attr(out, "empty")   <- length(tot) - length(use)
  out
}


# ---------------------------------------------------------------------
# 3. Normalise one assay
# ---------------------------------------------------------------------

cd_norm_assay <- function(m, batch, well, method = "batch_mor") {
  note <- NULL
  cell_sf <- NULL; well_sf <- NULL

  if (method == "sct") {
    out <- tryCatch(.cd_sct(m), error = function(e) e)
    if (inherits(out, "error")) {
      note   <- paste0("SCTransform failed (", conditionMessage(out),
                       "); used the batch-total method instead")
      method <- "batch"
    } else {
      drop <- attr(out, "dropped"); nz <- attr(out, "empty") %||% 0L
      note <- paste(c(
        if (length(drop)) sprintf(
          "%d target(s) seen in too few cells for vst, kept as zero", length(drop)),
        if (nz > 0) sprintf(
          "%s cell(s) with no counts held out of the fit", cd_n(nz))),
        collapse = "; ")
      if (!nzchar(note)) note <- NULL
      return(list(mat = out, method = "sct", cell_sf = NULL,
                  well_sf = NULL, note = note))
    }
  }

  if (method == "clr")
    return(list(mat = .cd_clr(m), method = "clr", cell_sf = NULL,
                well_sf = NULL, note = note))

  if (method == "none")
    return(list(mat = log1p(m), method = "none", cell_sf = NULL,
                well_sf = NULL, note = note))

  bs <- .cd_batch_scale(m, batch)
  x  <- bs$mat
  cell_sf <- bs$sf

  if (method == "batch_mor") {
    if (length(unique(well)) < 2L) {
      note <- paste(c(note, "one well only, so no well factor was applied"),
                    collapse = "; ")
      method <- "batch"
    } else {
      well_sf <- .cd_well_mor(x, well)
      x <- x / well_sf[well]
    }
  }
  list(mat = log1p(x), method = method, cell_sf = cell_sf,
       well_sf = well_sf, note = note)
}


# ---------------------------------------------------------------------
# 4. Normalise the run
# ---------------------------------------------------------------------

# Writes cd$norm. Every assay is normalised with the same method except
# where the method is inapplicable -- CLR is the protein convention and
# is offered per assay by the tab, not forced here.
cd_normalise <- function(cd, assays = NULL, method = "batch_mor",
                         per_assay = NULL, progress = NULL) {
  stopifnot(!is.null(cd), !is.null(cd$dt))
  inv <- cd_assays(cd)
  if (!nrow(inv)) stop("this run carries no measurement targets to normalize")
  if (is.null(assays)) assays <- inv$assay
  assays <- intersect(assays, inv$assay)
  if (!length(assays)) stop("none of the requested assays exist in this run")

  cells <- cd_cell_index(cd)
  if (length(cells) < 10L) stop("fewer than 10 cells are retained")
  well  <- cd_cell_wells(cd, cells)

  res <- list()
  for (a in assays) {
    meth <- per_assay[[a]] %||% method
    cd_note(progress, sprintf("normalizing %s (%s)",
                              CD_ASSAY_LABELS[[a]] %|% a, meth))
    cc <- cd_assay_cols(cd, a)
    m  <- cd_assay_matrix(cd, a, cells = cells, cols = cc)
    bt <- cd$cls$batch[match(cc, cd$cls$col)]
    r  <- cd_norm_assay(m, bt, well, meth)
    r$targets  <- cc
    r$raw_tot  <- rowSums(m)
    r$detected <- rowSums(m > 0)
    r$assay    <- a
    res[[a]]   <- r
    if (!is.null(r$note)) cd_note(progress, paste0("  ", r$note))
  }

  cd$norm <- list(cells = cells, well = well, assays = res,
                  method = method, per_assay = per_assay,
                  at = Sys.time())
  # Any embedding built on the previous normalisation is now stale.
  cd$emb <- NULL
  stage_mark(cd, "norm", detail = sprintf(
    "%s on %s", method, paste(vapply(assays, function(a)
      CD_ASSAY_LABELS[[a]] %|% a, character(1)), collapse = " + ")))
}

cd_has_norm <- function(cd)
  !is.null(cd) && !is.null(cd$norm) && length(cd$norm$assays) > 0L

# One row per assay: targets, method, what the size factors did.
cd_norm_summary <- function(cd) {
  if (!cd_has_norm(cd)) return(NULL)
  do.call(rbind, lapply(cd$norm$assays, function(r) {
    csf <- if (is.null(r$cell_sf)) NA_real_ else
      diff(stats::quantile(as.vector(r$cell_sf), c(0.05, 0.95), na.rm = TRUE))
    data.frame(
      Assay        = CD_ASSAY_LABELS[[r$assay]] %|% r$assay,
      Targets      = length(r$targets),
      Method       = unname(names(CD_NORM_METHODS)[
                       match(r$method, CD_NORM_METHODS)]) %|% r$method,
      `Median counts per cell` = stats::median(r$raw_tot),
      `Targets detected per cell` = round(stats::median(r$detected), 1),
      `Cell factor 5-95% spread` = if (is.na(csf)) NA else round(csf, 2),
      `Well factor range` = if (is.null(r$well_sf)) NA_character_ else
        sprintf("%.2f - %.2f", min(r$well_sf), max(r$well_sf)),
      Note = r$note %|% "",
      check.names = FALSE, stringsAsFactors = FALSE)
  }))
}

# Long frame of well size factors for the diagnostic plot.
cd_norm_wellsf <- function(cd) {
  if (!cd_has_norm(cd)) return(NULL)
  out <- lapply(cd$norm$assays, function(r) {
    if (is.null(r$well_sf)) return(NULL)
    data.frame(Assay = CD_ASSAY_LABELS[[r$assay]] %|% r$assay,
               Well = names(r$well_sf), Factor = as.numeric(r$well_sf),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  if (is.null(out) || !nrow(out)) return(NULL)
  out
}

# Per-cell totals before and after, for the "did the size factor do
# anything" panel. Downsampled: this is a distribution, not a census.
cd_norm_depth <- function(cd, assay, max_cells = PLOT_MAX_CELLS) {
  r <- cd$norm$assays[[assay]]; if (is.null(r)) return(NULL)
  i <- .cd_thin(nrow(r$mat), max_cells)
  M <- r$mat[i, , drop = FALSE]
  # Both panels must be the same functional of the same quantity or the
  # comparison says nothing: log(total counts) against a sum of logged
  # values differ by orders of magnitude for arithmetic reasons alone.
  # Every method except sct returns log1p of a count-scale value, so the
  # normalised total is taken back to the count scale and logged exactly
  # as the raw total is. sct returns Pearson residuals, which have no
  # count-scale total at all -- that panel is named for what it is.
  comparable <- !identical(r$method, "sct") &&
                isTRUE(min(M, na.rm = TRUE) >= 0)
  lab <- if (comparable) "Normalized" else "Residual sum (different quantity)"
  out <- data.frame(
    Well  = cd$norm$well[i],
    Stage = rep(c("Raw", lab), each = length(i)),
    Value = c(log1p(r$raw_tot[i]),
              if (comparable) log1p(rowSums(expm1(M), na.rm = TRUE))
              else rowSums(M, na.rm = TRUE)),
    stringsAsFactors = FALSE)
  attr(out, "comparable") <- comparable
  attr(out, "stages")     <- c("Raw", lab)
  out
}

# Per-target mean against variance, before and after. The point of a
# variance-stabilising step is that the trend flattens; if it does not,
# the panel says so.
cd_norm_meanvar <- function(cd, assay) {
  r <- cd$norm$assays[[assay]]; if (is.null(r)) return(NULL)
  raw <- cd_assay_matrix(cd, assay, cells = cd$norm$cells, cols = r$targets)
  lr  <- log1p(raw)
  data.frame(
    Target = rep(cd_target_name(cd$cls)[r$targets], 2),
    Stage  = rep(c("Raw (log1p)", "Normalized"), each = length(r$targets)),
    Mean   = c(colMeans(lr), colMeans(r$mat)),
    SD     = c(matrixStats::colSds(lr), matrixStats::colSds(r$mat)),
    stringsAsFactors = FALSE)
}


# ---------------------------------------------------------------------
# 5. Feature space
# ---------------------------------------------------------------------

# Even thinning that keeps the order of the rows (so a plot's points are
# spread over the run rather than taken from its first wells).
.cd_thin <- function(n, cap) {
  if (!is.finite(cap) || n <= cap) return(seq_len(n))
  round(seq(1, n, length.out = cap))
}

# Stratified subsample by well, so a small well is not lost when a large
# run is capped for clustering.
.cd_strat <- function(well, cap, seed = 1234L) {
  n <- length(well)
  if (!is.finite(cap) || n <= cap) return(seq_len(n))
  set.seed(seed)
  sp <- split(seq_len(n), well)
  take <- pmax(1L, round(cap * lengths(sp) / n))
  sort(unlist(Map(function(i, k) if (length(i) <= k) i else sample(i, k),
                  sp, take), use.names = FALSE))
}

# The matrix PCA runs on: the selected assays' normalised values, each
# target z-scored and clipped. Clipping matters here -- a single cell
# with a 200-fold count for one target otherwise defines its own
# principal component.
cd_feature_matrix <- function(cd, assays = NULL, rows = NULL,
                              scale = TRUE, clip = 10, nfeatures = 0) {
  stopifnot(cd_has_norm(cd))
  if (is.null(assays)) assays <- names(cd$norm$assays)
  assays <- intersect(assays, names(cd$norm$assays))
  if (!length(assays)) stop("no normalized assay was selected")
  parts <- lapply(assays, function(a) {
    m <- cd$norm$assays[[a]]$mat
    if (!is.null(rows)) m <- m[rows, , drop = FALSE]
    colnames(m) <- paste0(a, ":", cd$norm$assays[[a]]$targets)
    m
  })
  X <- do.call(cbind, parts)
  sds <- matrixStats::colSds(X)
  X <- X[, is.finite(sds) & sds > 0, drop = FALSE]
  if (nfeatures > 0 && nfeatures < ncol(X)) {
    v <- matrixStats::colVars(X)
    X <- X[, order(v, decreasing = TRUE)[seq_len(nfeatures)], drop = FALSE]
  }
  if (isTRUE(scale)) {
    X <- scale(X)
    X[!is.finite(X)] <- 0
    if (is.finite(clip) && clip > 0) {
      X[X >  clip] <-  clip
      X[X < -clip] <- -clip
    }
  }
  X
}


# ---------------------------------------------------------------------
# 6. Graph
# ---------------------------------------------------------------------

# The k nearest neighbours of every cell (itself first), searched in
# chunks of query cells so that Cancel running analysis (Run Log) can stop
# the search between chunks: on a large run it is the longest single call
# of the clustering. A cell's neighbours do not depend on the chunking --
# the tree is the same every time -- so the result is that of one call.
.cd_knn_idx <- function(x, k, chunk = 2500L) {
  n <- nrow(x)
  if (n <= chunk) return(RANN::nn2(x, k = k)$nn.idx)
  out <- matrix(0L, n, k)
  for (s in seq(1L, n, by = chunk)) {
    cd_cancel_point()                      # Cancel running analysis: between chunks
    e <- min(n, s + chunk - 1L)
    out[s:e, ] <- RANN::nn2(x, query = x[s:e, , drop = FALSE], k = k)$nn.idx
  }
  out
}

# Shared-nearest-neighbour graph with Jaccard weights, built in row
# chunks and pruned inside each chunk. A A' at 250k cells is ~100M
# non-zeros if materialised whole; chunking keeps the peak bounded and
# the pruned result is a fraction of that.
.cd_snn <- function(idx, prune = 1/15, chunk = 20000L) {
  n <- nrow(idx); k <- ncol(idx)
  A <- Matrix::sparseMatrix(i = rep(seq_len(n), times = k),
                            j = as.vector(idx), x = 1, dims = c(n, n))
  At <- Matrix::t(A)
  out <- vector("list", 0L); s <- 1L
  while (s <= n) {
    cd_cancel_point()                      # Cancel running analysis: between chunks
    e  <- min(n, s + chunk - 1L)
    S  <- Matrix::drop0(A[s:e, , drop = FALSE] %*% At)
    tr <- Matrix::summary(S)
    ii <- tr$i + s - 1L; jj <- tr$j
    xx <- tr$x / (2 * k - tr$x)
    sel <- xx >= prune & ii != jj
    if (any(sel))
      out[[length(out) + 1L]] <- cbind(ii[sel], jj[sel], xx[sel])
    s <- e + 1L
  }
  if (!length(out)) stop("the neighbour graph came out empty")
  tr <- do.call(rbind, out)
  Matrix::sparseMatrix(i = tr[, 1], j = tr[, 2], x = tr[, 3], dims = c(n, n))
}

.cd_graph <- function(S)
  igraph::graph_from_adjacency_matrix(S, mode = "max", weighted = TRUE,
                                      diag = FALSE)


# ---------------------------------------------------------------------
# 7. Embedding + clustering
# ---------------------------------------------------------------------

# Writes cd$emb. Long enough to be worth a progress object; every stage
# announces itself so the Run Log shows where a slow run is.
cd_run_embedding <- function(cd, assays = NULL, npcs = 30L, k = 20L,
                             harmony = FALSE, batch_var = "Well",
                             method = "leiden",
                             resolutions = NULL,
                             resolution = NULL, embed = "umap",
                             min_dist = 0.3, nfeatures = 0,
                             max_cells = CLUSTER_MAX_CELLS,
                             seed = 1234L, progress = NULL) {
  stopifnot(cd_has_norm(cd))
  # The clustering method and what its sweep varies (R/02b_cluster_methods.R).
  # `resolution` is the chosen value of that parameter -- a resolution
  # for Leiden and Louvain, a number of clusters for k-means and Ward, a
  # number of mixture components for the Gaussian mixture -- and
  # `resolutions` the values swept; each has a per-method default.
  method <- cd_cluster_method(method)
  prm <- cd_cluster_params(method, resolutions, resolution)
  all_cells <- cd$norm$cells
  rows <- .cd_strat(cd$norm$well, max_cells, seed)
  cells <- all_cells[rows]
  well  <- cd$norm$well[rows]
  n <- length(cells)
  if (n < 30L) stop("at least 30 cells are needed to build a neighbour graph")

  cd_note(progress, sprintf("assembling the feature matrix (%s cells)", cd_n(n)))
  X <- cd_feature_matrix(cd, assays, rows = rows, nfeatures = nfeatures)
  npcs <- max(2L, min(as.integer(npcs), ncol(X) - 1L, n - 1L))

  # irlba earns its keep on a wide panel (thousands of RNA probes) and
  # warns -- correctly -- when asked for a large share of the spectrum.
  # A targeted cytoprofiling panel is narrow, so below a few hundred
  # targets the exact decomposition is both cheaper and warning-free.
  exact <- ncol(X) <= 200L || npcs > ncol(X) / 2
  cd_note(progress, sprintf("PCA to %d components (%s)", npcs,
                            if (exact) "exact" else "truncated"))
  set.seed(seed)
  pcs <- if (exact)
    stats::prcomp(X, center = FALSE, scale. = FALSE, rank. = npcs)$x
  else
    irlba::prcomp_irlba(X, n = npcs, center = FALSE, scale. = FALSE)$x
  colnames(pcs) <- paste0("PC", seq_len(ncol(pcs)))
  # Variance explained is read off the scores rather than pc$sdev: with
  # center/scale switched off (X is already standardised) prcomp_irlba's
  # sdev is not on the same footing as the column variances of X, and
  # the elbow plot has to be a fraction of a real total.
  pc_var  <- matrixStats::colVars(pcs)
  var_expl <- pc_var / sum(matrixStats::colVars(X))

  used_harmony <- FALSE
  if (isTRUE(harmony)) {
    md <- data.frame(batch = .cd_batch_vector(cd, cells, batch_var),
                     stringsAsFactors = FALSE)
    if (length(unique(md$batch)) < 2L) {
      cd_note(progress, "harmony skipped: the batch variable has one level")
    } else if (!requireNamespace("harmony", quietly = TRUE)) {
      cd_note(progress, "harmony skipped: the package is not installed")
    } else {
      cd_note(progress, sprintf("harmony over %s (%d levels)", batch_var,
                                length(unique(md$batch))))
      h <- tryCatch(harmony::RunHarmony(pcs, md, "batch", verbose = FALSE),
                    error = function(e) e)
      if (inherits(h, "error"))
        cd_note(progress, paste("harmony failed:", conditionMessage(h)))
      else { pcs <- as.matrix(h); used_harmony <- TRUE }
    }
  }

  cd_note(progress, sprintf("%d-nearest neighbours", k))
  k <- max(3L, min(as.integer(k), n - 1L))
  nn <- .cd_knn_idx(pcs, k + 1L)
  # The graph is the longest silent stretch of the run (minutes on a busy
  # machine at the example's size), so the console says when it starts and
  # what it produced.
  cd_note(progress, sprintf("shared-neighbour graph over %s cells", cd_n(n)))
  S  <- .cd_snn(nn)
  g  <- .cd_graph(S)
  cd_note(progress, sprintf("neighbour graph: %s cells, %s edges", cd_n(igraph::vcount(g)),
                            cd_n(igraph::ecount(g))))

  # Cells in sparse regions can lose every edge to the SNN prune. Each
  # becomes its own component, and no community method can merge a
  # component -- so they are added to the cluster count at every
  # resolution and make the sweep look as if resolution does nothing.
  # Measured here so the sweep panel and the run log can separate them
  # from the clusters that carry cells.
  comp <- igraph::components(g)
  small <- comp$csize < CLUSTER_MIN_CELLS
  frag_comps <- sum(small)
  frag_cells <- sum(comp$csize[small])
  if (comp$no > 1L)
    cd_note(progress, sprintf(
      "the neighbour graph has %s components; %s cell(s) sit in components below %d",
      cd_n(comp$no), cd_n(frag_cells), CLUSTER_MIN_CELLS))

  cd_note(progress, if (length(prm$values) > 1L)
    sprintf("%s over %d values of the %s", cd_cluster_label(method), length(prm$values),
            tolower(prm$label))
    else sprintf("%s", cd_cluster_label(method)))
  w <- igraph::E(g)$weight
  # Every method's partitions are kept for every swept value, so moving
  # along the sweep afterwards relabels without recomputing; and every
  # partition's modularity is measured on this same graph, so methods
  # can be compared on one number.
  memb <- .cd_cluster_partitions(method, g, w, pcs, prm$values, seed, progress)
  bic <- attr(memb, "bic"); attr(memb, "bic") <- NULL
  sweep <- .cd_cluster_sweep(memb, g, w, bic)
  if (all(is.na(sweep$bic))) sweep$bic <- NULL
  chosen <- prm$chosen
  # The mixture's default is the number of components the BIC prefers;
  # any method's choice falls back to the nearest value that fitted.
  if (is.null(chosen) && !is.null(bic) && any(is.finite(bic)))
    chosen <- as.numeric(names(bic)[which.max(bic)])
  if (is.null(chosen) || is.null(memb[[as.character(chosen)]])) {
    av <- as.numeric(names(memb))
    chosen <- av[which.min(abs(av - (chosen %||% stats::median(av))))]
  }
  resolution <- chosen

  cd_note(progress, sprintf("%s embedding", toupper(embed)))
  set.seed(seed)
  xy <- if (embed == "tsne") {
    if (!requireNamespace("Rtsne", quietly = TRUE))
      stop("Rtsne is not installed")
    p <- max(5, min(30, floor((n - 1) / 3)))
    Rtsne::Rtsne(pcs, dims = 2L, perplexity = p, pca = FALSE,
                 check_duplicates = FALSE, verbose = FALSE)$Y
  } else {
    uwot::umap(pcs, n_neighbors = k, min_dist = min_dist, metric = "euclidean",
               n_threads = cd_n_workers(), verbose = FALSE)
  }
  colnames(xy) <- c("dim1", "dim2")

  cd$emb <- list(cells = cells, rows = rows, well = well,
                 pcs = pcs, sdev = sqrt(pc_var), var_explained = var_expl,
                 harmony = used_harmony, batch_var = batch_var,
                 k = k, npcs = npcs, nfeatures = ncol(X),
                 exact_pca = exact,
                 components = comp$no, frag_comps = frag_comps,
                 frag_cells = frag_cells,
                 features = colnames(X),
                 assays = assays %||% names(cd$norm$assays),
                 sweep = sweep, memberships = memb,
                 method = method, param_name = prm$name, param_label = prm$label,
                 bic = bic,
                 resolution = resolution,
                 clusters = .cd_relabel(memb[[as.character(resolution)]]),
                 embed = embed, xy = xy,
                 subsampled = length(rows) < length(all_cells),
                 seed = seed, at = Sys.time())
  # Markers and module scores were computed against the clusters that
  # existed when they ran. Re-embedding or moving the resolution changes
  # those clusters, so keeping the old tables would show a marker list
  # beside groups it never saw -- wrong in a way no caption can fix.
  cd$markers <- NULL; cd$enrich <- NULL
  cd$scores <- NULL; cd$score_summary <- NULL
  cd <- cd_annot_forget(cd)
  # The differential tables come from raw per-well counts and survive a
  # re-clustering untouched -- but the composition test is per cluster,
  # so only that part is dropped.
  # [["de"]], not $de: a run with no DE result has no "de" element, and
  # $de then partially matches "derived" (the loader's list) -- this line
  # used to write an empty "de" onto every clustered run, which the DE page
  # took for a finished contrast.
  if (!is.null(cd[["de"]])) cd[["de"]]$comp <- NULL
  nres <- sum(table(cd$emb$clusters) >= CLUSTER_MIN_CELLS)
  stage_mark(cd, "cluster", detail = sprintf(
    "%d clusters (%s) over %s cells; %d hold %d+ cells",
    nlevels(cd$emb$clusters), cd_emb_method_phrase(cd$emb), cd_n(n), nres,
    CLUSTER_MIN_CELLS))
}

# Cluster ids ordered by size, so cluster 1 is the largest -- the
# convention a reader expects, and stable across resolutions in a way
# that the graph algorithm's own numbering is not.
.cd_relabel <- function(m) {
  tb <- sort(table(m), decreasing = TRUE)
  factor(match(m, as.integer(names(tb))),
         levels = seq_along(tb), labels = seq_along(tb))
}

.cd_batch_vector <- function(cd, cells, var) {
  if (var == "Well") return(as.character(cd$dt$Well[cells]))
  w <- as.data.frame(cd$wells)
  if (!var %in% names(w)) return(as.character(cd$dt$Well[cells]))
  as.character(w[[var]][match(as.character(cd$dt$Well[cells]), w$Well)])
}

cd_has_emb <- function(cd) !is.null(cd) && !is.null(cd$emb)

# Switch resolution without recomputing the graph: the memberships for
# every swept resolution were kept for exactly this.
cd_set_resolution <- function(cd, resolution) {
  if (!cd_has_emb(cd)) return(cd)
  key <- as.character(resolution)
  if (is.null(cd$emb$memberships[[key]])) return(cd)
  cd$emb$resolution <- resolution
  cd$emb$clusters <- .cd_relabel(cd$emb$memberships[[key]])
  # Markers and module scores were computed against the clusters that
  # existed when they ran. Re-embedding or moving the resolution changes
  # those clusters, so keeping the old tables would show a marker list
  # beside groups it never saw -- wrong in a way no caption can fix.
  cd$markers <- NULL; cd$enrich <- NULL
  cd$scores <- NULL; cd$score_summary <- NULL
  cd <- cd_annot_forget(cd)
  # The differential tables come from raw per-well counts and survive a
  # re-clustering untouched -- but the composition test is per cluster,
  # so only that part is dropped.
  # [["de"]], not $de: a run with no DE result has no "de" element, and
  # $de then partially matches "derived" (the loader's list) -- this line
  # used to write an empty "de" onto every clustered run, which the DE page
  # took for a finished contrast.
  if (!is.null(cd[["de"]])) cd[["de"]]$comp <- NULL
  cd
}


# ---------------------------------------------------------------------
# 8. The plotting frame and the diagnostics
# ---------------------------------------------------------------------

# One row per embedded cell with everything any panel colours by.
cd_emb_df <- function(cd, max_cells = Inf) {
  if (!cd_has_emb(cd)) return(NULL)
  e <- cd$emb
  i <- .cd_thin(length(e$cells), max_cells)
  cells <- e$cells[i]
  w  <- as.data.frame(cd$wells)
  wi <- match(as.character(cd$dt$Well[cells]), w$Well)
  # Depth means counts. Cell-painting channels are integrated stain
  # intensities in the millions, so including them here would make the
  # depth colouring -- and the depth-ratio diagnostic built on it -- a
  # readout of stain brightness instead.
  ca <- intersect(e$assays, CD_PROBE_CLASSES)
  if (!length(ca)) ca <- e$assays
  tot <- rowSums(do.call(cbind, lapply(ca, function(a)
    cd$norm$assays[[a]]$raw_tot[e$rows[i]])))
  area <- if ("AreaUm" %in% names(cd$dt)) cd$dt$AreaUm[cells] else NA_real_
  gcol <- cd_guide_col(cd)
  out <- data.frame(
    dim1 = e$xy[i, 1], dim2 = e$xy[i, 2],
    Cluster = e$clusters[i],
    Well = as.character(cd$dt$Well[cells]),
    Group = as.character(w$Group[wi]),
    Condition = as.character(w$WellLabel[wi]),
    TimeH = w$TimeH[wi],
    Replicate = w$Replicate[wi],
    Counts = tot,
    logCounts = log10(tot + 1),
    Area = as.numeric(area),
    Guide = if (is.null(gcol)) NA_character_ else
      cd_guide_label(cd$dt[[gcol]][cells]),
    # the annotated cell state, once Cell state annotation has applied one
    cellstate = if ("cellstate" %in% names(cd$dt)) as.character(cd$dt$cellstate[cells])
                else NA_character_,
    stringsAsFactors = FALSE)
  attr(out, "counts_from") <- ca
  out
}

# What a reader should check before believing a cluster.
#
#   Dominance   the largest single well's share of the cluster. A cluster
#               at 1.00 is one well, which is a batch, not a cell state --
#               unless that well is the only one holding its condition.
#   Evenness    Shannon entropy of the cluster's condition mix over
#               log(#conditions): 1 is uniform, 0 is a single condition.
#   Depth ratio the cluster's median counts over the run's. Far from 1
#               means the cluster is partly a depth bin, which is what a
#               size factor is meant to prevent.
cd_cluster_diagnostics <- function(cd) {
  if (!cd_has_emb(cd)) return(NULL)
  d <- cd_emb_df(cd)
  e <- cd$emb
  # Nuclear:cell area per cell, aligned to the embedding's cells (the
  # frame is unthinned here, so its rows are e$cells in order). A ratio,
  # so pixel or micron areas give the same number.
  nucr <- if (nrow(d) == length(e$cells) && all(c("NuclearArea", "Area") %in% names(cd$dt))) {
    ar <- as.numeric(cd$dt$Area[e$cells]); nr <- as.numeric(cd$dt$NuclearArea[e$cells])
    ifelse(is.finite(ar) & ar > 0, nr / ar, NA_real_)
  } else rep(NA_real_, nrow(d))
  med_all <- stats::median(d$Counts)
  ngrp <- length(unique(d$Group[!is.na(d$Group)]))
  sp <- split(seq_len(nrow(d)), d$Cluster)
  out <- do.call(rbind, lapply(names(sp), function(cl) {
    i  <- sp[[cl]]
    wt <- table(d$Well[i])
    gt <- table(d$Group[i])
    p  <- gt / sum(gt); p <- p[p > 0]
    ev <- if (ngrp > 1) -sum(p * log(p)) / log(ngrp) else NA_real_
    dr <- stats::median(d$Counts[i]) / med_all
    data.frame(
      Cluster = cl,
      Cells = length(i),
      `% of cells` = round(100 * length(i) / nrow(d), 2),
      Wells = length(wt),
      `Top well` = names(wt)[which.max(wt)],
      Dominance = round(max(wt) / sum(wt), 3),
      `Top condition` = names(gt)[which.max(gt)],
      `Top condition %` = round(100 * max(gt) / sum(gt), 1),
      Evenness = round(ev, 3),
      `Median counts` = round(stats::median(d$Counts[i])),
      `Depth ratio` = round(dr, 2),
      `Median area (um2)` = round(stats::median(d$Area[i], na.rm = TRUE), 1),
      `Median nuclear:cell area` = round(stats::median(nucr[i], na.rm = TRUE), 3),
      Flag = paste(c(
        if (isTRUE(max(wt) / sum(wt) >= 0.9) && length(wt) > 1) "single well",
        if (isTRUE(dr >= 1.5 || dr <= 1/1.5)) "depth-driven",
        if (length(i) < 20L) "tiny"), collapse = ", "),
      check.names = FALSE, stringsAsFactors = FALSE)
  }))
  out[order(-out$Cells), , drop = FALSE]
}

# Long frame of cluster composition for the stacked-bar panel.
cd_cluster_composition <- function(cd, by = "Group", normalise = TRUE) {
  d <- cd_emb_df(cd); if (is.null(d)) return(NULL)
  if (!by %in% names(d)) by <- "Well"
  tb <- as.data.frame(table(Cluster = d$Cluster, Level = d[[by]]),
                      stringsAsFactors = FALSE)
  names(tb)[3] <- "Cells"
  if (isTRUE(normalise)) {
    tot <- stats::ave(tb$Cells, tb$Level, FUN = sum)
    tb$Fraction <- ifelse(tot > 0, tb$Cells / tot, 0)
  } else {
    tb$Fraction <- tb$Cells
  }
  tb$By <- by
  tb
}

# Worker count for uwot/harmony: respect the cap when one is set, else
# leave a core for the session itself.
cd_n_workers <- function() {
  if (N_WORKERS_CAP > 0L) return(N_WORKERS_CAP)
  max(1L, min(8L, parallel::detectCores(logical = FALSE) %|% 1L - 1L))
}
