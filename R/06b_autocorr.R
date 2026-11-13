# =====================================================================
# TetonFlow :: R/06b_autocorr.R
#
# Spatial autocorrelation of every measured feature: Moran's I and
# Geary's C, per well, and evidence combined across wells.
#
# Three decisions, each of which changes the numbers:
#
#   1. The neighbour graph is built INSIDE each imaging field. Field
#      coordinates are local (R/06_spatial.R, header), so a graph on
#      the stitched display would join cells millimetres apart. A well's
#      weight matrix is therefore block-diagonal, one block per field,
#      and no edge crosses a seam.
#   2. The null is randomisation, with the analytical variances
#      (Cliff and Ord): the values are permuted over the positions that
#      exist, so crowding and field shape are kept and only the
#      association between value and place is removed. The formulas are
#      the ones spdep's moran.test() and geary.test() use, and the test
#      suite holds this vectorised version to spdep's numbers.
#   3. One well is one replicate. Each feature gets its own I and C in
#      every well, BH-adjusted across features within the well; the
#      per-feature verdict for the run combines the wells' z-scores by
#      Stouffer's method, so a feature has to be structured in most
#      wells to be called, not in one well that dominates by cell count.
#
# Panel targets are read from the normalised assays (a raw count is
# proportional to cell size, and cell size has spatial structure of its
# own); morphology features from the per-cell table.
#
# The scale matters and is always reported: on a subsampled run the k
# nearest neighbours are farther apart than in the tissue, and I then
# describes structure at that larger distance.
# =====================================================================

CD_AC_MIN_CELLS <- .env_int("TETONDAVIS_AC_MIN_CELLS", 30L)   # per well
# A feature whose within-field rank correlation with distance from the
# field centre reaches this (median over fields) is reported as carrying
# a radial trend -- the signature of illumination fall-off. Measured on
# the built-in example: mean stain intensities -0.20 to -0.60 (median
# -0.42), shape features about -0.03.
CD_AC_RADIAL_RHO <- .env_num("TETONDAVIS_AC_RADIAL_RHO", 0.2)

#' Residuals after removing a smooth surface from each field.
#'
#' A quadratic in the field's own coordinates (1, u, v, u^2, v^2, uv)
#' plus distance from the field centre takes out everything at the scale
#' of the field -- illumination
#' fall-off, a gradient across the image, a field brighter than its
#' neighbours -- and leaves what varies from one cell to the next. Moran's
#' I on these residuals measures similarity between NEIGHBOURS, which is
#' the spatial structure that belongs to the cells.
.cd_detrend_fields <- function(X, x, y, field, min_cells = 12L) {
  R <- X
  for (f in unique(field)) {
    i <- which(field == f)
    Xi <- X[i, , drop = FALSE]
    su <- stats::sd(x[i]); sv <- stats::sd(y[i])
    if (length(i) < min_cells || !is.finite(su) || !is.finite(sv) || su == 0 || sv == 0) {
      R[i, ] <- sweep(Xi, 2L, colMeans(Xi))
      next
    }
    u <- (x[i] - mean(x[i])) / su; v <- (y[i] - mean(y[i])) / sv
    # Distance from the field centre as its own term: fall-off that is
    # proportional to distance is a cone, which a quadratic only
    # approximates (a planted cone kept I = 0.15 without this term).
    cx <- (min(x[i]) + max(x[i])) / 2; cy <- (min(y[i]) + max(y[i])) / 2
    rr <- sqrt((x[i] - cx)^2 + (y[i] - cy)^2)
    rr <- if (max(rr) > 0) rr / max(rr) else rr
    R[i, ] <- qr.resid(qr(cbind(1, u, v, u^2, v^2, u * v, rr)), Xi)
  }
  R
}

#' Each feature's rank correlation with distance from its field's centre,
#' within each field, summarised as the median over fields.
#'
#' The centre is the midpoint of the field's observed extent -- the
#' image centre is not in the table, and with hundreds of cells a field
#' the observed extent is the image to within a cell or two.
.cd_radial_rho <- function(X, x, y, field, min_cells = 10L) {
  rho <- matrix(NA_real_, 0L, ncol(X))
  for (f in unique(field)) {
    i <- which(field == f)
    if (length(i) < min_cells) next
    cx <- (min(x[i]) + max(x[i])) / 2; cy <- (min(y[i]) + max(y[i])) / 2
    r <- rank(sqrt((x[i] - cx)^2 + (y[i] - cy)^2))
    R <- apply(X[i, , drop = FALSE], 2L, rank)
    rho <- rbind(rho, suppressWarnings(stats::cor(R, r))[, 1L])
  }
  if (!nrow(rho)) return(rep(NA_real_, ncol(X)))
  unname(apply(rho, 2L, stats::median, na.rm = TRUE))
}

# ---------------------------------------------------------------------
# 1. The graph
# ---------------------------------------------------------------------

#' Row-standardised kNN weights inside each field, as one sparse matrix.
#'
#' A field with m cells gets min(k, m - 1) neighbours per cell. The
#' cell itself is removed by index rather than by assuming it comes
#' first: two cells at identical coordinates make the order of a
#' zero-distance tie arbitrary.
cd_field_knn_weights <- function(x, y, field, k = CD_SP_K) {
  n <- length(x)
  stopifnot(length(y) == n, length(field) == n)
  I <- vector("list"); J <- vector("list"); V <- vector("list")
  dist <- rep(NA_real_, n)
  for (f in unique(field)) {
    idx <- which(field == f)
    m <- length(idx)
    if (m < 2L) next
    kk <- min(as.integer(k), m - 1L)
    nn <- RANN::nn2(cbind(x[idx], y[idx]), k = kk + 1L)
    self <- nn$nn.idx == seq_len(m)
    keep <- !self
    noself <- rowSums(self) == 0L
    if (any(noself)) keep[noself, kk + 1L] <- FALSE
    nb <- matrix(t(nn$nn.idx)[t(keep)], ncol = kk, byrow = TRUE)
    dd <- matrix(t(nn$nn.dists)[t(keep)], ncol = kk, byrow = TRUE)
    I[[f]] <- rep(idx, times = kk)
    J[[f]] <- idx[as.vector(nb)]
    V[[f]] <- rep(1 / kk, m * kk)
    dist[idx] <- dd[, 1L]
  }
  if (!length(I)) cd_stop("no field holds two cells, so no cell has a neighbour")
  W <- Matrix::sparseMatrix(i = unlist(I, use.names = FALSE),
                            j = unlist(J, use.names = FALSE),
                            x = unlist(V, use.names = FALSE), dims = c(n, n))
  attr(W, "nn_dist") <- dist
  W
}

# ---------------------------------------------------------------------
# 2. The statistics, for every column of X at once
# ---------------------------------------------------------------------

#' Moran's I and Geary's C with their randomisation moments.
#'
#' X is cells x features; W is the n x n weight matrix. A column that is
#' constant has no autocorrelation to measure and comes back NA.
cd_moran_geary <- function(X, W) {
  X <- as.matrix(X)
  n <- nrow(X)
  if (n < 4L) cd_stop("Moran's I needs at least four cells")
  W <- methods::as(W, "CsparseMatrix")
  rs <- Matrix::rowSums(W); cs <- Matrix::colSums(W)
  S0 <- sum(W)
  Ws <- W + Matrix::t(W)
  S1 <- 0.5 * sum(Ws^2)
  S2 <- sum((rs + cs)^2)
  Z <- sweep(X, 2L, colMeans(X), "-")
  sz2 <- colSums(Z^2)
  ok <- is.finite(sz2) & sz2 > 0
  b2 <- n * colSums(Z^4) / sz2^2
  WZ <- as.matrix(W %*% Z)
  zWz <- colSums(Z * WZ)
  I <- (n / S0) * zWz / sz2
  EI <- -1 / (n - 1)
  VI <- (n * ((n^2 - 3 * n + 3) * S1 - n * S2 + 3 * S0^2) -
           b2 * ((n^2 - n) * S1 - 2 * n * S2 + 6 * S0^2)) /
    ((n - 1) * (n - 2) * (n - 3) * S0^2) - EI^2
  # sum_ij w_ij (z_i - z_j)^2, without forming the pairs
  num <- colSums(Z^2 * rs) + colSums(Z^2 * cs) - 2 * zWz
  C <- ((n - 1) / (2 * S0)) * num / sz2
  VC <- ((n - 1) * S1 * (n^2 - 3 * n + 3 - (n - 1) * b2) -
           0.25 * (n - 1) * S2 * (n^2 + 3 * n - 6 - (n^2 - n + 2) * b2) +
           S0^2 * (n^2 - 3 - (n - 1)^2 * b2)) /
    (n * (n - 2) * (n - 3) * S0^2)
  zI <- (I - EI) / sqrt(VI)
  zC <- (1 - C) / sqrt(VC)
  # An unnamed matrix still gets one row per column.
  fn <- colnames(X) %||% paste0("V", seq_len(ncol(X)))
  out <- data.frame(Feature = fn, I = I, EI = EI, VarI = VI, zI = zI,
                    pI = stats::pnorm(zI, lower.tail = FALSE),
                    C = C, VarC = VC, zC = zC,
                    pC = stats::pnorm(zC, lower.tail = FALSE),
                    stringsAsFactors = FALSE)
  out[!ok, c("I", "VarI", "zI", "pI", "C", "VarC", "zC", "pC")] <- NA_real_
  rownames(out) <- NULL
  out
}

# ---------------------------------------------------------------------
# 3. The features
# ---------------------------------------------------------------------

#' Every feature autocorrelation can be computed for: the normalised
#' panel targets ("assay:target") and the morphology columns.
cd_spatial_features <- function(cd, assays = NULL, morph = TRUE) {
  out <- list()
  if (cd_has_norm(cd)) {
    av <- names(cd$norm$assays)
    for (a in intersect(assays %||% av, av)) {
      tg <- cd$norm$assays[[a]]$targets
      f <- paste0(a, ":", tg)
      out[[a]] <- data.frame(Feature = f, Assay = a,
                             Label = cd_short_label(cd_feature_labels(cd, f)),
                             stringsAsFactors = FALSE)
    }
  }
  if (isTRUE(morph) && isTRUE(cd_has_morph(cd))) {
    # The app's default morphology families. Location_* is outside them
    # for the reason R/00_config.R gives: those columns are where a
    # stain's centre of mass sits in the image, i.e. coordinates, and a
    # coordinate's spatial autocorrelation is ~1 by construction. Tested
    # here they filled the top of the ranking with I = 0.97.
    mc <- cd_morph_cols(cd, CD_MO_FAMILIES)
    out[["morphology"]] <- data.frame(Feature = mc, Assay = "morphology",
                                      Label = cd_morph_label(cd, mc),
                                      stringsAsFactors = FALSE)
  }
  if (!length(out)) return(data.frame(Feature = character(0), Assay = character(0),
                                      Label = character(0)))
  do.call(rbind, unname(out))
}

#' Values of named features for rows of the per-cell table. Assay
#' features are the normalised values (NA for a row that was not
#' normalised); morphology features come from the table itself.
cd_feature_values <- function(cd, rows, features) {
  out <- matrix(NA_real_, length(rows), length(features),
                dimnames = list(NULL, features))
  is_assay <- grepl(":", features, fixed = TRUE)
  if (any(is_assay) && cd_has_norm(cd)) {
    r <- match(rows, cd$norm$cells)
    for (a in unique(sub(":.*$", "", features[is_assay]))) {
      sel <- which(is_assay & startsWith(features, paste0(a, ":")))
      A <- cd$norm$assays[[a]]
      if (is.null(A)) next
      j <- match(sub("^[^:]*:", "", features[sel]), A$targets)
      ok <- !is.na(j)
      if (!any(ok)) next
      hit <- !is.na(r)
      out[hit, sel[ok]] <- A$mat[r[hit], j[ok], drop = FALSE]
    }
  }
  if (any(!is_assay)) {
    mc <- features[!is_assay & features %in% names(cd$dt)]
    for (f in mc) out[, f] <- suppressWarnings(as.numeric(cd$dt[[f]][rows]))
  }
  out
}

# ---------------------------------------------------------------------
# 4. Per well, for the run
# ---------------------------------------------------------------------

#' Moran's I and Geary's C for every feature in every well.
#'
#' @return list(table = one row per well x feature, summary = one row
#'   per feature, wells = one row per well, meta).
cd_spatial_autocorr <- function(cd, k = CD_SP_K, assays = NULL, morph = TRUE,
                                alpha = FDR_ALPHA, min_cells = CD_AC_MIN_CELLS,
                                progress = NULL) {
  cc <- cd_spatial_cols(cd)
  if (is.null(cc) || !isTRUE(cd_has_spatial(cd)))
    cd_stop("this run carries no usable cell coordinates")
  feats <- cd_spatial_features(cd, assays, morph)
  if (!nrow(feats))
    cd_stop("no feature to test: normalize the panel, or load a run with morphology")
  rows <- cd_cell_index(cd)
  # Panel targets exist only for normalised cells; when any are tested,
  # every feature is measured on that same set of cells, so the I of a
  # target and of a morphology feature describe the same cells.
  if (any(feats$Assay != "morphology")) rows <- intersect(rows, cd$norm$cells)
  x <- as.numeric(cd$dt[[cc$x]][rows]); y <- as.numeric(cd$dt[[cc$y]][rows])
  fld <- if (is.na(cc$tile)) rep("all", length(rows)) else as.character(cd$dt[[cc$tile]][rows])
  wl <- as.character(cd$dt$Well[rows])
  ok <- is.finite(x) & is.finite(y) & !is.na(wl)
  rows <- rows[ok]; x <- x[ok]; y <- y[ok]; fld <- fld[ok]; wl <- wl[ok]
  wells <- sort_clusters(unique(wl))
  wmeta <- as.data.frame(cd$wells)
  res <- list(); info <- list()
  for (wi in seq_along(wells)) {
    w <- wells[wi]
    if (!is.null(progress)) progress(wi / (length(wells) + 1), sprintf("well %s", w))
    i <- which(wl == w)
    cond <- as.character(wmeta$WellLabel[match(w, wmeta$Well)])
    if (length(i) < min_cells) {
      info[[w]] <- data.frame(Well = w, Condition = cond, Cells = length(i), Fields = NA_integer_,
                              K = NA_integer_, MedianNN = NA_real_, Tested = FALSE,
                              Reason = sprintf("fewer than %d cells", min_cells))
      next
    }
    W <- cd_field_knn_weights(x[i], y[i], paste(w, fld[i]), k = k)
    X <- cd_feature_values(cd, rows[i], feats$Feature)
    # A feature missing in some cells of this well is imputed with the
    # well median when under 5% of cells are missing, and skipped
    # otherwise -- a per-feature cell set would need a graph per feature.
    miss <- colMeans(!is.finite(X))
    for (j in which(miss > 0 & miss <= 0.05)) {
      v <- X[, j]; v[!is.finite(v)] <- stats::median(v, na.rm = TRUE); X[, j] <- v
    }
    X <- X[, miss <= 0.05, drop = FALSE]
    mg <- cd_moran_geary(X, W)
    # The test stays on the raw values, where the randomisation moments
    # are exact; the detrended I is reported as the size of the structure
    # among neighbours (residuals are not exchangeable, so a p-value on
    # them would be approximate).
    mg$IDetrended <- cd_moran_geary(.cd_detrend_fields(X, x[i], y[i], paste(w, fld[i])), W)$I
    mg$RadialRho <- .cd_radial_rho(X, x[i], y[i], paste(w, fld[i]))
    mg$FDR_I <- stats::p.adjust(mg$pI, "BH")
    mg$FDR_C <- stats::p.adjust(mg$pC, "BH")
    mg$Well <- w; mg$Condition <- cond; mg$Cells <- length(i)
    res[[w]] <- mg
    info[[w]] <- data.frame(Well = w, Condition = cond, Cells = length(i),
                            Fields = length(unique(fld[i])), K = as.integer(k),
                            MedianNN = stats::median(attr(W, "nn_dist"), na.rm = TRUE),
                            Tested = TRUE, Reason = "")
  }
  if (!length(res)) cd_stop("no well holds ", min_cells, " cells with coordinates")
  tab <- data.table::rbindlist(res)
  tab <- merge(tab, data.table::as.data.table(feats), by = "Feature", sort = FALSE)
  data.table::setcolorder(tab, c("Well", "Condition", "Assay", "Feature", "Label", "Cells",
                                 "I", "EI", "zI", "pI", "FDR_I", "IDetrended",
                                 "C", "zC", "pC", "FDR_C", "RadialRho"))
  tab[, c("VarI", "VarC") := NULL]
  data.table::setorderv(tab, c("Well", "FDR_I"), na.last = TRUE)
  # Stouffer across wells: each well is an independent replicate, so the
  # combined z is the sum over sqrt(wells). Weighted equally on purpose --
  # weighting by cells would let one crowded well decide.
  summ <- tab[is.finite(zI), .(
    Wells = .N, MedianI = stats::median(I), MinI = min(I), MaxI = max(I),
    MedianIDetrended = stats::median(IDetrended, na.rm = TRUE),
    MedianC = stats::median(C),
    WellsSignificant = sum(FDR_I < alpha & I > EI, na.rm = TRUE),
    CombinedZ = sum(zI) / sqrt(.N),
    RadialRho = stats::median(RadialRho, na.rm = TRUE)), by = .(Assay, Feature, Label)]
  summ[, P := stats::pnorm(CombinedZ, lower.tail = FALSE)]
  summ[, FDR := stats::p.adjust(P, "BH")]
  summ[, Radial := is.finite(RadialRho) & abs(RadialRho) >= CD_AC_RADIAL_RHO]
  data.table::setorderv(summ, c("FDR", "MedianI"), c(1L, -1L), na.last = TRUE)
  wtab <- do.call(rbind, info)
  rownames(wtab) <- NULL
  if (!is.null(progress)) progress(1, "done")
  list(table = tab[], summary = summ[], wells = wtab,
       meta = list(k = as.integer(k), alpha = alpha, min_cells = min_cells,
                   radial_rho = CD_AC_RADIAL_RHO,
                   n_features = nrow(feats), n_wells = length(res),
                   median_nn = stats::median(wtab$MedianNN, na.rm = TRUE),
                   cells = sum(wtab$Cells[wtab$Tested]),
                   assays = unique(feats$Assay)))
}

# ---------------------------------------------------------------------
# 5. Figures
# ---------------------------------------------------------------------

.cd_ac_scale_note <- function(ac) sprintf(paste(
  "Neighbours: the %d nearest cells inside the same imaging field (no",
  "edge crosses a field seam), a median %.0f um to the nearest; on a",
  "subsampled run that distance is larger than in the tissue, and I",
  "describes structure at that scale."), ac$meta$k, ac$meta$median_nn)

#' The features with the most structure among neighbouring cells.
#'
#' Ranked by the median detrended I among the features called at the
#' FDR. Not by the call -- with hundreds of cells a well almost everything
#' is called -- and not by the raw I, which an illumination gradient
#' inflates for every intensity feature at once.
cd_autocorr_top <- function(ac, n = 20L) {
  s <- ac$summary[is.finite(MedianIDetrended)]
  sig <- s[FDR < ac$meta$alpha]
  if (nrow(sig)) s <- sig
  s <- s[order(-MedianIDetrended)]
  # A texture measure comes in four angles (..._3_00_256 to _3_03_256)
  # that are near-copies of one another; ranked separately they filled 20
  # of 24 rows with five measures. One row per measure, its strongest
  # angle, with the count of angles carried for the label.
  s[, Measure := .cd_texture_measure(Label)]
  s[, Angles := .N, by = Measure]
  s <- s[!duplicated(Measure)]
  s[seq_len(min(.N, n))]
}

# A texture feature's name without its angle token.
.cd_texture_measure <- function(x)
  sub("^(Texture_.*_[0-9]+)_0[0-3](_[0-9]+)$", "\\1\\2", as.character(x))

#' The features with the most structure among neighbouring cells: one
#' dot per well, so consistency between wells is visible beside the size,
#' and the raw I beside it, so what the field-scale trend contributed is
#' visible too.
cd_autocorr_plot <- function(ac, top = 24L, cd = NULL, labels = TRUE) {
  s <- cd_autocorr_top(ac, top)
  if (!nrow(s)) return(cd_placeholder("No feature could be tested."))
  d <- ac$table[Feature %in% s$Feature]
  # The label names the measure; a texture row says how many angles it
  # stands for (the strongest is drawn).
  # Plain words with the type at the end, so the tags line up at the axis:
  # "Nucleus: lower-quartile intensity [Morph]" (R/00_describe.R).
  lab_of <- stats::setNames(make.unique(cd_feature_short(s$Feature, cd), sep = " #"), s$Feature)
  d[, Name := factor(lab_of[Feature], levels = rev(unname(lab_of)))]
  raw <- data.table::data.table(Name = factor(unname(lab_of), levels = levels(d$Name)),
                                I = s$MedianI)
  nsig <- sum(ac$summary$FDR < ac$meta$alpha, na.rm = TRUE)
  conds <- unique(d$Condition)
  pal <- if (!is.null(cd)) cd_level_colours(conds, cd) else NULL
  p <- ggplot2::ggplot(d, ggplot2::aes(IDetrended, Name)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.35) +
    ggplot2::geom_point(data = raw, ggplot2::aes(I, Name), shape = 124, size = 4.2,
                        colour = "grey55") +
    ggplot2::stat_summary(fun = stats::median, geom = "point", shape = 124,
                          size = 5, colour = "grey15") +
    ggplot2::geom_point(ggplot2::aes(colour = Condition), size = 1.9, alpha = 0.85,
                        position = ggplot2::position_jitter(height = 0.12, width = 0,
                                                            seed = 1)) +
    ggplot2::labs(
      x = "Moran's I, field trend removed (one dot per well)", y = NULL,
      title = "Spatial structure among neighbouring cells",
      subtitle = cd_wrap(sprintf(paste(
        "%d of %d features differ from random placement at FDR <= %s (wells",
        "combined); the %d with the most structure left after detrending are shown"),
        nsig, nrow(ac$summary), format(ac$meta$alpha), nrow(s)), 100),
      caption = cd_wrap(paste(
        "Each field's values had a smooth surface (quadratic in position, plus",
        "distance from the field centre) removed before I was computed: that",
        "takes out illumination fall-off and any gradient or",
        "offset at the scale of the image, and leaves similarity between",
        "neighbouring cells. Dots: that I in each well; black bar: its median;",
        "grey bar: the median I before the trend was removed. A feature whose",
        "grey bar sits far right of its dots was structured mostly by the",
        "field-scale trend. The test is on the raw values against random",
        "placement of each well's own values, with wells combined by Stouffer's",
        "method; with hundreds of cells a well even a very small I is",
        "significant, so read the size of I, not the call.",
        if (any(s$Angles > 1L, na.rm = TRUE))
          "A texture row stands for its measurement in four directions and shows the strongest."
        else "",
        .cd_ac_scale_note(ac)), 118)) +
    cd_theme() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 9),
                   plot.title.position = "plot", plot.caption.position = "plot")
  attr(p, "cd_features") <- s$Feature
  p <- p + (if (!is.null(pal)) ggplot2::scale_colour_manual(values = pal) else
    cd_scale_colour(length(conds)))
  if (!isTRUE(labels)) p <- p + ggplot2::theme(axis.text.y = ggplot2::element_blank())
  p
}

#' Columns for the per-field feature grid: wide enough panels to read.
cd_field_panel_cols <- function(n) if (n <= 3L) max(1L, n) else if (n <= 9L) 3L else 4L

#' The pixel height that fits n field panels at a drawn width: one row of
#' panels per cd_field_panel_cols() features, each as tall as a field is
#' wide relative to its height, plus the title, subtitle and caption.
cd_field_panel_height <- function(n, width_px, aspect = 0.8) {
  if (is.null(width_px) || !is.finite(width_px) || n < 1L) return(720)
  nc <- cd_field_panel_cols(n); rows <- ceiling(n / nc)
  panel_w <- (width_px - 150) / nc
  round(min(1800, max(420, 190 + rows * (panel_w * aspect + 46))))
}

#' Several features on one field's own coordinates.
#'
#' Each panel is scaled to its own feature (z within the field, clipped
#' at +-2.5), because the point is where each feature is high, not how
#' its level compares with another feature's.
cd_field_feature_panel <- function(cd, features, well = NULL, field = NULL,
                                   title = NULL, max_features = 16L) {
  cc <- cd_spatial_cols(cd)
  if (is.null(cc)) return(cd_placeholder("This run carries no cell coordinates."))
  features <- utils::head(unique(features), max_features)
  if (!length(features)) return(cd_placeholder("No feature to draw."))
  rows <- cd_cell_index(cd)
  if (any(grepl(":", features, fixed = TRUE)) && cd_has_norm(cd))
    rows <- intersect(rows, cd$norm$cells)
  wl <- as.character(cd$dt$Well[rows])
  fl <- if (is.na(cc$tile)) rep("all", length(rows)) else as.character(cd$dt[[cc$tile]][rows])
  if (is.null(well)) well <- names(sort(table(wl), decreasing = TRUE))[1L]
  inw <- wl == well
  if (!any(inw)) return(cd_placeholder(sprintf("Well %s has no cell with coordinates.", well)))
  if (is.null(field)) field <- names(sort(table(fl[inw]), decreasing = TRUE))[1L]
  sel <- rows[inw & fl == field]
  if (length(sel) < 5L)
    return(cd_placeholder(sprintf("Field %s of well %s holds too few cells to draw.", field, well)))
  X <- cd_feature_values(cd, sel, features)
  # Strip names in plain words with the type first (R/00_describe.R):
  # "[Morph] Granularity at scale 8 - Actin stain", "[Stain] Actin stain -
  # total stain signal in the whole cell". The old "Actin [cellpaint]" did
  # not say whether a panel was a morphology measure or a stain total.
  nm <- make.unique(cd_feature_strip(features, cd, width = 28L), sep = " #")
  long <- do.call(rbind, lapply(seq_along(features), function(j) {
    v <- X[, j]
    s <- stats::sd(v, na.rm = TRUE)
    z <- if (is.finite(s) && s > 0) (v - mean(v, na.rm = TRUE)) / s else rep(0, length(v))
    data.frame(X = as.numeric(cd$dt[[cc$x]][sel]), Y = as.numeric(cd$dt[[cc$y]][sel]),
               Z = pmax(-2.5, pmin(2.5, z)), Panel = nm[j], stringsAsFactors = FALSE)
  }))
  long$Panel <- factor(long$Panel, levels = unique(nm))
  cond <- as.character(as.data.frame(cd$wells)$WellLabel[match(well, cd$wells$Well)])
  p <- ggplot2::ggplot(long, ggplot2::aes(X, Y, colour = Z)) +
    ggplot2::geom_point(size = 0.9, alpha = 0.9) +
    ggplot2::scale_colour_gradient2(low = COL_SIG_DOWN, mid = "grey88", high = COL_SIG_UP,
                                    midpoint = 0, limits = c(-2.5, 2.5),
                                    name = "z within\nthe field") +
    ggplot2::coord_fixed() +
    ggplot2::facet_wrap(~ Panel, ncol = cd_field_panel_cols(length(features))) +
    ggplot2::labs(
      x = sprintf("x (%s)", cc$unit), y = sprintf("y (%s)", cc$unit),
      title = title %||% sprintf("Well %s (%s), field %s: %d features where the cells are",
                                 well, cond, field, length(features)),
      subtitle = cd_wrap(paste0("Shown: ", cd_feature_mix(features, cd), "."), 110),
      caption = cd_wrap(sprintf(paste(
        "Each dot is one of the %s cells of this imaging field, at its measured",
        "position (the field's own coordinates, not the stitched display),",
        "coloured by that cell's measured value. These are per-cell values,",
        "not microscope images: the images are on the Spatial Images tab. Each",
        "panel is scaled to its own feature (z within the field, clipped at",
        "+-2.5), so colour shows where a feature is high, not how it compares",
        "with another feature."), cd_n(length(sel))), 110)) +
    cd_theme() +
    ggplot2::theme(strip.text = ggplot2::element_text(size = 9, hjust = 0, lineheight = 0.95),
                   axis.text = ggplot2::element_text(size = 7),
                   plot.title.position = "plot", plot.caption.position = "plot")
  attr(p, "cd_features") <- features
  attr(p, "cd_where") <- list(well = well, field = field, condition = cond, cells = length(sel))
  p
}

#' A contrast's top targets, one field from each arm, on a scale shared
#' within each target so the two arms can be compared by colour.
cd_contrast_spatial_plot <- function(cd, de, n = 4L) {
  cc <- cd_spatial_cols(cd)
  if (is.null(cc) || !cd_has_norm(cd)) return(cd_placeholder(
    "Spatial maps of the top targets need cell coordinates and normalized values."))
  tb <- de$table[is.finite(de$table$FDR), ]
  tb <- tb[order(tb$FDR, -abs(tb$log2FC)), ]
  feats <- paste0(tb$Assay, ":", tb$Feature)
  feats <- feats[sub(":.*$", "", feats) %in% names(cd$norm$assays)]
  feats <- utils::head(unique(feats), n)
  if (!length(feats)) return(cd_placeholder("No tested target has normalized per-cell values."))
  des <- as.data.frame(de$design); m <- de$meta
  arm_well <- function(lv) {
    w <- as.character(des$Well[des$Usable & as.character(des[[m$group]]) == lv])
    w[which.max(des$CellsKept[match(w, des$Well)])]
  }
  rows <- intersect(cd_cell_index(cd), cd$norm$cells)
  wl <- as.character(cd$dt$Well[rows])
  fl <- if (is.na(cc$tile)) rep("all", length(rows)) else as.character(cd$dt[[cc$tile]][rows])
  parts <- list()
  for (lv in c(m$alt, m$ref)) {
    w <- arm_well(lv)
    if (!length(w)) next
    f <- names(sort(table(fl[wl == w]), decreasing = TRUE))[1L]
    sel <- rows[wl == w & fl == f]
    X <- cd_feature_values(cd, sel, feats)
    for (j in seq_along(feats))
      parts[[paste(lv, j)]] <- data.frame(
        X = as.numeric(cd$dt[[cc$x]][sel]), Y = as.numeric(cd$dt[[cc$y]][sel]),
        V = X[, j], Feature = feats[j],
        Arm = sprintf("%s\nwell %s, field %s", lv, w, f), stringsAsFactors = FALSE)
  }
  d <- do.call(rbind, parts)
  if (is.null(d) || !nrow(d)) return(cd_placeholder("Neither arm has a field to draw."))
  # shared scale within a target: z against the two fields pooled
  d$Z <- stats::ave(d$V, d$Feature, FUN = function(v) {
    s <- stats::sd(v, na.rm = TRUE)
    if (is.finite(s) && s > 0) pmax(-2.5, pmin(2.5, (v - mean(v, na.rm = TRUE)) / s)) else 0 * v
  })
  lab <- tb$Label[match(feats, paste0(tb$Assay, ":", tb$Feature))]
  fc <- tb$log2FC[match(feats, paste0(tb$Assay, ":", tb$Feature))]
  # Wrapped one label at a time: cd_wrap() joins a vector into ONE
  # string, which put every target's name on every row. A break is
  # allowed after "_" so a long pair name does not widen the strip.
  wrap1 <- function(s) gsub("_ ", "_", cd_wrap(gsub("_", "_ ", s), 16))
  tl <- sprintf("%s\n(%s)\nlog2FC %.2f", vapply(lab, wrap1, character(1)),
                sub(":.*$", "", feats), fc)
  d$Target <- factor(tl[match(d$Feature, feats)], levels = tl)
  d$Arm <- factor(d$Arm, levels = unique(d$Arm))
  ggplot2::ggplot(d, ggplot2::aes(X, Y, colour = Z)) +
    ggplot2::geom_point(size = 0.7, alpha = 0.9) +
    ggplot2::scale_colour_gradient2(low = COL_SIG_DOWN, mid = "grey88", high = COL_SIG_UP,
                                    midpoint = 0, limits = c(-2.5, 2.5),
                                    name = "z, both\nfields pooled") +
    ggplot2::coord_fixed() +
    ggplot2::facet_grid(Target ~ Arm) +
    ggplot2::labs(x = sprintf("x (%s)", cc$unit), y = sprintf("y (%s)", cc$unit),
                  title = sprintf("Top targets of %s vs %s, where the cells are", m$alt, m$ref),
                  caption = cd_wrap(paste(
                    "One imaging field from the most populous well of each arm, at",
                    "measured positions. Within a row the colour scale is shared by",
                    "the two fields (z against both pooled), so a field that is",
                    "redder carries more of that target. One field per arm",
                    "illustrates a call; the test itself is over wells."), 104)) +
    cd_theme() +
    ggplot2::theme(strip.text.y = ggplot2::element_text(size = 7, angle = 0),
                   strip.text.x = ggplot2::element_text(size = 7.5),
                   axis.text = ggplot2::element_text(size = 6),
                   plot.title.position = "plot", plot.caption.position = "plot")
}
