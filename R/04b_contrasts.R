# =====================================================================
# TetonFlow :: R/04b_contrasts.R
#
# Well-level contrasts beyond the per-assay pseudobulk of R/04_de.R.
#
# Every function here keeps the rule R/04_de.R is built on: the WELL is
# the replicate. A per-cell test answers "do these cells differ", which
# at thousands of cells is yes for almost anything; the claim a
# comparison makes is about the condition, and the wells are what
# replicate a condition. So each readout is summarised per well first
# and the wells are tested:
#
#   cd_de_by_cluster    the assay contrast repeated inside each cluster,
#                       on pseudobulk of that cluster's cells per well.
#                       A cluster is tested only where both arms have
#                       enough wells holding enough of its cells; the
#                       others are listed with the reason.
#   cd_de_states        cell-state shares per well, quasi-binomial --
#                       the composition engine applied to the
#                       annotation's labels instead of the clusters.
#   cd_de_modules       module scores averaged per well, moderated t.
#   cd_de_morphology    morphology medians per well, moderated t; on a
#                       log2 scale where the feature is positive, and
#                       linear otherwise, with the scale in the table.
#
# and the per-well tables a comparison is read from:
#
#   cd_pseudobulk_pca            the wells in one PCA across assays
#   cd_cluster_props_by_well     cluster shares, one row per well
#   cd_module_scores_by_well     module scores, one row per well
#   cd_features_by_well          the top DE targets' values per well
#   cd_de_summary                counts of calls per assay
#   cd_contrast_confounding      do the two arms share a plate or run?
#
# Significance is the FDR; the effect size is its own column and never
# decides what is reported.
# =====================================================================

# A cluster's cells in a well, below which that well is not a replicate
# of the cluster; and how many such wells each arm needs.
CD_DEC_MIN_CELLS <- .env_int("TETONDAVIS_DEC_MIN_CELLS", 10L)
CD_DEC_MIN_WELLS <- .env_int("TETONDAVIS_DEC_MIN_WELLS", 2L)

# Usable wells per arm.
.cd_arm_wells <- function(design, group, ref, alt) {
  d <- design[design$Usable %||% TRUE & !is.na(design[[group]]), , drop = FALSE]
  list(ref = as.character(d$Well[as.character(d[[group]]) == ref]),
       alt = as.character(d$Well[as.character(d[[group]]) == alt]))
}

# ---------------------------------------------------------------------
# 1. Differential analysis inside each cluster
# ---------------------------------------------------------------------
cd_de_by_cluster <- function(cd, group, ref, alt, assays = NULL,
                             compartment = "cell",
                             min_cells = CD_DEC_MIN_CELLS,
                             min_wells = CD_DEC_MIN_WELLS,
                             size = "ratio", shrink = TRUE,
                             progress = NULL) {
  if (!cd_has_emb(cd)) cd_stop("per-cluster analysis needs clusters")
  if (identical(ref, alt)) cd_stop("pick two different groups")
  des <- cd_well_design(cd, min_cells = 1L)
  if (!group %in% names(des)) cd_stop("the design has no column ", group)
  av <- cd_assays(cd)
  assays <- intersect(assays %||% av$assay, av$assay)
  if (!length(assays)) cd_stop("no assay selected")
  cl <- as.character(cd$emb$clusters)
  rows <- cd$emb$cells
  wl <- as.character(cd$dt$Well)
  grp_of <- stats::setNames(as.character(des[[group]]), as.character(des$Well))
  qc <- cd$keep %||% rep(TRUE, nrow(cd$dt))
  out <- list(); skip <- list()
  for (k in sort_clusters(unique(cl))) {
    # This cluster's QC-passing cells, in wells that carry a group.
    cells <- rows[cl == k]
    cells <- cells[qc[cells] & !is.na(grp_of[wl[cells]])]
    n <- table(wl[cells])
    ok_w <- names(n)[n >= min_cells]
    nr <- sum(grp_of[ok_w] == ref); na <- sum(grp_of[ok_w] == alt)
    if (nr < min_wells || na < min_wells) {
      skip[[k]] <- data.frame(Cluster = k, Cells = length(cells),
                              WellsRef = nr, WellsAlt = na,
                              Reason = sprintf(paste("fewer than %d well(s) per arm",
                                                     "holding %d+ of its cells"),
                                               min_wells, min_cells),
                              stringsAsFactors = FALSE)
      next
    }
    if (!is.null(progress)) progress(sprintf("cluster %s", k))
    for (a in assays) {
      pb <- tryCatch(cd_pseudobulk(cd, a, compartment, min_cells = min_cells,
                                   cells = cells), error = function(e) e)
      tb <- if (inherits(pb, "error")) pb else tryCatch(
        if (identical(pb$type, "counts"))
          cd_de_counts(pb, des, group, ref, alt, size = size, shrink = shrink)
        else cd_de_limma(pb, des, group, ref, alt),
        error = function(e) e)
      if (inherits(tb, "error")) {
        skip[[paste(k, a)]] <- data.frame(Cluster = k, Cells = length(cells),
                                          WellsRef = nr, WellsAlt = na,
                                          Reason = paste0(a, ": ", conditionMessage(tb)),
                                          stringsAsFactors = FALSE)
        next
      }
      eng <- sprintf("%s, %s", attr(tb, "engine"), attr(tb, "fit"))
      data.table::set(tb, j = "Cluster", value = k)
      data.table::set(tb, j = "Assay", value = a)
      data.table::set(tb, j = "Cells", value = length(cells))
      data.table::set(tb, j = "WellsRef", value = nr)
      data.table::set(tb, j = "WellsAlt", value = na)
      data.table::set(tb, j = "Engine", value = eng)
      out[[paste(k, a)]] <- tb
    }
  }
  res <- if (length(out)) data.table::rbindlist(out, fill = TRUE) else
    data.table::data.table(Cluster = character(0), Assay = character(0),
                           Feature = character(0), Label = character(0),
                           log2FC = numeric(0), P = numeric(0), FDR = numeric(0))
  # FDR is within one cluster and assay, because each is its own fit.
  # FDRAll is BH over every row of the table, for a reader scanning
  # across clusters for the best hits. It is NOT uniformly larger: BH
  # over a bigger set can lower an adjusted p-value when the added
  # tests are strong, so neither column is "the conservative one".
  res[, FDRAll := stats::p.adjust(P, "BH")]
  front <- intersect(c("Cluster", "Assay", "Feature", "Label", "BaseMean", "log2FC",
                       "SE", "Stat", "P", "FDR", "FDRAll", "Cells", "WellsRef",
                       "WellsAlt", "Engine"), names(res))
  data.table::setcolorder(res, front)
  data.table::setorderv(res, c("Cluster", "FDR", "P"), na.last = TRUE)
  data.table::setattr(res, "skipped", if (length(skip))
    do.call(rbind, skip) else data.frame())
  data.table::setattr(res, "min_cells", min_cells)
  data.table::setattr(res, "min_wells", min_wells)
  data.table::setattr(res, "contrast", list(group = group, ref = ref, alt = alt))
  res[]
}

# ---------------------------------------------------------------------
# 2. Shares per well: clusters, cell states, cell-cycle phase
# ---------------------------------------------------------------------
# The composition engine, for any per-cell label. One quasi-binomial GLM
# per label on the per-well counts in and out of it, fitted over every
# group in the design and read at the contrast coefficient; the
# dispersion is estimated from the wells, because cells in a well are
# correlated and binomial standard errors would make every shift look
# significant.
.cd_de_shares <- function(lab, well, design, group, ref, alt,
                          min_cells = CLUSTER_MIN_CELLS, what = "Cluster") {
  d <- design[(design$Usable %||% TRUE) & !is.na(design[[group]]), , drop = FALSE]
  keep <- well %in% as.character(d$Well) & !is.na(lab)
  if (!any(keep)) cd_stop("no labelled cell falls in a usable well")
  tb <- table(factor(well[keep], levels = as.character(d$Well)),
              droplevels(factor(lab[keep])))
  tot <- rowSums(tb)
  g <- stats::relevel(factor(as.character(d[[group]])), ref = ref)
  if (!alt %in% levels(g)) cd_stop(alt, " has no usable well in this design")
  coefname <- paste0("g", alt)
  # A label is testable only if the two contrasted groups hold enough
  # cells to put a fraction in each well. Below the floor the model is
  # fitting one or two cells spread over a dozen wells, and -- the part
  # that actually costs something -- every such label enters the BH
  # denominator and pushes real shifts out of significance. They are
  # dropped before the adjustment and the count is disclosed.
  inpair <- as.character(g) %in% c(ref, alt)
  ccells <- colSums(tb[inpair, , drop = FALSE])
  keepcl <- names(ccells)[ccells >= min_cells]
  n_small <- ncol(tb) - length(keepcl)
  # tot stays the well's full labelled count: a fraction is over every
  # cell in the well, not only the cells in tested labels.
  tb <- tb[, keepcl, drop = FALSE]
  rows <- lapply(colnames(tb), function(j) {
    y <- as.integer(tb[, j]); n <- as.integer(tot)
    frac <- function(lv) {
      i <- which(as.character(g) == lv)
      if (!length(i)) NA_real_ else sum(y[i]) / sum(n[i])
    }
    fa <- frac(alt); fr <- frac(ref)
    fit <- try(suppressWarnings(stats::glm(
      cbind(y, n - y) ~ g, family = stats::quasibinomial)), silent = TRUE)
    co <- if (inherits(fit, "try-error")) NULL else {
      s <- summary(fit)$coefficients
      if (coefname %in% rownames(s)) s[coefname, ] else NULL
    }
    # A label seen in only one of the two groups separates: the odds
    # ratio is unbounded and the Wald p-value is meaningless. Kept in
    # the table and flagged rather than dropped, because "absent in the
    # control" is usually the most interesting row on the page.
    sep <- isTRUE(fa == 0 || fr == 0 || is.na(fa) || is.na(fr))
    data.table::data.table(
      .lab = j,
      Cells = sum(y[as.character(g) %in% c(ref, alt)]),
      FracRef = fr, FracAlt = fa,
      log2FC = if (is.null(co) || sep) NA_real_ else co[[1L]] / log(2),
      SE = if (is.null(co) || sep) NA_real_ else co[[2L]] / log(2),
      Stat = if (is.null(co) || sep) NA_real_ else co[[3L]],
      P = if (is.null(co) || sep) NA_real_ else co[[4L]],
      Dispersion = if (inherits(fit, "try-error")) NA_real_
                   else summary(fit)$dispersion,
      Separated = sep)
  })
  out <- if (length(rows)) data.table::rbindlist(rows) else
    data.table::data.table(
      .lab = character(0), Cells = integer(0),
      FracRef = numeric(0), FracAlt = numeric(0), log2FC = numeric(0),
      SE = numeric(0), Stat = numeric(0), P = numeric(0),
      Dispersion = numeric(0), Separated = logical(0))
  data.table::setnames(out, ".lab", what)
  out$FDR <- stats::p.adjust(out$P, "BH")
  out[, `:=`(WellsRef = sum(as.character(g) == ref), WellsAlt = sum(as.character(g) == alt))]
  data.table::setorder(out, P, na.last = TRUE)
  # The per-well fractions the model was fitted on, kept so a figure can
  # show the wells rather than only the verdict.
  wf <- data.table::data.table(
    Well = rep(rownames(tb), times = ncol(tb)),
    .lab = rep(colnames(tb), each = nrow(tb)),
    Cells = as.integer(tb),
    Total = rep(as.integer(tot), times = ncol(tb)))
  data.table::setnames(wf, ".lab", what)
  wf$Frac <- ifelse(wf$Total > 0, wf$Cells / wf$Total, NA_real_)
  wf$Group <- as.character(g)[match(wf$Well, as.character(d$Well))]
  data.table::setattr(out, "wells", wf)
  data.table::setattr(out, "engine", "quasi-binomial GLM")
  data.table::setattr(out, "cells", sum(keep))
  data.table::setattr(out, "small", n_small)
  data.table::setattr(out, "min_cells", min_cells)
  out
}

# Cell-state (or cell-cycle phase) shares per well. The labels are the
# annotation page's, applied to the embedded cells.
cd_de_states <- function(cd, group, ref, alt, column = "cellstate",
                         min_cells = CLUSTER_MIN_CELLS) {
  if (!column %in% names(cd$dt) || all(is.na(cd$dt[[column]])))
    cd_stop(sprintf("no %s labels on this run -- apply the cell-state annotation first",
                    if (identical(column, "phase")) "cell-cycle" else "cell-state"))
  v <- as.character(cd$dt[[column]])
  qc <- cd$keep %||% rep(TRUE, nrow(cd$dt))
  i <- which(!is.na(v) & qc)
  des <- cd_well_design(cd)
  .cd_de_shares(v[i], as.character(cd$dt$Well[i]), des, group, ref, alt,
                min_cells = min_cells,
                what = if (identical(column, "phase")) "Phase" else "State")
}

# ---------------------------------------------------------------------
# 3. Per-cell values summarised per well, then a moderated t
# ---------------------------------------------------------------------
# A pseudobulk-shaped list around a features x wells matrix, so the
# continuous engine in R/04_de.R can test it unchanged.
.cd_pb_like <- function(M, labels = rownames(M), logged = FALSE,
                        assay = "custom", cells = NULL) {
  list(mat = M, cells = cells %||% attr(M, "cells"), targets = rownames(M),
       labels = labels, type = "continuous", logged = logged, assay = assay,
       compartment = "cell")
}

# Wells usable for a contrast: enough QC-passing cells, and a group.
.cd_usable_wells <- function(cd, group, min_cells = CD_DE_MIN_WELL) {
  des <- cd_well_design(cd, min_cells)
  des$Well[des$Usable & !is.na(des[[group]])]
}

# Module scores, averaged per well. The scores are the markers page's
# when it has computed them; otherwise the built-in signalling modules
# are scored here with the same function, so a batch comparison never
# silently omits modules.
cd_de_modules <- function(cd, group, ref, alt, min_cells = CD_DE_MIN_WELL,
                          S = NULL) {
  if (!cd_has_emb(cd)) cd_stop("module scores need the clustering's cells")
  S <- S %||% cd$scores %||% cd_default_module_scores(cd)
  if (is.null(S) || !ncol(S)) cd_stop("no module has two or more measured members")
  use <- .cd_usable_wells(cd, group, min_cells)
  w <- as.character(cd$dt$Well[cd$emb$cells])
  qc <- (cd$keep %||% rep(TRUE, nrow(cd$dt)))[cd$emb$cells]
  ok <- qc & w %in% use
  idx <- split(which(ok), factor(w[ok], levels = sort_clusters(use)))
  idx <- idx[lengths(idx) > 0L]
  M <- vapply(idx, function(ii) colMeans(S[ii, , drop = FALSE], na.rm = TRUE),
              numeric(ncol(S)))
  if (is.null(dim(M))) M <- matrix(M, nrow = 1L, dimnames = list(colnames(S), names(idx)))
  rownames(M) <- colnames(S)
  labs <- (attr(S, "labels") %||% stats::setNames(colnames(S), colnames(S)))[colnames(S)]
  labs[is.na(labs) | !nzchar(labs)] <- colnames(S)[is.na(labs) | !nzchar(labs)]
  des <- cd_well_design(cd, min_cells)
  res <- cd_de_limma(.cd_pb_like(M, labels = unname(labs), assay = "module",
                                 cells = lengths(idx)), des, group, ref, alt)
  arms <- .cd_arm_wells(des, group, ref, alt)
  mr <- rowMeans(M[, intersect(arms$ref, colnames(M)), drop = FALSE])
  ma <- rowMeans(M[, intersect(arms$alt, colnames(M)), drop = FALSE])
  sizes <- attr(S, "sizes") %||% stats::setNames(rep(NA_integer_, ncol(S)), colnames(S))
  res[, `:=`(Size = as.integer(sizes[Feature]), MeanRef = unname(mr[Feature]),
             MeanAlt = unname(ma[Feature]),
             WellsRef = length(intersect(arms$ref, colnames(M))),
             WellsAlt = length(intersect(arms$alt, colnames(M))))]
  data.table::setnames(res, c("Feature", "log2FC"), c("Module", "Diff"))
  data.table::setcolorder(res, c("Module", "Label", "Size", "MeanRef", "MeanAlt",
                                 "Diff", "SE", "Stat", "P", "FDR", "WellsRef", "WellsAlt"))
  data.table::setattr(res, "method", attr(S, "method") %||% "module score")
  data.table::setattr(res, "wells", M)
  data.table::setorderv(res, c("FDR", "P"), na.last = TRUE)
  res[]
}

# The built-in signalling modules, scored on the run when the markers
# page has not scored any.
cd_default_module_scores <- function(cd) {
  # The normalised features, named "assay:target" -- the names the
  # scoring function matches set members against, and the same list the
  # markers page offers.
  f <- tryCatch(cd_assay_features(cd), error = function(e) character(0))
  if (!length(f)) return(NULL)
  sets <- tryCatch(cd_signature_list(f, labels = cd_feature_labels(cd, f),
                                     genes = cd_feature_genes(cd, f)),
                   error = function(e) list())
  if (!length(sets)) return(NULL)
  tryCatch(cd_module_score(cd, sets, method = "ucell"), error = function(e) NULL)
}

# Morphology medians per well. A median, not a mean: morphology
# features are heavy-tailed and a handful of mis-segmented giants moves
# a well's mean. Positive features are compared on a log2 scale (the
# difference is a log ratio, which is how a size change is read); the
# rest, which can be negative, on their own scale. The two are fitted
# separately -- the variance trend means something different on each --
# and the FDR is taken over all of them together.
cd_de_morphology <- function(cd, group, ref, alt, features = NULL,
                             min_cells = CD_DE_MIN_WELL) {
  # The app's default families: Location_* holds coordinates, and a
  # contrast on where cells sit in their fields is a contrast on where
  # the fields fell (R/00_config.R, CD_MO_FAMILIES).
  cols <- features %||% cd_morph_cols(cd, CD_MO_FAMILIES)
  cols <- intersect(cols, names(cd$dt))
  if (!length(cols)) cd_stop("this run carries no morphology features")
  use <- .cd_usable_wells(cd, group, min_cells)
  qc <- cd$keep %||% rep(TRUE, nrow(cd$dt))
  rows <- which(qc & as.character(cd$dt$Well) %in% use)
  med <- cd$dt[rows, lapply(.SD, function(v) stats::median(as.numeric(v), na.rm = TRUE)),
               by = "Well", .SDcols = cols]
  wells <- as.character(med$Well)
  M <- t(as.matrix(med[, cols, with = FALSE]))
  colnames(M) <- wells
  M <- M[, sort_clusters(wells), drop = FALSE]
  ok <- apply(M, 1L, function(v) all(is.finite(v)) && stats::sd(v) > 0)
  M <- M[ok, , drop = FALSE]
  if (!nrow(M)) cd_stop("every morphology feature is constant or missing across wells")
  des <- cd_well_design(cd, min_cells)
  arms <- .cd_arm_wells(des, group, ref, alt)
  pos <- apply(M, 1L, function(v) all(v > 0))
  fits <- list(); failed <- list()
  for (sc in c("log2", "linear")) {
    sel <- if (sc == "log2") pos else !pos
    if (!any(sel)) next
    X <- if (sc == "log2") log2(M[sel, , drop = FALSE]) else M[sel, , drop = FALSE]
    r <- tryCatch(cd_de_limma(.cd_pb_like(X, assay = "morphology",
                                          logged = sc == "log2"),
                              des, group, ref, alt), error = function(e) e)
    if (inherits(r, "error")) {
      # Never dropped silently: the features and the reason are kept for
      # the page and the export log to report.
      failed[[sc]] <- data.frame(Scale = sc, Features = sum(sel),
                                 Reason = conditionMessage(r), stringsAsFactors = FALSE)
      next
    }
    r[, Scale := sc]
    fits[[sc]] <- r
  }
  if (!length(fits)) cd_stop("the morphology model could not be fitted: ",
                             paste(vapply(failed, `[[`, "", "Reason"), collapse = "; "))
  res <- data.table::rbindlist(fits, fill = TRUE)
  res[, FDR := stats::p.adjust(P, "BH")]
  mr <- rowMeans(M[, intersect(arms$ref, colnames(M)), drop = FALSE])
  ma <- rowMeans(M[, intersect(arms$alt, colnames(M)), drop = FALSE])
  res[, `:=`(MedianRef = unname(mr[Feature]), MedianAlt = unname(ma[Feature]),
             WellsRef = length(intersect(arms$ref, colnames(M))),
             WellsAlt = length(intersect(arms$alt, colnames(M))))]
  res[, Ratio := ifelse(Scale == "log2", MedianAlt / MedianRef, NA_real_)]
  res[, Label := cd_morph_label(cd, Feature)]
  data.table::setnames(res, "log2FC", "Diff")
  data.table::setcolorder(res, c("Feature", "Label", "Scale", "MedianRef", "MedianAlt",
                                 "Ratio", "Diff", "SE", "Stat", "P", "FDR",
                                 "WellsRef", "WellsAlt"))
  res[, c("BaseMean") := NULL]
  data.table::setorderv(res, c("FDR", "P"), na.last = TRUE)
  data.table::setattr(res, "wells", M)
  data.table::setattr(res, "n_features", nrow(M))
  data.table::setattr(res, "failed", if (length(failed)) do.call(rbind, failed) else NULL)
  res[]
}

# ---------------------------------------------------------------------
# 4. The wells as a whole
# ---------------------------------------------------------------------
# One PCA of the wells across every assay. Count assays enter as
# log2 CPM of the well's sums, continuous ones as their well means. Each
# feature is standardised across wells and each assay block is weighted
# by 1/sqrt(its feature count), so every assay carries the same total
# variance -- otherwise an RNA panel of hundreds of targets would be the
# whole PCA and 25 phospho targets would not register.
cd_pseudobulk_pca <- function(cd, assays = NULL, min_cells = CD_DE_MIN_WELL) {
  av <- cd_assays(cd)
  assays <- intersect(assays %||% av$assay, av$assay)
  blocks <- list(); nfeat <- integer(0)
  for (a in assays) {
    pb <- tryCatch(cd_pseudobulk(cd, a, "cell", min_cells), error = function(e) NULL)
    if (is.null(pb)) next
    M <- pb$mat
    if (identical(pb$type, "counts")) {
      lib <- colSums(M); lib[lib <= 0] <- NA
      M <- log2(sweep(M, 2L, lib, "/") * 1e6 + 1)
    }
    ok <- apply(M, 1L, function(v) all(is.finite(v)) && stats::sd(v) > 0)
    M <- M[ok, , drop = FALSE]
    if (nrow(M) < 2L) next
    rownames(M) <- paste0(a, ":", rownames(M))
    blocks[[a]] <- M; nfeat[a] <- nrow(M)
  }
  if (!length(blocks)) cd_stop("no assay has two or more variable features across wells")
  wells <- Reduce(intersect, lapply(blocks, colnames))
  if (length(wells) < 3L) cd_stop("a PCA of the wells needs at least three usable wells")
  Z <- do.call(rbind, lapply(blocks, function(M) {
    M <- M[, wells, drop = FALSE]
    (M - rowMeans(M)) / apply(M, 1L, stats::sd) / sqrt(nrow(M))
  }))
  pc <- stats::prcomp(t(Z), center = FALSE, scale. = FALSE)
  var <- pc$sdev^2 / sum(pc$sdev^2)
  k <- min(4L, ncol(pc$x))
  des <- as.data.frame(cd_well_design(cd, min_cells))
  sc <- data.table::data.table(Well = wells, pc$x[, seq_len(k), drop = FALSE])
  m <- match(wells, as.character(des$Well))
  sc[, Condition := as.character(des$WellLabel[m])]
  sc[, Replicate := des$Replicate[m]]
  for (cv in intersect(c("Plate", "Run"), names(des))) sc[[cv]] <- as.character(des[[cv]][m])
  sc[, Cells := des$CellsKept[m]]
  ld <- data.table::data.table(Feature = rownames(pc$rotation),
                               pc$rotation[, seq_len(k), drop = FALSE])
  ld[, Assay := sub(":.*$", "", Feature)]
  list(scores = sc, var = var[seq_len(k)], loadings = ld, features = nfeat,
       assays = names(blocks), wells = wells)
}

# Cluster shares per well, every cluster and every well.
cd_cluster_props_by_well <- function(cd) {
  if (!cd_has_emb(cd)) cd_stop("cluster proportions need clusters")
  w <- as.character(cd$dt$Well[cd$emb$cells])
  tb <- table(Well = w, Cluster = as.character(cd$emb$clusters))
  d <- data.table::as.data.table(tb)
  data.table::setnames(d, "N", "Cells")
  d[, Total := sum(Cells), by = Well]
  d[, Frac := ifelse(Total > 0, Cells / Total, NA_real_)]
  wl <- as.data.frame(cd$wells)
  d[, Condition := as.character(wl$WellLabel[match(Well, wl$Well)])]
  d[, Cluster := factor(Cluster, levels = sort_clusters(unique(Cluster)))]
  data.table::setorderv(d, c("Well", "Cluster"))
  d[]
}

# Module scores per well, long.
cd_module_scores_by_well <- function(cd, S = NULL) {
  if (!cd_has_emb(cd)) cd_stop("module scores need the clustering's cells")
  S <- S %||% cd$scores %||% cd_default_module_scores(cd)
  if (is.null(S)) cd_stop("no module has two or more measured members")
  w <- as.character(cd$dt$Well[cd$emb$cells])
  qc <- (cd$keep %||% rep(TRUE, nrow(cd$dt)))[cd$emb$cells]
  d <- data.table::data.table(Well = w[qc], S[qc, , drop = FALSE])
  m <- d[, c(list(Cells = .N), lapply(.SD, mean, na.rm = TRUE)), by = Well]
  long <- data.table::melt(m, id.vars = c("Well", "Cells"), variable.name = "Module",
                           value.name = "Score", variable.factor = FALSE)
  labs <- attr(S, "labels") %||% stats::setNames(colnames(S), colnames(S))
  sizes <- attr(S, "sizes") %||% stats::setNames(rep(NA_integer_, ncol(S)), colnames(S))
  long[, `:=`(Label = unname(labs[Module]), Size = as.integer(sizes[Module]))]
  wl <- as.data.frame(cd$wells)
  long[, Condition := as.character(wl$WellLabel[match(Well, wl$Well)])]
  data.table::setcolorder(long, c("Module", "Label", "Size", "Well", "Condition",
                                  "Cells", "Score"))
  data.table::setorderv(long, c("Module", "Well"))
  long[]
}

# The top DE targets' values in every well of the two arms, the table a
# reader checks a call against: log2 CPM for a count assay, the well
# mean otherwise. Columns are named well_condition.
# A pseudobulk matrix on the scale wells are compared on: counts as log2
# counts per million of the well's own total -- the depth divided out,
# as the model does -- and a continuous assay as its well mean. One
# definition, used by the per-well tables and the well heatmap alike, so
# a contrast's well values read the same wherever they appear.
.cd_well_scale <- function(pb) {
  M <- pb$mat
  if (identical(pb$type, "counts")) {
    lib <- colSums(M); lib[lib <= 0] <- NA
    M <- log2(sweep(M, 2L, lib, "/") * 1e6 + 1)
  }
  M
}
.cd_well_scale_name <- function(pb) if (identical(pb$type, "counts")) "log2 CPM" else "well mean"

cd_features_by_well <- function(de, n = 20L, alpha = FDR_ALPHA) {
  if (is.null(de$table) || !nrow(de$table)) cd_stop("no differential result to read")
  m <- de$meta
  des <- as.data.frame(de$design)
  arm <- function(lv) as.character(des$Well[des$Usable & !is.na(des[[m$group]]) &
                                              as.character(des[[m$group]]) == lv])
  wells <- c(sort_clusters(arm(m$alt)), sort_clusters(arm(m$ref)))
  out <- list()
  for (a in names(de$pb)) {
    pb <- de$pb[[a]]
    t <- de$table[de$table$Assay == a, , drop = FALSE]
    t <- t[order(t$FDR, t$P, na.last = TRUE), , drop = FALSE]
    t <- utils::head(t, n)
    if (!nrow(t)) next
    M <- .cd_well_scale(pb)
    ww <- intersect(wells, colnames(M))
    V <- M[match(t$Feature, rownames(M)), ww, drop = FALSE]
    colnames(V) <- paste0(ww, "_", ifelse(ww %in% arm(m$alt), m$alt, m$ref))
    out[[a]] <- data.table::data.table(Assay = a, Feature = t$Feature, Label = t$Label,
                                       log2FC = t$log2FC, FDR = t$FDR,
                                       Significant = !is.na(t$FDR) & t$FDR < alpha,
                                       Scale = .cd_well_scale_name(pb), V)
  }
  data.table::rbindlist(out, fill = TRUE)
}

# One row per assay: how many targets were tested and called.
cd_de_summary <- function(de, alpha = FDR_ALPHA) {
  t <- data.table::as.data.table(de$table)
  if (!nrow(t)) return(data.table::data.table())
  m <- de$meta
  s <- t[, {
    o <- order(FDR, P, na.last = TRUE)
    sig <- !is.na(FDR) & FDR < alpha
    .(Tested = .N, Significant = sum(sig), Up = sum(sig & log2FC > 0),
      Down = sum(sig & log2FC < 0), TopFeature = Label[o[1]],
      TopLog2FC = log2FC[o[1]], TopFDR = FDR[o[1]])
  }, by = Assay]
  s[, `:=`(Contrast = sprintf("%s vs %s", m$alt, m$ref), Group = m$group,
           WellsRef = m$n_ref, WellsAlt = m$n_alt)]
  data.table::setcolorder(s, c("Contrast", "Group", "Assay", "WellsRef", "WellsAlt"))
  s[]
}

# Can the two arms be told apart from their plate or run? When every
# well of one arm sits on one plate and every well of the other on
# another, condition and plate are the same variable and no model can
# separate them. Reported on every row of a comparison, never silently.
cd_contrast_confounding <- function(cd, group, ref, alt) {
  des <- as.data.frame(cd_well_design(cd))
  by <- intersect(c("Run", "Plate"), names(des))
  by <- by[vapply(by, function(b) length(unique(stats::na.omit(des[[b]]))) > 1L,
                  logical(1))]
  if (!length(by)) return(list(confounded = FALSE, by = NA_character_,
                               detail = "one plate and one run"))
  for (b in by) {
    lr <- unique(stats::na.omit(as.character(des[[b]][as.character(des[[group]]) == ref])))
    la <- unique(stats::na.omit(as.character(des[[b]][as.character(des[[group]]) == alt])))
    if (length(lr) && length(la) && !length(intersect(lr, la)))
      return(list(confounded = TRUE, by = b,
                  detail = sprintf("%s is on %s %s and %s on %s %s", ref, tolower(b),
                                   paste(lr, collapse = ","), alt, tolower(b),
                                   paste(la, collapse = ","))))
  }
  list(confounded = FALSE, by = by[1], detail = sprintf("the two arms share a %s",
                                                        tolower(by[1])))
}
