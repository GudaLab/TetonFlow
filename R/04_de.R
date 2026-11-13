# =====================================================================
# TetonFlow :: R/04_de.R
#
# Differential analysis between conditions, with the WELL as the unit
# of replication.
#
# The cells in a well are not independent replicates: they share a
# plate position, a staining round, a segmentation pass and an imaging
# field. A test that treats 3,000 cells as 3,000 replicates answers
# "do these cells differ" -- at this n the answer is yes for nearly
# every target -- while the claim on the slide is about the condition.
# So every test here aggregates to the well first and tests wells.
#
# Three engines, chosen by what the readout IS rather than by what the
# modality is called:
#
#   probe counts (rna, protein, phospho) -> negative binomial (DESeq2)
#     on per-well count sums. These columns are per-cell probe counts:
#     small integers with a true zero, a mean-variance relationship,
#     and a per-well depth that has to be divided out. Verified rather
#     than assumed -- a class whose values are not non-negative
#     integers is routed to the continuous engine instead, because an
#     intensity table must never reach a negative-binomial fit.
#
#   continuous features (cell painting, morphology) -> moderated t
#     (limma) on per-well means of log values. There is no count to
#     model, and a few hundred correlated features is the regime
#     empirical-Bayes variance shrinkage was built for.
#
#   cluster composition -> quasi-binomial GLM on per-well cluster
#     fractions. A cluster's share of a well is a proportion, and the
#     cells behind it are correlated within the well, so the binomial
#     variance is far too small; the quasi-binomial dispersion is
#     estimated from the wells instead of assumed to be 1.
#
# Both parametric engines are fitted over ALL wells in the design and
# the requested contrast is extracted afterwards. Subsetting to the two
# groups first would discard the other wells' contribution to the
# dispersion and variance estimates, which in a two-replicate design is
# most of the information there is.
#
# Nothing here needs normalisation or clustering: pseudobulk is built
# from the raw per-cell columns, so a contrast can be tested straight
# after QC. Only the composition engine needs clusters.
# =====================================================================

# Probe classes whose per-cell values are counts by construction.
CD_DE_COUNT_CLASSES <- c("rna", "protein", "phospho")

# A well with a handful of surviving cells is not a replicate. Wells
# under this many QC-passing cells are dropped from the design and
# named in the run note.
CD_DE_MIN_WELL <- .env_int("TETONDAVIS_DE_MIN_WELL", 50L)

# Well-level columns that can never define a contrast: identifiers,
# plate geometry and the cell counts themselves.
CD_DE_SKIP_COLS <- c("Well", "Row", "Column", "Cells", "CellsKept",
                     "Usable", "CellDiameter")

# ---------------------------------------------------------------------
# 1. The design
# ---------------------------------------------------------------------

#' Well-level design table for the loaded run
#'
#' One row per well in the manifest, with the number of QC-passing
#' cells and whether the well clears the replicate floor.
#'
#' @param cd TetonFlow run object.
#' @param min_cells smallest usable well.
#' @return data.frame with the manifest columns plus CellsKept, Usable.
cd_well_design <- function(cd, min_cells = CD_DE_MIN_WELL) {
  if (is.null(cd) || is.null(cd$wells)) return(NULL)
  w <- as.data.frame(cd$wells, stringsAsFactors = FALSE)
  keep <- cd$keep %||% rep(TRUE, nrow(cd$dt))
  n <- table(as.character(cd$dt$Well)[keep])
  w$CellsKept <- as.integer(n[match(as.character(w$Well), names(n))])
  w$CellsKept[is.na(w$CellsKept)] <- 0L
  w$Usable <- w$CellsKept >= min_cells
  w[order(match(as.character(w$Well), sort_clusters(w$Well))), , drop = FALSE]
}

#' Well-level columns that could define a contrast
#'
#' A column qualifies when at least two of its levels hold at least
#' `min_wells` usable wells -- anything less cannot support a test with
#' the well as the replicate. Numeric columns with many distinct values
#' are treated as covariates, not factors.
#'
#' @return named character vector, names are UI labels.
cd_de_factors <- function(cd, min_cells = CD_DE_MIN_WELL, min_wells = 2L) {
  w <- cd_well_design(cd, min_cells)
  if (is.null(w)) return(character(0))
  w <- w[w$Usable, , drop = FALSE]
  if (!nrow(w)) return(character(0))
  out <- character(0)
  for (k in setdiff(names(w), CD_DE_SKIP_COLS)) {
    v <- w[[k]]
    if (all(is.na(v))) next
    u <- unique(as.character(v[!is.na(v)]))
    if (length(u) < 2L) next
    if (is.numeric(v) && length(u) > 8L) next
    tb <- table(as.character(v[!is.na(v)]))
    if (sum(tb >= min_wells) >= 2L) out <- c(out, k)
  }
  if (!length(out)) return(character(0))
  lab <- vapply(out, function(k) {
    n <- length(unique(w[[k]][!is.na(w[[k]])]))
    sprintf("%s (%d level%s)", k, n, if (n == 1L) "" else "s")
  }, character(1))
  stats::setNames(out, lab)
}

#' Levels of a contrast factor that have enough usable wells
#'
#' Natural-sorted, so a time course reads 0, 0.5, 1, 8, 24, 48 rather
#' than alphabetically.
cd_de_levels <- function(cd, group, min_cells = CD_DE_MIN_WELL,
                         min_wells = 2L) {
  w <- cd_well_design(cd, min_cells)
  if (is.null(w) || !group %in% names(w)) return(character(0))
  w <- w[w$Usable & !is.na(w[[group]]), , drop = FALSE]
  tb <- table(as.character(w[[group]]))
  sort_clusters(names(tb)[tb >= min_wells])
}

# ---------------------------------------------------------------------
# 2. Pseudobulk
# ---------------------------------------------------------------------

#' Is this assay a count readout?
#'
#' Class-driven with a data check: the probe classes are counts by
#' construction in Cells2Stats, but a run whose values are not
#' non-negative integers is reported as continuous so it cannot reach
#' the negative-binomial engine.
#'
#' @return "counts" or "continuous", or NA when the assay is absent.
cd_assay_scale <- function(cd, assay, compartment = "cell", n = 4000L) {
  cc <- cd_assay_cols(cd, assay, compartment)
  if (!length(cc)) return(NA_character_)
  if (!assay %in% CD_DE_COUNT_CLASSES) return("continuous")
  i <- seq_len(min(n, nrow(cd$dt)))
  v <- unlist(lapply(head(cc, 8L), function(x) cd$dt[[x]][i]), use.names = FALSE)
  v <- v[is.finite(v)]
  if (!length(v)) return("continuous")
  if (all(v >= 0) && all(abs(v - round(v)) < 1e-8)) "counts" else "continuous"
}

#' Aggregate an assay to one value per well
#'
#' Counts are summed -- a well's total is what a negative-binomial
#' model expects, with the depth handled by size factors downstream.
#' Continuous features are averaged on the log scale, which is the
#' geometric mean: intensity and area distributions have a long right
#' tail, and one bright cell should not carry the well. A feature with
#' negative values (a signed shape descriptor) is averaged untransformed
#' and the returned object says so.
#'
#' @param compartment one of "cell" or "nuclear"; never both at once,
#'   because the same target measured in two compartments shares a
#'   display label and would silently collide.
#' @return list(mat = features x wells, cells, targets, labels, type,
#'   logged, assay, compartment).
cd_pseudobulk <- function(cd, assay, compartment = "cell",
                          min_cells = CD_DE_MIN_WELL, type = NULL,
                          cells = NULL) {
  compartment <- match.arg(compartment, c("cell", "nuclear", "cytoplasm"))
  cc <- cd_assay_cols(cd, assay, compartment)
  if (!length(cc))
    cd_stop("no ", assay, " columns in the ", compartment, " compartment")
  type <- type %||% cd_assay_scale(cd, assay, compartment)
  qc <- cd$keep %||% rep(TRUE, nrow(cd$dt))
  if (is.null(cells)) {
    des <- cd_well_design(cd, min_cells)
    use <- des$Well[des$Usable]
  } else {
    # A subset of rows -- one cluster's cells, say. The well floor is
    # applied WITHIN the subset: a well with 3,000 cells of which 4 are
    # in this cluster is not a replicate of this cluster.
    sub <- rep(FALSE, nrow(cd$dt)); sub[cells] <- TRUE
    qc <- qc & sub
    n <- table(as.character(cd$dt$Well)[qc])
    use <- names(n)[n >= min_cells]
  }
  keep <- which(qc & as.character(cd$dt$Well) %in% as.character(use))
  if (!length(keep)) cd_stop("no well reaches ", min_cells, " cells")
  wf <- factor(as.character(cd$dt$Well)[keep],
               levels = sort_clusters(as.character(use)))

  logged <- FALSE
  if (identical(type, "counts")) {
    M <- vapply(cc, function(x)
      as.numeric(tapply(cd$dt[[x]][keep], wf, sum, na.rm = TRUE)),
      numeric(nlevels(wf)))
  } else {
    neg <- any(vapply(cc, function(x)
      any(cd$dt[[x]][keep] < 0, na.rm = TRUE), logical(1)))
    logged <- !neg
    M <- vapply(cc, function(x) {
      v <- cd$dt[[x]][keep]
      as.numeric(tapply(if (logged) log2(v + 1) else v, wf, mean, na.rm = TRUE))
    }, numeric(nlevels(wf)))
  }
  M[!is.finite(M)] <- if (identical(type, "counts")) 0 else NA_real_
  mat <- t(M)
  dimnames(mat) <- list(cc, levels(wf))
  list(mat = mat,
       cells = as.integer(table(wf)),
       targets = cc,
       labels = cd_feature_labels(cd, paste0(assay, ":", cc)),
       type = type, logged = logged, assay = assay,
       compartment = compartment)
}

# ---------------------------------------------------------------------
# 3. Engines
# ---------------------------------------------------------------------

# Group vector for the pseudobulk columns, releveled so `ref` is the
# baseline. Returned as a data.frame because both engines want colData.
.cd_de_coldata <- function(pb, design, group, ref) {
  d <- design[match(colnames(pb$mat), as.character(design$Well)), , drop = FALSE]
  d$cdgrp <- stats::relevel(factor(as.character(d[[group]])), ref = ref)
  d$cdcells <- pb$cells
  rownames(d) <- as.character(d$Well)
  d
}

#' Negative-binomial test on per-well count sums
#'
#' @param size "ratio" for DESeq2's median-of-ratios factors,
#'   "total" to divide by the well's total counts.
#' @param shrink shrink the fold changes toward zero.
#' @return data.table(Feature, Label, BaseMean, log2FC, SE, Stat, P,
#'   FDR) with attributes fit, size, shrunk.
cd_de_counts <- function(pb, design, group, ref, alt,
                         size = c("ratio", "total"), shrink = TRUE,
                         progress = NULL) {
  size <- match.arg(size)
  if (!requireNamespace("DESeq2", quietly = TRUE))
    cd_stop("DESeq2 is not installed; the count engine needs it")
  K <- round(pb$mat)
  storage.mode(K) <- "integer"
  d <- .cd_de_coldata(pb, design, group, ref)
  if (!alt %in% levels(d$cdgrp))
    cd_stop(alt, " has no usable well in this design")
  if (!is.null(progress)) progress("fitting dispersions")
  dds <- DESeq2::DESeqDataSetFromMatrix(K, d, design = ~ cdgrp)
  if (identical(size, "total")) {
    tot <- colSums(K)
    if (any(tot <= 0)) cd_stop("a well has no counts at all")
    DESeq2::sizeFactors(dds) <- tot / exp(mean(log(tot)))
  } else {
    # poscounts, not the plain median of ratios: a probe with a zero in
    # any well would otherwise drop out of the factor entirely, and at
    # 12-16% zeros that is most of the panel.
    dds <- DESeq2::estimateSizeFactors(dds, type = "poscounts")
  }
  # A targeted panel has tens of features, not thousands, and the
  # parametric dispersion trend regularly fails to converge on 25
  # points. Step down instead of failing, and record which fit held so
  # the figure caption can say it.
  fitted <- NULL; used <- NA_character_
  for (ft in c("parametric", "local", "mean")) {
    r <- try(suppressMessages(DESeq2::DESeq(dds, fitType = ft, quiet = TRUE)),
             silent = TRUE)
    if (!inherits(r, "try-error")) { fitted <- r; used <- ft; break }
  }
  if (is.null(fitted)) cd_stop("the dispersion fit did not converge")
  if (!is.null(progress)) progress("testing the contrast")
  ct <- c("cdgrp", alt, ref)
  res <- DESeq2::results(fitted, contrast = ct, independentFiltering = FALSE)
  shrunk <- FALSE
  if (isTRUE(shrink)) {
    sh <- try(suppressMessages(DESeq2::lfcShrink(fitted, contrast = ct,
                                                 type = "normal", res = res,
                                                 quiet = TRUE)), silent = TRUE)
    if (!inherits(sh, "try-error")) { res <- sh; shrunk <- TRUE }
  }
  out <- data.table::data.table(
    Feature = rownames(res),
    Label   = pb$labels[match(rownames(res), pb$targets)],
    BaseMean = as.numeric(res$baseMean),
    log2FC  = as.numeric(res$log2FoldChange),
    SE      = as.numeric(res$lfcSE),
    Stat    = as.numeric(res$stat %||% rep(NA_real_, nrow(res))),
    P       = as.numeric(res$pvalue),
    FDR     = as.numeric(res$padj))
  data.table::setattr(out, "engine", "DESeq2 (negative binomial)")
  data.table::setattr(out, "fit", used)
  data.table::setattr(out, "size", size)
  data.table::setattr(out, "shrunk", shrunk)
  out
}

#' Moderated t test on per-well means of continuous features
#'
#' Fitted over every group in the design with a means model, then the
#' contrast is extracted; eBayes borrows variance across features,
#' which is what makes a two-replicate design testable at all.
cd_de_limma <- function(pb, design, group, ref, alt, progress = NULL) {
  if (!requireNamespace("limma", quietly = TRUE))
    cd_stop("limma is not installed; the continuous engine needs it")
  X <- pb$mat
  d <- .cd_de_coldata(pb, design, group, ref)
  if (!alt %in% levels(d$cdgrp))
    cd_stop(alt, " has no usable well in this design")
  ok <- rowSums(is.finite(X)) == ncol(X) & apply(X, 1L, stats::sd) > 0
  if (!any(ok)) cd_stop("every feature is constant or missing across wells")
  X <- X[ok, , drop = FALSE]
  g <- factor(make.names(as.character(d$cdgrp)),
              levels = make.names(levels(d$cdgrp)))
  mm <- stats::model.matrix(~ 0 + g)
  colnames(mm) <- levels(g)
  if (!is.null(progress)) progress("fitting the linear model")
  fit <- limma::lmFit(X, mm)
  ct <- limma::makeContrasts(contrasts = paste0(make.names(alt), " - ",
                                                make.names(ref)),
                             levels = mm)
  # trend = TRUE: the variance of an intensity feature depends on its
  # level, so a flat prior would over-shrink the bright end. robust =
  # TRUE keeps one wild feature from setting the prior for all of them.
  fit2 <- limma::eBayes(limma::contrasts.fit(fit, ct), trend = TRUE,
                        robust = TRUE)
  tt <- limma::topTable(fit2, number = Inf, sort.by = "none")
  # Feature ids from the fitted matrix, not from topTable: with a single
  # feature topTable names its one row "1", and every lookup by name
  # downstream then misses it. sort.by = "none" keeps the input order,
  # so the matrix's row names line up with the table's rows.
  stopifnot(nrow(tt) == nrow(X))
  out <- data.table::data.table(
    Feature = rownames(X),
    Label   = pb$labels[match(rownames(X), pb$targets)],
    BaseMean = as.numeric(tt$AveExpr),
    log2FC  = as.numeric(tt$logFC),
    SE      = as.numeric(sqrt(fit2$s2.post) * fit2$stdev.unscaled[, 1L]),
    Stat    = as.numeric(tt$t),
    P       = as.numeric(tt$P.Value),
    FDR     = as.numeric(tt$adj.P.Val))
  data.table::setattr(out, "engine", "limma (moderated t)")
  data.table::setattr(out, "fit", if (isTRUE(pb$logged)) "log2 well means"
                                  else "untransformed well means")
  data.table::setattr(out, "size", "none")
  data.table::setattr(out, "shrunk", FALSE)
  out
}

#' Composition shift per cluster, well as the replicate
#'
#' One quasi-binomial GLM per cluster on the per-well counts in/out of
#' that cluster, fitted over the whole design and read at the contrast
#' coefficient. The dispersion is estimated, not assumed: cells in a
#' well are correlated, so binomial standard errors would be far too
#' small and every cluster would look significant.
#'
#' Clusters come from the embedding, so these fractions are over the
#' embedded cells -- a subsample of the run when the run is large.
cd_de_composition <- function(cd, design, group, ref, alt,
                              min_cells = CLUSTER_MIN_CELLS,
                              progress = NULL) {
  if (!cd_has_emb(cd)) cd_stop("cluster composition needs clusters")
  # The engine itself is shared with the cell-state and cell-cycle share
  # tests (.cd_de_shares, R/04b_contrasts.R), so the three readings of
  # "what fraction of a well is X" cannot drift apart.
  .cd_de_shares(cd$emb$clusters, as.character(cd$dt$Well[cd$emb$cells]),
                design, group, ref, alt, min_cells = min_cells, what = "Cluster")
}

# ---------------------------------------------------------------------
# 4. One contrast, every requested assay
# ---------------------------------------------------------------------

#' Run a contrast
#'
#' @param assays probe classes to test; defaults to every assay the run
#'   carries.
#' @param floor fold-change floor. Reported as a column, never used to
#'   filter -- a targeted panel compresses fold changes, and dropping
#'   rows under an effect-size cut hides the targets whose small,
#'   well-replicated shift is the actual finding.
#' @return list(table, comp, pb, meta) -- also assigned to cd$de by the
#'   module.
cd_de_run <- function(cd, group, ref, alt, assays = NULL,
                      compartment = "cell", size = "ratio", shrink = TRUE,
                      floor = 0.25, min_cells = CD_DE_MIN_WELL,
                      composition = TRUE, min_cluster = CLUSTER_MIN_CELLS,
                      progress = NULL) {
  if (is.null(cd) || is.null(cd$dt)) cd_stop("no run is loaded")
  if (identical(ref, alt)) cd_stop("pick two different groups")
  des <- cd_well_design(cd, min_cells)
  av <- cd_assays(cd)
  assays <- intersect(assays %||% av$assay, av$assay)
  if (!length(assays)) cd_stop("no assay selected")

  tabs <- list(); pbs <- list(); eng <- character(0)
  for (a in assays) {
    if (!is.null(progress)) progress(paste("pseudobulk:", a))
    pb <- cd_pseudobulk(cd, a, compartment, min_cells)
    ty <- pb$type
    tb <- if (identical(ty, "counts"))
      cd_de_counts(pb, des, group, ref, alt, size = size, shrink = shrink,
                   progress = progress)
    else
      cd_de_limma(pb, des, group, ref, alt, progress = progress)
    # set(), not $<- : the engine attributes are read back below and a
    # copying assignment would drop them.
    data.table::set(tb, j = "Assay", value = a)
    data.table::set(tb, j = "Scale", value = ty)
    tabs[[a]] <- tb; pbs[[a]] <- pb
    eng[[a]] <- sprintf("%s, %s", attr(tb, "engine"), attr(tb, "fit"))
  }
  tab <- data.table::rbindlist(tabs, fill = TRUE)
  # Significance is FDR. The fold-change floor is a reported column so
  # a reader can see which calls are also large, without it silently
  # deciding what is on the page.
  tab$PassesFloor <- is.finite(tab$log2FC) & abs(tab$log2FC) >= floor
  data.table::setcolorder(tab, c("Assay", "Feature", "Label", "Scale",
                                 "BaseMean", "log2FC", "SE", "Stat", "P",
                                 "FDR", "PassesFloor"))
  data.table::setorder(tab, FDR, P, na.last = TRUE)

  comp <- NULL
  if (isTRUE(composition) && cd_has_emb(cd)) {
    if (!is.null(progress)) progress("cluster composition")
    comp <- try(cd_de_composition(cd, des, group, ref, alt,
                                  min_cells = min_cluster), silent = TRUE)
    if (inherits(comp, "try-error")) comp <- NULL
  }
  dropped <- as.character(des$Well[!des$Usable])
  list(table = tab, comp = comp, pb = pbs, design = des,
       meta = list(group = group, ref = ref, alt = alt, assays = assays,
                   compartment = compartment, size = size, shrink = shrink,
                   floor = floor, min_cells = min_cells,
                   min_cluster = min_cluster, engines = eng,
                   wells = sum(des$Usable), dropped = dropped,
                   n_ref = sum(des$Usable & des[[group]] == ref),
                   n_alt = sum(des$Usable & des[[group]] == alt),
                   at = Sys.time()))
}

cd_has_de <- function(cd)
  !is.null(cd) && !is.null(cd[["de"]]) && !is.null(cd[["de"]]$table) &&
    nrow(cd[["de"]]$table) > 0L

#' The contrast as one readable string, for captions and file names.
cd_de_label <- function(de) {
  m <- de$meta
  sprintf("%s: %s vs %s%s", m$group, m$alt, m$ref,
          switch(m$compartment %||% "cell", nuclear = ", nuclear",
                 cytoplasm = ", cytoplasm", ""))
}
