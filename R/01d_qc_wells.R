# =====================================================================
# TetonFlow :: R/01d_qc_wells.R
#
# Per-well quality control: what the segmentation produced in each well,
# and which wells stand apart from the rest of the run.
#
# Segmentation QC summarises measurements the run already carries -- the
# cell and nuclear areas the instrument's own segmentation reported.
# Nothing here re-segments. A well whose segmentation went wrong is
# flagged and named; what to do with it is the user's decision.
#
#   cd_qc_matrix       one row per cell: area, nuclear area, assigned and
#                      ambient counts, guide call, tile address. Built
#                      here once and shared with the QC page.
#   cd_seg_qc_by_well  per well: anucleate share, shares under and over
#                      the area bounds, median nuclear:cell area ratio
#   cd_qc_wells        per well: every QC metric in one table
#   cd_qc_well_flags   robust z of each metric within the run; a well is
#                      flagged on any metric beyond |z| > 3.5
#
# Computed over EVERY segmented cell, before the cell filters: the
# filters remove exactly the cells these numbers count, so a filtered
# view would report a clean segmentation for any well.
# =====================================================================

CD_SEG_MIN_AREA <- .env_num("TETONDAVIS_SEG_MIN_AREA", 50)      # um2
CD_SEG_MAX_AREA <- .env_num("TETONDAVIS_SEG_MAX_AREA", 3000)    # um2
CD_QC_ROBUST_Z  <- .env_num("TETONDAVIS_QC_ROBUST_Z", 3.5)
# Wells needed before a median and MAD say anything about "the run".
CD_QC_MIN_WELLS <- .env_int("TETONDAVIS_QC_MIN_WELLS", 5L)

# Metrics a well can be flagged on, and what kind of number each is. A
# share is a binomial proportion of the well's cells, so its spread has
# a floor set by counting noise (see cd_qc_well_flags).
CD_QC_FLAG_METRICS <- c(
  Cells = "count", MedianArea = "level", MedianNuclearArea = "level",
  NucCellRatio = "level", MedianAssigned = "level", AssignedFraction = "level",
  CallRate = "share", Anucleate = "share", Small = "share", Large = "share")

CD_QC_METRIC_LABELS <- c(
  Cells = "cells", MedianArea = "median cell area", MedianNuclearArea =
    "median nuclear area", NucCellRatio = "nuclear:cell area ratio",
  MedianAssigned = "median assigned counts", AssignedFraction =
    "assigned fraction", CallRate = "guide call rate", Anucleate =
    "anucleate share", Small = "share under the area floor", Large =
    "share over the area ceiling")

#' One row per cell of the QC quantities.
cd_qc_matrix <- function(cd) {
  dt <- cd$dt; cls <- cd$cls
  tg  <- cd_default_norm_targets(cls)
  amb <- cls$col[cls$class == "ambient"]

  area <- if ("AreaUm" %in% names(dt)) dt$AreaUm else dt[["Area"]]
  nuc  <- if ("NuclearAreaUm" %in% names(dt)) dt$NuclearAreaUm else
          dt[["NuclearArea"]]
  asg  <- if (length(tg))
            rowSums(as.matrix(dt[, tg, with = FALSE]), na.rm = TRUE) else
            rep(NA_real_, nrow(dt))
  ambc <- if (length(amb))
            rowSums(as.matrix(dt[, amb, with = FALSE]), na.rm = TRUE) else
            rep(0, nrow(dt))
  gcol <- cd_guide_col(cd)
  conf <- grep("^Confidence\\.", names(dt), value = TRUE)

  m <- data.table::data.table(
    Well  = as.character(dt$Well),
    Tile  = if ("Tile" %in% names(dt)) as.character(dt$Tile) else NA_character_,
    area  = as.numeric(area),
    nuc   = if (is.null(nuc)) NA_real_ else as.numeric(nuc),
    assigned = asg,
    ambient  = ambc,
    conf  = if (length(conf)) as.numeric(dt[[conf[1]]]) else NA_real_,
    called = if (is.null(gcol)) NA else !is.na(dt[[gcol]]))
  m[, frac := data.table::fifelse(assigned + ambient > 0,
                                  assigned / (assigned + ambient), NA_real_)]

  # class totals, for the "counts by target class" view
  # Whole-cell columns only: a nuclear (or derived cytoplasm) column is
  # the same molecules counted again in part of the cell, so summing every
  # column of a class counted the nucleus twice.
  for (k in c("rna", "protein", "phospho", "cellpaint")) {
    cc <- cls$col[cls$class == k & cls$compartment == "cell"]
    cc <- intersect(cc, names(dt))
    if (length(cc))
      m[[paste0("cls_", k)]] <-
        rowSums(as.matrix(dt[, cc, with = FALSE]), na.rm = TRUE)
  }

  # labels to split by
  w <- as.data.frame(cd$wells)
  m$WellLabel <- w$WellLabel[match(m$Well, w$Well)]
  # No per-cell batch exists in this format: batches are a property of
  # the measurement COLUMNS (.B01 / .P01 / .CP01), not of a cell.
  tp <- cd_tile_parse(m$Tile)
  m$lane <- tp$lane; m$trow <- tp$row; m$tcol <- tp$col; m$site <- tp$site
  m
}

#' Segmentation QC per well.
cd_seg_qc_by_well <- function(cd, m = NULL, min_area = CD_SEG_MIN_AREA,
                              max_area = CD_SEG_MAX_AREA) {
  if (is.null(m)) m <- cd_qc_matrix(cd)
  # The area bounds are in square microns; on a run that reports only
  # pixels they mean nothing, and the two shares are left empty rather
  # than computed against the wrong unit.
  um <- "AreaUm" %in% names(cd$dt)
  has_nuc <- any(is.finite(m$nuc))
  d <- m[, .(Cells = .N,
             Anucleate = if (has_nuc) mean(!is.finite(nuc) | nuc <= 0) else NA_real_,
             Small = if (um) mean(area < min_area, na.rm = TRUE) else NA_real_,
             Large = if (um) mean(area > max_area, na.rm = TRUE) else NA_real_,
             MedianArea = stats::median(area, na.rm = TRUE),
             MedianNuclearArea = if (has_nuc)
               stats::median(nuc[is.finite(nuc) & nuc > 0]) else NA_real_,
             NucCellRatio = if (has_nuc) stats::median(
               (nuc / area)[is.finite(nuc) & nuc > 0 & is.finite(area) & area > 0])
               else NA_real_),
         by = .(Well, Condition = WellLabel)]
  d <- d[order(match(Well, sort_clusters(unique(Well))))]
  data.table::setattr(d, "min_area", min_area)
  data.table::setattr(d, "max_area", max_area)
  data.table::setattr(d, "unit", if (um) "um2" else "px")
  d[]
}

#' Every per-well QC metric in one table.
cd_qc_wells <- function(cd, m = NULL) {
  if (is.null(m)) m <- cd_qc_matrix(cd)
  seg <- cd_seg_qc_by_well(cd, m)
  q <- m[, .(MedianAssigned = stats::median(assigned, na.rm = TRUE),
             AssignedFraction = stats::median(frac, na.rm = TRUE),
             CallRate = if (all(is.na(called))) NA_real_ else mean(called, na.rm = TRUE),
             Tiles = data.table::uniqueN(Tile)), by = Well]
  merge(seg, q, by = "Well", sort = FALSE)
}

#' Robust z of each metric within the run, and the wells it flags.
#'
#' z = (value - run median) / (1.4826 x MAD). Two guards on the scale:
#'   * a MAD of zero (most wells identical) falls back to 1.2533 x the
#'     mean absolute deviation, and to "no spread" when that is zero too;
#'   * for a share, the scale is never smaller than the counting noise of
#'     a share at the run's median from a well of median size. Without
#'     it, a run where eleven wells have no anucleate cell and one has
#'     two flags that one well -- a robust z of thousands, for two cells.
cd_qc_well_flags <- function(w, metrics = CD_QC_FLAG_METRICS, z = CD_QC_ROBUST_Z,
                             min_wells = CD_QC_MIN_WELLS) {
  w <- data.table::as.data.table(w)
  metrics <- metrics[names(metrics) %in% names(w)]
  n_med <- stats::median(w$Cells, na.rm = TRUE)
  out <- data.table::data.table(Well = w$Well, Condition = w$Condition, Cells = w$Cells)
  flags <- vector("list", nrow(w))
  for (k in names(metrics)) {
    v <- as.numeric(w[[k]])
    ok <- is.finite(v)
    zz <- rep(NA_real_, length(v))
    if (sum(ok) >= min_wells) {
      med <- stats::median(v[ok])
      s <- stats::mad(v[ok])
      if (!is.finite(s) || s == 0) s <- 1.2533 * mean(abs(v[ok] - med))
      if (identical(unname(metrics[[k]]), "share") && is.finite(n_med) && n_med > 0) {
        p <- min(max(med, 1 / n_med), 1 - 1 / n_med)
        s <- max(s, sqrt(p * (1 - p) / n_med))
      }
      zz[ok] <- if (is.finite(s) && s > 0) (v[ok] - med) / s else 0
    }
    # set(), not out[[...]] <-: R-level assignment copies a data.table,
    # and the := below then has to repair the copy (with a warning)
    data.table::set(out, j = paste0("z_", k), value = round(zz, 2))
    hit <- which(is.finite(zz) & abs(zz) > z)
    for (h in hit) flags[[h]] <- c(flags[[h]], sprintf(
      "%s %s (z %+.1f)", CD_QC_METRIC_LABELS[[k]] %||% k,
      if (identical(unname(metrics[[k]]), "share")) cd_pct(v[h], 1) else
        format(signif(v[h], 3), big.mark = ","), zz[h]))
  }
  out[, Flags := vapply(flags, function(f) if (length(f)) paste(f, collapse = "; ") else "",
                        character(1))]
  out[, Flagged := nzchar(Flags)]
  data.table::setattr(out, "threshold", z)
  data.table::setattr(out, "assessed", sum(vapply(names(metrics), function(k)
    sum(is.finite(as.numeric(w[[k]]))) >= min_wells, logical(1))))
  out[]
}

#' Segmentation per well, with the wells flagged on each metric outlined.
cd_seg_qc_plot <- function(seg, flags = NULL, cd = NULL) {
  if (is.null(seg) || !nrow(seg)) return(cd_placeholder("No well to summarise."))
  um <- identical(attr(seg, "unit"), "um2")
  mets <- c(Anucleate = "anucleate cells (%)",
            Small = sprintf("cells under %s um2 (%%)", format(attr(seg, "min_area"))),
            Large = sprintf("cells over %s um2 (%%)", format(attr(seg, "max_area"))),
            NucCellRatio = "nuclear:cell area ratio (median)")
  keep <- names(mets)[vapply(names(mets), function(k) any(is.finite(seg[[k]])), logical(1))]
  if (!length(keep)) return(cd_placeholder(cd_wrap(paste(
    "This run reports neither a nuclear area nor a cell area in square",
    "microns, so there is no segmentation summary to draw."), 50)))
  d <- data.table::rbindlist(lapply(keep, function(k) data.table::data.table(
    Well = seg$Well, Condition = seg$Condition, Metric = mets[[k]], Key = k,
    Value = if (k == "NucCellRatio") seg[[k]] else 100 * seg[[k]])))
  d[, Metric := factor(Metric, levels = unname(mets[keep]))]
  d[, Well := factor(Well, levels = seg$Well)]
  d[, Flag := FALSE]
  if (!is.null(flags)) {
    zc <- paste0("z_", d$Key)
    zv <- vapply(seq_len(nrow(d)), function(r) {
      j <- match(as.character(d$Well[r]), flags$Well)
      if (is.na(j) || !zc[r] %in% names(flags)) NA_real_ else flags[[zc[r]]][j]
    }, numeric(1))
    d[, Flag := is.finite(zv) & abs(zv) > (attr(flags, "threshold") %||% CD_QC_ROBUST_Z)]
  }
  conds <- unique(as.character(seg$Condition))
  pal <- if (!is.null(cd)) cd_level_colours(conds, cd) else NULL
  nflag <- if (is.null(flags)) 0L else sum(flags$Flagged)
  p <- ggplot2::ggplot(d, ggplot2::aes(Well, Value, fill = Condition)) +
    ggplot2::geom_col(ggplot2::aes(colour = Flag), width = 0.75, linewidth = 0.9) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = COL_FLAGGED, `FALSE` = NA),
                                 breaks = "TRUE", labels = sprintf(
                                   "|robust z| > %s", format(CD_QC_ROBUST_Z)),
                                 name = NULL, drop = FALSE) +
    ggplot2::facet_wrap(~ Metric, scales = "free_y", ncol = 2L) +
    ggplot2::labs(
      x = NULL, y = NULL, title = "Segmentation, well by well",
      subtitle = sprintf("%d well(s) flagged on at least one QC metric (table qc_well_flags)",
                         nflag),
      caption = cd_wrap(paste(
        "Summaries of the instrument's own segmentation over every segmented",
        "cell, before any filter -- nothing is re-segmented. A cell with no",
        "segmented nucleus (nuclear area 0) is anucleate. An outlined bar is a",
        "well whose value sits more than", format(CD_QC_ROBUST_Z), "robust",
        "standard deviations from the run's median (1.4826 x MAD; for a share,",
        "never less than its counting noise)."), 110)) +
    cd_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   plot.title.position = "plot", plot.caption.position = "plot")
  p <- p + (if (!is.null(pal)) ggplot2::scale_fill_manual(values = pal) else
    cd_scale_fill(length(conds)))
  p
}
