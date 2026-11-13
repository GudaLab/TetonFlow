# =====================================================================
# TetonFlow :: R/10_views.R
#
# The shared view engine: split a panel by condition, show or hide its
# labels, pick the top N targets per group, and get those targets'
# per-cell values in one tidy table.
#
# All four were being done per page, or not at all. Splitting by
# condition existed nowhere on the cell-level views; a label toggle
# existed on two panels out of sixty. Doing it once, here, is not only
# less code -- it is the only way the three rules below hold
# everywhere, and each of them is a way a split panel misleads a
# reader:
#
#   1. A PANEL STATES ITS OWN n. Two UMAP panels, one with 3,000 cells
#      and one with 30, look equally dense; without the count a reader
#      compares them as peers. The count goes in the strip, not the
#      caption, because that is where the eye already is.
#
#   2. PANELS SHARE THEIR SCALES. Colour and axes are computed over the
#      whole drawn set, never within a panel. Per-panel z scores would
#      make the same colour mean a different value in each panel, which
#      is precisely the comparison a split is drawn to support.
#
#   3. A LEVEL TOO SMALL TO DRAW IS DROPPED AND SAID. Silently drawing
#      a 4-cell condition invites a claim about it; silently omitting
#      it hides that the run has one.
#
# Nothing here computes statistics. Marker selection defers to
# cd_marker_top() and values to the stored normalised matrices, so a
# view can never disagree with the page that produced the numbers.
# =====================================================================


# ---------------------------------------------------------------------
# Splitting
# ---------------------------------------------------------------------

# A split needs at least two levels to be a split, and a facet grid
# beyond about a dozen panels stops being readable at any figure size --
# 12 wells is the built-in example's natural ceiling and a sensible
# general one. Anything wider (Guide, at 28 levels) is better read as a
# composition bar than as 28 scatter panels.
CD_SPLIT_MIN_LEVELS <- 2L
CD_SPLIT_MAX_LEVELS <- 12L

# Cells per panel below which the panel is dropped rather than drawn.
# A handful of cells cannot show a distribution, a density or a
# neighbourhood, and drawn small it reads as "this condition is empty"
# rather than "this condition was barely sampled".
CD_SPLIT_MIN_CELLS <- 20L


# Which groupings this run can be split by, ready for selectInput.
#
# Derived from cd_emb_df()'s own columns rather than a hand-written
# list: a run that carries no guide assignment, or one well per
# condition, then offers exactly what it can support and nothing else.
cd_split_choices <- function(cd, min_levels = CD_SPLIT_MIN_LEVELS,
                             max_levels = CD_SPLIT_MAX_LEVELS,
                             max_cells = 20000L, well_only = FALSE) {
  none <- c("No split (one panel)" = "none")
  if (!cd_has_emb(cd)) return(none)
  d <- cd_emb_df(cd, max_cells = max_cells)
  if (is.null(d) || !nrow(d)) return(none)
  cand <- c(Condition = "Condition", Group = "Group", Well = "Well",
            Replicate = "Replicate", Cluster = "Cluster",
            `Cell state` = "cellstate", Guide = "Guide")
  # well_only: the spatial map and the morphology space are drawn from
  # their own frames, and only the well-level variables can be attached
  # to those by join. Offering a split the page cannot honour and then
  # quietly drawing one panel is worse than not offering it.
  if (isTRUE(well_only))
    cand <- cand[cand %in% c("Condition", "Group", "Well", "Replicate")]
  ok <- vapply(cand, function(v) {
    if (!v %in% names(d)) return(FALSE)
    x <- d[[v]]
    if (all(is.na(x))) return(FALSE)
    k <- length(unique(as.character(x[!is.na(x)])))
    k >= min_levels && k <= max_levels
  }, logical(1))
  out <- cand[ok]
  if (!length(out)) return(none)
  # Labels a reader recognises, and the count, so the choice is made
  # knowing how many panels it produces.
  nm <- vapply(seq_along(out), function(i) { v <- out[[i]]
    sprintf("%s (%d panels)", names(out)[i],
            length(unique(as.character(d[[v]][!is.na(d[[v]])])))) },
    character(1))
  c(none, stats::setNames(unname(out), unname(nm)))
}


# Add the panel factor to a per-cell frame.
#
# Returns the frame with a `.panel` column, the number of panels, and
# what was left out -- the caller puts that in the caption. `split` of
# "none" comes back with `.panel` NULL and n = 1, so a caller can use
# this unconditionally.
cd_split_apply <- function(d, split = "none",
                           min_cells = CD_SPLIT_MIN_CELLS,
                           count_by = NULL) {
  out <- list(d = d, n = 1L, dropped = character(0), dropped_cells = 0L,
              var = NULL, note = "")
  if (is.null(d) || !nrow(d) || is.null(split) || !nzchar(split) ||
      identical(split, "none") || !split %in% names(d)) return(out)
  v <- as.character(d[[split]])
  keep_na <- !is.na(v)
  # count_by names the column that identifies a cell. A long table holds
  # one row per cell per feature, so counting rows would multiply every
  # strip's n by the number of features drawn -- a panel claiming 22,288
  # cells where the run has 1,393.
  cells <- if (!is.null(count_by) && count_by %in% names(d))
    d[[count_by]] else seq_len(nrow(d))
  tb <- tapply(cells[keep_na], v[keep_na], function(x) length(unique(x)))
  tb <- tb[!is.na(tb)]
  small <- names(tb)[tb < min_cells]
  keep <- keep_na & !(v %in% small)
  if (!any(keep)) {
    # Every level is under the floor: refuse the split rather than
    # return an empty frame the caller would draw as blank panels.
    out$note <- sprintf(paste("Every %s holds fewer than %d cells, so the",
                              "panel is not split."), split, min_cells)
    return(out)
  }
  dropped_cells <- sum(!keep)
  d <- d[keep, , drop = FALSE]
  v <- v[keep]
  # Order by the run's own ordering where the column is a factor (time
  # points belong in time order, not alphabetical), else by level size.
  lev <- if (is.factor(d[[split]])) intersect(levels(d[[split]]), unique(v))
         else sort_clusters(unique(v))
  cells <- if (!is.null(count_by) && count_by %in% names(d))
    d[[count_by]] else seq_len(nrow(d))
  n_per <- tapply(cells, v, function(x) length(unique(x)))[lev]
  d$.panel <- factor(
    sprintf("%s  (n = %s)", v, cd_n(as.integer(n_per[v]))),
    levels = sprintf("%s  (n = %s)", lev, cd_n(as.integer(n_per[lev]))))
  note <- sprintf("Split by %s: %d panel(s), scales shared.", split,
                  length(lev))
  if (length(small))
    note <- paste(note, sprintf(paste("%d level(s) holding %s cell(s) are",
                                      "under the %d-cell floor and are not",
                                      "drawn."),
                                length(small), cd_n(dropped_cells),
                                min_cells))
  list(d = d, n = length(lev), dropped = small,
       dropped_cells = as.integer(dropped_cells), var = split, note = note)
}


# Attach a split variable to a per-cell frame that is not the embedding
# frame.
#
# A condition is a property of the well, not of the cell, so any frame
# carrying a Well column can have one joined on. The embedding frame
# already has these columns; the spatial map's stitched frame and the
# morphology score frame do not.
cd_attach_split <- function(cd, d, split = "none") {
  if (is.null(d) || !nrow(d)) return(d)
  if (identical(split, "none") || is.null(split) || !nzchar(split)) return(d)
  if (split %in% names(d)) return(d)
  if (!"Well" %in% names(d)) return(d)
  w <- as.data.frame(cd$wells)
  wi <- match(as.character(d$Well), w$Well)
  v <- switch(split,
              Group     = as.character(w$Group[wi]),
              Condition = as.character(w$WellLabel[wi]),
              Replicate = as.character(w$Replicate[wi]),
              Well      = as.character(d$Well),
              NULL)
  if (!is.null(v)) d[[split]] <- v
  d
}


# The facet itself. Fixed scales by default -- a split exists to be
# compared across, and free scales quietly remove the comparison.
cd_facet <- function(p, n_panels, free = FALSE, ncol = NULL) {
  if (is.null(n_panels) || n_panels <= 1L) return(p)
  if (is.null(ncol)) ncol <- if (n_panels <= 3L) n_panels else
    if (n_panels <= 8L) 4L else ceiling(sqrt(n_panels))
  p + ggplot2::facet_wrap(~ .panel, ncol = ncol,
                          scales = if (free) "free" else "fixed")
}


# ---------------------------------------------------------------------
# Labels
# ---------------------------------------------------------------------

# Per-level centroids for label placement. The median, not the mean: a
# cluster with a few cells flung across the embedding would otherwise
# have its label placed in empty space between the two lobes.
#' Per target and group (and split level): the mean of the drawn scale,
#' the fraction of cells above the target's median over every drawn
#' cell, and the cell count -- what the heatmap and the dot plot draw,
#' and what the dot-plot tables export.
#'
#' The fraction is against the median over ALL drawn cells. Against each
#' group's own median every group sits at 0.5 by construction.
cd_view_means <- function(d, col, panel = FALSE) {
  med <- d[, .(M = stats::median(get(col), na.rm = TRUE)), by = Feature]
  d <- merge(d, med, by = "Feature", sort = FALSE)
  by <- c("Feature", "Label", "Assay", "Group", if (isTRUE(panel)) c(".panel", "Split"))
  d[, .(V = mean(get(col), na.rm = TRUE),
        Frac = mean(get(col) > M, na.rm = TRUE),
        Cells = .N), by = by]
}

cd_centroids <- function(d, by, x = "dim1", y = "dim2") {
  if (is.null(d) || !nrow(d) || !all(c(by, x, y) %in% names(d))) return(NULL)
  v <- as.character(d[[by]])
  ok <- !is.na(v) & is.finite(d[[x]]) & is.finite(d[[y]])
  if (!any(ok)) return(NULL)
  sp <- split(which(ok), v[ok])
  out <- do.call(rbind, lapply(names(sp), function(k) {
    i <- sp[[k]]
    data.frame(label = k, x = stats::median(d[[x]][i]),
               y = stats::median(d[[y]][i]), n = length(i),
               stringsAsFactors = FALSE)
  }))
  names(out)[2:3] <- c(x, y)
  out
}


# A repelled text layer, or nothing at all when labels are off.
#
# Returns list() rather than NULL for the off case: adding an empty
# list to a ggplot is a documented no-op, so a caller writes
# `p + cd_label_layer(...)` once and the toggle needs no branch. That
# is what makes one checkbox able to drive every panel.
cd_label_layer <- function(lab, show = TRUE, x = "dim1", y = "dim2",
                           size = 4.2, colour = "grey10",
                           face = "bold", seed = 1L) {
  if (!isTRUE(show) || is.null(lab) || !nrow(lab)) return(list())
  if (!requireNamespace("ggrepel", quietly = TRUE))
    return(ggplot2::geom_text(
      data = lab, ggplot2::aes(.data[[x]], .data[[y]], label = label),
      colour = colour, size = size, fontface = face,
      inherit.aes = FALSE, show.legend = FALSE))
  ggrepel::geom_text_repel(
    data = lab, ggplot2::aes(.data[[x]], .data[[y]], label = label),
    colour = colour, size = size, fontface = face, seed = seed,
    box.padding = 0.2, bg.color = "white", bg.r = 0.12,
    inherit.aes = FALSE, show.legend = FALSE, max.overlaps = Inf)
}


# ---------------------------------------------------------------------
# Top targets per group
# ---------------------------------------------------------------------

# "protein:pAKT" -> "protein". Feature ids are built as assay:target by
# cd_feature_matrix(), and every view needs the assay back: a panel
# mixing a protein z score with a morphology z score has to say which
# is which, or the reader is comparing an abundance to a shape.
cd_feature_assay <- function(features)
  ifelse(grepl(":", features), sub(":.*$", "", features), NA_character_)

# Drop the batch token from a target name for display: once a panel
# band already says "Phospho", "phosS78-HSP27.B05" reads as
# "phosS78-HSP27". Kept wherever dropping it would make two targets
# print the same, which is the whole reason the suffix is carried.
cd_short_label <- function(x) {
  s <- sub("\\.(B|P|CP)[0-9]+$", "", as.character(x))
  dup <- s %in% unique(s[duplicated(s)])
  ifelse(dup, as.character(x), s)
}

cd_assay_label <- function(assay) {
  lab <- unname(CD_ASSAY_LABELS[assay])
  ifelse(is.na(lab), as.character(assay), lab)
}


# The top n targets per group, from the marker statistics the markers
# page already computed.
#
# Deliberately does NOT run the test itself. A view that computed its
# own statistics could disagree with the table on the page it sits next
# to -- different thresholds, a different grouping, a different assay
# set -- and two numbers for one claim is worse than no number. When
# the stored statistics were computed on a different grouping, this
# says so and returns nothing, and the caller shows that sentence.
cd_top_features <- function(cd, group = "Cluster", n = 5L, assays = NULL,
                            max_padj = 0.05, up_only = TRUE) {
  fail <- function(msg) structure(list(), class = "cd_no_features",
                                  reason = msg)
  mk <- cd$markers
  if (is.null(mk) || !NROW(mk))
    return(fail(paste("No marker statistics have been computed yet. Run the",
                      "markers page first; these views read its table so",
                      "that they cannot disagree with it.")))
  run <- attr(mk, "run")
  if (!is.null(run$group) && !identical(run$group, group))
    return(fail(sprintf(paste("The marker statistics on this run were",
                              "computed by %s, not by %s. Re-run the markers",
                              "page on %s, or read these views by %s."),
                        run$group, group, group, run$group)))
  d <- data.table::as.data.table(mk)
  if (!is.null(assays) && length(assays)) {
    d <- d[cd_feature_assay(Feature) %in% assays]
    if (!nrow(d))
      return(fail(paste("No marker in the selected assay(s). The statistics",
                        "were computed over",
                        paste(unique(cd_feature_assay(mk$Feature)),
                              collapse = ", "), ".")))
  }
  top <- cd_marker_top(d, n = n, max_padj = max_padj, up_only = up_only)
  if (is.null(top) || !nrow(top))
    return(fail(sprintf(paste("No target clears FDR <= %s in any group%s.",
                              "Raise the cut-off, or untick \"up in the group",
                              "only\"."), format(max_padj),
                        if (up_only) " while up in the group" else "")))
  top <- data.table::copy(top)
  top[, Assay := cd_feature_assay(Feature)]
  top[, Label := cd_feature_labels(cd, Feature)]
  top[, Rank := seq_len(.N), by = Group]
  top[]
}


# ---------------------------------------------------------------------
# Per-cell values for a set of targets
# ---------------------------------------------------------------------

# One row per cell per feature: the value as measured, the value as a z
# score, and the grouping and split the views draw against.
#
# The z score is computed across ALL drawn cells, once, before any
# split -- rule 2 at the top of this file. The cell metadata comes from
# cd_emb_df() and the values from the same thinned rows, so a value and
# its condition can never come from different cells.
cd_feature_long <- function(cd, features, group = "Cluster",
                            split = "none", max_cells = PLOT_MAX_CELLS) {
  stopifnot(cd_has_emb(cd), cd_has_norm(cd))
  features <- unique(as.character(features))
  if (!length(features)) return(NULL)
  e <- cd$emb
  i <- .cd_thin(length(e$cells), max_cells)
  meta <- cd_emb_df(cd, max_cells = max_cells)
  if (is.null(meta) || nrow(meta) != length(i))
    cd_stop("the embedding frame and its thinning disagree")

  rows <- e$rows[i]
  vals <- lapply(features, function(f) {
    a <- sub(":.*$", "", f); t <- sub("^[^:]*:", "", f)
    A <- cd$norm$assays[[a]]
    if (is.null(A)) return(NULL)
    j <- match(t, A$targets)
    if (is.na(j)) return(NULL)
    as.numeric(A$mat[rows, j])
  })
  keep <- !vapply(vals, is.null, logical(1))
  if (!any(keep)) return(NULL)
  features <- features[keep]; vals <- vals[keep]

  gv <- .cd_group_vec(cd, group)
  gv <- if (is.null(gv)) rep(NA_character_, length(e$cells))[i] else
    as.character(gv)[i]
  sv <- if (identical(split, "none") || is.null(split) ||
            !split %in% names(meta)) NA_character_ else
    as.character(meta[[split]])

  out <- data.table::rbindlist(lapply(seq_along(features), function(k) {
    v <- vals[[k]]
    mu <- mean(v, na.rm = TRUE); sd <- stats::sd(v, na.rm = TRUE)
    data.table::data.table(
      Cell = i, Feature = features[k], Value = v,
      Z = if (is.finite(sd) && sd > 0) (v - mu) / sd else rep(0, length(v)),
      Group = gv, Split = sv, dim1 = meta$dim1, dim2 = meta$dim2)
  }))
  out[, Assay := cd_feature_assay(Feature)]
  out[, Label := cd_feature_labels(cd, Feature)]
  # Clip the z scores for drawing only. One cell at z = 40 otherwise
  # takes the whole colour ramp and every other cell reads as zero; the
  # native Value column is untouched, and it is what gets exported.
  out[, Zc := pmax(-4, pmin(4, Z))]
  out[!is.na(Group)]
}


# The order features should be drawn in: by assay, then by the group
# they mark, then by rank within that group. A heatmap whose rows are
# in test order and a violin whose rows are alphabetical are the same
# five targets read as two different stories.
cd_feature_order <- function(top) {
  if (is.null(top) || !NROW(top)) return(character(0))
  d <- data.table::as.data.table(top)
  data.table::setorder(d, Assay, Group, Rank)
  unique(d$Feature)
}
