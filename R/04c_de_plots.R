# =====================================================================
# TetonFlow :: R/04c_de_plots.R
#
# Figures for one contrast, as plain functions of its result.
#
# These were closures inside the Differential analysis page, reading the
# page's inputs directly. The batch comparisons page draws the same
# figures for every contrast in a list, so they are lifted here with
# the four page inputs (FDR, the reported fold-change floor, how many
# targets to label, which target to show) made arguments. The DE page
# calls them with its inputs; the batch page with its own settings. One
# implementation, so a contrast drawn on either page is the same figure.
#
# Every function takes a result that exists. Saying "run the contrast
# first" is the page's job, because only the page knows which button.
# =====================================================================

# Group of each well of a pseudobulk matrix, natural-ordered.
.cd_de_wgroups <- function(de, wells) {
  d <- de$design
  g <- as.character(d[[de$meta$group]])[match(wells, as.character(d$Well))]
  factor(g, levels = sort_clusters(g))
}
.cd_de_sigclass <- function(d, al) {
  ifelse(!is.finite(d$FDR) | d$FDR > al, "not significant",
         ifelse(d$log2FC > 0, "up", "down"))
}
.cd_de_sigcol <- function() {
  s <- c(up = COL_SIG_UP, down = COL_SIG_DOWN)
  s[["not significant"]] <- COL_SIG_NONE
  s
}
# One sentence naming the engine behind each panel. Grouped by engine
# and naming the assays: listed once per assay, two count assays read
# "DESeq2 ..., parametric; DESeq2 ..., parametric" and the reader cannot
# tell which panel the limma line belongs to.
.cd_de_engine_line <- function(de) {
  e <- unlist(de$meta$engines)
  if (!length(e)) return("")
  if (is.null(names(e)) || !all(nzchar(names(e))))
    return(paste(unique(unname(e)), collapse = "; "))
  u <- unique(unname(e))
  paste(vapply(u, function(x) sprintf("%s: %s",
                                      paste(names(e)[e == x], collapse = " and "), x),
               character(1)), collapse = "; ")
}

# ---------------------------------------------------------------------
# Volcano
# ---------------------------------------------------------------------
cd_de_volcano_plot <- function(de, alpha = FDR_ALPHA, floor = 0.25, topn = 12L,
                               labels = TRUE) {
  al <- alpha; fl <- floor
  d <- de$table[is.finite(de$table$log2FC) & is.finite(de$table$FDR), ]
  if (!nrow(d)) return(cd_placeholder(cd_wrap(paste(
    "No test returned both a fold change and an FDR, so there is",
    "nothing to place on these axes."), 44)))
  d$Call <- .cd_de_sigclass(d, al)
  d$Y <- -log10(pmax(d$FDR, .Machine$double.xmin))
  lab <- d[d$Call != "not significant", ]
  lab <- lab[order(lab$FDR), ]
  if (nrow(lab) > topn) lab <- lab[seq_len(topn), ]
  nfl <- sum(d$FDR <= al & !d$PassesFloor)
  p <- ggplot2::ggplot(d, ggplot2::aes(log2FC, Y)) +
    ggplot2::geom_vline(xintercept = c(-fl, fl), linetype = "dashed",
                        colour = "grey55", linewidth = 0.35) +
    ggplot2::geom_hline(yintercept = -log10(al), linetype = "dashed",
                        colour = "grey55", linewidth = 0.35) +
    ggplot2::geom_point(ggplot2::aes(colour = Call), size = 2.1,
                        alpha = 0.9) +
    ggplot2::scale_colour_manual(values = .cd_de_sigcol(), name = NULL) +
    ggplot2::facet_wrap(~ Assay, scales = "free", nrow = 1) +
    ggplot2::labs(
      x = "log2 fold change", y = "-log10 FDR",
      title = cd_de_label(de),
      subtitle = sprintf("%d well%s vs %d, %s cells per well or more",
                         de$meta$n_alt, if (de$meta$n_alt == 1) "" else "s",
                         de$meta$n_ref, cd_n(de$meta$min_cells)),
      caption = cd_wrap(paste0(
        "Dashed horizontal line: FDR ", format(al),
        ". Dashed verticals: the reported log2 ", format(fl),
        " floor -- drawn, never applied. ", nfl,
        " significant call", if (nfl == 1) "" else "s",
        " fall under it and are still on the page. ",
        .cd_de_engine_line(de), "."), 110)) +
    cd_theme()
  if (isTRUE(labels) && nrow(lab))
    p <- p + ggrepel::geom_text_repel(
      data = lab, ggplot2::aes(label = Label), size = 3.1,
      max.overlaps = 20, min.segment.length = 0.2, seed = 1)
  p
}

# ---------------------------------------------------------------------
# Fold change against abundance (MA)
# ---------------------------------------------------------------------
cd_de_ma_plot <- function(de, alpha = FDR_ALPHA, floor = 0.25, topn = 12L,
                          labels = TRUE) {
  al <- alpha
  d <- de$table[is.finite(de$table$log2FC) & is.finite(de$table$BaseMean), ]
  if (!nrow(d)) return(cd_placeholder(cd_wrap(paste(
    "No test returned a usable abundance."), 44)))
  d$Call <- .cd_de_sigclass(d, al)
  # counts come back on the natural scale, continuous features are
  # already log2 well means
  d$X <- ifelse(d$Scale == "counts", log2(d$BaseMean + 1), d$BaseMean)
  lab <- d[d$Call != "not significant", ]
  lab <- lab[order(lab$FDR), ]
  if (nrow(lab) > topn) lab <- lab[seq_len(topn), ]
  p <- ggplot2::ggplot(d, ggplot2::aes(X, log2FC)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey45",
                        linewidth = 0.35) +
    ggplot2::geom_hline(yintercept = c(-floor, floor), linetype = "dashed",
                        colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_point(ggplot2::aes(colour = Call), size = 2.1,
                        alpha = 0.9) +
    ggplot2::scale_colour_manual(values = .cd_de_sigcol(), name = NULL) +
    ggplot2::facet_wrap(~ Assay, scales = "free_x", nrow = 1) +
    ggplot2::labs(
      x = "mean abundance (log2)", y = "log2 fold change",
      title = "Fold change against how much there was to measure",
      caption = cd_wrap(paste(
        "The pattern to look for is a fan: large fold changes",
        "confined to the low-abundance end are what shrinkage is",
        "for. Shrinkage was", if (isTRUE(de$meta$shrink)) "applied."
        else "not applied."), 110)) +
    cd_theme()
  if (isTRUE(labels) && nrow(lab))
    p <- p + ggrepel::geom_text_repel(
      data = lab, ggplot2::aes(label = Label), size = 3.1,
      max.overlaps = 20, min.segment.length = 0.2, seed = 1)
  p
}

# ---------------------------------------------------------------------
# Top targets across every well of the design
# ---------------------------------------------------------------------
#' The well heatmap's numbers: the contrast's `topn` strongest targets
#' (by FDR), each well's value on the comparison scale (.cd_well_scale:
#' log2 CPM for counts, the well mean otherwise) and its z score across
#' the wells. NULL when no test returned a usable p-value.
cd_de_well_values <- function(de, topn = 12L) {
  tb <- de$table[is.finite(de$table$FDR), ]
  if (!nrow(tb)) return(NULL)
  tb <- tb[order(tb$FDR), ]
  tb <- tb[seq_len(min(nrow(tb), max(4L, topn))), ]
  sc <- lapply(de$pb, .cd_well_scale)
  rows <- lapply(seq_len(nrow(tb)), function(i) {
    pb <- de$pb[[tb$Assay[i]]]
    j <- match(tb$Feature[i], pb$targets)
    if (is.na(j)) return(NULL)
    v <- as.numeric(sc[[tb$Assay[i]]][j, ])
    z <- if (isTRUE(stats::sd(v, na.rm = TRUE) > 0))
      as.numeric(scale(v)) else rep(0, length(v))
    data.frame(Assay = tb$Assay[i], Feature = tb$Feature[i], Label = tb$Label[i],
               Well = colnames(pb$mat), Value = v, Z = z,
               Scale = .cd_well_scale_name(pb), log2FC = tb$log2FC[i], FDR = tb$FDR[i],
               stringsAsFactors = FALSE)
  })
  d <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
  if (is.null(d) || !nrow(d)) return(d)
  d$Group <- as.character(.cd_de_wgroups(de, d$Well))
  d
}

cd_de_well_heatmap <- function(de, topn = 12L) {
  d <- cd_de_well_values(de, topn)
  if (is.null(d)) return(cd_placeholder(cd_wrap(paste(
    "No test returned a usable p-value, so there is no ranking to",
    "take the top targets from."), 44)))
  if (!nrow(d)) return(cd_placeholder(cd_wrap(
    "None of the top targets could be matched back to a well.", 44)))
  d$Group <- factor(d$Group, levels = sort_clusters(unique(d$Group)))
  d$Label <- factor(d$Label, levels = rev(unique(d$Label)))
  d$Well <- factor(d$Well, levels = sort_clusters(unique(d$Well)))
  lim <- max(abs(d$Z), na.rm = TRUE)
  ggplot2::ggplot(d, ggplot2::aes(Well, Label, fill = Z)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    ggplot2::scale_fill_gradient2(
      low = COL_SIG_DOWN, mid = "white", high = COL_SIG_UP,
      midpoint = 0, limits = c(-lim, lim), name = "z across wells") +
    ggplot2::facet_grid(~ Group, scales = "free_x", space = "free_x") +
    ggplot2::labs(
      x = NULL, y = NULL,
      title = sprintf("Top %d target%s by FDR, every well in the design",
                      nlevels(d$Label), if (nlevels(d$Label) == 1) "" else "s"),
      caption = cd_wrap(paste(
        "Counts are compared as log2 counts per million of each well's total",
        "-- the depth divided out, as the model does -- and a continuous assay",
        "as its well mean; the values are in the exported table.",
        "Each row is standardised across wells, so colour compares",
        "wells within a target and never one target with another.",
        "Every group is shown, not only the two being contrasted:",
        "replicate wells sitting on opposite sides of white is the",
        "fastest way to see a call that the design does not support."),
        110)) +
    cd_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(
      angle = 90, hjust = 1, vjust = 0.5, size = 7))
}

# ---------------------------------------------------------------------
# One target, one point per well
# ---------------------------------------------------------------------
cd_de_target_plot <- function(de, key = NULL) {
  key <- key %|% paste0(de$table$Assay[1L], ":", de$table$Feature[1L])
  a <- sub(":.*$", "", key); f <- sub("^[^:]*:", "", key)
  pb <- de$pb[[a]]
  if (is.null(pb)) return(cd_placeholder(cd_wrap(paste(
    "That assay was not in the last contrast. Pick a target from the",
    "list, or run the contrast with that assay ticked."), 44)))
  j <- match(f, pb$targets)
  if (is.na(j)) return(cd_placeholder(cd_wrap(paste(
    "That target was not in the last contrast."), 44)))
  v <- as.numeric(pb$mat[j, ])
  counts <- identical(pb$type, "counts")
  if (counts) v <- 1000 * v / pmax(pb$cells, 1)
  d <- data.frame(Well = colnames(pb$mat), Value = v,
                  stringsAsFactors = FALSE)
  d$Group <- .cd_de_wgroups(de, d$Well)
  rep_col <- if ("Replicate" %in% names(de$design))
    as.character(de$design$Replicate)[
      match(d$Well, as.character(de$design$Well))] else NA_character_
  d$Replicate <- rep_col
  d$InContrast <- as.character(d$Group) %in% c(de$meta$ref, de$meta$alt)
  row <- de$table[de$table$Assay == a & de$table$Feature == f, ]
  p <- ggplot2::ggplot(d, ggplot2::aes(Group, Value)) +
    ggplot2::stat_summary(fun = mean, geom = "crossbar",
                          width = 0.55, linewidth = 0.3,
                          colour = "grey45") +
    ggplot2::geom_point(ggplot2::aes(colour = InContrast,
                                     shape = Replicate),
                        size = 3, alpha = 0.95,
                        position = ggplot2::position_jitter(
                          width = 0.08, height = 0, seed = 1)) +
    ggplot2::scale_colour_manual(
      values = c(`TRUE` = COL_SIG_UP, `FALSE` = "grey60"),
      labels = c(`TRUE` = "in the contrast", `FALSE` = "other group"),
      name = NULL, breaks = c("TRUE", "FALSE")) +
    ggplot2::labs(
      x = NULL,
      y = if (counts) "probe counts per 1,000 cells"
          else if (isTRUE(pb$logged)) "log2 well mean"
          else "well mean",
      title = if (nrow(row))
        sprintf("%s -- log2 FC %.3f, FDR %.3g", row$Label[1L],
                row$log2FC[1L], row$FDR[1L]) else f,
      subtitle = sprintf("one point per well, %s",
                         if (counts) "depth divided out by cell count"
                         else "aggregated per well"),
      caption = cd_wrap(paste(
        "This is the panel that decides whether a small FDR is worth",
        "anything. Two wells per group means two points: if they do",
        "not sit on the same side of the other group's pair, the call",
        "is carried by one well and the interval in the table is",
        "optimistic. Points are jittered horizontally only."), 110)) +
    cd_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(
      angle = 35, hjust = 1))
  if (all(is.na(d$Replicate)))
    p <- p + ggplot2::guides(shape = "none")
  p
}

# ---------------------------------------------------------------------
# Shares per well: clusters, cell states or phases
# ---------------------------------------------------------------------
# `cm` is a share-test result (.cd_de_shares): its first column names
# the label (Cluster, State or Phase) and its "wells" attribute holds
# the per-well fractions the model was fitted on.
cd_shares_plot <- function(cm, ref, alt, alpha = FDR_ALPHA) {
  what <- names(cm)[1L]
  noun <- switch(what, Cluster = "cluster", State = "cell state",
                 Phase = "cell-cycle phase", tolower(what))
  if (!nrow(cm))
    return(cd_placeholder(cd_wrap(sprintf(
      paste("No %s holds %d cells across the two contrasted groups,",
            "so none can be tested."), noun, attr(cm, "min_cells")), 44)))
  w <- attr(cm, "wells")
  if (is.null(w) || !nrow(w))
    return(cd_placeholder(cd_wrap(
      "The share test kept no per-well fractions.", 44)))
  w <- w[as.character(w$Group) %in% c(ref, alt), ]
  w$Group <- factor(as.character(w$Group), levels = c(ref, alt))
  w$Lab <- factor(as.character(w[[what]]),
                  levels = sort_clusters(as.character(cm[[what]])))
  w <- w[!is.na(w$Lab), ]
  al <- alpha
  ann <- data.frame(
    Lab = factor(as.character(cm[[what]]), levels = levels(w$Lab)),
    Y = vapply(as.character(cm[[what]]), function(k)
      suppressWarnings(max(100 * w$Frac[as.character(w$Lab) == k], na.rm = TRUE)),
      numeric(1)),
    Txt = ifelse(cm$Separated, "absent one side",
                 ifelse(is.finite(cm$FDR), sprintf("FDR %.3g", cm$FDR), "")),
    stringsAsFactors = FALSE)
  ann$Txt[!is.finite(ann$Y)] <- ""
  ann$Y[!is.finite(ann$Y)] <- 0
  nsig <- sum(cm$FDR <= al, na.rm = TRUE)
  eng <- attr(cm, "engine") %||% "The model"
  eng <- paste0(toupper(substr(eng, 1, 1)), substr(eng, 2, nchar(eng)))
  nsm <- as.integer(attr(cm, "small") %||% 0L)
  ggplot2::ggplot(w, ggplot2::aes(Lab, 100 * Frac, colour = Group)) +
    ggplot2::stat_summary(fun = mean, geom = "crossbar", width = 0.6,
                          linewidth = 0.3,
                          position = ggplot2::position_dodge(0.7),
                          show.legend = FALSE) +
    ggplot2::geom_point(size = 2.6, alpha = 0.95,
                        position = ggplot2::position_dodge(0.7)) +
    ggplot2::geom_text(data = ann, inherit.aes = FALSE,
                       ggplot2::aes(Lab, Y, label = Txt),
                       vjust = -0.9, size = 2.9, colour = "grey30") +
    ggplot2::scale_colour_manual(
      values = stats::setNames(c(COL_SIG_DOWN, COL_SIG_UP), c(ref, alt)),
      name = NULL) +
    ggplot2::expand_limits(y = 0) +
    ggplot2::labs(
      x = noun, y = "percent of the well's labelled cells",
      title = sprintf("%s shares: %s vs %s",
                      tools::toTitleCase(noun), alt, ref),
      subtitle = sprintf("%d of %d testable %s%s shift at FDR <= %s",
                         nsig, nrow(cm), noun,
                         if (nrow(cm) == 1) "" else "s", format(al)),
      caption = cd_wrap(paste(
        "One point per well.", eng,
        "fitted over every well in the design and read at this",
        "contrast, with the dispersion estimated from the wells --",
        "a binomial would call almost every share significant",
        "because it treats", cd_n(attr(cm, "cells")), "correlated",
        "cells as independent draws.",
        if (nsm > 0L) sprintf(paste("%d %s%s below the %d-cell floor %s not",
                                    "tested and %s not in the FDR denominator."),
                              nsm, noun, if (nsm == 1L) "" else "s",
                              attr(cm, "min_cells"), if (nsm == 1L) "was" else "were",
                              if (nsm == 1L) "is" else "are") else "",
        "Fractions are over every labelled cell in the well; labelled",
        "cells are a subsample of the run when the run is large."),
        110)) +
    cd_theme()
}

# ---------------------------------------------------------------------
# What each well contributed
# ---------------------------------------------------------------------
cd_de_depth_plot <- function(de) {
  des <- de$design
  cnt <- Filter(function(p) identical(p$type, "counts"), de$pb)
  tot <- if (length(cnt)) {
    m <- cnt[[1L]]$mat
    w <- colnames(m)
    stats::setNames(colSums(m), w)
  } else stats::setNames(rep(NA_real_, nrow(des)), as.character(des$Well))
  d <- data.frame(
    Well = as.character(des$Well),
    Cells = as.numeric(des$CellsKept),
    Counts = as.numeric(tot[match(as.character(des$Well), names(tot))]),
    Usable = des$Usable,
    Group = as.character(des[[de$meta$group]]),
    stringsAsFactors = FALSE)
  long <- rbind(
    data.frame(Well = d$Well, Group = d$Group, Usable = d$Usable,
               Metric = "cells kept by QC", Value = d$Cells),
    data.frame(Well = d$Well, Group = d$Group, Usable = d$Usable,
               Metric = sprintf("total %s counts",
                                if (length(cnt)) cnt[[1L]]$assay
                                else "count"),
               Value = d$Counts))
  long <- long[is.finite(long$Value), ]
  long$Well <- factor(long$Well, levels = sort_clusters(d$Well))
  nd <- sum(!des$Usable)
  ggplot2::ggplot(long, ggplot2::aes(Well, Value, fill = Usable)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::scale_fill_manual(
      values = c(`TRUE` = COL_OK, `FALSE` = COL_SIG_NONE),
      labels = c(`TRUE` = "used as a replicate", `FALSE` = "dropped"),
      name = NULL, breaks = c("TRUE", "FALSE")) +
    ggplot2::facet_grid(Metric ~ ., scales = "free_y") +
    ggplot2::labs(
      x = NULL, y = NULL,
      title = "What each well contributed",
      subtitle = sprintf("%d well%s in the design, %d under the %s-cell floor",
                         nrow(des), if (nrow(des) == 1) "" else "s", nd,
                         cd_n(de$meta$min_cells)),
      caption = cd_wrap(paste(
        "Read this before trusting the volcano. Depth correction was",
        paste0("'", de$meta$size, "'"), "-- if one well carries several",
        "times the counts of its replicate, the correction is doing",
        "the work and the two depth options are worth comparing."),
        110)) +
    cd_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(
      angle = 90, hjust = 1, vjust = 0.5, size = 7))
}

# =====================================================================
# Figures the batch page adds
# =====================================================================

# Module or morphology contrast: the strongest effects, one row each.
# The effect is the table's own Diff column (difference of well means
# for a module, of log2 or linear well medians for morphology), drawn
# with its standard error, coloured by the FDR call.
cd_contrast_effect_plot <- function(tab, ref, alt, alpha = FDR_ALPHA,
                                    topn = 25L, what = "module",
                                    labels = TRUE) {
  if (is.null(tab) || !nrow(tab))
    return(cd_placeholder(sprintf("No %s was tested in this contrast.", what)))
  d <- data.table::as.data.table(tab)[is.finite(Diff)]
  if (!nrow(d)) return(cd_placeholder(sprintf("No %s returned an effect.", what)))
  d <- d[order(P)][seq_len(min(.N, topn))]
  d[, Call := ifelse(!is.finite(FDR) | FDR > alpha, "not significant",
                     ifelse(Diff > 0, "up", "down"))]
  lab <- if ("Label" %in% names(d)) d$Label else d[[1L]]
  lab[is.na(lab) | !nzchar(lab)] <- as.character(d[[1L]])[is.na(lab) | !nzchar(lab)]
  if ("Scale" %in% names(d))
    lab <- ifelse(d$Scale == "log2", paste0(lab, "  (log2)"), lab)
  d[, Name := factor(make.unique(lab), levels = rev(make.unique(lab)))]
  nsig <- sum(tab$FDR <= alpha, na.rm = TRUE)
  xl <- if (identical(what, "module")) "difference in mean module score"
        else "difference in well medians (log2 ratio where marked)"
  p <- ggplot2::ggplot(d, ggplot2::aes(Diff, Name, colour = Call)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey45", linewidth = 0.35) +
    # geom_errorbarh() is deprecated from ggplot2 4.0; a horizontal bar is
    # geom_errorbar() with orientation "y".
    ggplot2::geom_errorbar(ggplot2::aes(xmin = Diff - SE, xmax = Diff + SE),
                           width = 0, orientation = "y", linewidth = 0.4,
                           na.rm = TRUE) +
    ggplot2::geom_point(size = 2.2) +
    ggplot2::scale_colour_manual(values = .cd_de_sigcol(), name = NULL, drop = FALSE) +
    ggplot2::labs(
      x = xl, y = NULL,
      title = sprintf("%s: %s vs %s", tools::toTitleCase(
        if (identical(what, "module")) "module scores" else "morphology"), alt, ref),
      subtitle = sprintf("%d of %d tested at FDR <= %s; the %d smallest p-values shown",
                         nsig, nrow(tab), format(alpha), nrow(d)),
      caption = cd_wrap(paste(
        "One row per", what, "with its standard error. Each value is a",
        if (identical(what, "module")) "mean over a well's cells, and the test is"
        else "median over a well's cells, and the test is",
        "a moderated t over wells, so the bar width reflects the agreement",
        "between replicate wells, not the number of cells."), 104)) +
    cd_theme() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 7.5))
  if (!isTRUE(labels)) p <- p + ggplot2::theme(axis.text.y = ggplot2::element_blank())
  p
}

# Per-cluster DE: clusters by the targets that move most anywhere.
cd_de_by_cluster_plot <- function(bc, alpha = FDR_ALPHA, topn = 20L, labels = TRUE) {
  if (is.null(bc) || !nrow(bc)) {
    sk <- attr(bc, "skipped")
    return(cd_placeholder(cd_wrap(if (is.data.frame(sk) && nrow(sk))
      sprintf(paste("No cluster has %d or more wells per arm holding %d+ of",
                    "its cells, so none could be tested within itself."),
              attr(bc, "min_wells") %||% CD_DEC_MIN_WELLS,
              attr(bc, "min_cells") %||% CD_DEC_MIN_CELLS)
      else "No per-cluster result.", 58)))
  }
  d <- data.table::as.data.table(bc)[is.finite(log2FC)]
  best <- d[order(P), .(P = min(P)), by = .(Assay, Feature, Label)][order(P)]
  best <- best[seq_len(min(.N, topn))]
  d <- d[best[, .(Assay, Feature)], on = c("Assay", "Feature"), nomatch = 0L]
  d[, Name := paste0(cd_short_label(Label), "  [", Assay, "]")]
  d[, Name := factor(Name, levels = rev(unique(d$Name[order(match(
    paste(d$Assay, d$Feature), paste(best$Assay, best$Feature)))])))]
  d[, Cluster := factor(Cluster, levels = sort_clusters(unique(Cluster)))]
  d[, Mark := ifelse(is.finite(FDR) & FDR <= alpha, "*", "")]
  ct <- attr(bc, "contrast")
  lim <- max(abs(d$log2FC), na.rm = TRUE); if (!is.finite(lim) || lim <= 0) lim <- 1
  sk <- attr(bc, "skipped")
  nsk <- if (is.data.frame(sk)) length(unique(sk$Cluster[grepl("fewer than", sk$Reason)])) else 0L
  p <- ggplot2::ggplot(d, ggplot2::aes(Cluster, Name, fill = log2FC)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    ggplot2::scale_fill_gradient2(low = COL_SIG_DOWN, mid = "white", high = COL_SIG_UP,
                                  midpoint = 0, limits = c(-lim, lim),
                                  name = "log2 FC") +
    ggplot2::labs(
      x = "cluster", y = NULL,
      # The contrast is in the title because the figure travels alone --
      # into a slide or a manuscript -- without the folder that
      # names it.
      title = if (is.list(ct) && !is.null(ct$alt))
        sprintf("Within each cluster: %s vs %s", ct$alt, ct$ref)
        else "Differential analysis within each cluster",
      subtitle = sprintf("the %d targets with the smallest p-value in any cluster; * FDR <= %s",
                         nrow(best), format(alpha)),
      caption = cd_wrap(paste(
        "Each cluster is its own pseudobulk: the cells of that cluster summed",
        "per well, then tested over wells. A target moving in one cluster",
        "only is invisible to the whole-well contrast.",
        if (nsk) sprintf(paste("%d cluster(s) had too few wells holding enough",
                               "of their cells and are not drawn; the table",
                               "lists them with the reason."), nsk) else ""), 104)) +
    cd_theme() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 7.5))
  if (isTRUE(labels))
    p <- p + ggplot2::geom_text(ggplot2::aes(label = Mark), size = 3.6, vjust = 0.75)
  p
}

# Every contrast at once: significant calls per contrast and assay.
cd_de_overview_plot <- function(summ, alpha = FDR_ALPHA, labels = TRUE) {
  if (is.null(summ) || !nrow(summ))
    return(cd_placeholder("No contrast in the list has been run."))
  d <- data.table::as.data.table(summ)
  d[, Contrast := factor(Contrast, levels = rev(unique(Contrast)))]
  d[, Txt := sprintf("%d up / %d down\nof %d", Up, Down, Tested)]
  p <- ggplot2::ggplot(d, ggplot2::aes(Assay, Contrast, fill = Significant)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.6) +
    ggplot2::scale_fill_gradient(low = "grey95", high = COL_SIG_UP,
                                 name = sprintf("calls at\nFDR <= %s", format(alpha))) +
    ggplot2::labs(x = NULL, y = NULL,
                  title = "Significant targets per contrast and assay",
                  caption = cd_wrap(paste(
                    "Each tile is one pseudobulk contrast over wells. The count",
                    "depends on how many wells each arm has: a contrast resting",
                    "on two wells a side can only call large, consistent shifts."), 96)) +
    cd_theme() + ggplot2::theme(panel.grid = ggplot2::element_blank())
  if (isTRUE(labels))
    p <- p + ggplot2::geom_text(ggplot2::aes(label = Txt), size = 2.9, lineheight = 0.9)
  p
}

# The wells in one PCA, coloured by condition.
cd_well_pca_plot <- function(pca, cd = NULL, labels = TRUE) {
  s <- data.table::as.data.table(pca$scores)
  if (!nrow(s) || !"PC2" %in% names(s))
    return(cd_placeholder("The well PCA needs at least three wells."))
  shp <- intersect(c("Run", "Plate"), names(s))
  shp <- shp[vapply(shp, function(k) data.table::uniqueN(s[[k]]) > 1L, logical(1))]
  lev <- unique(s$Condition)
  pal <- if (!is.null(cd)) cd_level_colours(lev, cd) else NULL
  p <- ggplot2::ggplot(s, ggplot2::aes(PC1, PC2, colour = Condition)) +
    ggplot2::geom_point(if (length(shp)) ggplot2::aes(shape = .data[[shp[1]]]) else NULL,
                        size = 3.2, alpha = 0.95) +
    ggplot2::labs(
      x = sprintf("PC1 (%.0f%%)", 100 * pca$var[1]),
      y = sprintf("PC2 (%.0f%%)", 100 * pca$var[2]),
      title = "The wells, across every assay at once",
      caption = cd_wrap(sprintf(paste(
        "One point per well. Every feature is standardised across wells and",
        "each assay is weighted by one over the square root of its feature",
        "count, so %s carry equal weight. Replicate wells of one condition",
        "should sit together; a well sitting with another condition is the",
        "first thing to check before any contrast that uses it."),
        paste(pca$assays, collapse = ", ")), 100)) +
    cd_theme()
  p <- p + (if (!is.null(pal)) ggplot2::scale_colour_manual(values = pal) else
    cd_scale_colour("default"))
  if (isTRUE(labels))
    p <- p + ggrepel::geom_text_repel(ggplot2::aes(label = Well), size = 2.9,
                                      show.legend = FALSE, seed = 1,
                                      min.segment.length = 0.2)
  p
}
