# =====================================================================
# TetonFlow :: R/06d_groups.R
#
# Groups and samples: how many cells each group holds, which CRISPR
# target genes they carry, and what they look like.
#
# A group is a condition, a well (one sample), a cluster, a target gene
# or a cell state. For each, cd_group_summary() counts every cell of the
# run once:
#
#   Cells      cells in the table with this group
#   Kept       of those, kept by QC
#   OnImages   of those, in a field the run has an image of
#   Wells, Fields, Share (% of the run's cells)
#   Top genes  the commonest target genes, with counts (for a gene
#              grouping, the commonest conditions instead)
#
# Every cell is in exactly one row: cells outside a grouping (not
# clustered, no state, no guide call) are a row of their own, so the
# Cells column always adds up to the run.
# =====================================================================

CD_GROUP_OUTSIDE <- c(Cluster = "Not clustered", cellstate = "No cell state",
                      Gene = "Unassigned", Condition = "No condition", Well = "No well")

#' Groupings the run supports, as select choices.
cd_group_choices <- function(cd) {
  if (is.null(cd) || is.null(cd$dt)) return(character(0))
  ch <- c("Condition" = "Condition", "Well (one sample)" = "Well")
  if (cd_has_emb(cd)) ch <- c(ch, "Cluster" = "Cluster")
  if (!is.null(cd_guide_col(cd))) ch <- c(ch, "CRISPR target gene" = "Gene")
  if (isTRUE(.cd_has_states(cd))) ch <- c(ch, "Cell state (annotated)" = "cellstate")
  ch
}

#' One group label per table row, with cells outside the grouping named.
cd_group_of_cells <- function(cd, by) {
  n <- nrow(cd$dt)
  v <- switch(by,
    Well = as.character(cd$dt$Well),
    cd_image_cell_values(cd, by))
  if (is.null(v) || is.numeric(v)) cd_stop("there is no grouping called ", by, " in this run")
  v <- as.character(v)
  v[is.na(v) | !nzchar(v)] <- CD_GROUP_OUTSIDE[[by]] %||% "None"
  v
}

#' The order groups are listed in: the run's own condition order, wells
#' and clusters naturally, the rest by size -- and the outside-the-grouping
#' row last.
.cd_group_levels <- function(cd, by, v) {
  u <- unique(v)
  out <- CD_GROUP_OUTSIDE[[by]] %||% "None"
  lev <- switch(by,
    Condition = c(intersect(levels(cd$wells$Group), u), sort(setdiff(u, levels(cd$wells$Group)))),
    Well = sort_clusters(u), Cluster = sort_clusters(u),
    names(sort(table(v), decreasing = TRUE)))
  c(setdiff(lev, out), intersect(out, u))
}

#' The target gene (or, grouping by gene, the condition) of each cell:
#' the second dimension the summary breaks each group down by.
.cd_group_cross <- function(cd, by) {
  if (identical(by, "Gene")) return(list(name = "Condition", v = cd_group_of_cells(cd, "Condition")))
  g <- cd_guide_col(cd)
  if (is.null(g)) return(NULL)
  list(name = "Gene", v = cd_guide_label(cd$dt[[g]]))
}

cd_group_summary <- function(cd, by = "Condition", top = 3L) {
  v <- cd_group_of_cells(cd, by)
  lev <- .cd_group_levels(cd, by, v)
  keep <- cd$keep %||% rep(TRUE, nrow(cd$dt))
  imaged <- if (cd_has_images(cd)) as.character(cd$dt$Tile) %in% cd$images$fields$Tile else
    rep(FALSE, nrow(cd$dt))
  d <- data.table::data.table(G = factor(v, levels = lev), Well = as.character(cd$dt$Well),
                              Tile = as.character(cd$dt$Tile), Kept = keep, Img = imaged)
  s <- d[, .(Cells = .N, Kept = sum(Kept), OnImages = sum(Img & Kept),
             Wells = data.table::uniqueN(Well), Fields = data.table::uniqueN(Tile)), by = G]
  s[, Share := 100 * Cells / nrow(d)]
  cr <- .cd_group_cross(cd, by)
  if (!is.null(cr)) {
    d[, X := cr$v]
    tops <- d[, .N, by = .(G, X)][order(G, -N)][, .(Top = paste(sprintf("%s %s", utils::head(X, top),
                                                                        cd_n(utils::head(N, top))),
                                                              collapse = "; ")), by = G]
    s <- merge(s, tops, by = "G", all.x = TRUE)
    data.table::setnames(s, "Top", if (identical(cr$name, "Gene")) "Top target genes" else "Top conditions")
  }
  if (identical(by, "Well")) {
    w <- as.data.frame(cd$wells)
    s[, Condition := as.character(w$WellLabel[match(as.character(G), w$Well)])]
  }
  data.table::setorder(s, G)
  data.table::setnames(s, "G", "Group")
  s[, Group := as.character(Group)]
  data.table::setattr(s, "by", by)    # not attr<-: that copies the table
  s[]
}

#' Group x gene (or group x condition) counts, with each gene's share of
#' its group (columns of the heatmap sum to 100).
cd_group_composition <- function(cd, by = "Condition") {
  cr <- .cd_group_cross(cd, by)
  if (is.null(cr)) return(NULL)
  v <- cd_group_of_cells(cd, by)
  lev <- .cd_group_levels(cd, by, v)
  d <- data.table::data.table(Group = factor(v, levels = lev), Item = cr$v)
  m <- d[, .(Cells = .N), by = .(Group, Item)]
  m[, ShareOfGroup := 100 * Cells / sum(Cells), by = Group]
  m[, ShareOfItem := 100 * Cells / sum(Cells), by = Item]
  data.table::setorder(m, Group, -Cells)
  m[, Group := as.character(Group)]
  data.table::setnames(m, c("Item", "ShareOfItem"),
                       c(cr$name, paste0("ShareOf", cr$name)))
  data.table::setattr(m, "cross", cr$name)
  m[]
}

# Colours for the second dimension: conditions keep their own colours;
# genes take the palette by frequency, with the non-targeting control and
# unassigned cells in greys so they never look like a target.
.cd_cross_colours <- function(cd, items, cross) {
  if (identical(cross, "Condition")) return(cd_level_colours(items, cd))
  real <- setdiff(items, c("Unassigned", "NT", "Other genes"))
  col <- stats::setNames(cd_pal(length(real)), real)
  c(col, Unassigned = "grey82", NT = "grey45", `Other genes` = "grey65")[items]
}

.cd_group_top_items <- function(m, cross, n_items) {
  tot <- m[, .(N = sum(Cells)), by = c(cross)][order(-N)]
  items <- tot[[cross]]
  fixed <- intersect(c("NT", "Unassigned"), items)
  keep <- utils::head(setdiff(items, fixed), n_items)
  list(keep = keep, fixed = fixed, other = setdiff(items, c(keep, fixed)), tot = tot)
}

#' Cells per group, stacked by target gene (by condition for a gene
#' grouping).
cd_group_counts_plot <- function(cd, by = "Condition", n_items = 8L, labels = TRUE) {
  m <- cd_group_composition(cd, by)
  s <- cd_group_summary(cd, by)
  ttl <- names(cd_group_choices(cd))[cd_group_choices(cd) == by] %||% by
  if (is.null(m)) {
    p <- ggplot2::ggplot(s, ggplot2::aes(factor(Group, levels = Group), Cells)) +
      ggplot2::geom_col(fill = "grey45", width = 0.75)
    cross <- NULL
  } else {
    cross <- attr(m, "cross")
    ti <- .cd_group_top_items(m, cross, n_items)
    m[, Show := ifelse(get(cross) %in% c(ti$keep, ti$fixed), get(cross), "Other genes")]
    mm <- m[, .(Cells = sum(Cells)), by = .(Group, Show)]
    item_lev <- c(ti$keep, if (length(ti$other)) "Other genes", ti$fixed)
    mm[, Show := factor(Show, levels = item_lev)]
    mm[, Group := factor(Group, levels = s$Group)]
    p <- ggplot2::ggplot(mm, ggplot2::aes(Group, Cells, fill = Show)) +
      ggplot2::geom_col(width = 0.75, colour = "white", linewidth = 0.2) +
      ggplot2::scale_fill_manual(values = .cd_cross_colours(cd, item_lev, cross),
                                 name = if (identical(cross, "Gene")) "Target gene" else "Condition")
  }
  if (isTRUE(labels))
    p <- p + ggplot2::geom_text(data = s, ggplot2::aes(factor(Group, levels = Group), Cells,
                                                       label = cd_n(Cells)),
                                inherit.aes = FALSE, vjust = -0.35, size = 3, colour = "grey20")
  p + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.08)),
                                  labels = function(x) cd_n(x)) +
    ggplot2::labs(x = NULL, y = "Cells",
                  title = sprintf("Cells per %s%s", tolower(ttl),
                                  if (is.null(cross)) "" else
                                    if (identical(cross, "Gene")) ", by CRISPR target gene" else ", by condition"),
                  caption = cd_wrap(sprintf(paste(
                    "Every cell of the run is counted once (%s in all), QC-removed cells",
                    "included; the table beside gives the cells kept by QC and on images.%s"),
                    cd_n(sum(s$Cells)),
                    if (identical(cross, "Gene")) paste(
                      " NT is the non-targeting control guide; Unassigned cells have no",
                      "guide call.") else ""), 100)) +
    cd_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = if (nrow(s) > 6L) 35 else 0,
                                                       hjust = if (nrow(s) > 6L) 1 else 0.5),
                   plot.title.position = "plot", plot.caption.position = "plot")
}

#' Each gene's share of each group's cells (columns sum to 100%).
cd_group_share_heatmap <- function(cd, by = "Condition", n_items = 8L, labels = TRUE) {
  m <- cd_group_composition(cd, by)
  if (is.null(m)) return(cd_placeholder(
    "This run has no CRISPR guide calls, so there is no gene composition to show.",
    "Target genes per group"))
  cross <- attr(m, "cross")
  s <- cd_group_summary(cd, by)
  ti <- .cd_group_top_items(m, cross, n_items)
  m[, Show := ifelse(get(cross) %in% c(ti$keep, ti$fixed), get(cross), "Other genes")]
  mm <- m[, .(Share = sum(ShareOfGroup), Cells = sum(Cells)), by = .(Group, Show)]
  full <- data.table::CJ(Group = s$Group, Show = unique(mm$Show))
  mm <- merge(full, mm, by = c("Group", "Show"), all.x = TRUE)
  mm[is.na(Share), `:=`(Share = 0, Cells = 0L)]
  overall <- ti$tot[, .(Show = get(cross), Pct = 100 * N / sum(N))]
  item_lev <- c(ti$keep, if (length(ti$other)) "Other genes", ti$fixed)
  ov <- stats::setNames(overall$Pct, overall$Show)
  if (length(ti$other)) ov["Other genes"] <- sum(overall$Pct[overall$Show %in% ti$other])
  mm[, Show := factor(Show, levels = rev(item_lev))]
  mm[, Group := factor(Group, levels = s$Group)]
  ttl <- names(cd_group_choices(cd))[cd_group_choices(cd) == by] %||% by
  p <- ggplot2::ggplot(mm, ggplot2::aes(Group, Show, fill = Share)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.6) +
    ggplot2::scale_fill_gradient(low = "#f7fbff", high = "#08306b", limits = c(0, NA),
                                 name = "% of the\ngroup's cells") +
    ggplot2::scale_y_discrete(labels = function(x) sprintf("%s (%.0f%% overall)", x, ov[x])) +
    ggplot2::labs(x = NULL, y = NULL,
                  title = sprintf("%s per %s",
                                  if (identical(cross, "Gene")) "Target genes" else "Conditions",
                                  tolower(ttl)),
                  caption = cd_wrap(paste(
                    "Each column is one group and sums to 100%: the share of its cells carrying",
                    "each", if (identical(cross, "Gene")) "target gene" else "condition",
                    "(in brackets, that share over the whole run). A row much darker in one",
                    "column than its overall share is enriched there."), 100)) +
    cd_theme(grid = FALSE) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = if (nrow(s) > 6L) 35 else 0,
                                                       hjust = if (nrow(s) > 6L) 1 else 0.5),
                   plot.title.position = "plot", plot.caption.position = "plot")
  if (isTRUE(labels))
    p <- p + ggplot2::geom_text(ggplot2::aes(label = sprintf("%.0f", Share),
                                             colour = I(ifelse(Share > 0.55 * max(Share), "white", "grey20"))),
                                size = 2.9)
  p
}
