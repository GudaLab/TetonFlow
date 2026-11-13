# =====================================================================
# TetonFlow :: R/12_tables.R
#
# Tables the app computes and draws but did not write: as plain
# functions of the run, so the figure on a page and the table exported
# beside it are one computation rather than two that can drift apart.
# Each page registers the ones that belong to it, and each page's suite
# checks the table against the numbers its figure draws.
#
#   cd_column_classes_table   what the app decided every input column is
#   cd_panel_table            the antibody/probe panel as parsed at load
#   cd_resolution_sweep_table clusters per Leiden resolution
#   cd_cluster_by_condition   cluster x condition: counts, % of cluster,
#                             % of condition, spread over wells
#   cd_cluster_centroids      each cluster's place on the embedding --
#                             where the map's labels sit
#   cd_group_means_all        every feature of every assay, mean per group
#                             (and per group x condition), on every
#                             analysed cell
# =====================================================================

#' What the app decided every input column is.
#'
#' The classification drives everything downstream -- which columns are
#' panel targets, which are morphology, which compartment a value is --
#' so a reader auditing a result needs it as much as the result.
cd_column_classes_table <- function(cd) {
  cls <- cd$cls
  if (is.null(cls) || !NROW(cls)) return(NULL)
  data.frame(Column = cls$col, Class = cls$class, Batch = cls$batch,
             `Batch prefix` = cls$prefix, Library = cls$library,
             `Base name` = cls$base, Feature = cls$feature,
             Compartment = cls$compartment, `Morphology family` = cls$family,
             `Stain channel` = cls$channel,
             check.names = FALSE, stringsAsFactors = FALSE)
}

#' The panel as parsed at load (RunStats.json, or Panel.json without it).
cd_panel_table <- function(cd) {
  p <- cd$panel
  if (is.null(p) || !NROW(p)) return(NULL)
  as.data.frame(p, stringsAsFactors = FALSE)
}

#' Clusters per Leiden resolution, as the sweep figure draws them.
cd_resolution_sweep_table <- function(cd) {
  e <- cd$emb
  if (is.null(e) || is.null(e$sweep) || !NROW(e$sweep)) return(NULL)
  s <- as.data.frame(e$sweep)
  out <- data.frame(Resolution = s$resolution, Clusters = s$clusters,
                    Resolved = s$resolved, Modularity = s$modularity,
                    Singletons = s$singletons, Fragments = s$frag_cells,
                    Chosen = isTRUE(is.finite(e$resolution)) &
                      abs(s$resolution - e$resolution) < 1e-9)
  names(out)[3] <- sprintf("Clusters with >= %d cells", CLUSTER_MIN_CELLS)
  names(out)[5] <- "One-cell clusters"
  names(out)[6] <- sprintf("Cells in clusters under %d", CLUSTER_MIN_CELLS)
  out
}

#' Cluster x condition: counts, % of cluster, % of condition, and how
#' the cluster's share varies between the condition's wells.
#'
#' The spread is the point. A cluster at 10% of a condition's cells might
#' be 10% of every well or 40% of one well and 0% of three; only the
#' second is a plate effect, and only the per-well numbers can say which.
cd_cluster_by_condition <- function(cd, by = "Condition") {
  d <- cd_emb_df(cd)
  if (is.null(d) || !nrow(d)) return(NULL)
  if (!by %in% names(d)) by <- "Group"
  dt <- data.table::data.table(Cluster = as.character(d$Cluster),
                               Level = as.character(d[[by]]),
                               Well = as.character(d$Well))
  dt <- dt[!is.na(Cluster) & !is.na(Level) & !is.na(Well)]
  if (!nrow(dt)) return(NULL)
  tab <- dt[, .(Cells = .N), by = .(Cluster, Level)]
  full <- data.table::CJ(Cluster = unique(dt$Cluster), Level = unique(dt$Level))
  tab <- merge(full, tab, by = c("Cluster", "Level"), all.x = TRUE)
  tab[is.na(Cells), Cells := 0L]
  tab[, PctCluster := 100 * Cells / sum(Cells), by = Cluster]
  tab[, PctLevel := 100 * Cells / sum(Cells), by = Level]

  # The cluster's share of each well, over the wells of that condition.
  wl <- unique(dt[, .(Well, Level)])
  wn <- dt[, .(N = .N), by = Well]
  cw <- dt[, .(n = .N), by = .(Well, Cluster)]
  per <- data.table::CJ(Well = unique(dt$Well), Cluster = unique(dt$Cluster))
  per <- merge(merge(per, wl, by = "Well"), wn, by = "Well")
  per <- merge(per, cw, by = c("Well", "Cluster"), all.x = TRUE)
  per[is.na(n), n := 0L]
  per[, P := 100 * n / N]
  sp <- per[, .(Wells = .N, Mean = mean(P),
                SD = if (.N > 1L) stats::sd(P) else NA_real_,
                Min = min(P), Max = max(P)), by = .(Cluster, Level)]
  out <- merge(tab, sp, by = c("Cluster", "Level"), all.x = TRUE)
  out <- out[order(match(Cluster, sort_clusters(unique(Cluster))), Level)]
  res <- data.frame(out$Cluster, out$Level, out$Cells, out$PctCluster,
                    out$PctLevel, out$Wells, out$Mean, out$SD, out$Min, out$Max,
                    stringsAsFactors = FALSE)
  names(res) <- c("Cluster", by, "Cells", "% of cluster", sprintf("%% of %s", tolower(by)),
                  "Wells", "Mean % of well", "SD % of well", "Min % of well",
                  "Max % of well")
  res
}

#' Each cluster's place on the embedding: the median of its cells'
#' coordinates, which is where the map puts its label. A cluster of
#' fewer than 10 cells is not labelled on the map; the table says which.
cd_cluster_centroids <- function(cd) {
  d <- cd_emb_df(cd)
  if (is.null(d) || !nrow(d)) return(NULL)
  c0 <- cd_centroids(d, "Cluster")
  if (is.null(c0)) return(NULL)
  c0 <- c0[order(match(c0$label, sort_clusters(c0$label))), , drop = FALSE]
  em <- toupper(cd$emb$embed %||% "embedding")
  out <- data.frame(Cluster = c0$label, Cells = c0$n, x = c0$dim1, y = c0$dim2,
                    `Labelled on the map` = c0$n >= 10L,
                    check.names = FALSE, stringsAsFactors = FALSE)
  names(out)[3:4] <- paste0(em, c("_1", "_2"))
  out
}

#' Every feature of every normalised assay: its mean per group, and per
#' group x split level, on every analysed cell.
#'
#' Two values per cell group. `Mean` is the normalised value. `Mean z`
#' averages each cell's z score over the analysed cells, with the cell's
#' z clipped at +/-4 -- exactly what the feature-view heatmap and dot plot
#' average, so one extreme cell cannot carry a small group.
cd_group_means_all <- function(cd, group = "Cluster", split = NULL, assays = NULL) {
  if (!cd_has_emb(cd) || !cd_has_norm(cd)) return(NULL)
  e <- cd$emb
  gv <- .cd_group_vec(cd, group)
  if (is.null(gv)) return(NULL)
  gv <- as.character(gv)
  sv <- NULL
  if (!is.null(split) && !identical(split, "none")) {
    meta <- cd_emb_df(cd)
    if (!split %in% names(meta)) return(NULL)
    sv <- as.character(meta[[split]])
  }
  keep <- !is.na(gv) & (if (is.null(sv)) TRUE else !is.na(sv))
  key <- if (is.null(sv)) gv else paste(gv, sv, sep = "\r")
  k <- key[keep]
  A <- intersect(assays %||% names(cd$norm$assays), names(cd$norm$assays))
  out <- data.table::rbindlist(lapply(A, function(a) {
    N <- cd$norm$assays[[a]]
    M <- N$mat[e$rows, , drop = FALSE]
    storage.mode(M) <- "double"
    mu <- colMeans(M, na.rm = TRUE)
    sdv <- matrixStats::colSds(M, na.rm = TRUE)
    Z <- sweep(M, 2L, mu)
    ok <- is.finite(sdv) & sdv > 0
    Z[, ok] <- sweep(Z[, ok, drop = FALSE], 2L, sdv[ok], "/")
    Z[, !ok] <- 0
    # pmin/pmax take their attributes from the FIRST argument: with a
    # scalar first the matrix would lose its dimensions.
    Z <- pmin(pmax(Z, -4), 4)
    S  <- rowsum(M[keep, , drop = FALSE], k, na.rm = TRUE)
    SZ <- rowsum(Z[keep, , drop = FALSE], k, na.rm = TRUE)
    C  <- rowsum((!is.na(M[keep, , drop = FALSE])) + 0, k)
    feat <- paste0(a, ":", N$targets)
    data.table::data.table(
      Key = rep(rownames(S), times = ncol(S)),
      Feature = rep(feat, each = nrow(S)),
      Cells = as.vector(C),
      Mean = as.vector(S) / pmax(as.vector(C), 1),
      MeanZ = as.vector(SZ) / pmax(as.vector(C), 1))
  }))
  if (!nrow(out)) return(NULL)
  out[, Group := sub("\r.*$", "", Key)]
  if (!is.null(sv)) out[, Split := sub("^[^\r]*\r", "", Key)]
  out[, Assay := cd_assay_label(cd_feature_assay(Feature))]
  out[, Target := cd_short_label(cd_feature_labels(cd, Feature))]
  o <- list(out$Assay, match(out$Feature, unique(out$Feature)),
            match(out$Group, sort_clusters(unique(out$Group))))
  if (!is.null(sv)) o <- c(o, list(match(out$Split, sort(unique(out$Split)))))
  out <- out[do.call(order, o)]
  res <- data.frame(out$Assay, out$Feature, out$Target, out$Group,
                    stringsAsFactors = FALSE)
  names(res) <- c("Assay", "Feature", "Target", group)
  if (!is.null(sv)) res[[split]] <- out$Split
  res$Cells <- out$Cells
  res$Mean <- out$Mean
  res$`Mean z (cells clipped at +/-4)` <- out$MeanZ
  res
}
