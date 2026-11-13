# =====================================================================
# TetonFlow :: R/13_trajectory.R
#
# Trajectory and pseudotime on the clustered cells, the page the other
# SpatioProfiler apps call "Trajectory and Pseudotime Analysis".
#
#   Monocle 3   (Cao et al. 2019) when the monocle3 package is installed:
#               a principal graph learned on the run's UMAP, cells ordered
#               from the root group
#   built-in    the shortest-path distance from the root group through the
#               k-nearest-neighbour graph of the run's principal components
#               (the graph the clustering used), scaled to 0-1 -- a
#               diffusion-free geodesic pseudotime that needs no package
#
# The root is a group (a cluster or an annotated cell state) chosen on the
# page: pseudotime only means something once a start is named, and the
# app cannot know which state is the beginning.
# =====================================================================

CD_TRAJ_METHODS <- c("Monocle 3 (if installed)" = "monocle3", "Built-in graph pseudotime" = "builtin")

# k nearest neighbours of each row of X (cells x PCs): RANN, then dbscan,
# then an exact search in blocks.
.cd_traj_knn <- function(X, k) {
  k <- min(k, nrow(X) - 1L)
  if (requireNamespace("RANN", quietly = TRUE)) {
    nn <- RANN::nn2(X, k = k + 1L)
    return(list(idx = nn$nn.idx[, -1, drop = FALSE], dist = nn$nn.dists[, -1, drop = FALSE]))
  }
  if (requireNamespace("dbscan", quietly = TRUE)) {
    nn <- dbscan::kNN(X, k = k)
    return(list(idx = nn$id, dist = nn$dist))
  }
  idx <- matrix(0L, nrow(X), k); dst <- matrix(0, nrow(X), k)
  sq <- rowSums(X^2)
  for (b in split(seq_len(nrow(X)), ceiling(seq_len(nrow(X)) / 1000L))) {
    d2 <- outer(sq[b], sq, "+") - 2 * X[b, , drop = FALSE] %*% t(X)
    d2[cbind(seq_along(b), b)] <- Inf
    o <- t(apply(d2, 1, function(r) order(r)[seq_len(k)]))
    idx[b, ] <- o
    dst[b, ] <- sqrt(pmax(t(vapply(seq_along(b), function(i) d2[i, o[i, ]], numeric(k))), 0))
  }
  list(idx = idx, dist = dst)
}

#' Pseudotime of the embedded cells.
#'   group      "Cluster" or another grouping of .cd_group_vec()
#'   root       the group the trajectory starts from
#'   method     "monocle3" or "builtin"
#'   max_cells  cells used (a stratified subsample above it)
cd_trajectory <- function(cd, group = "Cluster", root = NULL, method = c("monocle3", "builtin"),
                          max_cells = 30000L, k = NULL, progress = NULL) {
  method <- match.arg(method)
  if (!cd_has_emb(cd)) cd_stop("cluster the run first (Clustering and UMAP)")
  e <- cd$emb
  gv <- .cd_group_vec(cd, group)
  if (is.null(gv)) cd_stop("the grouping '", group, "' is not available for this run")
  gv <- as.character(gv)
  i <- seq_along(e$cells)
  if (length(i) > max_cells) {
    set.seed(1L)
    i <- sort(unlist(lapply(split(i, gv), function(x)
      if (length(x) <= ceiling(max_cells * length(x) / length(gv))) x
      else sample(x, ceiling(max_cells * length(x) / length(gv))))))
  }
  groups <- gv[i]
  root <- as.character(root %||% names(sort(table(groups), decreasing = TRUE))[1])
  if (!root %in% groups) cd_stop("the root group '", root, "' has no cells")
  pcs <- e$pcs[i, , drop = FALSE]
  xy <- e$xy[i, , drop = FALSE]
  note <- function(x) if (is.function(progress)) progress(x)
  used <- method
  graph_edges <- NULL
  pt <- NULL
  if (identical(method, "monocle3")) {
    if (!requireNamespace("monocle3", quietly = TRUE)) {
      used <- "builtin"
      note("monocle3 is not installed; using the built-in graph pseudotime")
    } else {
      note("Monocle 3: principal graph on the UMAP")
      pt <- tryCatch({
        feats <- e$features %||% colnames(pcs)
        expr <- Matrix::Matrix(t(pcs), sparse = TRUE)
        rownames(expr) <- paste0("PC", seq_len(nrow(expr))); colnames(expr) <- paste0("cell", i)
        cds <- monocle3::new_cell_data_set(
          expr, cell_metadata = data.frame(group = groups, row.names = colnames(expr)),
          gene_metadata = data.frame(gene_short_name = rownames(expr), row.names = rownames(expr)))
        SingleCellExperiment::reducedDims(cds)$PCA <- pcs
        um <- xy; rownames(um) <- colnames(expr); colnames(um) <- c("UMAP_1", "UMAP_2")
        SingleCellExperiment::reducedDims(cds)$UMAP <- um
        cds <- monocle3::cluster_cells(cds, reduction_method = "UMAP")
        cds <- monocle3::learn_graph(cds, use_partition = TRUE, verbose = FALSE)
        # root: the principal-graph node closest to the root group's cells
        cl <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
        rv <- cl[groups == root, 1]
        node <- igraph::V(monocle3::principal_graph(cds)[["UMAP"]])$name[as.numeric(names(which.max(table(rv))))]
        cds <- monocle3::order_cells(cds, root_pr_nodes = node)
        dp <- t(cds@principal_graph_aux[["UMAP"]]$dp_mst)
        g <- monocle3::principal_graph(cds)[["UMAP"]]
        el <- igraph::as_edgelist(g, names = TRUE)
        graph_edges <- data.frame(x = dp[el[, 1], 1], y = dp[el[, 1], 2], xend = dp[el[, 2], 1], yend = dp[el[, 2], 2])
        as.numeric(monocle3::pseudotime(cds, reduction_method = "UMAP"))
      }, error = function(err) {
        note(paste("Monocle 3 failed (", conditionMessage(err), "); using the built-in graph pseudotime"))
        NULL
      })
      if (is.null(pt)) used <- "builtin"
    }
  }
  if (identical(used, "builtin")) {
    note("Neighbour graph of the principal components")
    k <- as.integer(k %||% e$k %||% 15L)
    nn <- .cd_traj_knn(pcs, k)
    el <- cbind(rep(seq_len(nrow(pcs)), ncol(nn$idx)), as.vector(nn$idx))
    g <- igraph::graph_from_edgelist(el, directed = FALSE)
    igraph::E(g)$weight <- pmax(as.vector(nn$dist), 1e-9)
    g <- igraph::simplify(g, edge.attr.comb = "min")
    note("Shortest paths from the root group")
    rc <- which(groups == root)
    centre <- colMeans(pcs[rc, , drop = FALSE])
    start <- rc[which.min(rowSums(sweep(pcs[rc, , drop = FALSE], 2, centre)^2))]
    d <- as.numeric(igraph::distances(g, v = start, weights = igraph::E(g)$weight))
    d[!is.finite(d)] <- NA_real_
    pt <- d
  }
  pt[!is.finite(pt)] <- NA_real_
  rng <- range(pt, na.rm = TRUE)
  scaled <- if (all(is.finite(rng)) && diff(rng) > 0) (pt - rng[1]) / diff(rng) else pt
  cells <- data.frame(Cell = e$cells[i], Group = groups, dim1 = xy[, 1], dim2 = xy[, 2],
                      Pseudotime = round(scaled, 5), stringsAsFactors = FALSE)
  list(cells = cells, rows = e$rows[i], group = group, root = root, method = used,
       requested = method, edges = graph_edges, n_unreached = sum(is.na(scaled)),
       at = Sys.time())
}

#' Spearman correlation of every normalized feature with pseudotime.
cd_trajectory_features <- function(cd, tr, assays = NULL) {
  assays <- intersect(assays %||% names(cd$norm$assays), names(cd$norm$assays))
  ok <- !is.na(tr$cells$Pseudotime)
  pt <- tr$cells$Pseudotime[ok]
  rows <- tr$rows[ok]
  out <- do.call(rbind, lapply(assays, function(a) {
    A <- cd$norm$assays[[a]]
    M <- as.matrix(A$mat[rows, , drop = FALSE])
    rk <- rank(pt)
    rho <- suppressWarnings(stats::cor(apply(M, 2, rank), rk))
    rho <- as.numeric(rho)
    n <- length(pt)
    tstat <- rho * sqrt((n - 2) / pmax(1 - rho^2, 1e-12))
    p <- 2 * stats::pt(-abs(tstat), df = n - 2)
    data.frame(Feature = paste0(a, ":", A$targets), Assay = a, Target = A$targets,
               Spearman_rho = round(rho, 4), P = signif(p, 4), stringsAsFactors = FALSE)
  }))
  if (is.null(out) || !nrow(out)) return(data.frame())
  out$FDR <- signif(stats::p.adjust(out$P, "BH"), 4)
  out <- out[is.finite(out$Spearman_rho), , drop = FALSE]
  out[order(-abs(out$Spearman_rho)), , drop = FALSE]
}

cd_trajectory_umap_plot <- function(tr) {
  d <- tr$cells
  p <- ggplot2::ggplot(d, ggplot2::aes(dim1, dim2)) +
    ggplot2::geom_point(ggplot2::aes(colour = Pseudotime), size = 0.5, alpha = 0.8) +
    ggplot2::scale_colour_viridis_c(option = "plasma", na.value = "grey85", name = "Pseudotime") +
    ggplot2::labs(x = "UMAP 1", y = "UMAP 2",
                  title = sprintf("Pseudotime from %s (%s)", tr$root,
                                  if (identical(tr$method, "monocle3")) "Monocle 3" else "built-in graph pseudotime"),
                  subtitle = if (tr$n_unreached) sprintf("%s cells not connected to the root (grey)", cd_n(tr$n_unreached)) else NULL) +
    davis_theme(12)
  if (!is.null(tr$edges) && nrow(tr$edges))
    p <- p + ggplot2::geom_segment(data = tr$edges, ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
                                   colour = "black", linewidth = 0.6, inherit.aes = FALSE)
  rc <- d[d$Group == tr$root, , drop = FALSE]
  if (nrow(rc)) p <- p + ggplot2::annotate("point", x = stats::median(rc$dim1), y = stats::median(rc$dim2),
                                           shape = 21, size = 5, fill = "white", colour = "black", stroke = 1.2)
  p
}

cd_trajectory_group_plot <- function(tr, group_label = "Group") {
  d <- tr$cells[!is.na(tr$cells$Pseudotime), , drop = FALSE]
  ord <- names(sort(tapply(d$Pseudotime, d$Group, stats::median)))
  d$Group <- factor(d$Group, levels = ord)
  ggplot2::ggplot(d, ggplot2::aes(Group, Pseudotime, fill = Group)) +
    ggplot2::geom_violin(scale = "width", colour = NA, alpha = 0.85) +
    ggplot2::geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
    ggplot2::scale_fill_manual(values = davis_palette(length(ord)), guide = "none") +
    ggplot2::labs(x = group_label, y = "Pseudotime", title = "Pseudotime of each group, in order") +
    davis_theme(12) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

cd_trajectory_feature_plot <- function(cd, tr, feats, n = 12L) {
  if (is.null(feats) || !nrow(feats)) return(davis_notice_plot("No features", "No normalized feature to correlate."))
  top <- utils::head(feats$Feature, n)
  long <- cd_feature_long(cd, top, group = tr$group)
  if (is.null(long) || !nrow(long)) return(davis_notice_plot("No features", "No per-cell values for the top features."))
  long <- as.data.frame(long)
  e <- cd$emb
  pt <- stats::setNames(tr$cells$Pseudotime, as.character(match(tr$cells$Cell, e$cells)))
  long$Pseudotime <- pt[as.character(long$Cell)]
  long <- long[is.finite(long$Pseudotime), , drop = FALSE]
  if (!nrow(long)) return(davis_notice_plot("No features", "The plotted cells have no pseudotime."))
  long$Label <- factor(long$Label, levels = unique(long$Label[match(top, long$Feature)]))
  ggplot2::ggplot(long, ggplot2::aes(Pseudotime, Zc)) +
    ggplot2::geom_point(size = 0.3, alpha = 0.25, colour = "grey45") +
    ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "#d7301f", linewidth = 1) +
    ggplot2::facet_wrap(~Label, scales = "free_y") +
    ggplot2::labs(x = "Pseudotime", y = "Scaled value (z)",
                  title = "Features that change most along the trajectory") +
    davis_theme(11)
}
