# =====================================================================
# TetonFlow :: R/13b_traj_monocle.R
#
# Trajectory and Pseudotime Analysis as in XeniumFlow, MerscopeFlow and
# VisiumFlow (Monocle 3): 1. learn the principal graph on the run's UMAP,
# 2. order the cells in pseudotime from a root group, 3. find the
# features that change along the pseudotime (graph_test, Moran's I),
# 4. plot them. Ported from XeniumFlow R/trajectory.R (xs_ -> tc_); the
# Seurat object it works on is built from the run by tc_traj_seurat().
# =====================================================================

tc_natural_levels <- function(x) {
  x <- unique(as.character(x)); x <- x[!is.na(x) & nzchar(trimws(x))]
  if (!length(x)) return(x)
  n <- suppressWarnings(as.numeric(x))
  if (all(is.finite(n))) return(x[order(n, x)])
  if (requireNamespace("stringi", quietly = TRUE)) return(stringi::stri_sort(x, numeric = TRUE))
  sort(x)
}
tc_palette <- function(n) grDevices::hcl.colors(max(1, n), "Dynamic")

# A Seurat object of the embedded cells for Monocle 3: the raw values of one
# assay (RNA when the run has it) as counts, the run's UMAP, the clusters and
# annotated cell states, the well as sample and the cell position in microns.
tc_traj_seurat <- function(cd, assay = NULL) {
  if (!cd_has_emb(cd)) cd_stop("cluster the run first (Clustering and UMAP)")
  e <- cd$emb
  assays <- names(cd$norm$assays)
  if (is.null(assay) || !assay %in% assays) assay <- if ("RNA" %in% assays) "RNA" else assays[[1]]
  targets <- cd$norm$assays[[assay]]$targets
  raw <- cd_assay_matrix(cd, assay, cells = e$cells, cols = targets)
  if (is.null(raw) || !ncol(raw)) cd_stop("the assay '", assay, "' has no targets")
  raw[raw < 0] <- 0
  cells <- paste0("cell", e$cells)
  feats <- make.unique(gsub("_", "-", cd_feature_labels(cd, paste0(assay, ":", targets))))
  counts <- Matrix::Matrix(t(raw), sparse = TRUE)
  dimnames(counts) <- list(feats, cells)
  md <- data.frame(row.names = cells, seurat_clusters = factor(e$clusters, levels = tc_natural_levels(e$clusters)),
                   sample = as.character(e$well), stringsAsFactors = FALSE)
  st <- tryCatch(.cd_group_vec(cd, "cellstate"), error = function(err) NULL)
  if (!is.null(st) && length(st) == length(cells)) md$cell_state <- factor(as.character(st))
  if (all(c("Xum", "Yum") %in% names(cd$dt))) {
    md$center_x <- as.numeric(cd$dt$Xum[e$cells]); md$center_y <- as.numeric(cd$dt$Yum[e$cells])
  } else if (all(c("X", "Y") %in% names(cd$dt))) {
    md$center_x <- as.numeric(cd$dt$X[e$cells]); md$center_y <- as.numeric(cd$dt$Y[e$cells])
  }
  obj <- SeuratObject::CreateSeuratObject(counts, assay = "TC", meta.data = md, min.cells = 0, min.features = 0)
  xy <- as.matrix(e$xy); dimnames(xy) <- list(cells, c("UMAP_1", "UMAP_2"))
  obj[["umap"]] <- SeuratObject::CreateDimReducObject(embeddings = xy, key = "UMAP_", assay = "TC")
  # log-normalised values for the gene plots (as Seurat's LogNormalize)
  lib <- Matrix::colSums(counts); lib[lib <= 0] <- 1
  SeuratObject::LayerData(obj, assay = "TC", layer = "data") <-
    methods::as(log1p(Matrix::t(Matrix::t(counts) / lib) * 1e4), "CsparseMatrix")
  obj@misc$tc_traj_assay <- assay
  obj
}
#
# This module deliberately keeps trajectory state separate from the Seurat
# object.  The returned model contains a Monocle cell_data_set and compact
# provenance only; callers publish the final, cell-level metadata explicitly
# with tc_trajectory_publish().  Count matrices remain sparse throughout.

tc_trajectory_require <- function() {
  needed <- c("monocle3", "SingleCellExperiment", "SummarizedExperiment")
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop(
      "Monocle 3 trajectory analysis requires the Bioconductor package(s): ",
      paste(missing, collapse = ", "),
      ". Install them during TetonFlow setup, then restart the application.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

tc_trajectory_report <- function(progress, fraction, label) {
  if (!is.function(progress)) return(invisible(NULL))
  args <- tryCatch(names(formals(progress)), error = function(e) NULL)
  if (length(args) >= 2L || "..." %in% args) progress(fraction, label) else progress(label)
  invisible(NULL)
}

tc_trajectory_scalar_integer <- function(value, label, lower, upper) {
  if (length(value) != 1L || !is.numeric(value) || is.na(value) ||
      !is.finite(value) || value != floor(value) || value < lower || value > upper) {
    stop(label, " must be an integer between ", lower, " and ", upper, ".",
         call. = FALSE)
  }
  as.integer(value)
}

tc_trajectory_validate_model <- function(model, ordered = FALSE) {
  tc_trajectory_require()
  if (!inherits(model, "tc_trajectory_model") || !is.list(model) ||
      is.null(model$cds) || !methods::is(model$cds, "cell_data_set")) {
    stop("The trajectory model is invalid. Learn the Monocle 3 graph again.",
         call. = FALSE)
  }
  if (!identical(model$stage, "learned") && !identical(model$stage, "ordered")) {
    stop("The trajectory model has an unknown stage. Learn the graph again.",
         call. = FALSE)
  }
  if (isTRUE(ordered) && !identical(model$stage, "ordered")) {
    stop("Order cells from a root identity before viewing pseudotime.",
         call. = FALSE)
  }
  invisible(model)
}

# Cells x graph nodes that fit in half of the available memory (Linux:
# /proc/meminfo; elsewhere 2.5e7), between 1e7 and 1e8. The environment
# variable XS_DAVIS_TRAJECTORY_NODE_BUDGET sets it explicitly (for example on
# servers whose memory limit is lower than the memory reported by the system).
tc_trajectory_node_budget <- function() {
  env <- suppressWarnings(as.numeric(Sys.getenv("XS_DAVIS_TRAJECTORY_NODE_BUDGET", "")))
  if (length(env) == 1L && is.finite(env) && env > 0) return(env)
  avail <- tryCatch({
    m <- readLines("/proc/meminfo", warn = FALSE)
    as.numeric(sub("^MemAvailable:\\s+([0-9]+).*", "\\1", grep("^MemAvailable:", m, value = TRUE))) * 1024
  }, error = function(e) NA_real_, warning = function(w) NA_real_)
  budget <- if (length(avail) == 1L && is.finite(avail)) avail * 0.5 / (8 * 12) else 2.5e7
  min(1e8, max(1e7, budget))
}

#' Learn a Monocle 3 principal graph on an existing Seurat UMAP.
#'
#' @return A compact list of class `tc_trajectory_model`.  It intentionally
#'   does not retain the input Seurat object.
#'   group_by  metadata column whose labels are used as the Monocle clusters
#'             (VisiumFlow: Seurat clusters or predicted cell types). With
#'             use_partition = FALSE all cells form one partition, as in VisiumFlow.
tc_trajectory_learn_graph <- function(obj, assay = NULL, reduction = "umap",
                                      k = 20L, use_partition = TRUE,
                                      close_loop = TRUE, seed = 1234L,
                                      learn_graph_control = NULL,
                                      progress = NULL, group_by = NULL) {
  tc_trajectory_require()
  if (!inherits(obj, "Seurat"))
    stop("Trajectory learning requires a Seurat object.", call. = FALSE)
  if (length(reduction) != 1L || is.na(reduction) || !nzchar(reduction) ||
      !reduction %in% names(obj@reductions)) {
    stop("Run clustering and create a UMAP reduction before learning a trajectory.",
         call. = FALSE)
  }
  if (!is.logical(use_partition) || length(use_partition) != 1L || is.na(use_partition) ||
      !is.logical(close_loop) || length(close_loop) != 1L || is.na(close_loop)) {
    stop("Trajectory partition and loop options must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(learn_graph_control) && !is.list(learn_graph_control))
    stop("Monocle learn_graph_control must be a list or NULL.", call. = FALSE)

  cells <- colnames(obj)
  if (length(cells) < 10L)
    stop("Trajectory learning requires at least 10 cells after QC.", call. = FALSE)
  k <- tc_trajectory_scalar_integer(k, "Trajectory neighbor count", 2L,
                                    .Machine$integer.max)
  # Keep the UI default usable for small post-QC datasets while respecting the
  # kNN requirement that a cell cannot be its own neighbor.
  k <- min(k, length(cells) - 1L)
  seed <- tc_trajectory_scalar_integer(seed, "Trajectory random seed", 0L,
                                       .Machine$integer.max)

  tc_trajectory_report(progress, 0.05, "Validate UMAP coordinates")
  embedding <- SeuratObject::Embeddings(obj, reduction = reduction)
  if (ncol(embedding) < 2L || is.null(rownames(embedding)) ||
      anyDuplicated(rownames(embedding)) || !all(cells %in% rownames(embedding))) {
    stop("The selected UMAP must contain unique coordinates for every retained cell.",
         call. = FALSE)
  }
  embedding <- as.matrix(embedding[cells, seq_len(2L), drop = FALSE])
  if (any(!is.finite(embedding)))
    stop("The selected UMAP contains missing or non-finite coordinates. Rerun clustering/UMAP.",
         call. = FALSE)
  colnames(embedding) <- c("UMAP_1", "UMAP_2")

  assays <- names(obj@assays)
  if (is.null(assay) || length(assay) == 0L || is.na(assay) || !nzchar(assay))
    assay <- if ("TC" %in% assays) "TC" else SeuratObject::DefaultAssay(obj)
  if (length(assay) != 1L || !assay %in% assays)
    stop("The requested trajectory count assay is not available.", call. = FALSE)
  layers <- SeuratObject::Layers(obj[[assay]])
  if (!"counts" %in% layers)
    stop("Trajectory learning requires a raw counts layer in assay '", assay, "'.",
         call. = FALSE)

  tc_trajectory_report(progress, 0.15, "Create sparse Monocle cell data set")
  counts <- SeuratObject::LayerData(obj, assay = assay, layer = "counts")
  if (!inherits(counts, "sparseMatrix"))
    counts <- Matrix::Matrix(counts, sparse = TRUE)
  if (!all(cells %in% colnames(counts)))
    stop("The raw count layer does not contain every UMAP cell.", call. = FALSE)
  counts <- counts[, cells, drop = FALSE]
  if (!nrow(counts) || anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts)))
    stop("The trajectory count matrix needs unique genes and cells.", call. = FALSE)
  stored_values <- if ("x" %in% methods::slotNames(counts))
    methods::slot(counts, "x") else numeric()
  if (any(!is.finite(stored_values)) || any(stored_values < 0))
    stop("The trajectory count matrix contains invalid or negative values.", call. = FALSE)

  cell_metadata <- as.data.frame(obj[[]][cells, , drop = FALSE],
                                 stringsAsFactors = FALSE)
  gene_metadata <- data.frame(gene_short_name = rownames(counts),
                              row.names = rownames(counts),
                              stringsAsFactors = FALSE)
  cds <- monocle3::new_cell_data_set(
    counts,
    cell_metadata = cell_metadata,
    gene_metadata = gene_metadata
  )
  SingleCellExperiment::reducedDim(cds, "UMAP") <- embedding

  labels <- NULL
  if (!is.null(group_by) && length(group_by) == 1L && nzchar(group_by)) {
    if (!group_by %in% names(cell_metadata))
      stop("The cell grouping '", group_by, "' is not available. Run that step first.", call. = FALSE)
    raw_labels <- cell_metadata[[group_by]]
    if (anyNA(raw_labels) || any(!nzchar(trimws(as.character(raw_labels)))))
      stop("The selected cell grouping has missing labels.", call. = FALSE)
    labels <- factor(as.character(raw_labels), levels = tc_natural_levels(raw_labels))
    names(labels) <- cells
  }
  one_partition <- factor(stats::setNames(rep("1", length(cells)), cells))
  if (isTRUE(use_partition) || is.null(labels)) {
    tc_trajectory_report(progress, 0.35, "Cluster cells on the existing UMAP (Monocle partitions)")
    set.seed(seed)
    cds <- tryCatch(
      monocle3::cluster_cells(
        cds, reduction_method = "UMAP", k = k,
        random_seed = seed, verbose = FALSE
      ),
      error = function(e) stop(
        "Monocle 3 could not cluster the existing UMAP: ", conditionMessage(e),
        ". Rerun UMAP or adjust the trajectory neighbor count.", call. = FALSE
      )
    )
    if (!is.null(labels)) cds@clusters[["UMAP"]]$clusters <- labels
    if (!isTRUE(use_partition)) cds@clusters[["UMAP"]]$partitions <- one_partition
  } else {
    # VisiumFlow: the selected labels are the clusters and all cells are one partition
    tc_trajectory_report(progress, 0.35, "Assign cell groups as Monocle clusters")
    cds@clusters[["UMAP"]] <- list(cluster_result = list(), partitions = one_partition,
                                   clusters = labels)
  }
  # Monocle uses (clusters per partition) x 15 x log10(cells) graph nodes; its
  # cells x nodes matrices (about 12 copies) need several GB for large sections,
  # so the node count is capped by the available memory (tc_trajectory_node_budget).
  if (is.null(learn_graph_control$ncenter)) {
    parts <- as.character(cds@clusters[["UMAP"]]$partitions)
    groups <- as.character(cds@clusters[["UMAP"]]$clusters)
    default_nodes <- max(vapply(split(groups, parts), function(g)
      round(length(unique(g)) * 15 * log10(length(g))), numeric(1)))
    cap <- max(50, floor(tc_trajectory_node_budget() / length(cells)))
    if (default_nodes > cap) {
      learn_graph_control <- c(learn_graph_control %||% list(), list(ncenter = as.integer(cap)))
      message("Monocle principal graph: ", cap, " nodes (Monocle default ", default_nodes,
              ") to limit memory for ", length(cells), " cells.")
    }
  }

  tc_trajectory_report(progress, 0.65, "Learn the Monocle principal graph")
  cds <- tryCatch(
    monocle3::learn_graph(
      cds, use_partition = use_partition, close_loop = close_loop,
      learn_graph_control = learn_graph_control, verbose = FALSE
    ),
    error = function(e) stop(
      "Monocle 3 could not learn a trajectory graph: ", conditionMessage(e),
      ". Check that the UMAP contains connected biological structure and enough cells.",
      call. = FALSE
    )
  )
  graph <- monocle3::principal_graph(cds)[["UMAP"]]
  if (is.null(graph) || igraph::vcount(graph) < 2L)
    stop("Monocle 3 did not learn a usable trajectory graph. Adjust UMAP or trajectory settings.",
         call. = FALSE)

  tc_trajectory_report(progress, 1, "Trajectory graph learned")
  structure(
    list(
      cds = cds,
      stage = "learned",
      assay = assay,
      reduction = reduction,
      group_by = group_by,
      parameters = list(
        k = k, use_partition = use_partition, close_loop = close_loop,
        seed = seed, learn_graph_control = learn_graph_control, group_by = group_by
      ),
      root_source = NULL,
      root_identity = NULL,
      representative_root_cells = character(),
      package_versions = c(
        monocle3 = as.character(utils::packageVersion("monocle3")),
        Seurat = as.character(utils::packageVersion("Seurat"))
      )
    ),
    class = c("tc_trajectory_model", "list")
  )
}

tc_trajectory_representative_roots <- function(cds, root_cells) {
  partitions <- monocle3::partitions(cds, reduction_method = "UMAP")
  if (is.null(names(partitions))) names(partitions) <- colnames(cds)
  partitions <- partitions[colnames(cds)]
  closest <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  if (is.null(closest) || is.null(rownames(closest)))
    stop("The learned Monocle graph is missing its cell-to-graph mapping. Learn it again.",
         call. = FALSE)
  root_cells <- intersect(root_cells, rownames(closest))
  by_partition <- split(root_cells, as.character(partitions[root_cells]), drop = TRUE)
  representatives <- vapply(by_partition, function(partition_cells) {
    vertices <- as.character(closest[partition_cells, 1L])
    frequency <- table(vertices)
    modal_vertex <- names(frequency)[which.max(frequency)]
    partition_cells[match(modal_vertex, vertices)]
  }, character(1))
  unname(representatives)
}

#' Order cells from a selected metadata identity without relearning the graph.
tc_trajectory_order_cells <- function(model, root_source = "seurat_clusters",
                                      root_identity, progress = NULL) {
  tc_trajectory_validate_model(model)
  if (length(root_source) != 1L || is.na(root_source) || !nzchar(root_source))
    stop("Choose one metadata field for the trajectory root.", call. = FALSE)
  if (length(root_identity) != 1L || is.na(root_identity) ||
      !nzchar(trimws(as.character(root_identity))))
    stop("Choose one non-empty root identity before ordering cells.", call. = FALSE)

  cds <- model$cds
  metadata <- as.data.frame(SummarizedExperiment::colData(cds),
                            stringsAsFactors = FALSE)
  if (!root_source %in% names(metadata))
    stop("Root field '", root_source,
         "' is not present. Choose an available cluster or annotation field.",
         call. = FALSE)
  labels <- as.character(metadata[[root_source]])
  if (anyNA(labels) || any(!nzchar(trimws(labels))))
    stop("The selected root field contains missing or empty labels. Complete the labels first.",
         call. = FALSE)
  root_identity <- as.character(root_identity)
  root_cells <- rownames(metadata)[labels == root_identity]
  if (!length(root_cells))
    stop("No cells belong to root identity '", root_identity, "'.", call. = FALSE)

  tc_trajectory_report(progress, 0.15, "Map the root identity to graph partitions")
  representative_roots <- tc_trajectory_representative_roots(cds, root_cells)
  if (!length(representative_roots))
    stop("The selected root identity does not map to the learned trajectory graph.",
         call. = FALSE)

  tc_trajectory_report(progress, 0.45, "Order cells along the learned graph")
  cds <- tryCatch(
    monocle3::order_cells(
      cds, reduction_method = "UMAP", root_cells = representative_roots,
      verbose = FALSE
    ),
    error = function(e) stop(
      "Monocle 3 could not order cells from the selected root: ",
      conditionMessage(e), ". Learn the graph again or select another root identity.",
      call. = FALSE
    )
  )
  pseudotime <- monocle3::pseudotime(cds, reduction_method = "UMAP")
  if (!length(pseudotime) || !any(is.finite(pseudotime)))
    stop("No cells are reachable from the selected root. Select a root on the learned graph.",
         call. = FALSE)
  unreachable <- sum(!is.finite(pseudotime))
  if (unreachable > 0L) {
    message(unreachable, " cell", if (unreachable == 1L) " is" else "s are",
            " in graph partitions without the selected root and will have missing pseudotime.")
  }

  model$cds <- cds
  model$stage <- "ordered"
  model$root_source <- root_source
  model$root_identity <- root_identity
  model$representative_root_cells <- representative_roots
  tc_trajectory_report(progress, 1, "Pseudotime ordered")
  model
}

#' Extract cell-level trajectory metadata in Monocle cell order.
tc_trajectory_metadata <- function(model) {
  tc_trajectory_validate_model(model, ordered = TRUE)
  cds <- model$cds
  cells <- colnames(cds)
  raw <- monocle3::pseudotime(cds, reduction_method = "UMAP")
  raw <- as.numeric(raw[cells])
  reachable <- is.finite(raw)
  scaled <- rep(NA_real_, length(raw))
  if (any(reachable)) {
    limits <- range(raw[reachable])
    span <- diff(limits)
    scaled[reachable] <- if (span <= .Machine$double.eps) 0 else
      (raw[reachable] - limits[1L]) / span
  }
  partitions <- monocle3::partitions(cds, reduction_method = "UMAP")
  if (is.null(names(partitions))) names(partitions) <- cells
  partitions <- as.character(partitions[cells])
  metadata <- as.data.frame(SummarizedExperiment::colData(cds),
                            stringsAsFactors = FALSE)
  root_labels <- as.character(metadata[cells, model$root_source])
  data.frame(
    cell = cells,
    tc_pseudotime = scaled,
    tc_pseudotime_raw = replace(raw, !reachable, NA_real_),
    tc_trajectory_reachable = reachable,
    tc_trajectory_partition = partitions,
    tc_trajectory_root = root_labels == model$root_identity,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

#' Publish ordered pseudotime metadata to a Seurat object in one metadata write.
tc_trajectory_publish <- function(obj, model) {
  if (!inherits(obj, "Seurat"))
    stop("Pseudotime can only be published to a Seurat object.", call. = FALSE)
  trajectory_metadata <- tc_trajectory_metadata(model)
  cells <- colnames(obj)
  missing_cells <- setdiff(cells, trajectory_metadata$cell)
  extra_cells <- setdiff(trajectory_metadata$cell, cells)
  if (length(missing_cells) || length(extra_cells)) {
    stop("The learned trajectory no longer matches the retained cells. Learn the graph again.",
         call. = FALSE)
  }
  rownames(trajectory_metadata) <- trajectory_metadata$cell
  trajectory_metadata$cell <- NULL
  trajectory_metadata <- trajectory_metadata[cells, , drop = FALSE]
  obj <- SeuratObject::AddMetaData(obj, metadata = trajectory_metadata)
  obj@misc$tc_trajectory <- list(
    method = "Monocle 3 learn_graph/order_cells on existing Seurat UMAP",
    package_versions = model$package_versions,
    assay = model$assay,
    reduction = model$reduction,
    parameters = model$parameters,
    root_source = model$root_source,
    root_identity = model$root_identity,
    representative_root_cells = model$representative_root_cells
  )
  obj
}

#' Plot the learned graph, optionally colored by pseudotime or cell metadata.
tc_trajectory_graph_plot <- function(model, color_by = NULL, point_size = 0.45,
                                     show_graph_labels = TRUE,
                                     title = "Learned trajectory", cluster_labels = TRUE) {
  tc_trajectory_validate_model(model)
  if (is.null(color_by) || !length(color_by) || is.na(color_by) || !nzchar(color_by))
    color_by <- if (identical(model$stage, "ordered")) "pseudotime" else "cluster"
  allowed_special <- c("cluster", "partition", "pseudotime")
  metadata_fields <- names(SummarizedExperiment::colData(model$cds))
  if (!color_by %in% c(allowed_special, metadata_fields))
    stop("Graph color field '", color_by, "' is not available.", call. = FALSE)
  if (identical(color_by, "pseudotime"))
    tc_trajectory_validate_model(model, ordered = TRUE)
  if (length(point_size) != 1L || !is.numeric(point_size) ||
      !is.finite(point_size) || point_size <= 0)
    stop("Trajectory point size must be a positive number.", call. = FALSE)
  p <- monocle3::plot_cells(
    model$cds, reduction_method = "UMAP", color_cells_by = color_by,
    show_trajectory_graph = TRUE, label_cell_groups = FALSE,
    label_branch_points = isTRUE(show_graph_labels),
    label_roots = isTRUE(show_graph_labels),
    label_leaves = isTRUE(show_graph_labels),
    cell_size = point_size, rasterize = FALSE
  )
  if (isTRUE(cluster_labels) && "seurat_clusters" %in% metadata_fields) {
    xy <- SingleCellExperiment::reducedDim(model$cds, "UMAP")
    md <- as.data.frame(SummarizedExperiment::colData(model$cds))
    lab <- stats::aggregate(data.frame(x = xy[, 1], y = xy[, 2]),
      list(cluster = as.character(md$seurat_clusters)), stats::median)
    p <- p + ggrepel::geom_label_repel(data = lab, ggplot2::aes(x, y, label = cluster),
      inherit.aes = FALSE, color = "#182635", fill = "white", size = 3,
      seed = 1234, max.overlaps = Inf, min.segment.length = 0)
  }
  p + ggplot2::labs(title = title)
}

#' Plot ordered pseudotime on UMAP with the learned principal graph.
tc_trajectory_pseudotime_plot <- function(model, point_size = 0.45,
                                          show_graph_labels = FALSE,
                                          title = "Pseudotime") {
  tc_trajectory_validate_model(model, ordered = TRUE)
  tc_trajectory_graph_plot(
    model, color_by = "pseudotime", point_size = point_size,
    show_graph_labels = show_graph_labels, title = title
  )
}

#' Plot ordered pseudotime in physical TC coordinates.
tc_trajectory_spatial_plot <- function(obj, model, point_size = 0.7,
                                       title = "Spatial pseudotime") {
  tc_trajectory_validate_model(model, ordered = TRUE)
  if (!inherits(obj, "Seurat"))
    stop("Spatial pseudotime requires a Seurat object.", call. = FALSE)
  if (length(point_size) != 1L || !is.numeric(point_size) ||
      !is.finite(point_size) || point_size <= 0)
    stop("Spatial pseudotime point size must be a positive number.", call. = FALSE)
  md <- obj[[]]
  if (!all(c("center_x", "center_y") %in% names(md)))
    stop("Spatial pseudotime requires center_x and center_y cell coordinates.",
         call. = FALSE)
  trajectory_metadata <- tc_trajectory_metadata(model)
  index <- match(rownames(md), trajectory_metadata$cell)
  if (anyNA(index))
    stop("The trajectory no longer matches the spatial cells. Learn the graph again.",
         call. = FALSE)
  df <- data.frame(
    cell = rownames(md), x = as.numeric(md$center_x), y = as.numeric(md$center_y),
    pseudotime = trajectory_metadata$tc_pseudotime[index],
    reachable = trajectory_metadata$tc_trajectory_reachable[index],
    stringsAsFactors = FALSE
  )
  if ("sample" %in% names(md)) df$sample <- factor(md$sample)
  if (!any(is.finite(df$x) & is.finite(df$y)))
    stop("No finite spatial coordinates are available for trajectory cells.",
         call. = FALSE)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, color = pseudotime)) +
    ggplot2::geom_point(size = point_size, alpha = 0.9, na.rm = TRUE) +
    ggplot2::scale_color_viridis_c(na.value = "grey75", name = "Pseudotime") +
    ggplot2::coord_fixed() +
    ggplot2::theme_void(base_size = 12) +
    ggplot2::labs(title = title)
  if ("sample" %in% names(df) && nlevels(df$sample) > 1L)
    p <- p + ggplot2::facet_wrap(~sample, scales = "fixed")
  p
}

#' Plot one gene against ordered pseudotime without densifying the assay.
tc_trajectory_gene_plot <- function(obj, model, gene, assay = NULL,
                                    show_points = TRUE, point_size = 0.65,
                                    bins = 40L, max_points = 50000L,
                                    title = NULL) {
  tc_trajectory_validate_model(model, ordered = TRUE)
  if (!inherits(obj, "Seurat"))
    stop("The pseudotime gene plot requires a Seurat object.", call. = FALSE)
  if (length(gene) != 1L || is.na(gene) || !nzchar(trimws(gene)))
    stop("Select exactly one gene for the pseudotime plot.", call. = FALSE)
  if (!is.logical(show_points) || length(show_points) != 1L || is.na(show_points))
    stop("The show-points option must be TRUE or FALSE.", call. = FALSE)
  bins <- tc_trajectory_scalar_integer(bins, "Pseudotime trend bin count", 5L, 200L)
  max_points <- tc_trajectory_scalar_integer(max_points, "Pseudotime point limit", 100L,
                                             .Machine$integer.max)
  if (length(point_size) != 1L || !is.numeric(point_size) ||
      !is.finite(point_size) || point_size <= 0)
    stop("Pseudotime gene point size must be a positive number.", call. = FALSE)

  if (is.null(assay) || !length(assay) || is.na(assay) || !nzchar(assay))
    assay <- if (model$assay %in% names(obj@assays)) model$assay else
      SeuratObject::DefaultAssay(obj)
  if (!assay %in% names(obj@assays))
    stop("The requested gene-expression assay is not available.", call. = FALSE)
  layers <- SeuratObject::Layers(obj[[assay]])
  layer <- if ("data" %in% layers) "data" else if ("counts" %in% layers) "counts" else NULL
  if (is.null(layer))
    stop("The selected assay has neither normalized data nor raw counts.", call. = FALSE)
  if (!gene %in% rownames(obj[[assay]]))
    stop("Gene '", gene,
         "' is not in the selected assay. Gene symbols are case-sensitive.",
         call. = FALSE)

  trajectory_metadata <- tc_trajectory_metadata(model)
  cells <- trajectory_metadata$cell
  if (!all(cells %in% colnames(obj)))
    stop("The trajectory no longer matches the expression cells. Learn the graph again.",
         call. = FALSE)
  expression_matrix <- SeuratObject::LayerData(
    obj, assay = assay, layer = layer, features = gene, cells = cells
  )
  # Only a single sparse row is converted to a vector; the assay is never
  # materialized as a dense matrix.
  expression <- as.numeric(expression_matrix[gene, cells, drop = TRUE])
  expression_label <- if (identical(layer, "counts")) "log1p raw counts" else
    "Normalized expression"
  if (identical(layer, "counts")) expression <- log1p(expression)
  df <- data.frame(
    cell = cells, pseudotime = trajectory_metadata$tc_pseudotime,
    expression = expression, stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$pseudotime) & is.finite(df$expression), , drop = FALSE]
  if (nrow(df) < 3L || length(unique(df$pseudotime)) < 2L)
    stop("At least three reachable cells with variable pseudotime are needed for a gene trend.",
         call. = FALSE)
  df <- df[order(df$pseudotime, df$cell), , drop = FALSE]

  breaks <- unique(seq(min(df$pseudotime), max(df$pseudotime),
                       length.out = min(bins, length(unique(df$pseudotime))) + 1L))
  if (length(breaks) < 2L)
    stop("Pseudotime has no usable range for a gene trend.", call. = FALSE)
  bin <- cut(df$pseudotime, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  trend <- data.frame(
    pseudotime = as.numeric(tapply(df$pseudotime, bin, mean, na.rm = TRUE)),
    expression = as.numeric(tapply(df$expression, bin, mean, na.rm = TRUE))
  )
  trend <- trend[is.finite(trend$pseudotime) & is.finite(trend$expression), , drop = FALSE]
  point_data <- df
  if (nrow(point_data) > max_points) {
    keep <- unique(as.integer(round(seq(1, nrow(point_data), length.out = max_points))))
    point_data <- point_data[keep, , drop = FALSE]
  }
  p <- ggplot2::ggplot(df, ggplot2::aes(x = pseudotime, y = expression))
  if (isTRUE(show_points)) {
    p <- p + ggplot2::geom_point(data = point_data, size = point_size,
                                 alpha = 0.25, color = "#18a6a6")
  }
  p +
    ggplot2::geom_line(data = trend, linewidth = 1.1, color = "#e05263") +
    ggplot2::geom_point(data = trend, size = 1.5, color = "#e05263") +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::labs(
      title = if (is.null(title) || !length(title) || is.na(title) || !nzchar(title))
        paste(gene, "along pseudotime") else title,
      x = "Scaled pseudotime", y = paste(expression_label, "(", gene, ")")
    )
}

# VisiumFlow style views -------------------------------------------------------

tc_trajectory_group_label <- function(group_by) {
  if (is.null(group_by)) return("Monocle cluster")
  switch(group_by, seurat_clusters = "Cluster", cell_state = "Cell state", group_by)
}
tc_trajectory_group_plural <- function(group_by) {
  if (is.null(group_by)) return("Monocle clusters")
  switch(group_by, seurat_clusters = "clusters", cell_state = "cell states", group_by)
}

#' monocle3::plot_cells with the VisiumFlow label options.
#'   color_by "cluster" (learned trajectory) or "pseudotime" (ordered cells)
tc_trajectory_cells_plot <- function(model, color_by = c("cluster", "pseudotime"),
                                     label_groups_by_cluster = FALSE,
                                     label_branch_points = TRUE, label_roots = TRUE,
                                     label_leaves = FALSE, title = NULL) {
  color_by <- match.arg(color_by)
  tc_trajectory_validate_model(model, ordered = identical(color_by, "pseudotime"))
  n <- ncol(model$cds)
  p <- monocle3::plot_cells(
    model$cds, reduction_method = "UMAP", color_cells_by = color_by,
    label_cell_groups = color_by == "cluster", label_groups_by_cluster = isTRUE(label_groups_by_cluster),
    label_branch_points = isTRUE(label_branch_points), label_roots = isTRUE(label_roots),
    label_leaves = isTRUE(label_leaves),
    group_label_size = 5, graph_label_size = 4,
    cell_size = if (n > 50000) 0.25 else 0.45, rasterize = FALSE)
  # Monocle cannot label groups on a continuous color; label the groups at
  # their median UMAP position instead.
  if (color_by == "pseudotime" && isTRUE(label_groups_by_cluster)) {
    xy <- SingleCellExperiment::reducedDim(model$cds, "UMAP")
    grp <- monocle3::clusters(model$cds, reduction_method = "UMAP")[rownames(xy)]
    lab <- stats::aggregate(data.frame(x = xy[, 1], y = xy[, 2]), list(group = as.character(grp)), stats::median)
    p <- p + ggrepel::geom_label_repel(data = lab, ggplot2::aes(x, y, label = group),
      inherit.aes = FALSE, color = "#182635", fill = "white", size = 3.5, alpha = .85,
      seed = 1234, max.overlaps = Inf, min.segment.length = 0)
  }
  p + ggplot2::labs(title = title %||% if (color_by == "cluster")
    paste0("Trajectory plot (", tc_trajectory_group_plural(model$group_by), ")") else
    "Cells plotted in pseudotime")
}

#' Pseudotime distribution per cell group: as listed and ordered by median.
tc_trajectory_pseudotime_boxplot <- function(model) {
  tc_trajectory_validate_model(model, ordered = TRUE)
  cds <- model$cds
  pt <- monocle3::pseudotime(cds, reduction_method = "UMAP")[colnames(cds)]
  grp <- monocle3::clusters(cds, reduction_method = "UMAP")[colnames(cds)]
  df <- data.frame(pseudotime = as.numeric(pt), group = factor(as.character(grp),
                   levels = tc_natural_levels(grp)), stringsAsFactors = FALSE)
  df <- df[is.finite(df$pseudotime), , drop = FALSE]
  if (!nrow(df)) stop("No cells have a finite pseudotime.", call. = FALSE)
  lab <- tc_trajectory_group_label(model$group_by)
  pal <- stats::setNames(tc_palette(nlevels(df$group)), levels(df$group))
  base <- function(d, title) ggplot2::ggplot(d, ggplot2::aes(pseudotime, group, fill = group)) +
    ggplot2::geom_boxplot(outlier.size = .3, outlier.alpha = .3) +
    ggplot2::scale_fill_manual(values = pal, guide = "none") +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::labs(title = title, x = "Monocle 3 pseudotime", y = lab)
  med <- tapply(df$pseudotime, df$group, stats::median)
  ordered <- df; ordered$group <- factor(ordered$group, levels = names(sort(med[!is.na(med)])))
  p <- patchwork::wrap_plots(base(df, paste("Pseudotime by", sub("^Cell", "cell", lab))),
    base(ordered, paste(lab, "ordered by median pseudotime")), ncol = 2)
  attr(p, "tc_export_dims") <- c(12, max(5, 2 + .32 * nlevels(df$group)))
  p
}

#' Genes that change along the trajectory (monocle3::graph_test, Moran's I).
tc_trajectory_graph_test <- function(model, neighbor_graph = c("principal_graph", "knn"),
                                     cores = 1L, progress = NULL) {
  neighbor_graph <- match.arg(neighbor_graph)
  tc_trajectory_validate_model(model, ordered = TRUE)
  tc_trajectory_report(progress, 0.1, paste("Moran's I test on the", gsub("_", " ", neighbor_graph)))
  gt <- tryCatch(monocle3::graph_test(model$cds, neighbor_graph = neighbor_graph,
                   reduction_method = "UMAP", cores = max(1L, as.integer(cores)), verbose = FALSE),
                 error = function(e) stop("Monocle 3 graph_test failed: ", conditionMessage(e), call. = FALSE))
  gt <- as.data.frame(gt)
  gt <- gt[gt$status == "OK" & is.finite(gt$q_value), , drop = FALSE]
  if (!nrow(gt)) stop("No gene could be tested along the trajectory.", call. = FALSE)
  gt <- gt[order(gt$q_value, -gt$morans_I), , drop = FALSE]
  tc_trajectory_report(progress, 1, "Gene table ready")
  data.frame(gene = as.character(gt$gene_short_name), morans_I = signif(gt$morans_I, 4),
             morans_test_statistic = signif(gt$morans_test_statistic, 4),
             p_value = signif(gt$p_value, 4), q_value = signif(gt$q_value, 4),
             status = gt$status, neighbor_graph = neighbor_graph,
             row.names = NULL, stringsAsFactors = FALSE)
}

#' Pseudotime on the Seurat UMAP (FeaturePlot), labelled by the trajectory groups.
tc_trajectory_feature_pseudotime <- function(obj, model, label = TRUE) {
  tc_trajectory_validate_model(model, ordered = TRUE)
  if (!"tc_pseudotime_raw" %in% names(obj[[]])) stop("Build pseudotime first.", call. = FALSE)
  md <- obj[[]]
  emb <- SeuratObject::Embeddings(obj, "umap")
  df <- data.frame(x = emb[rownames(md), 1], y = emb[rownames(md), 2], pt = md$tc_pseudotime_raw)
  df <- df[order(!is.na(df$pt), df$pt), , drop = FALSE]
  p <- ggplot2::ggplot(df, ggplot2::aes(x, y, colour = pt)) +
    ggplot2::geom_point(size = if (nrow(df) > 50000) .2 else .5, stroke = 0) +
    ggplot2::scale_colour_viridis_c(option = "plasma", na.value = "grey85", name = "Pseudotime") +
    ggplot2::labs(x = "UMAP 1", y = "UMAP 2", title = "Pseudotime plot") + ggplot2::theme_classic()
  if (isTRUE(label) && !is.null(model$group_by) && model$group_by %in% names(md)) {
    g <- factor(as.character(md[[model$group_by]]))
    ctr <- data.frame(g = levels(g), x = as.numeric(tapply(df$x[match(rownames(md), rownames(df))], g, stats::median)),
                      y = as.numeric(tapply(df$y[match(rownames(md), rownames(df))], g, stats::median)))
    p <- p + ggplot2::geom_text(data = ctr, ggplot2::aes(x, y, label = g), inherit.aes = FALSE, size = 4)
  }
  p
}

#' Selected genes along pseudotime (binned mean trend, one panel per gene).
tc_trajectory_genes_trend <- function(obj, model, genes, bins = 40L) {
  tc_trajectory_validate_model(model, ordered = TRUE)
  genes <- intersect(genes, rownames(obj))
  if (!length(genes)) stop("None of the genes are in the panel.", call. = FALSE)
  meta <- tc_trajectory_metadata(model)
  meta <- meta[is.finite(meta$tc_pseudotime_raw), , drop = FALSE]
  expr <- SeuratObject::LayerData(obj, layer = "data", features = genes, cells = meta$cell)
  breaks <- unique(stats::quantile(meta$tc_pseudotime_raw, seq(0, 1, length.out = bins + 1L), names = FALSE))
  bin <- cut(meta$tc_pseudotime_raw, breaks, include.lowest = TRUE, labels = FALSE)
  rows <- lapply(genes, function(g) {
    v <- as.numeric(expr[g, meta$cell])
    data.frame(gene = g, pseudotime = as.numeric(tapply(meta$tc_pseudotime_raw, bin, mean)),
               expression = as.numeric(tapply(v, bin, mean)),
               pct = as.numeric(tapply(v > 0, bin, mean)) * 100)
  })
  df <- do.call(rbind, rows); df$gene <- factor(df$gene, levels = genes)
  p <- ggplot2::ggplot(df, ggplot2::aes(pseudotime, expression)) +
    ggplot2::geom_point(ggplot2::aes(size = pct), color = "#18a6a6", alpha = .7) +
    ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE, color = "#e05263", linewidth = .9) +
    ggplot2::facet_wrap(~gene, scales = "free_y", ncol = min(3L, length(genes))) +
    ggplot2::scale_size_continuous(range = c(.5, 3), name = "% cells") +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::labs(title = "Gene expression along pseudotime", x = "Monocle 3 pseudotime",
                  y = "Mean normalized expression (pseudotime bins)")
  attr(p, "tc_export_dims") <- c(min(3L, length(genes)) * 4 + 1, ceiling(length(genes) / 3) * 3.2 + 1)
  p
}
