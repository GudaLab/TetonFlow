# =====================================================================
# TetonFlow :: R/mod_traj.R  --  Trajectory and Pseudotime Analysis
#
# The same four steps as the Trajectory and Pseudotime Analysis page of
# VisiumFlow, XeniumFlow and MerscopeFlow (Monocle 3, R/13b_traj_monocle.R):
#   1. Learn trajectory       principal graph on the run's UMAP, with the
#                             clusters or the annotated cell states as groups
#   2. Order cells            pseudotime from a root group
#   3. Find genes             targets that change along the pseudotime
#                             (graph_test, Moran's I) in the chosen assay
#   4. Plot genes             the top targets (or your own) on the UMAP, at
#                             each cell's position and along the pseudotime
# =====================================================================

trajUI <- function(id) {
  ns <- NS(id)
  yn <- c("Yes" = "TRUE", "No" = "FALSE")
  tagList(
    fluidRow(
      column(4,
        box(width = 12, status = "primary", solidHeader = TRUE, title = "1. Learn trajectory",
            uiOutput(ns("group_ui")),
            uiOutput(ns("assay_ui")),
            tags$p(class = "cd-small", "Uses the UMAP from Clustering and UMAP."),
            fluidRow(
              column(6, selectInput(ns("partition"), "use_partition", yn, "FALSE")),
              column(6, selectInput(ns("close_loop"), "close_loop", yn, "TRUE"))),
            conditionalPanel(sprintf("input['%s'] == 'TRUE'", ns("partition")),
              numericInput(ns("k"), "Neighbours for Monocle partitions", 20, 2, 100)),
            numericInput(ns("max_nodes"), "Maximum principal graph nodes (0 = automatic)", 0, 0, 5000, 50),
            fluidRow(
              column(6, selectInput(ns("label_groups"), "label_groups_by_cluster", yn, "FALSE")),
              column(6, selectInput(ns("label_branch"), "label_branch_points", yn, "TRUE"))),
            fluidRow(
              column(6, selectInput(ns("label_roots"), "label_roots", yn, "TRUE")),
              column(6, selectInput(ns("label_leaves"), "label_leaves", yn, "FALSE"))),
            cd_run_button(ns("learn"), "Learn Trajectory", icon = icon("diagram-project")),
            div(id = ns("pstatus"), style = "margin-top:6px;")),
        box(width = 12, status = "primary", solidHeader = TRUE, title = "2. Order cells in pseudotime",
            uiOutput(ns("root_ui")),
            fluidRow(
              column(6, selectInput(ns("pt_label_groups"), "label_groups_by_cluster", yn, "TRUE")),
              column(6, selectInput(ns("pt_label_branch"), "label_branch_points", yn, "TRUE"))),
            fluidRow(
              column(6, selectInput(ns("pt_label_roots"), "label_roots", yn, "FALSE")),
              column(6, selectInput(ns("pt_label_leaves"), "label_leaves", yn, "FALSE"))),
            div(class = "cd-note", "Pseudotime starts at the principal-graph node to which most cells of the root group are mapped."),
            cd_run_button(ns("order"), "Pseudotime analysis", icon = icon("route"))),
        box(width = 12, status = "primary", solidHeader = TRUE, title = "3. Find genes that change along the pseudotime",
            fluidRow(
              column(6, selectInput(ns("neighbor_graph"), "neighbor_graph",
                                    c("Principal graph" = "principal_graph", "KNN" = "knn"), "principal_graph")),
              column(6, selectInput(ns("feature_label"), "label_groups_by_cluster", yn, "TRUE"))),
            div(class = "cd-note", "graph_test (Moran's I) tests every target of the assay chosen in step 1."),
            cd_run_button(ns("find"), "Find genes", icon = icon("magnifying-glass"))),
        box(width = 12, status = "primary", solidHeader = TRUE, title = "4. Plot genes along the pseudotime",
            selectInput(ns("n_genes"), "No. of genes to display",
                        c(stats::setNames(as.character(1:10), as.character(1:10)), "List of gene names" = "gene_name_list"), "5"),
            conditionalPanel(sprintf("input['%s'] == 'gene_name_list'", ns("n_genes")),
              textAreaInput(ns("gene_text"), "Enter your genes for plotting (separated by commas)", rows = 4)),
            cd_run_button(ns("plot_genes"), "Plot genes", icon = icon("chart-area")))),
      column(8,
        box(width = 12, status = "info", solidHeader = TRUE, title = "Trajectory and pseudotime analysis (Monocle 3)",
            p("Monocle 3 learns a principal graph on the UMAP, with the clusters or the annotated cell states as its",
              "cell groups. Cells are then ordered in pseudotime from a root group, and graph_test (Moran's I) finds",
              "the targets whose values change along the trajectory."),
            p(class = "cd-small", "Trajectories are exploratory: choose a biologically justified root, and confirm",
              "direction and lineage with independent evidence such as a time course."),
            uiOutput(ns("summary"))),
        fluidRow(plotBoxUI(ns("graph"), "Trajectory plot", width = 12, height = "600px")),
        fluidRow(plotBoxUI(ns("cells_pt"), "Cells plotted in pseudotime", width = 12, height = "600px")),
        fluidRow(plotBoxUI(ns("box"), "Cells ordered by group and Monocle 3 pseudotime", width = 12, height = "520px")),
        fluidRow(plotBoxUI(ns("pt_umap"), "Pseudotime plot", width = 6, height = "520px"),
                 plotBoxUI(ns("pt_tissue"), "Pseudotime plot with spatial positions", width = 6, height = "520px")),
        fluidRow(tableBoxUI(ns("genes"), "List of genes that change along the pseudotime", width = 12)),
        fluidRow(plotBoxUI(ns("gene_umap"), "Pseudotime plot for the top selected genes", width = 12, height = "620px")),
        fluidRow(plotBoxUI(ns("gene_tissue"), "Top selected genes with spatial positions", width = 12, height = "620px")),
        fluidRow(plotBoxUI(ns("gene_trend"), "Selected genes along the pseudotime", width = 12, height = "620px")),
        fluidRow(tableBoxUI(ns("celltab"), "Per-cell pseudotime", width = 12))))
  )
}

trajServer <- function(id, shared, registry, goto = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    st <- reactiveValues(obj = NULL, model = NULL, ordered = FALSE, genes = NULL, plot_genes = NULL)
    NEED <- "Not run yet: learn the trajectory (step 1), then order the cells (step 2)."
    need <- function(title) cd_placeholder(cd_wrap(NEED, 60), title)
    yes <- function(id, default = TRUE) if (is.null(input[[id]])) default else !identical(input[[id]], "FALSE")

    output$group_ui <- renderUI({
      cd <- shared$cd
      ch <- c("Clusters" = "seurat_clusters")
      if (!is.null(cd) && cd_has_emb(cd) && !is.null(tryCatch(.cd_group_vec(cd, "cellstate"), error = function(e) NULL)))
        ch <- c(ch, "Annotated cell states" = "cell_state")
      selectInput(ns("group"), "Select the cell type method", choices = ch, selected = cd_keep_choice(isolate(input$group), ch))
    })
    output$assay_ui <- renderUI({
      cd <- shared$cd
      a <- if (is.null(cd) || is.null(cd$norm)) character(0) else names(cd$norm$assays)
      sel <- if ("RNA" %in% a) "RNA" else if (length(a)) a[[1]] else ""
      selectInput(ns("assay"), "Assay whose targets are tested (steps 3 and 4)", choices = a,
                  selected = cd_keep_choice(isolate(input$assay), a, sel))
    })
    output$root_ui <- renderUI({
      obj <- st$obj; g <- input$group %||% "seurat_clusters"
      lv <- if (is.null(obj) || !g %in% names(obj[[]])) character(0) else tc_natural_levels(obj[[]][[g]])
      selectInput(ns("root"), "Root group (start of the trajectory)", choices = lv,
                  selected = cd_keep_choice(isolate(input$root), lv, if (length(lv)) lv[[1]] else ""))
    })

    # a new clustering or new labels clear the result
    seen <- reactiveVal(NULL)
    observe({
      k <- paste(cd_labels_key(shared$cd), shared$cd$emb$at %||% "")
      old <- isolate(seen()); seen(k)
      if (!is.null(old) && !identical(old, k)) {
        st$obj <- NULL; st$model <- NULL; st$ordered <- FALSE; st$genes <- NULL; st$plot_genes <- NULL
      }
    })

    run_step <- function(label, expr) {
      withProgress(message = cd_progress_msg("traj", label), value = 0.05,
                   with_runlog(shared, tryCatch(expr, error = function(e) e)))
    }
    progress_fun <- function(frac, label) {
      try(setProgress(value = max(0.05, min(0.95, frac)), detail = label), silent = TRUE)
      cd_console_emit(label, "TRAJ")
    }

    observeEvent(input$learn, {
      cd <- shared$cd
      if (!cd_has_emb(cd) || !cd_has_norm(cd)) {
        mark_failed(session, "cluster the run first")
        cd_notify("Normalize and cluster the run first (Clustering and UMAP).", "warning"); return()
      }
      group <- input$group %||% "seurat_clusters"
      runlog_note(shared, sprintf("trajectory: learn graph (%s, %s)", group, input$assay %||% ""), level = "TRAJ")
      out <- run_step("Learn Trajectory", {
        tc_trajectory_require()
        obj <- tc_traj_seurat(cd, input$assay)
        nodes <- suppressWarnings(as.integer(input$max_nodes %||% 0L))
        model <- tc_trajectory_learn_graph(obj, assay = "TC", k = input$k %||% 20L,
          use_partition = identical(input$partition, "TRUE"),
          close_loop = !identical(input$close_loop, "FALSE"), group_by = group,
          learn_graph_control = if (length(nodes) == 1L && !is.na(nodes) && nodes >= 10L) list(ncenter = nodes) else NULL,
          progress = progress_fun)
        list(obj = obj, model = model)
      })
      if (inherits(out, "error")) {
        mark_failed(session, conditionMessage(out))
        cd_notify(paste("The trajectory could not be learned:", conditionMessage(out)), "error"); return()
      }
      st$obj <- out$obj; st$model <- out$model; st$ordered <- FALSE; st$genes <- NULL; st$plot_genes <- NULL
      mark_done(session)
      runlog_note(shared, sprintf("trajectory learned on %s cells", cd_n(ncol(out$obj))), level = "TRAJ")
    })

    observeEvent(input$order, {
      if (is.null(st$model)) { cd_notify("Learn the trajectory first (step 1).", "warning"); return() }
      req(input$root)
      out <- run_step("Pseudotime analysis", {
        m <- tc_trajectory_order_cells(st$model, st$model$group_by %||% "seurat_clusters", input$root,
                                       progress = progress_fun)
        list(model = m, obj = tc_trajectory_publish(st$obj, m))
      })
      if (inherits(out, "error")) {
        mark_failed(session, conditionMessage(out))
        cd_notify(paste("Pseudotime could not be computed:", conditionMessage(out)), "error"); return()
      }
      st$model <- out$model; st$obj <- out$obj; st$ordered <- TRUE; st$genes <- NULL; st$plot_genes <- NULL
      det <- sprintf("Monocle 3 from %s (%s), %s cells", input$root,
                     tc_trajectory_group_label(st$model$group_by), cd_n(ncol(st$obj)))
      shared$cd <- stage_mark(shared$cd, "traj", detail = det)
      mark_done(session)
      runlog_note(shared, paste("trajectory:", det), level = "TRAJ")
    })

    observeEvent(input$find, {
      if (is.null(st$model) || !isTRUE(st$ordered)) { cd_notify("Run Pseudotime analysis first (step 2).", "warning"); return() }
      out <- run_step("Find genes", {
        cores <- if (.Platform$OS.type == "windows") 1L else
          max(1L, min(4L, parallel::detectCores(logical = FALSE) %/% 2L, na.rm = TRUE))
        tc_trajectory_graph_test(st$model, input$neighbor_graph %||% "principal_graph", cores = cores,
                                 progress = progress_fun)
      })
      if (inherits(out, "error")) {
        mark_failed(session, conditionMessage(out))
        cd_notify(paste("graph_test could not run:", conditionMessage(out)), "error"); return()
      }
      st$genes <- out
      n <- if (identical(input$n_genes, "gene_name_list")) 5L else as.integer(input$n_genes %||% 5L)
      st$plot_genes <- utils::head(out$gene, n)
      mark_done(session)
      runlog_note(shared, sprintf("trajectory genes: %d with q < 0.05", sum(out$q_value < 0.05, na.rm = TRUE)), level = "TRAJ")
    })

    observeEvent(input$plot_genes, {
      if (is.null(st$model) || !isTRUE(st$ordered)) { cd_notify("Run Pseudotime analysis first (step 2).", "warning"); return() }
      genes <- if (identical(input$n_genes, "gene_name_list")) {
        g <- trimws(unlist(strsplit(input$gene_text %||% "", "[,;[:space:]]+")))
        g <- g[nzchar(g)]
        hit <- rownames(st$obj)[match(toupper(gsub("_", "-", g)), toupper(rownames(st$obj)))]
        miss <- g[is.na(hit)]
        if (length(miss)) cd_notify(paste("Not in the assay:", paste(miss, collapse = ", ")), "warning")
        unique(hit[!is.na(hit)])
      } else {
        if (is.null(st$genes)) { cd_notify("Run Find genes first (step 3), or choose 'List of gene names'.", "warning"); return() }
        utils::head(st$genes$gene, as.integer(input$n_genes %||% 5L))
      }
      if (!length(genes)) { cd_notify("Enter at least one target of the assay.", "warning"); return() }
      st$plot_genes <- utils::head(genes, 12L)
      runlog_note(shared, paste("trajectory gene plots:", paste(st$plot_genes, collapse = ", ")), level = "TRAJ")
    })

    output$summary <- renderUI({
      m <- st$model
      if (is.null(m)) return(p(class = "text-info", if (requireNamespace("monocle3", quietly = TRUE))
        "Select the cell type method and click Learn Trajectory." else
        "Monocle 3 is not installed: see INSTALL.md, then restart TetonFlow."))
      nodes <- tryCatch(igraph::vcount(monocle3::principal_graph(m$cds)[["UMAP"]]), error = function(e) NA)
      learned <- p(HTML(sprintf("Trajectory learned on the UMAP of <b>%s</b> cells with %s as groups; %s principal graph nodes.",
                                cd_n(ncol(m$cds)), tc_trajectory_group_plural(m$group_by), nodes)))
      if (!isTRUE(st$ordered)) return(tagList(learned, p(class = "text-info", "Choose the root group and click Pseudotime analysis.")))
      z <- tc_trajectory_metadata(m)
      tagList(learned,
        p(HTML(sprintf("Root: <b>%s</b>. <b>%s</b> cells reached; %s cells are in partitions without the root.",
                       htmltools::htmlEscape(m$root_identity), cd_n(sum(z$tc_trajectory_reachable)),
                       cd_n(sum(!z$tc_trajectory_reachable))))),
        if (!is.null(st$genes)) p(sprintf("%d targets change along the trajectory (q < 0.05).", sum(st$genes$q_value < 0.05, na.rm = TRUE))))
    })

    ordered <- function() !is.null(st$model) && isTRUE(st$ordered)
    plotBoxServer("graph", function() {
      if (is.null(st$model)) return(need("Trajectory plot"))
      tc_trajectory_cells_plot(st$model, "cluster", label_groups_by_cluster = yes("label_groups", FALSE),
                               label_branch_points = yes("label_branch"), label_roots = yes("label_roots"),
                               label_leaves = yes("label_leaves", FALSE))
    }, registry, "trajectory_plot")
    plotBoxServer("cells_pt", function() {
      if (!ordered()) return(need("Cells plotted in pseudotime"))
      tc_trajectory_cells_plot(st$model, "pseudotime", label_groups_by_cluster = yes("pt_label_groups"),
                               label_branch_points = yes("pt_label_branch"), label_roots = yes("pt_label_roots", FALSE),
                               label_leaves = yes("pt_label_leaves", FALSE))
    }, registry, "trajectory_cells_in_pseudotime")
    plotBoxServer("box", function() {
      if (!ordered()) return(need("Pseudotime by group"))
      tc_trajectory_pseudotime_boxplot(st$model)
    }, registry, "trajectory_pseudotime_by_group")
    plotBoxServer("pt_umap", function() {
      if (!ordered()) return(need("Pseudotime plot"))
      tc_trajectory_feature_pseudotime(st$obj, st$model, yes("feature_label"))
    }, registry, "trajectory_pseudotime_umap")
    plotBoxServer("pt_tissue", function() {
      if (!ordered()) return(need("Pseudotime with spatial positions"))
      tc_trajectory_spatial_plot(st$obj, st$model, point_size = if (ncol(st$obj) > 50000) .3 else .6,
                                 title = "Pseudotime at each cell's position (one panel per well)")
    }, registry, "trajectory_pseudotime_spatial")
    tableBoxServer("genes", function() {
      if (is.null(st$genes)) return(data.frame(note = "Run Find genes (step 3)."))
      st$genes
    }, registry, "trajectory_genes")
    sel_genes <- function() {
      g <- st$plot_genes
      if (!ordered() || !length(g) || is.null(st$obj)) return(character(0))
      intersect(g, rownames(st$obj))
    }
    gene_long <- function(g, where = c("umap", "tissue")) {
      where <- match.arg(where)
      md <- st$obj[[]]
      xy <- if (where == "umap") SeuratObject::Embeddings(st$obj, "umap")[rownames(md), 1:2, drop = FALSE] else
        cbind(md$center_x, md$center_y)
      dat <- SeuratObject::LayerData(st$obj, assay = "TC", layer = "data")[g, rownames(md), drop = FALSE]
      do.call(rbind, lapply(g, function(x) data.frame(x = xy[, 1], y = xy[, 2], value = as.numeric(dat[x, ]),
                                                     gene = x, sample = md$sample)))
    }
    plotBoxServer("gene_umap", function() {
      g <- sel_genes(); if (!length(g)) return(need("Top selected genes on the UMAP"))
      d <- gene_long(g, "umap"); d$gene <- factor(d$gene, levels = g)
      d <- d[order(d$value), , drop = FALSE]
      ggplot2::ggplot(d, ggplot2::aes(x, y, colour = value)) + ggplot2::geom_point(size = .4, stroke = 0) +
        ggplot2::facet_wrap(~gene, ncol = min(3L, length(g))) +
        ggplot2::scale_colour_gradient(low = "grey88", high = "#c0392b", name = "Expression") +
        ggplot2::labs(x = "UMAP 1", y = "UMAP 2", title = "Top selected genes on the UMAP") + ggplot2::theme_classic()
    }, registry, "trajectory_top_genes_umap")
    plotBoxServer("gene_tissue", function() {
      g <- sel_genes(); if (!length(g)) return(need("Top selected genes on the tissue"))
      if (!all(c("center_x", "center_y") %in% names(st$obj[[]]))) return(cd_placeholder("The run has no cell positions.", "Tissue"))
      d <- gene_long(g[seq_len(min(6L, length(g)))], "tissue")
      d$gene <- factor(d$gene, levels = unique(d$gene))
      d <- d[order(d$value), , drop = FALSE]
      ggplot2::ggplot(d, ggplot2::aes(x, y, colour = value)) + ggplot2::geom_point(size = .35, stroke = 0) +
        ggplot2::facet_grid(gene ~ sample, scales = "free") + ggplot2::scale_y_reverse() +
        ggplot2::scale_colour_gradient(low = "grey88", high = "#c0392b", name = "Expression") +
        ggplot2::labs(x = NULL, y = NULL, title = "Top selected genes at each cell's position (up to 6 genes)") +
        ggplot2::theme_classic() + ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank())
    }, registry, "trajectory_top_genes_spatial")
    plotBoxServer("gene_trend", function() {
      g <- sel_genes(); if (!length(g)) return(need("Selected genes along the pseudotime"))
      tc_trajectory_genes_trend(st$obj, st$model, g)
    }, registry, "trajectory_top_genes_trend")
    tableBoxServer("celltab", function() {
      if (!ordered()) return(data.frame(note = NEED))
      z <- tc_trajectory_metadata(st$model)
      md <- st$obj[[]]
      for (f in intersect(c("seurat_clusters", "cell_state", "sample"), names(md))) z[[f]] <- as.character(md[z$cell, f])
      z
    }, registry, "trajectory_pseudotime_per_cell")
  })
}
