# =====================================================================
# TetonFlow :: R/mod_cluster.R  --  Clustering and embedding
#
# PCA -> optional Harmony -> shared-nearest-neighbour graph -> Leiden
# over a resolution sweep -> UMAP (or t-SNE). One run computes every
# resolution in the sweep and keeps all of them, so moving the
# resolution afterwards is instant and does not rebuild the graph.
#
# The tab's opinion, stated in the panels rather than in a warning box:
# a cluster is only interesting once you know it is not a well, and not
# a depth bin. Both are measured for every cluster and shown next to
# the cluster's size, because a UMAP will happily separate either.
# =====================================================================

CD_COLOUR_BY <- c(
  "Cluster"                 = "Cluster",
  # the labels applied on Cell state annotation (the next page)
  "Cell state (annotated)"  = "cellstate",
  "Well"                    = "Well",
  "Condition"               = "Group",
  "Time (h)"                = "TimeH",
  "Counts per cell"         = "logCounts",
  "Cell area"               = "Area",
  "Guide / target"          = "Guide")


clusterUI <- function(id) {
  ns <- NS(id)
  tagList(

    # ---- 1. controls ------------------------------------------------
    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Embedding and clustering",
          div(class = "cd-small cd-dim", style = "margin-bottom:8px;",
              HTML(paste0(
                "Runs on the normalized values. Every value in the ",
                "sweep is computed once; the menu under the method then ",
                "moves between them without recomputing anything."))),
          uiOutput(ns("assay_pick")),
          selectInput(ns("method"), "Clustering method",
                      choices = CD_CLUSTER_METHODS, selected = "leiden"),
          uiOutput(ns("method_note")),
          uiOutput(ns("param_ui")),
          fluidRow(
            column(6, numericInput(ns("npcs"), "Components", value = 30,
                                   min = 2, max = 200, step = 5)),
            column(6, numericInput(ns("k"), "Neighbours (k)", value = 20,
                                   min = 3, max = 200, step = 5))),
          fluidRow(
            column(6, selectInput(ns("embed"), "Embedding",
                                  choices = c("UMAP" = "umap",
                                              "t-SNE" = "tsne"),
                                  selected = "umap")),
            column(6, numericInput(ns("mindist"), "UMAP min_dist",
                                   value = 0.3, min = 0.001, max = 0.99,
                                   step = 0.05))),
          fluidRow(
            column(6, numericInput(ns("nfeat"), "Top variable targets",
                                   value = 0, min = 0, step = 10)),
            column(6, numericInput(ns("seed"), "Seed", value = 1234,
                                   min = 1, step = 1))),
          div(class = "cd-small cd-dim", style = "margin:-6px 0 8px 0;",
              "0 variable targets means use them all -- the right choice ",
              "for a targeted panel, where every target was chosen on ",
              "purpose."),
          checkboxInput(ns("harmony"),
                        "Correct the embedding for well (Harmony)", FALSE),
          conditionalPanel(
            condition = sprintf("input['%s'] === true", ns("harmony")),
            div(class = "cd-note cd-warn", style = "margin-bottom:8px;",
                HTML(paste0(
                  "<strong>Only when wells are replicates.</strong> In this ",
                  "design a condition occupies a well, so correcting for ",
                  "well removes the treatment effect along with the batch. ",
                  "Use it when the same condition appears in several wells ",
                  "and the embedding is splitting them.")))),
          cd_run_button(ns("go"), "Run clustering"),
          br(),
          pageStatusUI(ns, "go"),
          uiOutput(ns("state"))
      ),
      .cd_box_kind(box(width = 8, status = "info", solidHeader = TRUE, collapsible = TRUE,
          title = "The clustering sweep",
          uiOutput(ns("res_pick")),
          plotOutput(ns("sweep_inline"), height = "300px")
      ), "figure")
    ),

    # ---- 2. the embedding -------------------------------------------
    fluidRow(
      box(width = 3, status = "info", solidHeader = TRUE,
          title = "Embedding view",
          selectInput(ns("colby"), "Colour by", choices = CD_COLOUR_BY,
                      selected = "Cluster"),
          checkboxInput(ns("labels"), "Label the clusters", TRUE),
          uiOutput(ns("split_ui")),
          sliderInput(ns("ptsize"), "Point size", min = 0.1, max = 3,
                      value = 0.5, step = 0.1),
          div(class = "cd-small cd-dim",
              HTML(paste0(
                "Colour by <em>Counts per cell</em> at least once. If the ",
                "embedding has a depth gradient running across it, the ",
                "clusters on either side are partly a sequencing-depth ",
                "split, not a biological one.")))),
      plotBoxUI(ns("embed"), "Embedding", width = 9, height = "640px")
    ),

    fluidRow(
      plotBoxUI(ns("overview"), "Cluster, well, condition and depth",
                width = 12, height = "760px")
    ),

    # ---- 3. structure -----------------------------------------------
    fluidRow(
      plotBoxUI(ns("elbow"), "Variance explained per component",
                width = 5, height = "400px"),
      plotBoxUI(ns("quality"), "Is each cluster a cell state?", width = 7,
                height = "400px")
    ),

    fluidRow(
      box(width = 3, status = "info", solidHeader = TRUE,
          title = "Composition",
          selectInput(ns("compby"), "Break down by",
                      choices = c("Condition" = "Group", "Well" = "Well",
                                  "Guide / target" = "Guide"),
                      selected = "Group"),
          radioButtons(ns("compnorm"), NULL,
                       choices = c("Fraction of each group" = "frac",
                                   "Cell counts" = "count"),
                       selected = "frac"),
          div(class = "cd-small cd-dim",
              "Fractions are within the group, so a small well is",
              "comparable with a large one.")),
      plotBoxUI(ns("composition"), "Cluster composition", width = 9,
                height = "460px")
    ),

    fluidRow(tableBoxUI(ns("diag"), "Cluster diagnostics", width = 12))
  )
}


clusterServer <- function(id, shared, registry, goto) {
  moduleServer(id, function(input, output, session) {

    output$assay_pick <- renderUI({
      cd <- shared$cd
      if (!cd_has_norm(cd))
        return(div(class = "cd-note cd-warn",
                   "Normalize the run first -- the Normalization tab."))
      a <- names(cd$norm$assays)
      ch <- stats::setNames(a, vapply(a, function(x)
        sprintf("%s (%d)", CD_ASSAY_LABELS[[x]] %|% x,
                length(cd$norm$assays[[x]]$targets)), character(1)))
      checkboxGroupInput(session$ns("assays"), "Assays in the distance metric",
                         choices = ch, selected = a)
    })

    output$method_note <- renderUI({
      m <- input$method %|% "leiden"
      div(class = "cd-small cd-dim", style = "margin:-8px 0 8px 0;", switch(m,
        leiden = "Communities in the neighbour graph, swept over resolutions.",
        louvain = paste("Communities in the neighbour graph with the older optimiser,",
                        "swept over resolutions. Slower than Leiden."),
        fastgreedy = paste("Agglomerative modularity on the neighbour graph: one",
                           "partition, the one of highest modularity."),
        kmeans = sprintf(paste("k-means on the components for k = %d to %d; fitted on up",
                               "to %s cells, every cell assigned to its nearest centre."),
                         min(CD_CLUSTER_K), max(CD_CLUSTER_K), cd_n(CD_CLUSTER_FIT_MAX)),
        ward = sprintf(paste("Ward hierarchical clustering of the components on %s cells,",
                             "cut at k = %d to %d; every other cell joins its nearest",
                             "clustered cell."), cd_n(CD_CLUSTER_WARD_MAX),
                       min(CD_CLUSTER_K), max(CD_CLUSTER_K)),
        gmm = sprintf(paste("Gaussian mixtures (full covariance) on the first %d",
                            "components of %s cells, %d to %d components; the default",
                            "is the number the BIC prefers."), CD_CLUSTER_GMM_DIMS,
                      cd_n(CD_CLUSTER_GMM_MAX), min(CD_CLUSTER_GMM_G), max(CD_CLUSTER_GMM_G))),
        tags$br(),
        tags$span(style = "opacity:.8;", paste(
          "Not offered: Walktrap and Infomap took over 3.5 minutes on the",
          "A549 example's 31,110 cells (Walktrap's cost grows with the",
          "square of the cell count); label propagation reached half Leiden's",
          "modularity and has no setting to adjust.")))
    })

    # ---- run --------------------------------------------------------
    observeEvent(input$go, {
      cd <- shared$cd
      if (!cd_has_norm(cd)) {
        mark_failed(session, "the run is not normalized")
        cd_notify("Normalize the run before clustering.", "error"); return()
      }
      a <- cd_picked(input, "assays", names(cd$norm$assays))
      if (!length(a)) {
        mark_failed(session, "no assay is selected"); return()
      }
      meth <- input$method %|% "leiden"
      chosen <- cd_cluster_choice(meth, input$res)
      prm <- cd_cluster_params(meth, chosen = chosen)
      runlog_note(shared, sprintf(
        "clustering on %s: %s%s, %d components, k=%d, %s%s",
        paste(a, collapse = " + "), cd_cluster_label(meth),
        if (identical(prm$name, "none")) "" else
          sprintf(" (%s %s)", tolower(prm$label),
                  if (is.null(chosen)) "chosen by BIC" else .cd_fmt_param(chosen, prm$name)),
        as.integer(input$npcs %|% 30),
        as.integer(input$k %|% 20), toupper(input$embed %|% "umap"),
        if (isTRUE(input$harmony)) ", harmony on well" else ""),
        level = "CLUSTER")

      out <- withProgress(message = cd_progress_msg("cluster", "Run clustering"), value = 0.05, {
        with_runlog(shared, tryCatch(
          cd_run_embedding(
            cd, assays = a,
            npcs = as.integer(input$npcs %|% 30),
            k = as.integer(input$k %|% 20),
            harmony = isTRUE(input$harmony),
            method = meth, resolution = chosen, embed = input$embed %|% "umap",
            min_dist = input$mindist %|% 0.3,
            nfeatures = as.integer(input$nfeat %|% 0),
            seed = as.integer(input$seed %|% 1234),
            progress = function(msg) {
              incProgress(0.13, detail = msg)
              runlog_note(shared, msg, level = "CLUSTER")
            }),
          error = function(e) e))
      })
      if (inherits(out, "error")) {
        mark_failed(session, conditionMessage(out))
        runlog_note(shared, paste("clustering failed:", conditionMessage(out)),
                    level = "FAIL")
        cd_notify(paste("Clustering failed:", conditionMessage(out)), "error")
        return()
      }
      shared$cd <- out
      runlog_note(shared, sprintf(
        "%d clusters (%s) over %s cells",
        nlevels(out$emb$clusters), cd_emb_method_phrase(out$emb),
        cd_n(length(out$emb$cells))), level = "CLUSTER")
      mark_done(session)
      cd_notify(sprintf(paste("%d clusters. Check the diagnostics table",
                              "before reading anything into them."),
                        nlevels(out$emb$clusters)), "message")
    })

    # ---- the method's parameter: one menu, before and after a run -----
    # Under the method, in Embedding and clustering, from the start: the
    # value Run clustering uses ("0.5 (default)" for Leiden and Louvain).
    # After a run by the same method it lists the values the run swept,
    # and choosing one moves to that partition at once -- relabelled from
    # the stored sweep, never recomputed. Redrawn when the method or the
    # run's partition changes, not on every write to the run.
    emb_key <- reactiveVal("none")
    observe({
      e <- shared$cd$emb
      k <- if (is.null(e)) "none" else
        paste(e$method %||% "leiden", format(e$resolution %||% ""),
              paste(e$sweep$resolution, collapse = ","), sep = "|")
      if (!identical(k, isolate(emb_key()))) emb_key(k)
    })
    output$param_ui <- renderUI({
      emb_key()
      meth <- input$method %|% "leiden"
      m <- cd_cluster_menu(meth, isolate(shared$cd$emb))
      if (is.null(m))
        return(div(class = "cd-small cd-dim", style = "margin:-4px 0 10px 0;",
                   sprintf("%s gives one partition; it has no parameter to choose.",
                           cd_cluster_label(meth))))
      ran <- identical(isolate(shared$cd$emb$method) %||% "", meth)
      tagList(
        selectInput(session$ns("res"), m$label, choices = m$choices, selected = m$selected, width = "100%"),
        div(class = "cd-small cd-dim", style = "margin:-8px 0 10px 0;",
            if (ran) "Every value here is computed: choosing one moves to it at once."
            else "Run clustering uses this value, and sweeps the others for the figure."))
    })

    # The sweep box says where the control is, rather than holding a second one.
    output$res_pick <- renderUI({
      cd <- shared$cd
      if (!cd_has_emb(cd))
        return(div(class = "cd-note cd-dim",
                   "Run the clustering: every value of the sweep is computed at once."))
      sw <- cd$emb$sweep
      if (nrow(sw) < 2L)
        return(div(class = "cd-note cd-dim", sprintf(
          "%s gives one partition, so there is nothing to move between.",
          cd_cluster_label(cd$emb$method %||% "leiden"))))
      div(class = "cd-note cd-dim", sprintf(paste(
        "%d values computed; in use: %s. Move between them with the %s menu",
        "under Embedding and clustering."), nrow(sw),
        .cd_fmt_param(cd$emb$resolution, cd$emb$param_name %||% "resolution"),
        cd_emb_param_label(cd$emb)))
    })

    observeEvent(input$res, {
      cd <- shared$cd
      if (!cd_has_emb(cd)) return()
      m <- cd_cluster_parse(input$res)
      # A value for another method is that method's next run, not a move.
      if (!identical(m$method, cd$emb$method %||% "leiden")) return()
      r <- m$value
      if (!is.finite(r) || isTRUE(all.equal(r, as.numeric(cd$emb$resolution)))) return()
      out <- cd_set_resolution(cd, r)
      if (identical(nlevels(out$emb$clusters), 0L)) return()
      shared$cd <- out
      runlog_note(shared, sprintf("%s %s -> %d clusters",
                                  tolower(cd_emb_param_label(out$emb)), format(r),
                                  nlevels(out$emb$clusters)), level = "CLUSTER")
    }, ignoreInit = TRUE)

    output$state <- renderUI({
      cd <- shared$cd
      if (!cd_has_emb(cd))
        return(div(class = "cd-note cd-dim",
                   "No embedding yet. The marker, differential and ",
                   "annotation tabs all work from the clusters this step ",
                   "produces."))
      e <- cd$emb
      div(class = "cd-note", HTML(sprintf(paste0(
        "<strong>%d clusters</strong> (%s). %s cells, %d ",
        "targets, %d components%s%s."),
        nlevels(e$clusters), htmltools::htmlEscape(cd_emb_method_phrase(e)),
        cd_n(length(e$cells)),
        e$nfeatures, e$npcs,
        if (isTRUE(e$harmony)) ", Harmony-corrected" else "",
        if (isTRUE(e$subsampled)) sprintf(
          ", subsampled from %s", cd_n(length(cd$norm$cells))) else "")))
    })

    # -----------------------------------------------------------------
    # Panels
    # -----------------------------------------------------------------
    need_emb <- function(what) {
      cd <- shared$cd
      if (!cd_has_norm(cd))
        return(cd_placeholder(cd_wrap(paste0(
          what, " needs normalized values. Run the Normalization tab first.")),
          "Not normalized yet"))
      if (!cd_has_emb(cd))
        return(cd_placeholder(cd_wrap(paste0(
          what, " appears once the clustering has run. Press Run clustering.")),
          "No embedding yet"))
      NULL
    }

    emb_df <- reactive({
      cd <- shared$cd
      req(cd_has_emb(cd))
      cd_emb_df(cd, max_cells = PLOT_MAX_CELLS)
    })

    # Splitting the embedding by condition is the comparison this page
    # exists for and could not make: one panel per level, on shared axes
    # and one colour scale, so a cluster that appears at 24 h and not at
    # 0 h is visible as an absence rather than inferred from a bar chart.
    output$split_ui <- renderUI({
      ch <- cd_split_choices(shared$cd)
      selectInput(session$ns("split"), "Split by",
                  choices = ch,
                  selected = cd_keep_choice(isolate(input$split), ch, "none"))
    })
    split_by <- reactive(input$split %|% "none")

    # The embedding, coloured by anything. Discrete and continuous
    # colourings need different scales and different legends, so the
    # branch is explicit rather than hidden in a helper.
    embed_plot <- function(colby, label = TRUE, size = 0.5) {
      ph <- need_emb("The embedding"); if (!is.null(ph)) return(ph)
      d <- emb_df()
      cd <- shared$cd
      lab <- names(CD_COLOUR_BY)[match(colby, CD_COLOUR_BY)] %|% colby
      if (!colby %in% names(d)) colby <- "Cluster"
      # The split subsets rows, so the colouring has to be taken after
      # it -- taken before, the vector and the frame would be different
      # lengths the moment a level fell under the cell floor.
      sp <- cd_split_apply(d, split_by())
      d <- sp$d
      v <- d[[colby]]
      if (all(is.na(v)) && identical(colby, "cellstate"))
        return(cd_placeholder(cd_wrap(paste(
          "No cell states are applied to this run yet. On Cell state",
          "annotation, press Propose labels and then Apply labels to the run;",
          "the embedding can then be coloured and labelled by them."))))
      if (all(is.na(v)))
        return(cd_placeholder(cd_wrap(sprintf(paste(
          "This run carries no %s, so the embedding cannot be coloured by",
          "it. Every other colouring in the list still works."),
          tolower(lab)))))
      disc <- is.factor(v) || is.character(v)
      axes <- if (identical(cd$emb$embed, "tsne")) c("t-SNE 1", "t-SNE 2")
              else c("UMAP 1", "UMAP 2")
      p <- ggplot(d, aes(dim1, dim2))
      pooled <- NULL
      if (disc) {
        if (identical(colby, "Cluster")) {
          # Clusters under the cell floor -- the graph fragments a
          # neighbour graph leaves, 72 one-cell clusters on the full
          # example -- are pooled as "other", drawn grey and not named:
          # the floor every other page uses. A top-24 by size picked an
          # arbitrary 18 of the tied fragments for the legend, coloured
          # them from a stretched palette (so cluster 2 here was not
          # cluster 2's colour on any other page), and put an "other"
          # label at the pooled cells' median, inside cluster 1.
          sz <- table(as.character(cd$emb$clusters))
          small <- names(sz)[sz < CLUSTER_MIN_CELLS]
          d$.col <- cd_cluster_display(v, cd)
          if (length(small)) pooled <- c(n = length(small), cells = sum(sz[small]))
        } else {
          # Too many levels to read: keep the biggest and pool the rest,
          # rather than printing a legend nobody can use.
          d$.col <- cd_lump_levels(factor(v))
        }
        pal <- cd_level_colours(levels(d$.col), cd, clusters = identical(colby, "Cluster"))
        if ("other" %in% names(pal)) pal[["other"]] <- "grey72"
        p <- ggplot(d, aes(dim1, dim2, colour = .col)) +
          cd_geom_point(nrow(d), size = size) +
          scale_colour_manual(values = pal, breaks = levels(d$.col), drop = FALSE) +
          guides(colour = guide_legend(override.aes = list(size = 3),
                                       title = lab))
        if (isTRUE(label) && colby %in% c("Cluster", "cellstate")) {
          # Per panel, not once for the run. A label placed at a
          # cluster's global centroid lands in every panel, including
          # the ones where that cluster has no cells -- which is exactly
          # the claim a split is drawn to check.
          keys <- if (sp$n > 1L) list(d$.panel, d$.col) else list(d$.col)
          parts <- split(seq_len(nrow(d)), keys, drop = TRUE)
          ctr <- do.call(rbind, lapply(parts, function(i) data.frame(
            dim1 = stats::median(d$dim1[i]), dim2 = stats::median(d$dim2[i]),
            label = as.character(d$.col[i[1]]),
            .panel = if (sp$n > 1L) as.character(d$.panel[i[1]]) else
              NA_character_,
            n = length(i), stringsAsFactors = FALSE)))
          # A handful of cells in a panel is not a cluster to name there,
          # and the pooled fragments are not a cluster at all.
          ctr <- ctr[ctr$n >= 10L & ctr$label != "other", , drop = FALSE]
          if (sp$n > 1L && nrow(ctr))
            ctr$.panel <- factor(ctr$.panel, levels = levels(d$.panel))
          p <- p + cd_label_layer(ctr, show = TRUE,
                                  size = if (sp$n > 1L) 3.2 else 4.4)
        }
      } else {
        p <- p + cd_geom_point(nrow(d), size = size,
                               mapping = aes(colour = .data[[colby]])) +
          cd_scale_c("viridis") + labs(colour = lab)
      }
      cd_facet(p, sp$n) +
        labs(x = axes[1], y = axes[2],
             caption = cd_wrap(sprintf(paste(
               "%s cells, %d targets, %d components, k = %d%s.",
               "Drawn on at most %s points.%s %s"),
               cd_n(length(cd$emb$cells)), cd$emb$nfeatures, cd$emb$npcs,
               cd$emb$k,
               if (isTRUE(cd$emb$harmony)) ", Harmony-corrected" else "",
               cd_n(PLOT_MAX_CELLS),
               if (is.null(pooled)) "" else sprintf(paste(
                 " %d cluster(s) holding %s cell(s) in total are under the",
                 "%d-cell floor and drawn grey as 'other'."),
                 pooled[["n"]], cd_n(pooled[["cells"]]), CLUSTER_MIN_CELLS),
               sp$note), 100)) +
        cd_theme(grid = FALSE)
    }

    # The four-panel overview: the same embedding under the four
    # colourings that decide whether the clustering is trustworthy.
    build_overview <- function() {
      ph <- need_emb("The overview"); if (!is.null(ph)) return(ph)
      ps <- lapply(c("Cluster", "Well", "Group", "logCounts"), function(v)
        embed_plot(v, label = identical(v, "Cluster"), size = 0.45) +
          labs(caption = NULL) +
          theme(legend.key.size = grid::unit(0.8, "lines"),
                plot.margin = grid::unit(c(3, 3, 3, 3), "pt")))
      ttl <- c("Cluster", "Well", "Condition", "Counts per cell (log10)")
      ps <- Map(function(p, t) p + ggtitle(t), ps, ttl)
      patchwork::wrap_plots(ps, ncol = 2) +
        patchwork::plot_annotation(
          caption = cd_wrap(paste(
            "If the cluster panel and the well panel show the same",
            "partition, the clusters are wells. If the cluster panel",
            "tracks the depth panel, they are depth bins. Either is a",
            "reason to revisit the normalization before interpreting."), 110),
          theme = cd_theme())
    }

    # Elbow. Cumulative variance on a second axis would need a
    # transformation the reader has to decode; two panels do not.
    build_elbow <- function() {
      ph <- need_emb("The elbow plot"); if (!is.null(ph)) return(ph)
      e <- shared$cd$emb
      d <- data.frame(PC = seq_along(e$var_explained),
                      Var = 100 * e$var_explained)
      d$Cumulative <- cumsum(d$Var)
      # The cumulative line rides a second axis; the rescaling constant
      # is computed here rather than inside aes(), where referring to
      # the data frame by name is both slower and deprecated.
      sf <- max(d$Var) / max(d$Cumulative)
      d$CumScaled <- d$Cumulative * sf
      ggplot(d, aes(PC, Var)) +
        geom_col(fill = COL_OK, alpha = 0.85) +
        geom_line(aes(y = CumScaled), colour = "grey25", linewidth = 0.6) +
        geom_point(aes(y = CumScaled), colour = "grey25", size = 1.1) +
        scale_y_continuous(
          name = "Variance explained (%)",
          sec.axis = sec_axis(~ . / sf, name = "Cumulative (%)")) +
        labs(x = "Component",
             caption = cd_wrap(sprintf(paste(
               "The %d components kept account for %.1f%% of the variance",
               "in the %d standardised targets."),
               nrow(d), max(d$Cumulative), e$nfeatures), 95)) +
        cd_theme()
    }

    # Resolution sweep. Two things move with resolution and the reader
    # needs both: how many clusters, and how well-separated they are.
    build_sweep <- function() {
      ph <- need_emb("The resolution sweep"); if (!is.null(ph)) return(ph)
      e <- shared$cd$emb
      d <- e$sweep
      # The filled series is the count of clusters that carry cells. The
      # grey series behind it is the raw count, which also counts graph
      # fragments: those can never merge, so the raw count barely moves
      # with resolution and on its own reads as if the control is inert.
      # The fragment count is a property of the neighbour graph, not of
      # any one resolution, so it is read off the graph diagnostics
      # rather than differenced out of the sweep.
      frag <- e$frag_comps %||% 0L
      ggplot(d, aes(resolution)) +
        geom_vline(xintercept = e$resolution, linetype = 2,
                   colour = COL_FLAGGED, linewidth = 0.8) +
        geom_line(aes(y = clusters), colour = "grey78", linewidth = 0.7) +
        geom_point(aes(y = clusters), colour = "grey78", size = 1.9) +
        geom_line(aes(y = resolved), colour = "grey30") +
        geom_point(aes(y = resolved, fill = modularity), shape = 21,
                   size = 4.6, colour = "grey20") +
        geom_text(aes(y = resolved, label = resolved), size = 2.9,
                  vjust = -1.4, colour = "grey25") +
        cd_scale_c("viridis", fill = TRUE) +
        scale_x_continuous(breaks = d$resolution) +
        expand_limits(y = c(0, max(d$clusters) * 1.1)) +
        labs(x = cd_emb_param_label(e),
             y = sprintf("Clusters holding %d+ cells", CLUSTER_MIN_CELLS),
             fill = "Modularity",
             title = cd_emb_method_phrase(e),
             caption = cd_wrap(paste(c(
               "Modularity is how much better the partition is than a",
               "random graph with the same degrees, measured on the same",
               "neighbour graph whichever method made the partition, so it",
               "compares methods too. The dashed line is the value in use;",
               "every value shown is already computed, so moving to it is",
               "immediate.",
               if (!is.null(e$bic) && any(is.finite(e$bic))) sprintf(paste(
                 "The Bayesian information criterion prefers %s components",
                 "(the default choice); fewer components with full",
                 "covariances can each hold a lot of structure."),
                 names(e$bic)[which.max(e$bic)]),
               if (frag > 0L) sprintf(paste(
                 "The grey line is the raw count, which also counts the %d",
                 "component(s) the neighbour graph leaves below %d cells",
                 "(%s cells in total); no resolution can merge them."),
                 frag, CLUSTER_MIN_CELLS, cd_n(e$frag_cells %||% 0L))),
               collapse = " "), 105)) +
        cd_theme()
    }
    output$sweep_inline <- renderPlot(cd_try_plot(build_sweep(),
                                      "The resolution sweep"), bg = "white")

    # Dominance against size, coloured by depth ratio: the whole
    # diagnostics table as one picture.
    build_quality <- function() {
      ph <- need_emb("The cluster quality panel"); if (!is.null(ph)) return(ph)
      d <- cd_cluster_diagnostics(shared$cd)
      if (is.null(d) || !nrow(d)) return(cd_placeholder("No clusters."))
      d$Depth <- d$`Depth ratio`
      ggplot(d, aes(`% of cells`, Dominance)) +
        annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.9, ymax = Inf,
                 fill = COL_FLAGGED, alpha = 0.12) +
        geom_hline(yintercept = 0.9, linetype = 2, colour = COL_FLAGGED) +
        geom_point(aes(fill = Depth, size = Cells), shape = 21,
                   colour = "grey20") +
        ggrepel::geom_text_repel(aes(label = Cluster), size = 3.4,
                                 colour = "grey15", seed = 1) +
        scale_size_area(max_size = 9, labels = cd_n) +
        scale_fill_gradient2(low = "#2166AC", mid = "grey92", high = "#B2182B",
                             midpoint = 1, name = "Depth ratio") +
        scale_x_continuous(labels = function(x) paste0(x, "%")) +
        scale_y_continuous(limits = c(0, 1)) +
        labs(x = "Share of all cells", y = "Largest well's share of the cluster",
             size = "Cells",
             caption = cd_wrap(paste(
               "Above the dashed line a cluster is essentially one well.",
               "Red or blue fill means its cells carry markedly more or",
               "fewer counts than the run's median, so part of what",
               "separates it is depth rather than state."), 100)) +
        cd_theme()
    }

    # Composition. Fractions within the group by default, because the
    # wells differ several-fold in yield and raw counts would just
    # re-draw that.
    build_composition <- function(by = NULL, frac = NULL) {
      ph <- need_emb("The composition panel"); if (!is.null(ph)) return(ph)
      by   <- by %|% (input$compby %|% "Group")
      if (identical(by, "Guide") && is.null(cd_guide_col(shared$cd)))
        return(cd_placeholder(paste("This run carries no guide / target calls, so the clusters",
                                    "cannot be broken down by them."), "The composition panel"))
      frac <- if (is.null(frac)) identical(input$compnorm %|% "frac", "frac")
              else isTRUE(frac)
      d <- cd_cluster_composition(shared$cd, by = by, normalise = frac)
      if (is.null(d) || !nrow(d)) return(cd_placeholder("No clusters."))
      d <- d[d$Cells > 0, , drop = FALSE]
      # Eighty entries cannot be told apart in a legend, and the ones
      # inflating the count are graph fragments that occupy no visible
      # share of any bar. Keep the clusters that carry cells, pool the
      # rest into one band, and say so in the caption.
      # Which clusters to show is the floor used everywhere else, not a
      # top-N: the fragments are all tied at a handful of cells, so a
      # top-N picks between them arbitrarily and the legend ends up
      # listing an unexplained subset.
      pooled <- 0L
      tot <- sort(tapply(d$Cells, d$Cluster, sum), decreasing = TRUE)
      top <- names(tot)[tot >= CLUSTER_MIN_CELLS]
      if (!length(top)) top <- names(tot)[1]
      if (length(top) > 20L) top <- names(tot)[1:20]
      if (length(top) < length(tot)) {
        top <- top[order(suppressWarnings(as.numeric(top)), top)]
        pooled <- length(tot) - length(top)
        d$Cluster <- ifelse(d$Cluster %in% top, as.character(d$Cluster),
                            "other")
        d <- stats::aggregate(cbind(Cells, Fraction) ~ Cluster + Level,
                              data = d, FUN = sum)
        d$Cluster <- factor(d$Cluster, levels = c(top, "other"))
      }
      if (length(unique(d$Level)) > 30L) {
        top <- names(sort(tapply(d$Cells, d$Level, sum),
                          decreasing = TRUE))[1:30]
        d <- d[d$Level %in% top, , drop = FALSE]
      }
      # Conditions in the run's own order (the time course on the
      # example), wells in plate order -- not alphabetical, which put
      # IL_0.5r before IL_0hr and IL_8hr last.
      lv <- unique(as.character(d$Level))
      ref <- switch(by, Group = levels(shared$cd$wells$Group),
                    Well = as.character(shared$cd$wells$Well), NULL)
      d$Level <- factor(d$Level, levels = c(intersect(ref, lv), sort(setdiff(lv, ref))))
      if (!is.factor(d$Cluster)) d$Cluster <- factor(d$Cluster, levels = sort_clusters(unique(d$Cluster)))
      fpal <- cd_level_colours(levels(d$Cluster), shared$cd, clusters = TRUE)
      if ("other" %in% names(fpal)) fpal[["other"]] <- "grey72"
      ggplot(d, aes(Level, Fraction, fill = Cluster)) +
        geom_col(width = 0.82) +
        scale_fill_manual(values = fpal, breaks = levels(d$Cluster)) +
        scale_y_continuous(labels = if (frac) scales::percent else cd_n,
                           expand = expansion(mult = c(0, 0.02))) +
        labs(x = NULL, y = if (frac) "Share of the group's cells" else "Cells",
             fill = "Cluster",
             caption = cd_wrap(paste(c(
               "A cluster that appears in one bar only is either a real",
               "condition-specific state or that group's technical",
               "signature; the diagnostics table below distinguishes them.",
               if (pooled > 0L) sprintf(
                 "The %d smallest clusters are pooled as 'other'.", pooled)),
               collapse = " "), 100)) +
        cd_theme() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
    }

    plotBoxServer("embed", function() cd_try_plot(
      embed_plot(input$colby %|% "Cluster", input$labels, input$ptsize %|% 0.5),
      "The embedding"), registry, "embedding")
    plotBoxServer("overview", function() cd_try_plot(build_overview(),
                  "The overview"), registry, "umap_overview")
    plotBoxServer("elbow", function() cd_try_plot(build_elbow(),
                  "The elbow plot"), registry, "pca_elbow")
    plotBoxServer("quality", function() cd_try_plot(build_quality(),
                  "The cluster quality panel"), registry, "cluster_quality")
    plotBoxServer("composition", function() cd_try_plot(build_composition(),
                  "The composition panel"), registry, "cluster_composition")

    # The sweep is drawn inline beside the controls rather than in a
    # plotBox, so register it for export explicitly.
    isolate({
      registry$plots[["resolution_sweep"]] <-
        function() cd_try_plot(build_sweep(), "The resolution sweep")
      registry$plot_pages[["resolution_sweep"]] <- .page_of(session)
    })

    # Every colouring and every breakdown into the bulk export.
    observe({
      if (!cd_has_emb(shared$cd)) return()
      register_view_variants(registry, session, "embedding",
        function(v) cd_try_plot(embed_plot(v, TRUE, 0.5), "The embedding"),
        CD_COLOUR_BY)
      register_view_variants(registry, session, "cluster_composition",
        function(v) cd_try_plot(build_composition(v, TRUE),
                                "The composition panel"),
        c("Condition" = "Group", "Well" = "Well", "Guide" = "Guide"))
    })

    tableBoxServer("diag", function() cd_cluster_diagnostics(shared$cd),
                   registry, "cluster_diagnostics")

    # The data behind three panels, for the export: the sweep figure, the
    # composition bars (with the per-well spread the bars cannot show),
    # and the label positions on the map.
    register_tables(registry, session, list(
      clustering_resolution_sweep = function() cd_resolution_sweep_table(shared$cd),
      cluster_by_condition        = function() cd_cluster_by_condition(shared$cd, "Condition"),
      cluster_centroids           = function() cd_cluster_centroids(shared$cd)))
  })
}

