# =====================================================================
# TetonFlow :: R/mod_spatial.R
#
# Where the cells are. Four things about this data set the shape of the
# page, and each of them is a way to read a spatial panel wrongly:
#
#   1. Coordinates are LOCAL TO A TILE. Measured on the example run,
#      all twelve tiles of a well span the same 0..2607 x 0..1739 um
#      box, so two cells with the same (X, Y) in different tiles are in
#      different places. Every neighbour, density and point-pattern
#      statistic on this page is therefore computed inside one tile and
#      pooled afterwards.
#   2. The flowcell map is a DISPLAY. Tiles are offset by their lane /
#      row / column address using a pitch estimated from the observed
#      extent, because the true stage step is not recorded. Cells drawn
#      either side of a seam are neighbours on screen and were never
#      measured as neighbours.
#   3. Enrichment is tested against random labelling, not against
#      random positions. The cells stay where they are and the cluster
#      labels are shuffled within a tile, so the null keeps the tissue
#      geometry -- crowding, edges, the shape of the field -- and only
#      removes the association between label and place.
#   4. Ripley's L stops well short of the tile. The isotropic edge
#      correction degrades as the radius approaches the window, and a
#      curve that runs to the window edge reports that degradation as
#      biology.
# =====================================================================

spatialUI <- function(id) {
  ns <- NS(id)
  tagList(

    # ---- 1. controls ------------------------------------------------
    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "View",
          uiOutput(ns("colour_pick")),
          uiOutput(ns("tile_pick")),
          checkboxInput(ns("labels"), "Label wells on the map", TRUE),
          uiOutput(ns("split_ui")),
          div(class = "cd-note",
              cd_wrap(paste(
                "The map stitches tiles by their flowcell address for",
                "display only. The pitch is estimated from the observed",
                "extent of the fields, so the spacing between tiles is",
                "approximate and two cells across a seam were never",
                "measured as neighbours."), 110))),

      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Point-pattern test",
          uiOutput(ns("label_pick")),
          numericInput(ns("k"), "Neighbours per cell (k)",
                       value = CD_SP_K, min = 3, max = 30, step = 1),
          numericInput(ns("nperm"), "Label permutations",
                       value = CD_SP_NPERM, min = 49, max = 2000, step = 50),
          numericInput(ns("mincl"), "Min labelled cells per cluster",
                       value = CD_SP_MIN_CLUSTER, min = 10, max = 500,
                       step = 10),
          cd_run_button(ns("go"), "Run spatial tests"),
          uiOutput(ns("run_note"))),

      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Thresholds",
          numericInput(ns("alpha"), "FDR threshold", value = 0.05,
                       min = 0.001, max = 0.5, step = 0.01),
          numericInput(ns("sigma"), "Density bandwidth (um)",
                       value = CD_SP_SIGMA, min = 20, max = 600, step = 10),
          div(class = "cd-note",
              cd_wrap(paste(
                "The bandwidth is the scale at which crowding is",
                "measured. Well below the typical distance between",
                "neighbours it reports each cell's own kernel; well",
                "above it, the whole field. The density estimate is",
                "edge-corrected, so cells near the border of a field are",
                "not counted as sparse for being at the border."), 110)))),

    # ---- 2. the map -------------------------------------------------
    fluidRow(plotBoxUI(ns("map"), "Flowcell map (display stitch)",
                       height = "640px", width = 12)),

    # ---- 3. one tile, and crowding by cluster -----------------------
    fluidRow(
      plotBoxUI(ns("tile"), "Single field, as measured", height = "520px"),
      plotBoxUI(ns("density"), "Local density by cluster", height = "520px")),

    # ---- 4. the tests -----------------------------------------------
    fluidRow(
      plotBoxUI(ns("nbhd"), "Neighbourhood enrichment", height = "560px"),
      plotBoxUI(ns("ripley"), "Ripley's L, pooled over fields",
                height = "560px")),

    # ---- 5. autocorrelation ------------------------------------------
    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Spatial autocorrelation",
          div(class = "cd-note",
              cd_wrap(paste(
                "Moran's I and Geary's C for every panel target and",
                "morphology feature, in every well, on the same within-field",
                "neighbour graph as the tests above (k neighbours). Needs no",
                "clustering. Wells are combined so that a feature has to be",
                "structured in most wells to be called."), 104)),
          cd_run_button(ns("go_ac"), "Run autocorrelation"),
          uiOutput(ns("ac_note"))),
      plotBoxUI(ns("acplot"), "Most spatially structured features",
                height = "560px", width = 8)),
    fluidRow(
      box(width = 3, status = "primary", solidHeader = TRUE,
          title = "Features on one field",
          radioButtons(ns("fp_set"), "Which features",
                       choices = c("Most structured (needs the run above)" = "top",
                                   "Cell Painting stains" = "stains",
                                   "Choose" = "pick"),
                       selected = "stains"),
          uiOutput(ns("fp_pick")),
          uiOutput(ns("fp_well"))),
      plotBoxUI(ns("fpanel"), "Features where the cells are (one field, measured positions)",
                height = "720px", width = 9)),

    # ---- 6. tables --------------------------------------------------
    fluidRow(tableBoxUI(ns("actab"), "Autocorrelation per feature, wells combined",
                        width = 12)),
    fluidRow(tableBoxUI(ns("acwell"), "Autocorrelation per well and feature", width = 12)),
    fluidRow(tableBoxUI(ns("enrtab"), "Cluster contact enrichment", width = 12)),
    fluidRow(
      tableBoxUI(ns("tiletab"), "Field inventory", width = 6),
      tableBoxUI(ns("rtab"), "Pooled L(r)", width = 6))
  )
}

# =====================================================================
# server
# =====================================================================
spatialServer <- function(id, shared, registry, goto = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    colv  <- reactive(input$colour %|% "Cluster")
    sigma <- reactive(as.numeric(input$sigma %|% CD_SP_SIGMA))
    kk    <- reactive(as.integer(input$k %|% CD_SP_K))
    nperm <- reactive(as.integer(input$nperm %|% CD_SP_NPERM))
    mincl <- reactive(as.integer(input$mincl %|% CD_SP_MIN_CLUSTER))
    alpha <- reactive(as.numeric(input$alpha %|% 0.05))

    NEED_RUN  <- cd_wrap(paste("Press Run spatial tests to shuffle cluster",
                               "labels within each field."), 44)
    NO_COORDS <- cd_wrap(paste(
      "This run carries no cell coordinates, so there is nothing to",
      "place. The loader looks for micron coordinates first and falls",
      "back to pixels; a table with neither cannot be mapped."), 60)

    res <- reactiveVal(NULL)
    acr <- reactiveVal(NULL)       # autocorrelation, run on its own button

    # The stored tile table carries each tile's condition, so a design
    # change (or a new load) leaves it describing labels that are no
    # longer in force. Cleared on exactly those two events -- keyed on
    # cd_labels_key(), not on every write to the run.
    seen_labels <- reactiveVal(NULL)
    observe({
      k <- cd_labels_key(shared$cd)
      old <- isolate(seen_labels()); seen_labels(k)
      if (!is.null(old) && !identical(old, k)) { res(NULL); acr(NULL) }
    })

    # The stage detail reports both halves of the page when both ran.
    ac_detail <- function() {
      a <- isolate(acr()); if (is.null(a)) return("")
      sprintf("; Moran's I over %d feature(s) in %d well(s), %d structured at FDR <= %s",
              a$meta$n_features, a$meta$n_wells,
              sum(a$summary$FDR < a$meta$alpha, na.rm = TRUE), format(a$meta$alpha))
    }

    # ---- the frame ---------------------------------------------------
    # Two frames, deliberately. The statistics use every cell, because
    # thinning changes every distance; the map thins, and says so.
    sp_full <- reactive({
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt) || !cd_has_spatial(cd)) return(NULL)
      d <- try(cd_spatial_df(cd), silent = TRUE)
      if (inherits(d, "try-error")) return(NULL)
      d
    })

    sp_dens <- reactive({
      d <- sp_full(); if (is.null(d)) return(NULL)
      withProgress(message = cd_progress_msg("spatial", "Local density"), value = 0.3, {
        z <- try(cd_spatial_density(d, sigma = sigma()), silent = TRUE)
        if (inherits(z, "try-error")) d else z
      })
    })

    sp_disp <- reactive({
      d <- sp_dens(); if (is.null(d)) return(NULL)
      n <- nrow(d)
      if (n > PLOT_MAX_CELLS) {
        d <- d[.cd_thin(n, PLOT_MAX_CELLS), , drop = FALSE]
        attr(d, "thinned") <- n
      }
      d
    })

    # ---- pickers, built from the run --------------------------------
    output$colour_pick <- renderUI({
      d <- sp_full()
      ch <- c("Cluster" = "Cluster", "Treatment group" = "Group",
              "Well" = "Well", "Local density" = "Density",
              "A measured feature" = "Feature")
      if (!is.null(d) && all(is.na(d$Cluster)))
        ch <- ch[names(ch) != "Cluster"]
      if (isTRUE(.cd_has_states(shared$cd))) ch <- c(ch, "Cell state (annotated)" = "cellstate")
      tagList(
        selectInput(ns("colour"), "Colour cells by", choices = ch,
                    selected = cd_keep_choice(isolate(input$colour), ch)),
        conditionalPanel(sprintf("input['%s'] == 'Feature'", ns("colour")),
                         selectizeInput(ns("feature"), "Feature", choices = NULL)))
    })
    # Server-side: a run carries hundreds of morphology features.
    observe({
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt)) return()
      f <- cd_spatial_features(cd)
      if (!nrow(f)) return()
      ch <- stats::setNames(f$Feature, paste0(f$Label, "  [", f$Assay, "]"))
      updateSelectizeInput(session, "feature", choices = ch, server = TRUE,
                           selected = isolate(input$feature) %||% ch[[1L]])
    })

    # What the neighbourhood test labels cells by: the clusters, or the
    # cell states applied on Cell state annotation.
    output$label_pick <- renderUI({
      ch <- c("Cluster" = "Cluster")
      if (isTRUE(.cd_has_states(shared$cd))) ch <- c(ch, "Cell state (annotated)" = "cellstate")
      selectInput(ns("nb_by"), "Label cells by", choices = ch,
                  selected = isolate(input$nb_by) %|% "Cluster")
    })
    nb_by <- reactive({
      b <- input$nb_by %|% "Cluster"
      if (identical(b, "cellstate") && !isTRUE(.cd_has_states(shared$cd))) "Cluster" else b
    })

    output$tile_pick <- renderUI({
      d <- sp_full(); if (is.null(d)) return(NULL)
      n <- sort(table(d$Tile), decreasing = TRUE)
      selectInput(ns("tile"), "Field to show at full size",
                  choices = names(n), selected = names(n)[[1L]])
    })

    output$run_note <- renderUI({
      r <- res()
      if (is.null(r)) return(div(class = "cd-note", NEED_RUN))
      m <- r$nbhd$meta
      div(class = "cd-note",
          cd_wrap(sprintf(paste("%d %s over %s cells in %d fields;",
                                "%d permutations. Median nearest neighbour",
                                "%.0f um."),
                          m$clusters, if (identical(r$by, "cellstate")) "cell states" else "clusters",
                          format(m$cells, big.mark = ","),
                          m$tiles, m$nperm, m$nn_median), 44))
    })

    # ---- run --------------------------------------------------------
    observeEvent(input$go, {
      d <- sp_dens()
      if (is.null(d)) { cd_notify("No coordinates to test.", "warning"); return() }
      by <- nb_by()
      # Labelled by cell state: the test's labels are the annotated names
      # (d$Row is each cell's row in the run's table).
      if (identical(by, "cellstate"))
        d$Cluster <- as.character(shared$cd$dt$cellstate[d$Row])
      out <- withProgress(message = cd_progress_msg("spatial", "Spatial tests"), value = 0.05, {
        with_runlog(shared, tryCatch({
          incProgress(0.1, detail = "neighbourhood enrichment")
          runlog_note(shared, sprintf("spatial: labels=%s, k=%d, nperm=%d, min=%d",
                                      if (identical(by, "cellstate")) "cell states" else "clusters",
                                      kk(), nperm(), mincl()), level = "SPAT")
          ne <- cd_nbhd_enrichment(d, k = kk(), nperm = nperm(),
                                   min_cells = mincl(), seed = 1L)
          incProgress(0.5, detail = "Ripley's L")
          rp <- cd_ripley_pooled(d)
          list(nbhd = ne, ripley = rp, by = by)
        }, error = function(e) e))
      })
      if (inherits(out, "error")) {
        mark_failed(session, conditionMessage(out))
        runlog_note(shared, paste("spatial failed:", conditionMessage(out)),
                    level = "FAIL")
        cd_notify(paste("Spatial test failed:", conditionMessage(out)), "error")
        return()
      }
      res(out)
      nsig <- sum(out$nbhd$table$FDR <= alpha(), na.rm = TRUE)
      # Mark the stage on the run. Without this the page could complete
      # and still report as "pending" everywhere the run's own record is
      # read -- the home page's progress list, the session page, the
      # report's methods section, and the export inventory, which decides
      # readiness from the stage rather than by building every figure.
      shared$cd <- stage_mark(
        shared$cd, "spatial",
        detail = paste0(sprintf(paste("%sk = %d, %d permutation(s), min %d cells per",
                                      "cluster; %d of %d cluster pairs at FDR <= %s"),
                                if (identical(by, "cellstate")) "labelled by cell state; " else "",
                                kk(), nperm(), mincl(), nsig, nrow(out$nbhd$table),
                                format(alpha())), ac_detail()))
      runlog_note(shared, sprintf("spatial: %d of %d cluster pairs at FDR <= %s",
                                  nsig, nrow(out$nbhd$table), format(alpha())),
                  level = "SPAT")
      cd_notify(sprintf("%d of %d cluster pairs enriched or avoided at FDR <= %s",
                        nsig, nrow(out$nbhd$table), format(alpha())), "message")
    })

    # ---- shared plot pieces -----------------------------------------
    # One colour rule for the map and the single field, so a cluster is
    # the same colour in both.
    add_colour <- function(p, d, v) {
      # cd_scale_c() and cd_scale_colour() both take the PALETTE name as
      # their second argument, so a legend title has to go through
      # labs(), not name=, or it is read as a palette.
      if (identical(v, "Density"))
        p + cd_scale_c("magma", transform = "sqrt", na.value = "grey85") +
          ggplot2::labs(colour = "Cells/mm2")
      else if (identical(v, "Feature")) {
        # Clipped at the 1st and 99th percentiles: one bright cell would
        # otherwise take the whole ramp, and every other cell reads as low.
        q <- stats::quantile(d$Feature, c(0.01, 0.99), na.rm = TRUE, names = FALSE)
        if (!all(is.finite(q)) || q[1] >= q[2]) q <- range(d$Feature, na.rm = TRUE)
        p + cd_scale_c("viridis", limits = q, oob = scales::squish,
                       na.value = "grey85") +
          ggplot2::labs(colour = cd_wrap(feature_label(), 18))
      } else
        p + cd_scale_colour(nlevels(d[[v]]), na.value = "grey85",
                            levels = levels(d[[v]]), cd = shared$cd,
                            clusters = identical(v, "Cluster"),
                            guide = ggplot2::guide_legend(
                              override.aes = list(size = 2.5))) +
          ggplot2::labs(colour = switch(v, Group = "Treatment group",
                                        cellstate = "Cell state", v))
    }
    # The two colourings the spatial frame does not carry itself: a
    # measured feature (normalised target or morphology column) and the
    # annotation's cell state. Attached by row, on the frame being drawn.
    attach_colour <- function(d, v) {
      if (identical(v, "Feature")) {
        f <- input$feature
        if (is.null(f) || !nzchar(f)) return(d)
        d$Feature <- as.numeric(cd_feature_values(shared$cd, d$Row, f)[, 1L])
      } else if (identical(v, "cellstate")) {
        d$cellstate <- as.character(shared$cd$dt$cellstate[d$Row])
      }
      d
    }
    feature_label <- function() {
      f <- input$feature %||% ""
      fs <- cd_spatial_features(shared$cd)
      j <- match(f, fs$Feature)
      if (is.na(j)) f else sprintf("%s [%s]", fs$Label[j], fs$Assay[j])
    }
    prep <- function(d, v) {
      if (identical(v, "Cluster")) {
        # Fragments under the cell floor pooled as grey "other", and the
        # run's cluster colours (cd_cluster_display): the same clusters,
        # in the same colours, as the clustering page.
        d[[v]] <- cd_cluster_display(d[[v]], shared$cd)
      } else if (!v %in% c("Density", "Feature")) {
        f <- cd_lump_levels(as.character(d[[v]]))
        # cd_lump_levels() orders what it keeps by size; put those back
        # into the natural order the rest of the app labels clusters in,
        # with the pooled level last so it reads as a remainder.
        keep <- setdiff(levels(f), "other")
        d[[v]] <- factor(as.character(f),
                         levels = c(sort_clusters(keep),
                                    if ("other" %in% levels(f)) "other"))
      }
      d
    }

    # Only the well-level variables can be split here: the map is drawn
    # in stitched flowcell coordinates, and a condition reaches a cell
    # through its well.
    output$split_ui <- renderUI({
      selectInput(session$ns("split"), "Split by",
                  choices = cd_split_choices(shared$cd, well_only = TRUE),
                  selected = "none")
    })
    split_by <- reactive(input$split %|% "none")

    # ---- panels -----------------------------------------------------
    build_map <- function() {
      d <- sp_disp()
      if (is.null(d)) return(cd_placeholder(NO_COORDS))
      v <- colv()
      d <- attach_colour(d, v)
      if (!v %in% names(d)) return(cd_placeholder(
        if (identical(v, "Feature")) "Pick a feature to colour by." else NEED_RUN))
      g <- cd_global_coords(d)
      g <- prep(g, v)
      thin <- attr(d, "thinned")
      # Split before the plot, and keep coord_fixed with shared scales:
      # each panel then holds its own condition's wells at the same
      # micron scale and in the same place on the flowcell, so panel
      # geometry stays comparable and an empty region is a real absence.
      stitched <- attr(g, "stitched")
      sp <- cd_split_apply(cd_attach_split(shared$cd, g, split_by()),
                           split_by())
      g <- sp$d
      attr(g, "stitched") <- stitched
      p <- ggplot2::ggplot(g, ggplot2::aes(.data$gX, .data$gY,
                                           colour = .data[[v]])) +
        cd_geom_point(nrow(g), size = 0.22, alpha = 0.7) +
        # A margin, and more of it at the top: each well's label sits above
        # its field, and with no margin the top fields' labels were cut off.
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.02)) +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.07))) +
        ggplot2::coord_fixed() +
        ggplot2::labs(x = NULL, y = NULL,
                      title = if (isTRUE(attr(g, "stitched")))
                        "Fields placed by flowcell address"
                      else "Fields placed side by side (addresses unavailable)",
                      caption = cd_wrap(paste0(
                        "Display stitch: each field is offset by its lane, row ",
                        "and column using a pitch estimated from the observed ",
                        "extent, because the stage step is not recorded. ",
                        "Distances across a seam are not measurements, and no ",
                        "statistic on this page uses them. ",
                        if (!is.null(thin))
                          sprintf("%s of %s cells drawn. ",
                                  format(nrow(g), big.mark = ","),
                                  format(thin, big.mark = ",")) else "",
                        if (identical(v, "Cluster")) {
                          # Two greys: cells QC removed were never clustered
                          # (light, na.value), and "other" pools the clusters
                          # under the cell floor (darker, in the legend).
                          sz <- table(as.character(shared$cd$emb$clusters))
                          sm <- sz[sz < CLUSTER_MIN_CELLS]
                          paste0("Light grey cells were not clustered (removed by QC). ",
                                 if (length(sm)) sprintf(paste(
                                   "'other' pools the %d cluster(s) under the %d-cell",
                                   "floor (%s cells). "), length(sm), CLUSTER_MIN_CELLS,
                                   format(sum(sm), big.mark = ",")) else "")
                        } else "",
                        sp$note), 110)) +
        cd_theme() +
        ggplot2::theme(axis.text = ggplot2::element_blank(),
                       axis.ticks = ggplot2::element_blank(),
                       panel.grid = ggplot2::element_blank())
      p <- add_colour(p, g, v)
      if (isTRUE(input$labels) && isTRUE(attr(g, "stitched"))) {
        # Per panel when split: a well belongs to one condition, so its
        # label belongs in that condition's panel only.
        keys <- if (sp$n > 1L) list(g$.panel, g$Well) else list(g$Well)
        parts <- split(seq_len(nrow(g)), keys, drop = TRUE)
        lab <- do.call(rbind, lapply(parts, function(i) data.frame(
          Well = as.character(g$Well[i[1]]), gX = mean(g$gX[i]),
          gY = max(g$gY[i]),
          .panel = if (sp$n > 1L) as.character(g$.panel[i[1]]) else
            NA_character_,
          stringsAsFactors = FALSE)))
        if (sp$n > 1L && nrow(lab))
          lab$.panel <- factor(lab$.panel, levels = levels(g$.panel))
        p <- p + ggplot2::geom_text(
          data = lab, ggplot2::aes(.data$gX, .data$gY, label = .data$Well),
          inherit.aes = FALSE, size = if (sp$n > 1L) 2.1 else 2.6,
          vjust = -0.3, colour = "grey25")
      }
      cd_facet(p, sp$n)
    }

    build_tile <- function() {
      d <- sp_dens()
      if (is.null(d)) return(cd_placeholder(NO_COORDS))
      t <- input$tile %|% d$Tile[[1L]]
      s <- d[d$Tile == t, , drop = FALSE]
      if (!nrow(s)) return(cd_placeholder(cd_wrap("That field is empty.", 60)))
      v <- colv(); s <- attach_colour(s, v)
      if (!v %in% names(s)) v <- "Well"
      s <- prep(s, v)
      nn <- if (nrow(s) > 2 && requireNamespace("RANN", quietly = TRUE))
        stats::median(RANN::nn2(cbind(s$X, s$Y), k = 2L)$nn.dists[, 2]) else NA_real_
      p <- ggplot2::ggplot(s, ggplot2::aes(.data$X, .data$Y,
                                           colour = .data[[v]])) +
        cd_geom_point(nrow(s), size = 1.5, alpha = 0.85) +
        ggplot2::coord_fixed() +
        ggplot2::labs(
          x = "x (um)", y = "y (um)",
          title = sprintf("%s -- well %s, %s", t, s$Well[1], s$Group[1]),
          caption = cd_wrap(sprintf(paste(
            "%d cells in this field, median nearest neighbour %.0f um.",
            "This is the frame every statistic on the page is computed",
            "in: coordinates are local to the field, so neighbours are",
            "only defined here. Density is edge-corrected with a %.0f um",
            "kernel."), nrow(s), nn, sigma()), 110)) +
        cd_theme()
      add_colour(p, s, v)
    }

    build_density <- function() {
      d <- sp_dens()
      if (is.null(d)) return(cd_placeholder(NO_COORDS))
      if (!"Density" %in% names(d) || all(is.na(d$Density)))
        return(cd_placeholder(cd_wrap(paste(
          "Local density could not be estimated: no field holds enough",
          "cells for a kernel estimate."), 60)))
      s <- d[!is.na(d$Cluster) & !is.na(d$Density), , drop = FALSE]
      if (!nrow(s))
        return(cd_placeholder(cd_wrap(paste(
          "No clustered cell carries a density estimate. Cluster the",
          "cells on the Clustering page first."), 60)))
      # A violin needs a distribution. Clusters under the app's
      # describe-it floor are left out rather than drawn as one-cell
      # spikes -- with an unreadable axis and a caption longer than the
      # panel -- and the caption says how many went and why.
      med <- stats::median(s$Density, na.rm = TRUE)
      n_all <- table(factor(as.character(s$Cluster)))
      keep  <- names(n_all)[n_all >= CLUSTER_MIN_CELLS]
      gone  <- setdiff(names(n_all), keep)
      s <- s[as.character(s$Cluster) %in% keep, , drop = FALSE]
      if (!nrow(s))
        return(cd_placeholder(cd_wrap(sprintf(paste(
          "No cluster holds the %d cells needed to describe a density",
          "distribution; the largest holds %d. Lower the clustering",
          "resolution on the Clustering page."),
          CLUSTER_MIN_CELLS, max(n_all)), 60)))
      s$Cluster <- factor(as.character(s$Cluster),
                          levels = sort_clusters(keep))
      n <- table(s$Cluster)
      # Split into one panel per condition, on a shared y axis: whether
      # a cluster's neighbourhoods get more crowded over the time course
      # is the question, and it needs the axis held still.
      spl <- cd_split_apply(cd_attach_split(shared$cd, s, split_by()),
                            split_by())
      s <- spl$d
      p_dens <- ggplot2::ggplot(s, ggplot2::aes(.data$Cluster, .data$Density,
                                                fill = .data$Cluster)) +
        ggplot2::geom_hline(yintercept = med, linetype = "dashed",
                            colour = "grey45", linewidth = 0.4) +
        cd_geom_violin(scale = "width", linewidth = 0.25,
                             colour = "grey30", alpha = 0.85) +
        ggplot2::geom_boxplot(width = 0.14, outlier.shape = NA,
                              linewidth = 0.3, fill = "white", alpha = 0.9) +
        cd_scale_fill(nlevels(s$Cluster), levels = levels(s$Cluster), cd = shared$cd,
                      clusters = TRUE, guide = "none") +
        ggplot2::scale_y_continuous(transform = "sqrt") +
        ggplot2::labs(
          x = NULL, y = "Local density (cells/mm2)",
          title = "How crowded a cell's own neighbourhood is",
          caption = cd_wrap(sprintf(paste(
            "Kernel density at each cell's position within its own field,",
            "edge-corrected, %.0f um bandwidth, square-root axis. The",
            "dashed line is the median over all cells (%.0f cells/mm2).",
            "A cluster sitting above it occupies crowded neighbourhoods;",
            "this is a property of where those cells are, not of how many",
            "of them there are.%s Cluster sizes: %s."),
            sigma(), med,
            if (!length(gone)) "" else sprintf(paste(
              " %d cluster(s) holding %s cells are under the %d-cell",
              "floor and are not shown."),
              length(gone), cd_n(sum(n_all[gone])), CLUSTER_MIN_CELLS),
            paste(sprintf("%s n=%s", names(n), format(as.integer(n))),
                  collapse = ", ")), 110),
          subtitle = if (nzchar(spl$note)) cd_wrap(spl$note, 110) else NULL) +
        cd_theme()
      cd_facet(p_dens, spl$n)
    }

    build_nbhd <- function() {
      r <- res()
      if (is.null(r)) return(cd_placeholder(NEED_RUN))
      tb <- r$nbhd$table; m <- r$nbhd$meta
      lv <- sort_clusters(r$nbhd$levels)
      tb$A <- factor(tb$ClusterA, levels = lv)
      tb$B <- factor(tb$ClusterB, levels = rev(lv))
      # the table holds each unordered pair once; mirror for the heatmap
      mir <- tb; mir$A <- factor(tb$ClusterB, levels = lv)
      mir$B <- factor(tb$ClusterA, levels = rev(lv))
      hm <- rbind(tb, mir[mir$ClusterA != mir$ClusterB, , drop = FALSE])
      hm$star <- ifelse(hm$FDR <= alpha(), "*", "")
      lim <- max(abs(hm$Z), na.rm = TRUE)
      ggplot2::ggplot(hm, ggplot2::aes(.data$A, .data$B, fill = .data$Z)) +
        ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
        ggplot2::geom_text(ggplot2::aes(label = .data$star), size = 4,
                           vjust = 0.75, colour = "grey10") +
        ggplot2::scale_fill_gradient2(
          low = COL_SIG_DOWN, mid = "grey93", high = COL_SIG_UP,
          midpoint = 0, limits = c(-lim, lim)) +
        ggplot2::coord_fixed() +
        ggplot2::labs(
          x = NULL, y = NULL, fill = "Contacts vs\nrandom (z)",
          title = "Which cluster pairs touch more often than chance",
          caption = cd_wrap(sprintf(paste(
            "Contacts among each cell's %d nearest neighbours within its",
            "own field, compared with %d shuffles of the cluster labels",
            "inside each field. Red: the pair touches more often than",
            "labelling at random gives; blue: less often. The cells never",
            "move, so crowding and field shape are held fixed and only the",
            "label-to-place association is broken. * marks FDR <= %s.",
            "%d clusters passed the %d-cell floor; %d were dropped.%s"),
            m$k, m$nperm, format(alpha()), m$clusters, m$min_cells,
            m$dropped,
            # With tens of thousands of cells the contact counts are
            # large enough that almost any departure from random
            # labelling clears the threshold, and a panel of uniform
            # asterisks says nothing. Say so, and point the reader at
            # the effect size, which is the part that still varies.
            if (nrow(tb) && mean(tb$FDR <= alpha(), na.rm = TRUE) > 0.8)
              sprintf(paste(" With %s labelled cells almost every pair",
                            "clears the threshold, so read the colour",
                            "(how far from random) rather than the star."),
                      cd_n(m$cells)) else ""), 110)) +
        cd_theme() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45,
                                                           hjust = 1))
    }

    build_ripley <- function() {
      r <- res()
      if (is.null(r)) return(cd_placeholder(NEED_RUN))
      cv <- r$ripley$curve; m <- r$ripley$meta
      ggplot2::ggplot(cv, ggplot2::aes(.data$r, .data$L)) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                            colour = "grey40", linewidth = 0.4) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$L - .data$SE,
                                          ymax = .data$L + .data$SE),
                             fill = COL_SIG_UP, alpha = 0.18) +
        ggplot2::geom_line(linewidth = 0.7, colour = COL_SIG_UP) +
        ggplot2::labs(
          x = sprintf("Radius r (%s)", m$unit), y = "L(r) - r",
          title = "Are cells clustered, or spread, at each distance",
          caption = cd_wrap(sprintf(paste(
            "Ripley's K per field, isotropic edge correction, %s over %d",
            "fields and shown on the L scale so complete spatial",
            "randomness is the flat line at zero. Above zero: more cells",
            "within r than random placement gives, at that distance.",
            "Band is one standard error between fields. The radius stops",
            "at %.0f %s, well short of the field, because the edge",
            "correction degrades near the window and would show up as",
            "signal."),
            m$pooling, m$tiles, m$rmax, m$unit), 110)) +
        cd_theme()
    }

    # ---- autocorrelation ----------------------------------------------
    observeEvent(input$go_ac, {
      cd <- shared$cd
      if (is.null(cd) || !isTRUE(cd_has_spatial(cd))) {
        cd_notify("This run carries no usable cell coordinates.", "warning"); return()
      }
      out <- withProgress(message = cd_progress_msg("spatial", "Moran's I and Geary's C"), value = 0.02, {
        with_runlog(shared, tryCatch(
          cd_spatial_autocorr(cd, k = kk(), alpha = alpha(),
                              progress = function(f, w)
                                setProgress(value = max(0.02, min(0.98, f)), detail = w)),
          error = function(e) e))
      })
      if (inherits(out, "error")) {
        cd_notify(paste("Autocorrelation failed:", conditionMessage(out)), "error"); return()
      }
      acr(out)
      prior <- stage_status(shared$cd, "spatial")
      base <- if (isTRUE(stage_ran(shared$cd, "spatial")) && !is.null(prior$detail))
        sub("; Moran's I over.*$", "", prior$detail) else "autocorrelation only"
      shared$cd <- stage_mark(shared$cd, "spatial", detail = paste0(base, ac_detail()))
      nsig <- sum(out$summary$FDR < out$meta$alpha, na.rm = TRUE)
      runlog_note(shared, sprintf("spatial autocorrelation: %d of %d feature(s) structured, k = %d, median NN %.0f um",
                                  nsig, out$meta$n_features, out$meta$k, out$meta$median_nn),
                  level = "SPAT")
      cd_notify(sprintf("%d of %d features spatially structured at FDR <= %s.",
                        nsig, out$meta$n_features, format(out$meta$alpha)), "message")
    })

    output$ac_note <- renderUI({
      a <- acr()
      if (is.null(a)) return(div(class = "cd-note", "Not run yet."))
      div(class = "cd-note", cd_wrap(sprintf(paste(
        "%d feature(s) over %s cells in %d well(s); k = %d, median nearest",
        "neighbour %.0f um. %d structured at FDR <= %s."),
        a$meta$n_features, cd_n(a$meta$cells), a$meta$n_wells, a$meta$k,
        a$meta$median_nn, sum(a$summary$FDR < a$meta$alpha, na.rm = TRUE),
        format(a$meta$alpha)), 60))
    })

    output$fp_pick <- renderUI({
      if (!identical(input$fp_set, "pick")) return(NULL)
      selectizeInput(ns("fp_feats"), "Up to 16 features", choices = NULL, multiple = TRUE,
                     options = list(maxItems = 16))
    })
    observeEvent(input$fp_set, {
      if (!identical(input$fp_set, "pick")) return()
      f <- cd_spatial_features(shared$cd)
      updateSelectizeInput(session, "fp_feats", server = TRUE,
                           choices = stats::setNames(f$Feature, paste0(f$Label, "  [", f$Assay, "]")))
    })
    output$fp_well <- renderUI({
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$wells)) return(NULL)
      w <- as.data.frame(cd$wells)
      selectInput(ns("fp_wellsel"), "Well",
                  choices = stats::setNames(w$Well, sprintf("%s  (%s)", w$Well, w$WellLabel)))
    })
    panel_features <- reactive({
      cd <- shared$cd
      switch(input$fp_set %||% "stains",
             top = { a <- acr(); if (is.null(a)) character(0) else
               cd_autocorr_top(a, 16L)$Feature },
             stains = { f <- cd_spatial_features(cd)
                        f$Feature[f$Assay == "cellpaint"] },
             pick = input$fp_feats %||% character(0))
    })
    build_fpanel <- function() {
      cd <- shared$cd
      if (is.null(cd) || !isTRUE(cd_has_spatial(cd))) return(cd_placeholder(NO_COORDS))
      f <- panel_features()
      if (!length(f)) return(cd_placeholder(cd_wrap(switch(input$fp_set %||% "stains",
        top = "Run the autocorrelation first, or pick features.",
        stains = "This run has no Cell Painting stain channels; pick features instead.",
        "Pick up to 16 features."), 50)))
      cd_field_feature_panel(cd, f, well = input$fp_wellsel)
    }
    build_acplot <- function() {
      a <- acr()
      if (is.null(a)) return(cd_placeholder(cd_wrap(
        "Press Run autocorrelation to measure Moran's I for every feature.", 44)))
      cd_autocorr_plot(a, cd = shared$cd, labels = isTRUE(input$labels %|% TRUE))
    }

    # ---- registration -----------------------------------------------
    # ---- "What this shows", above each figure ---------------------------
    # Every figure on this page is drawn from per-cell measurements at the
    # cells' measured positions. None is a microscope image, and each says
    # so, with what its colour or panels are.
    colour_words <- function() {
      v <- colv()
      switch(v, Cluster = "the cell's cluster", Group = "its well's treatment group",
             Well = "its well", Density = "how crowded its neighbourhood is",
             cellstate = "its annotated cell state",
             Feature = { f <- input$feature %||% ""
                         if (nzchar(f)) paste0("its measured value of ", cd_feature_describe(f, shared$cd)$Words)
                         else "a measured feature (choose one)" },
             v)
    }
    NOT_IMAGES <- "These are measured cell positions, not microscope images; the images are on the Spatial Images tab."
    about_map <- function() sprintf(paste(
      "Every cell of the run as a dot at its measured position, each imaging field placed by",
      "its flowcell address for display. Colour: %s. %s"), colour_words(), NOT_IMAGES)
    about_tile <- function() {
      d <- sp_dens(); if (is.null(d)) return(NULL)
      t <- input$tile %|% d$Tile[[1L]]; s <- d[d$Tile == t, , drop = FALSE]
      sprintf(paste("One imaging field (%s, well %s, %s) exactly as measured: %s cells at their",
                    "x, y positions in microns. Colour: %s. Every statistic on this page is",
                    "computed within single fields like this one. %s"),
              t, s$Well[1] %||% "?", s$Group[1] %||% "?", cd_n(nrow(s)), colour_words(), NOT_IMAGES)
    }
    about_density <- function() sprintf(paste(
      "How many cells surround each cell (cells per mm2, a %.0f um kernel, within its own",
      "field), one violin per cluster. A cluster above the dashed median sits in crowded",
      "places; this describes where its cells are, not how many there are."), sigma())
    about_nbhd <- function() paste(
      "For every pair of clusters, whether their cells are each other's nearest neighbours",
      "more often (red) or less often (blue) than if the same cluster labels were shuffled",
      "among the same positions in each field. Needs Run spatial tests.")
    about_ripley <- function() paste(
      "Whether cells are packed together (above zero) or spread evenly (below zero) at each",
      "distance, from Ripley's K pooled over all fields. Needs Run spatial tests.")
    about_ac <- function() {
      a <- acr()
      if (is.null(a)) return(paste(
        "Which measured features are similar between neighbouring cells (Moran's I), for every",
        "protein, phospho, stain and morphology feature. Press Run autocorrelation."))
      s <- cd_autocorr_top(a, 24L)
      sprintf(paste("The %d features whose values are most alike between neighbouring cells",
                    "(Moran's I), one dot per well. %s. Labels give the stain or target, the",
                    "measure, and the type in brackets."),
              nrow(s), cd_feature_mix(s$Feature, shared$cd))
    }
    about_fpanel <- function() {
      cd <- shared$cd; f <- utils::head(unique(panel_features()), 16L)
      if (is.null(cd) || !length(f)) return(NULL)
      d <- cd_feature_describe(f, cd)
      w <- input$fp_wellsel %||% NULL
      cond <- if (is.null(w)) NULL else
        as.character(as.data.frame(cd$wells)$WellLabel[match(w, cd$wells$Well)])
      tagList(
        sprintf(paste("Each panel is one measured feature, drawn as every cell of one imaging",
                      "field (%s, its most populated field) at the cell's position, coloured by",
                      "the cell's value. %s."),
                if (is.null(w)) "the largest well" else sprintf("well %s, %s", w, cond),
                cd_feature_mix(f, cd)),
        tags$ul(lapply(seq_len(nrow(d)), function(j) tags$li(
          tags$span(class = "cd-tag", d$Tag[j]),
          sprintf("Panel %d: %s%s", j, sub("^([a-z])", "\\U\\1", sub(paste0("^", d$Type[j], " - "), "", d$Words[j]), perl = TRUE),
                  if (!is.na(d$Family[j])) sprintf(" (family: %s)", d$Family[j]) else "")))),
        NOT_IMAGES)
    }

    plotBoxServer("map", build_map, registry, "spatial_map", about = about_map)
    plotBoxServer("tile", build_tile, registry, "spatial_field", about = about_tile)
    plotBoxServer("density", build_density, registry, "spatial_density", about = about_density)
    plotBoxServer("nbhd", build_nbhd, registry, "spatial_enrichment", about = about_nbhd)
    plotBoxServer("ripley", build_ripley, registry, "spatial_ripley_L", about = about_ripley)
    plotBoxServer("acplot", build_acplot, registry, "spatial_autocorrelation", about = about_ac)
    # Sized to its rows at the width it is drawn, so a 6-panel grid is not
    # floated in a 16-panel box.
    fpanel_height <- function() cd_field_panel_height(
      length(utils::head(unique(panel_features()), 16L)),
      session$clientData[[paste0("output_", ns("fpanel-plot"), "_width")]])
    plotBoxServer("fpanel", build_fpanel, registry, "spatial_features_one_field",
                  height_fun = fpanel_height, about = about_fpanel)

    tableBoxServer("actab", function() {
      a <- acr(); if (is.null(a)) return(NULL)
      a$summary
    }, registry, "spatial_autocorrelation_summary")
    tableBoxServer("acwell", function() {
      a <- acr(); if (is.null(a)) return(NULL)
      a$table
    }, registry, "spatial_autocorrelation")

    tableBoxServer("enrtab", function() {
      r <- res(); if (is.null(r)) return(NULL)
      r$nbhd$table
    }, registry, "spatial_enrichment")

    tableBoxServer("tiletab", function() {
      d <- sp_dens(); if (is.null(d)) return(NULL)
      cd_spatial_tiles(d)
    }, registry, "spatial_fields")

    tableBoxServer("rtab", function() {
      r <- res(); if (is.null(r)) return(NULL)
      cv <- r$ripley$curve
      data.frame(r = round(cv$r, 1), L_minus_r = round(cv$L, 2),
                 SE = round(cv$SE, 2))
    }, registry, "spatial_ripley")

    invisible(list(result = res, autocorr = acr))
  })
}
