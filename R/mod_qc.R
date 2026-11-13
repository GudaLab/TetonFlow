# =====================================================================
# TetonFlow :: R/mod_qc.R  --  QC and filtering
#
# The tab that decides which cells the rest of the app sees. Three
# questions, in the order a cytoprofiling run raises them:
#
#   1. are the cells real?      segmentation area, nucleus, counts
#   2. are the wells usable?    per-well yield, assignment rate
#   3. is the flowcell even?    the same metrics laid out by tile
#
# Everything is computed once per run into one QC matrix (qcm) and every
# panel reads from that -- a 400,000-cell run cannot afford a rowSums
# over the panel on each reactive tick.
#
# Committing the filter writes cd$keep; from then on cd_cells() returns
# the retained cells and every downstream tab inherits the decision.
# =====================================================================

QC_METRICS <- c(
  "Cell area"                    = "area",
  "Nuclear area"                 = "nuc",
  "Assigned counts per cell"     = "assigned",
  "Assigned fraction of counts"  = "frac",
  "Counts by target class"       = "byclass")

QC_TILE_METRICS <- c(
  "Cells per tile"             = "cells",
  "Median assigned counts"     = "assigned",
  "Guide assignment rate"      = "rate",
  "Median cell area"           = "area")


qcUI <- function(id) {
  ns <- NS(id)
  tagList(

    # ---- 1. filters -------------------------------------------------
    fluidRow(
      box(width = 5, status = "primary", solidHeader = TRUE,
          title = "Cell filters",
          div(class = "cd-small cd-dim", style = "margin-bottom:8px;",
              HTML(paste0("Defaults follow the vendor's own cell-calling ",
                          "thresholds. Nothing is removed until you press ",
                          "<strong>Apply</strong>; the cascade beside this ",
                          "updates as you move a control so you can see the ",
                          "cost of a threshold before paying it."))),
          fluidRow(
            column(6, numericInput(ns("min_area"), "Min cell area (um2)",
                                   value = 100, min = 0, step = 10)),
            column(6, numericInput(ns("max_area"), "Max cell area (um2)",
                                   value = NA, min = 0, step = 100))),
          fluidRow(
            column(6, numericInput(ns("min_nuc"), "Min nuclear area (um2)",
                                   value = 20, min = 0, step = 5)),
            column(6, numericInput(ns("min_assigned"), "Min assigned counts",
                                   value = 10, min = 0, step = 5))),
          fluidRow(
            column(6, numericInput(ns("min_conf"), "Min guide confidence",
                                   value = 0, min = 0, max = 1, step = 0.05)),
            column(6, numericInput(ns("min_frac"), "Min assigned fraction",
                                   value = 0, min = 0, max = 1, step = 0.05))),
          checkboxInput(ns("require_nuc"), "Require a segmented nucleus", TRUE),
          checkboxInput(ns("drop_flagged"),
                        sprintf("Drop wells under %s cells",
                                cd_n(MIN_CELLS_PER_WELL)), FALSE),
          fluidRow(
            column(6, cd_run_button(ns("apply"), "Apply to the run")),
            column(6, actionButton(ns("reset"), "Vendor defaults",
                                   icon = icon("rotate-left", verify_fa = FALSE),
                                   class = "btn-default btn-block"))),
          br(),
          pageStatusUI(ns, c("apply", "reset")),
          uiOutput(ns("commit_note"))
      ),
      tableBoxUI(ns("cascade"), "Filter cascade (live preview)", width = 7,
                 status = "info")
    ),

    # ---- 2. cell-level distributions --------------------------------
    fluidRow(
      box(width = 3, status = "info", solidHeader = TRUE,
          title = "Per-cell view",
          selectInput(ns("metric"), "Metric", choices = QC_METRICS,
                      selected = "area"),
          selectInput(ns("cellby"), "Split by",
                      choices = c("Well" = "Well", "Condition" = "WellLabel"),
                      selected = "Well"),
          checkboxInput(ns("logy"), "Log scale", TRUE),
          checkboxInput(ns("showthr"), "Draw the current thresholds", TRUE),
          div(class = "cd-small cd-dim",
              HTML(paste0("Assigned fraction is panel counts over panel plus ",
                          "ambient counts -- a cell low on this is mostly ",
                          "background, whatever its total.")))),
      plotBoxUI(ns("cells"), "Per-cell distributions", height = "560px",
                width = 9)
    ),

    # ---- 3. per-well yield ------------------------------------------
    fluidRow(
      plotBoxUI(ns("wells"), "Cells per well", width = 7, height = "430px"),
      plotBoxUI(ns("rates"), "Guide assignment rate per well", width = 5,
                height = "430px")
    ),

    # ---- 3b. segmentation and outlier wells --------------------------
    fluidRow(
      plotBoxUI(ns("segqc"), "Segmentation per well", width = 8, height = "560px"),
      box(width = 4, status = "info", solidHeader = TRUE,
          title = "Outlier wells",
          div(class = "cd-small cd-dim",
              HTML(paste0("Each QC metric is put on a robust z scale within the ",
                          "run (median and MAD over wells); a well beyond ",
                          "|z| > ", CD_QC_ROBUST_Z, " on any metric is flagged ",
                          "here and on the per-well panels. Segmentation is ",
                          "summarised as the instrument reported it -- nothing ",
                          "is re-segmented."))),
          br(),
          uiOutput(ns("flagnote")))
    ),
    fluidRow(tableBoxUI(ns("flagtab"), "Outlier wells: robust z per QC metric",
                        width = 12)),
    fluidRow(tableBoxUI(ns("segtab"), "Segmentation QC per well", width = 12)),

    # ---- 4. flowcell geometry ---------------------------------------
    fluidRow(
      box(width = 3, status = "info", solidHeader = TRUE,
          title = "Flowcell view",
          selectInput(ns("tilemetric"), "Colour by",
                      choices = QC_TILE_METRICS, selected = "cells"),
          selectInput(ns("tilefacet"), "Facet by",
                      choices = c("Well" = "Well",
                                  "Lane and surface" = "lane_site",
                                  "Nothing" = "none"), selected = "Well"),
          div(class = "cd-small cd-dim",
              HTML(paste0("Each square is one imaging tile at its row and ",
                          "column on the flowcell surface. A gradient here ",
                          "-- an edge, a corner, a stripe -- is optical or ",
                          "fluidic, not biological, and is worth knowing ",
                          "before any spatial result is interpreted.")))),
      plotBoxUI(ns("tiles"), "Position on the flowcell", height = "600px",
                width = 9)
    ),

    # ---- 5. the table -----------------------------------------------
    fluidRow(tableBoxUI(ns("summary"), "Per-well QC summary", width = 12))
  )
}


qcServer <- function(id, shared, registry, goto) {
  moduleServer(id, function(input, output, session) {

    need_data <- function() {
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt)) return(NULL)
      cd
    }

    # -----------------------------------------------------------------
    # The QC matrix. Computed once per loaded run: the expensive part is
    # the two rowSums over the panel, which must not be repeated every
    # time a slider moves.
    # -----------------------------------------------------------------
    qcm <- eventReactive(shared$cd, {
      cd <- need_data(); req(cd)
      # The matrix is built in R/01d_qc_wells.R, shared with the per-well
      # segmentation summary and the outlier flags.
      cd_qc_matrix(cd)
    }, ignoreNULL = TRUE)

    # -----------------------------------------------------------------
    # Thresholds -> cascade. Debounced: a numericInput fires on every
    # keystroke, and each recompute walks the whole cell table.
    # -----------------------------------------------------------------
    thr <- reactive({
      list(min_area = input$min_area %|% 100,
           max_area = input$max_area %|% NA,
           min_nuclear_area = input$min_nuc %|% 20,
           min_assigned = input$min_assigned %|% 10,
           min_assign_rate = 0,
           require_nucleus = isTRUE(input$require_nuc),
           drop_edge_tiles = FALSE,
           min_confidence = input$min_conf %|% 0)
    })
    thr_d <- debounce(thr, 500)

    # Two conditions the engine's cascade does not cover, applied here so
    # the table shows them as their own steps rather than folding them in.
    extra_keep <- reactive({
      m <- qcm(); req(m)
      keep <- rep(TRUE, nrow(m)); steps <- list()
      mf <- input$min_frac %|% 0
      if (is.finite(mf) && mf > 0) {
        ok <- !is.na(m$frac) & m$frac >= mf
        steps[[length(steps) + 1L]] <- list(
          Step = sprintf("assigned fraction >= %.2f", mf), ok = ok,
          Note = "guards against ambient-dominated cells")
        keep <- keep & ok
      }
      if (isTRUE(input$drop_flagged)) {
        n_by <- table(m$Well)
        bad  <- names(n_by)[n_by < MIN_CELLS_PER_WELL]
        ok   <- !(m$Well %in% bad)
        steps[[length(steps) + 1L]] <- list(
          Step = sprintf("well has >= %s cells", cd_n(MIN_CELLS_PER_WELL)),
          ok = ok,
          Note = if (length(bad)) paste("dropped", paste(bad, collapse = ", "))
                 else "no well was under the floor")
        keep <- keep & ok
      }
      list(keep = keep, steps = steps)
    })

    casc_at <- function(t) {
      cd <- need_data(); req(cd)
      base <- cd_apply_filters(cd, t)
      ex   <- extra_keep()
      tab  <- base$table
      keep <- base$keep
      n    <- length(keep)
      for (s in ex$steps) {
        before <- sum(keep); keep <- keep & s$ok
        tab <- rbind(tab, data.frame(Step = s$Step, Removed = before - sum(keep),
                                     Retained = sum(keep),
                                     Pct = 100 * sum(keep) / max(1L, n),
                                     Note = s$Note, stringsAsFactors = FALSE))
      }
      list(keep = keep, table = tab, n_in = n, n_out = sum(keep))
    }
    # The preview is debounced -- a numericInput fires on every keystroke
    # and each recompute walks the whole cell table. Apply deliberately
    # does NOT go through the debounce: a user who edits a threshold and
    # clicks within the window must get the value they can see, not the
    # one the preview has not caught up to yet.
    casc <- reactive(casc_at(thr_d()))

    casc_df <- reactive({
      x <- casc()
      tab <- x$table
      tab$Pct <- sprintf("%.1f%%", tab$Pct)
      tab$Removed  <- cd_n(tab$Removed)
      tab$Retained <- cd_n(tab$Retained)
      rbind(tab, data.frame(Step = "RETAINED", Removed = "",
                            Retained = cd_n(x$n_out),
                            Pct = sprintf("%.1f%%", 100 * x$n_out / max(1L, x$n_in)),
                            Note = sprintf("of %s cells loaded", cd_n(x$n_in)),
                            stringsAsFactors = FALSE))
    })
    tableBoxServer("cascade", casc_df, registry, "qc_filter_cascade")

    observeEvent(input$reset, {
      d <- cd_filter_defaults()
      updateNumericInput(session, "min_area", value = d$min_area)
      updateNumericInput(session, "max_area", value = d$max_area)
      updateNumericInput(session, "min_nuc", value = d$min_nuclear_area)
      updateNumericInput(session, "min_assigned", value = d$min_assigned)
      updateNumericInput(session, "min_conf", value = d$min_confidence)
      updateNumericInput(session, "min_frac", value = 0)
      updateCheckboxInput(session, "require_nuc", value = d$require_nucleus)
      updateCheckboxInput(session, "drop_flagged", value = FALSE)
      mark_done(session)
    })

    observeEvent(input$apply, {
      cd <- need_data()
      if (is.null(cd)) { mark_failed(session, "no run is loaded"); return() }
      x <- casc_at(thr())
      if (x$n_out < 50) {
        mark_failed(session, sprintf(
          "only %s cells would survive -- loosen a threshold", cd_n(x$n_out)))
        cd_notify(sprintf("Only %s cells pass. Nothing was applied.",
                          cd_n(x$n_out)), "error")
        return()
      }
      cd$keep    <- x$keep
      cd$filters <- list(thresholds = thr(),
                         min_frac = input$min_frac %|% 0,
                         drop_flagged = isTRUE(input$drop_flagged),
                         table = x$table, n_in = x$n_in, n_out = x$n_out,
                         at = Sys.time())
      cd <- stage_mark(cd, "qc")
      shared$cd <- cd
      runlog_note(shared, sprintf(
        "QC applied: %s of %s cells retained (%.1f%%)",
        cd_n(x$n_out), cd_n(x$n_in), 100 * x$n_out / x$n_in), level = "QC")
      mark_done(session)
      cd_notify(sprintf("%s cells retained. Downstream tabs now use this set.",
                        cd_n(x$n_out)), "message")
    })

    output$commit_note <- renderUI({
      cd <- shared$cd
      f <- tryCatch(cd$filters, error = function(e) NULL)
      if (is.null(f))
        return(div(class = "cd-note",
                   HTML(paste0("<strong>No filter is committed yet.</strong> ",
                               "Every tab is currently using all ",
                               cd_n(cd_n_cells(cd, FALSE)), " loaded cells."))))
      div(class = "cd-note cd-good",
          HTML(sprintf(paste0("<strong>Committed %s.</strong> %s of %s cells ",
                              "(%.1f%%) are in use downstream."),
                       format(f$at, "%H:%M:%S"), cd_n(f$n_out), cd_n(f$n_in),
                       100 * f$n_out / f$n_in)))
    })

    # -----------------------------------------------------------------
    # Per-cell distributions
    # -----------------------------------------------------------------
    build_cells <- function(met) {
      cd <- need_data()
      if (is.null(cd)) return(cd_placeholder(cd_wrap(
        "Load a run on the Data Upload tab first."), "Per-cell QC"))
      cd_try_plot({
        m <- qcm()
        by <- input$cellby %|% "Well"
        keep <- casc()$keep

        if (met == "byclass") {
          ccols <- grep("^cls_", names(m), value = TRUE)
          if (!length(ccols)) return(cd_placeholder(cd_wrap(
            "No panel target columns were classified in this run.")))
          d <- data.table::melt(m[, c(by, ccols), with = FALSE],
                                id.vars = by, variable.name = "Class",
                                value.name = "Counts")
          d$Class <- sub("^cls_", "", d$Class)
          p <- ggplot2::ggplot(d, ggplot2::aes(.data[[by]], Counts + 1,
                                               fill = Class)) +
            cd_geom_violin(scale = "width", linewidth = 0.2,
                                 colour = "grey30") +
            ggplot2::facet_wrap(~Class, ncol = 1, scales = "free_y") +
            cd_scale_fill(length(unique(d$Class))) +
            ggplot2::labs(x = NULL, y = "counts per cell + 1") +
            cd_theme() + ggplot2::theme(legend.position = "none")
          if (isTRUE(input$logy)) p <- p + ggplot2::scale_y_log10()
          return(p)
        }

        lab <- c(area = "cell area (um2)", nuc = "nuclear area (um2)",
                 assigned = "assigned counts per cell",
                 frac = "assigned fraction of counts")[met]
        d <- data.table::data.table(g = m[[by]], v = m[[met]], keep = keep)
        d <- d[is.finite(v)]
        if (!nrow(d)) return(cd_placeholder(cd_wrap(paste0(
          "This run has no usable ", lab, " column."))))

        p <- ggplot2::ggplot(d, ggplot2::aes(g, v)) +
          cd_geom_violin(scale = "width", fill = "grey88",
                               colour = "grey40", linewidth = 0.25) +
          ggplot2::stat_summary(fun = median, geom = "point", size = 1.1,
                                colour = COL_SIG_DOWN) +
          ggplot2::labs(x = NULL, y = lab) + cd_theme() +
          ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45,
                                                             hjust = 1))
        if (isTRUE(input$logy) && met != "frac") {
          nz <- sum(d$v <= 0, na.rm = TRUE)
          p <- if (nz > 0)
            # A plain log10 axis drops every zero -- which here is exactly
            # the population this panel exists to show (cells with no
            # nucleus, cells with no assigned counts). Keep them on a
            # pseudo-log axis, which is linear through zero, and say so.
            p + ggplot2::scale_y_continuous(
                  transform = scales::pseudo_log_trans(sigma = 1, base = 10),
                  breaks = c(0, 1, 10, 100, 1000, 1e4, 1e5)) +
                ggplot2::labs(caption = sprintf(paste0(
                  "%s cells sit at zero; axis is pseudo-log (linear through ",
                  "zero) so they stay visible"), cd_n(nz)))
          else p + ggplot2::scale_y_log10()
        }
        if (isTRUE(input$showthr)) {
          t <- thr_d()
          h <- switch(met, area = t$min_area, nuc = t$min_nuclear_area,
                      assigned = t$min_assigned, frac = input$min_frac %|% 0)
          if (!is.null(h) && is.finite(h) && h > 0)
            p <- p + ggplot2::geom_hline(yintercept = h, linetype = 2,
                                         colour = COL_FLAGGED, linewidth = 0.5)
          if (met == "area" && is.finite(t$max_area))
            p <- p + ggplot2::geom_hline(yintercept = t$max_area, linetype = 2,
                                         colour = COL_FLAGGED, linewidth = 0.5)
        }
        p
      }, "The per-cell QC panel")
    }
    cells_plot <- reactive(build_cells(input$metric %|% "area"))
    plotBoxServer("cells", cells_plot, registry, "qc_cell_level")
    register_view_variants(registry, session, "qc_cell_level", build_cells,
                           QC_METRICS)

    # -----------------------------------------------------------------
    # Per-well yield and assignment rate
    # -----------------------------------------------------------------
    wellqc <- reactive({
      cd <- need_data(); req(cd)
      m <- qcm(); keep <- casc()$keep
      d <- m[, .(Cells = .N,
                 Retained = sum(keep[.I]),
                 MedArea = stats::median(area, na.rm = TRUE),
                 MedNuc = stats::median(nuc, na.rm = TRUE),
                 MedAssigned = stats::median(assigned, na.rm = TRUE),
                 MedFrac = stats::median(frac, na.rm = TRUE),
                 Rate = mean(called, na.rm = TRUE),
                 Tiles = data.table::uniqueN(Tile)), by = .(Well, WellLabel)]
      d[, Flagged := Cells < MIN_CELLS_PER_WELL]
      d[order(Well)]
    })

    # Segmentation summary and outlier flags, over every segmented cell
    # (R/01d_qc_wells.R). Independent of the filters on purpose: the
    # filters remove the cells these numbers count.
    segqc <- reactive({ cd <- need_data(); req(cd); cd_seg_qc_by_well(cd, qcm()) })
    wflags <- reactive({ cd <- need_data(); req(cd); cd_qc_well_flags(cd_qc_wells(cd, qcm())) })
    flagged_wells <- function() {
      fl <- tryCatch(wflags(), error = function(e) NULL)
      if (is.null(fl)) character(0) else fl$Well[fl$Flagged]
    }

    wells_plot <- reactive({
      cd <- need_data()
      if (is.null(cd)) return(cd_placeholder(cd_wrap(
        "Load a run on the Data Upload tab first."), "Cells per well"))
      cd_try_plot({
        d <- wellqc()
        d$Well <- factor(d$Well, levels = d$Well)
        p <- ggplot2::ggplot(d, ggplot2::aes(Well, Cells, fill = Flagged)) +
          ggplot2::geom_col(width = 0.75) +
          ggplot2::geom_col(ggplot2::aes(y = Retained), width = 0.75,
                            fill = "grey25", alpha = 0.55) +
          ggplot2::geom_hline(yintercept = MIN_CELLS_PER_WELL, linetype = 2,
                              colour = COL_FLAGGED) +
          ggplot2::scale_fill_manual(values = c("FALSE" = COL_OK,
                                                "TRUE" = COL_FLAGGED),
                                     labels = c("FALSE" = "ok",
                                                "TRUE" = "under floor"),
                                     name = NULL) +
          ggplot2::labs(x = NULL, y = "cells",
                        subtitle = paste0("dark overlay = retained by the ",
                                          "current filter",
                                          if (length(flagged_wells()))
                                            "; 'outlier' = flagged on a QC metric (see Outlier wells)"
                                          else "")) +
          cd_theme() +
          ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45,
                                                             hjust = 1))
        # a one-level legend reading "ok" is noise; the colour only
        # carries meaning once some well is actually under the floor
        if (length(unique(d$Flagged)) < 2) p <- p + ggplot2::guides(fill = "none")
        fw <- flagged_wells()
        if (length(fw))
          p <- p + ggplot2::geom_text(
            data = d[d$Well %in% fw, ], ggplot2::aes(Well, Cells, label = "outlier"),
            inherit.aes = FALSE, vjust = -0.5, size = 2.7, colour = COL_FLAGGED)
        p
      }, "The per-well yield panel")
    })
    plotBoxServer("wells", wells_plot, registry, "qc_cells_per_well")

    rates_plot <- reactive({
      cd <- need_data()
      if (is.null(cd)) return(cd_placeholder(cd_wrap(
        "Load a run on the Data Upload tab first."), "Assignment rate"))
      cd_try_plot({
        d <- wellqc()
        if (all(is.na(d$Rate))) return(cd_placeholder(cd_wrap(paste0(
          "This run carries no guide assignment column, so there is no ",
          "assignment rate to show. Every other QC panel still applies."))))
        d$Well <- factor(d$Well, levels = rev(d$Well))
        ggplot2::ggplot(d, ggplot2::aes(Rate, Well, fill = Flagged)) +
          ggplot2::geom_col(width = 0.75) +
          ggplot2::geom_vline(xintercept = mean(d$Rate, na.rm = TRUE),
                              linetype = 2, colour = "grey35") +
          ggplot2::scale_x_continuous(labels = function(x) cd_pct(x, 0),
                                      limits = c(0, 1)) +
          ggplot2::scale_fill_manual(values = c("FALSE" = COL_OK,
                                                "TRUE" = COL_FLAGGED),
                                     guide = "none") +
          ggplot2::labs(x = "cells with a guide call", y = NULL,
                        subtitle = paste0("dashed line = run mean",
                                          if (length(flagged_wells()))
                                            "; 'outlier' = flagged on a QC metric" else "")) +
          (if (length(flagged_wells()))
             ggplot2::geom_text(data = d[d$Well %in% flagged_wells(), ],
                                ggplot2::aes(Rate, Well, label = "outlier"),
                                inherit.aes = FALSE, hjust = -0.15, size = 2.7,
                                colour = COL_FLAGGED)) +
          cd_theme()
      }, "The assignment-rate panel")
    })
    plotBoxServer("rates", rates_plot, registry, "qc_assignment_rate")

    # -----------------------------------------------------------------
    # Flowcell position
    # -----------------------------------------------------------------
    build_tiles <- function(met) {
      cd <- need_data()
      if (is.null(cd)) return(cd_placeholder(cd_wrap(
        "Load a run on the Data Upload tab first."), "Flowcell position"))
      cd_try_plot({
        m <- qcm()
        if (all(is.na(m$trow)) || all(is.na(m$tcol)))
          return(cd_placeholder(cd_wrap(paste0(
            "Tile names in this run do not follow the LxRxxCxxSx convention, ",
            "so their position on the flowcell cannot be recovered. The ",
            "Spatial tab still works -- it uses the per-cell coordinates."))))
        d <- m[!is.na(trow) & !is.na(tcol),
               .(cells = .N,
                 assigned = stats::median(assigned, na.rm = TRUE),
                 rate = mean(called, na.rm = TRUE),
                 area = stats::median(area, na.rm = TRUE)),
               by = .(Well, lane, site, trow, tcol)]
        d$value <- d[[met]]
        fac <- input$tilefacet %|% "Well"
        d$facet <- switch(fac,
                          Well = d$Well,
                          lane_site = paste0("lane ", d$lane, "  surface ", d$site),
                          none = "flowcell")
        # Tile row/column are flowcell-GLOBAL: one well occupies a single
        # band of the full grid, so faceting on the raw coordinates draws
        # each panel as a sliver in a field of white. Renumber within the
        # panel instead of freeing the scales -- free scales are illegal
        # under coord_equal(), and square tiles are worth keeping.
        if (fac != "none") {
          d[, trow := trow - min(trow) + 1L, by = facet]
          d[, tcol := tcol - min(tcol) + 1L, by = facet]
        }
        labname <- names(QC_TILE_METRICS)[match(met, QC_TILE_METRICS)]

        p <- ggplot2::ggplot(d, ggplot2::aes(tcol, trow, fill = value)) +
          ggplot2::geom_tile(colour = "white", linewidth = 0.15) +
          ggplot2::scale_y_reverse(breaks = scales::breaks_pretty(4)) +
          ggplot2::coord_equal() +
          ggplot2::labs(x = "tile column", fill = labname,
                        y = if (fac == "none") "tile row"
                            else "tile row (within panel)") +
          cd_theme_map()
        p <- p + if (met == "rate")
          ggplot2::scale_fill_viridis_c(labels = function(x) cd_pct(x, 0),
                                        option = "D") else
          cd_scale_c(fill = TRUE)
        if (fac != "none") p <- p + ggplot2::facet_wrap(~facet)
        p
      }, "The flowcell-position panel")
    }
    tiles_plot <- reactive(build_tiles(input$tilemetric %|% "cells"))
    plotBoxServer("tiles", tiles_plot, registry, "qc_flowcell_position")
    register_view_variants(registry, session, "qc_flowcell_position",
                           build_tiles, QC_TILE_METRICS)

    # -----------------------------------------------------------------
    # The table
    # -----------------------------------------------------------------
    summary_df <- reactive({
      d <- as.data.frame(wellqc())
      data.frame(
        Well = d$Well, Condition = d$WellLabel, Tiles = d$Tiles,
        Cells = cd_n(d$Cells), Retained = cd_n(d$Retained),
        `Retained %` = sprintf("%.1f%%", 100 * d$Retained / pmax(1L, d$Cells)),
        `Median area` = round(d$MedArea, 1),
        `Median nuclear area` = round(d$MedNuc, 1),
        `Median assigned` = round(d$MedAssigned, 1),
        `Median assigned fraction` = round(d$MedFrac, 3),
        `Assignment rate` = ifelse(is.na(d$Rate), "-", cd_pct(d$Rate, 1)),
        Flag = ifelse(d$Flagged, "FLAGGED: under the cell floor", "ok"),
        Outlier = { fl <- tryCatch(wflags(), error = function(e) NULL)
                    if (is.null(fl)) "" else fl$Flags[match(d$Well, fl$Well)] },
        check.names = FALSE, stringsAsFactors = FALSE)
    })
    tableBoxServer("summary", summary_df, registry, "qc_summary")

    seg_plot <- reactive({
      cd <- need_data()
      if (is.null(cd)) return(cd_placeholder(cd_wrap(
        "Load a run on the Data Upload tab first."), "Segmentation per well"))
      cd_try_plot(cd_seg_qc_plot(segqc(), wflags(), cd), "The segmentation panel")
    })
    plotBoxServer("segqc", seg_plot, registry, "qc_segmentation_by_well")
    tableBoxServer("segtab", function() {
      if (is.null(need_data())) return(NULL)
      s <- data.table::copy(segqc())
      for (k in c("Anucleate", "Small", "Large")) s[[k]] <- round(100 * s[[k]], 2)
      data.table::setnames(s, c("Anucleate", "Small", "Large"),
                           c("Anucleate %", sprintf("Under %s um2 %%", CD_SEG_MIN_AREA),
                             sprintf("Over %s um2 %%", CD_SEG_MAX_AREA)))
      s
    }, registry, "seg_qc_by_well")
    tableBoxServer("flagtab", function() {
      if (is.null(need_data())) return(NULL)
      wflags()
    }, registry, "qc_well_flags")
    output$flagnote <- renderUI({
      if (is.null(need_data())) return(NULL)
      fl <- wflags()
      if (!attr(fl, "assessed"))
        return(div(class = "cd-note", sprintf(paste(
          "Outlier flags need at least %d wells with a value; this run has",
          "too few to say what is typical."), CD_QC_MIN_WELLS)))
      if (!any(fl$Flagged))
        return(div(class = "cd-note", sprintf(
          "No well is an outlier on any of %d QC metrics.", attr(fl, "assessed"))))
      tagList(lapply(which(fl$Flagged), function(i)
        div(class = "cd-note", HTML(sprintf("<strong>%s</strong> (%s): %s",
                                            fl$Well[i], fl$Condition[i],
                                            htmltools::htmlEscape(fl$Flags[i]))))))
    })
  })
}