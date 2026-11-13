# =====================================================================
# TetonFlow :: R/mod_norm.R  --  Normalisation
#
# The tab that turns counts into comparable values, and then shows the
# evidence that it worked. Four diagnostics, each answering a question
# a reviewer would ask about the step:
#
#   per-cell factors   did any hybridisation batch fail in a subset of
#                      cells?  (a bimodal factor distribution)
#   per-well factors   how much loading difference was there between
#                      wells, and is it plausibly technical?
#   depth before/after did the size factor actually flatten the spread
#                      of per-cell totals across wells?
#   mean-variance      is the variance still a function of the mean?
#
# The maths lives in R/02_analysis.R; this file is the interface to it.
# =====================================================================


normUI <- function(id) {
  ns <- NS(id)
  tagList(

    # ---- 1. controls ------------------------------------------------
    fluidRow(
      box(width = 5, status = "primary", solidHeader = TRUE,
          title = "Normalization",
          div(class = "cd-small cd-dim", style = "margin-bottom:8px;",
              HTML(paste0(
                "Counts are normalized <strong>within each hybridisation ",
                "batch</strong>, not against a cell's grand total: a cell ",
                "whose RNA round went in poorly should not have its protein ",
                "readout rescaled to compensate. Choose the assays, pick a ",
                "method, and press Normalize."))),
          uiOutput(ns("assay_pick")),
          selectInput(ns("method"), "Method", choices = CD_NORM_METHODS,
                      selected = "batch_mor"),
          div(id = ns("methodnote"), class = "cd-note",
              uiOutput(ns("note"))),
          checkboxInput(ns("clr_protein"),
                        "Use CLR for protein and phospho regardless", FALSE),
          br(),
          cd_run_button(ns("go"), "Normalize"),
          br(),
          pageStatusUI(ns, "go"),
          uiOutput(ns("state"))
      ),
      tableBoxUI(ns("summary"), "What the normalization did", width = 7)
    ),

    # ---- 2. size factors --------------------------------------------
    fluidRow(
      plotBoxUI(ns("cellsf"), "Per-cell size factors, by batch",
                width = 6, height = "420px"),
      plotBoxUI(ns("wellsf"), "Per-well size factors", width = 6,
                height = "420px")
    ),

    # ---- 3. before / after ------------------------------------------
    fluidRow(
      box(width = 3, status = "info", solidHeader = TRUE,
          title = "Diagnostic view",
          uiOutput(ns("assay_one")),
          div(class = "cd-small cd-dim",
              HTML(paste0(
                "The left panel is what the run looked like; the right is ",
                "what the rest of the app will see. Wells should line up ",
                "after normalization. They will not line up perfectly -- a ",
                "condition that genuinely changes total signal is supposed ",
                "to remain different.")))),
      plotBoxUI(ns("depth"), "Signal per cell, before and after",
                width = 9, height = "440px")
    ),

    fluidRow(
      plotBoxUI(ns("meanvar"), "Mean against standard deviation, per target",
                width = 12, height = "430px")
    )
  )
}


normServer <- function(id, shared, registry, goto) {
  moduleServer(id, function(input, output, session) {

    inv <- reactive({
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt)) return(NULL)
      x <- cd_assays(cd)
      if (!nrow(x)) return(NULL)
      x
    })

    # ---- assay pickers, driven by what the run actually holds -------
    output$assay_pick <- renderUI({
      i <- inv()
      if (is.null(i))
        return(div(class = "cd-note cd-warn",
                   "Load a run first -- the Data Upload tab."))
      ch <- stats::setNames(i$assay, sprintf("%s (%d targets, %s)",
                                             i$label, i$targets,
                                             ifelse(i$batches == 1, "1 batch",
                                                    paste(i$batches, "batches"))))
      checkboxGroupInput(session$ns("assays"), "Assays to normalize",
                         choices = ch, selected = i$assay)
    })

    output$assay_one <- renderUI({
      cd <- shared$cd
      ch <- if (cd_has_norm(cd)) {
        a <- names(cd$norm$assays)
        stats::setNames(a, vapply(a, function(x)
          CD_ASSAY_LABELS[[x]] %|% x, character(1)))
      } else character(0)
      selectInput(session$ns("assay1"), "Assay", choices = ch,
                  selected = ch[1])
    })

    output$note <- renderUI({
      m <- input$method %|% "batch_mor"
      HTML(htmltools::htmlEscape(CD_NORM_NOTES[[m]] %|% ""))
    })

    # ---- run --------------------------------------------------------
    observeEvent(input$go, {
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt)) {
        mark_failed(session, "no run is loaded"); return()
      }
      a <- cd_picked(input, "assays", inv()$assay)
      if (!length(a)) {
        mark_failed(session, "no assay is selected")
        cd_notify("Select at least one assay to normalize.", "error"); return()
      }
      per <- NULL
      if (isTRUE(input$clr_protein)) {
        pa <- intersect(a, c("protein", "phospho"))
        if (length(pa)) per <- stats::setNames(as.list(rep("clr", length(pa))), pa)
      }
      meth <- input$method %|% "batch_mor"
      runlog_note(shared, sprintf("normalizing %s with %s",
                                  paste(a, collapse = " + "), meth), level = "NORM")

      out <- withProgress(message = cd_progress_msg("norm", "Normalize"), value = 0.1, {
        with_runlog(shared, tryCatch(
          cd_normalise(cd, assays = a, method = meth, per_assay = per,
                       progress = function(msg) {
                         incProgress(0.8 / length(a), detail = msg)
                         runlog_note(shared, msg, level = "NORM")
                       }),
          error = function(e) e))
      })
      if (inherits(out, "error")) {
        mark_failed(session, conditionMessage(out))
        runlog_note(shared, paste("normalization failed:",
                                  conditionMessage(out)), level = "FAIL")
        cd_notify(paste("Normalization failed:", conditionMessage(out)), "error")
        return()
      }
      shared$cd <- out
      n <- sum(vapply(out$norm$assays, function(r) length(r$targets), integer(1)))
      runlog_note(shared, sprintf(
        "normalized %s targets over %s cells", cd_n(n),
        cd_n(length(out$norm$cells))), level = "NORM")
      mark_done(session)
      cd_notify(sprintf("%s targets normalized. The Clustering tab can run now.",
                        cd_n(n)), "message")
    })

    output$state <- renderUI({
      cd <- shared$cd
      if (!cd_has_norm(cd))
        return(div(class = "cd-note cd-dim",
                   "Nothing is normalized yet. The clustering, marker and ",
                   "differential tabs all read the normalized values, so ",
                   "this step comes before them."))
      n <- cd$norm
      div(class = "cd-note",
          HTML(sprintf(paste0("<strong>Normalized.</strong> %s cells, %s ",
                              "targets over %d assay(s), %s."),
                       cd_n(length(n$cells)),
                       cd_n(sum(vapply(n$assays, function(r)
                         length(r$targets), integer(1)))),
                       length(n$assays),
                       format(n$at, "%H:%M:%S"))))
    })

    # -----------------------------------------------------------------
    # Panels
    # -----------------------------------------------------------------
    need_norm <- function(what) {
      cd <- shared$cd
      if (!cd_has_norm(cd))
        return(cd_placeholder(cd_wrap(paste0(
          what, " appears once the run is normalized. Choose the assays ",
          "and press Normalize.")), "Not normalized yet"))
      NULL
    }

    # Per-cell factors. One violin per batch; a batch that failed in a
    # subset of cells shows a second mode, which no summary statistic
    # in the table beside it would reveal.
    build_cellsf <- function() {
      ph <- need_norm("The per-cell size factors"); if (!is.null(ph)) return(ph)
      cd <- shared$cd
      d <- do.call(rbind, lapply(cd$norm$assays, function(r) {
        if (is.null(r$cell_sf)) return(NULL)
        i <- .cd_thin(nrow(r$cell_sf), PLOT_MAX_CELLS)
        do.call(rbind, lapply(colnames(r$cell_sf), function(b)
          data.frame(Assay = CD_ASSAY_LABELS[[r$assay]] %|% r$assay,
                     Batch = b, Factor = r$cell_sf[i, b],
                     stringsAsFactors = FALSE)))
      }))
      if (is.null(d) || !nrow(d))
        return(cd_placeholder(cd_wrap(paste0(
          "This method does not use per-cell size factors, so there are ",
          "none to show. CLR, SCTransform and the raw log1p option all ",
          "rescale a cell without one."))))
      d <- d[is.finite(d$Factor) & d$Factor > 0, , drop = FALSE]
      ggplot(d, aes(Batch, Factor)) +
        cd_geom_violin(aes(fill = Assay), scale = "width", colour = NA,
                    alpha = 0.75) +
        geom_hline(yintercept = 1, linetype = 2, colour = "grey35") +
        scale_y_log10() +
        cd_scale_fill(length(unique(d$Assay))) +
        facet_grid(~ Assay, scales = "free_x", space = "free_x") +
        labs(x = "Hybridisation batch", y = "Size factor (log scale)",
             fill = NULL,
             caption = paste("Factor 1 is the batch median. A second mode",
                             "means that batch worked in only some cells.")) +
        cd_theme() + theme(legend.position = "none")
    }

    # Per-well factors. Points, not bars: the question is how far from 1
    # each well sits, and a bar chart from zero hides that.
    build_wellsf <- function() {
      ph <- need_norm("The per-well size factors"); if (!is.null(ph)) return(ph)
      d <- cd_norm_wellsf(shared$cd)
      if (is.null(d))
        return(cd_placeholder(cd_wrap(paste0(
          "No well-level factor was applied. It is part of the ",
          "\"batch total, then well median-of-ratios\" method; the other ",
          "methods leave well-to-well loading alone."))))
      cd <- shared$cd
      w  <- as.data.frame(cd$wells)
      d$Condition <- as.character(w$WellLabel[match(d$Well, w$Well)])
      d$Well <- factor(d$Well, levels = sort(unique(d$Well)))
      rng <- range(c(d$Factor, 1))
      ggplot(d, aes(Factor, Well, colour = Assay)) +
        geom_vline(xintercept = 1, linetype = 2, colour = "grey35") +
        geom_point(size = 2.6) +
        cd_scale_colour(length(unique(d$Assay))) +
        scale_x_continuous(limits = c(min(rng) * 0.98, max(rng) * 1.02)) +
        labs(x = "Median-of-ratios factor", y = NULL, colour = NULL,
             caption = cd_wrap(paste(
               "Each well's pseudobulk against the geometric mean of all",
               "wells. A well far from 1 was loaded or imaged differently;",
               "the factor divides that out before anything downstream."),
               90)) +
        cd_theme() + theme(legend.position = "top")
    }

    # Before/after. Raw is log1p(total counts); normalised is the row sum
    # of the normalised matrix, which is on the same log footing.
    # The on-screen panel and the per-assay export twin are the same
    # figure. Two copies of it is how the label on one drifts from the
    # label on the other -- so there is one builder and two thin callers.
    build_depth <- function()
      build_depth_for(input$assay1 %|% names(shared$cd$norm$assays)[1],
                      box = TRUE, what = "The before/after comparison")

    # Mean against SD per target. The diagonal reference is what an
    # unstabilised count distribution looks like.
    build_meanvar <- function()
      build_meanvar_for(input$assay1 %|% names(shared$cd$norm$assays)[1],
                        labels = TRUE, what = "The mean-variance trend")

    plotBoxServer("cellsf",  function() cd_try_plot(build_cellsf(),
                  "The per-cell size factors"), registry, "norm_cell_factors")
    plotBoxServer("wellsf",  function() cd_try_plot(build_wellsf(),
                  "The per-well size factors"), registry, "norm_well_factors")
    plotBoxServer("depth",   function() cd_try_plot(build_depth(),
                  "The before/after panel"), registry, "norm_depth")
    plotBoxServer("meanvar", function() cd_try_plot(build_meanvar(),
                  "The mean-variance panel"), registry, "norm_mean_variance")

    # Every assay's version of the two per-assay panels goes into the
    # bulk export, not only the one on screen.
    observe({
      cd <- shared$cd
      if (!cd_has_norm(cd)) return()
      a <- names(cd$norm$assays)
      v <- stats::setNames(a, vapply(a, function(x)
        CD_ASSAY_LABELS[[x]] %|% x, character(1)))
      register_view_variants(registry, session, "norm_depth",
        function(x) cd_try_plot(build_depth_for(x),
                                "The before/after panel"), v)
      register_view_variants(registry, session, "norm_mean_variance",
        function(x) cd_try_plot(build_meanvar_for(x),
                                "The mean-variance panel"), v)
    })

    # View-parameterised twins of the two panels above. The on-screen
    # versions read input$assay1; these take the assay as an argument so
    # the export can render one per assay without touching the input.
    build_depth_for <- function(a, box = FALSE, what = "This panel") {
      ph <- need_norm(what); if (!is.null(ph)) return(ph)
      cd <- shared$cd
      if (is.null(a) || is.null(cd$norm$assays[[a]]))
        return(cd_placeholder("That assay is not normalized."))
      d <- cd_norm_depth(cd, a); if (is.null(d)) return(cd_placeholder("-"))
      # Shared axis when the two panels are the same quantity -- that is
      # the whole reading of this panel, and a free axis would rescale
      # each panel to fill its own height and hide a residual well
      # offset. Freed only for sct, where the sides are not comparable.
      cmp <- isTRUE(attr(d, "comparable"))
      d$Stage <- factor(d$Stage, levels = attr(d, "stages") %||%
                                          c("Raw", "Normalized"))
      w <- as.data.frame(cd$wells)
      d$Condition <- as.character(w$WellLabel[match(d$Well, w$Well)])
      # The run's own condition order (time course order on the example),
      # not alphabetical, which put IL_0.5r before IL_0hr and IL_8hr last.
      cond_lev <- unique(c(intersect(levels(cd$wells$Group), d$Condition),
                           sort(unique(d$Condition))))
      d$Condition <- factor(d$Condition, levels = cond_lev)
      # A per-cell size factor scales every cell to one common total, so
      # after normalisation the cells of a well carry the same total (to
      # rounding) by construction. A violin of a constant is a line, and
      # its density estimate warns on every render. Those wells are drawn
      # as one marker each -- the value the well factor left them at --
      # and the caption says why there is no spread to show.
      d <- data.table::as.data.table(d)
      d[, Flat := (max(Value) - min(Value)) <= 1e-9 * max(1, abs(stats::median(Value))),
        by = .(Stage, Well)]
      flat <- unique(d[Flat == TRUE, .(Value = stats::median(Value)), by = .(Stage, Well, Condition)])
      vio <- d[Flat == FALSE]
      # An explicit width: in a panel where every well is flat the violin
      # layer has no rows, and ggplot's width estimate warns on the empty
      # range.
      p <- ggplot(vio, aes(Well, Value, fill = Condition)) +
        cd_geom_violin(scale = "width", colour = NA, alpha = 0.85, width = 0.9)
      if (box && nrow(vio))
        p <- p + geom_boxplot(width = 0.12, outlier.shape = NA,
                              fill = "white", colour = "grey25",
                              linewidth = 0.3)
      if (nrow(flat))
        p <- p + geom_point(data = flat, aes(Well, Value, fill = Condition),
                            shape = 23, size = 2.8, colour = "grey20",
                            inherit.aes = FALSE)
      nflat <- flat[Stage != "Raw", .N]
      ntot  <- d[Stage != "Raw", data.table::uniqueN(Well)]
      p +
        facet_wrap(~ Stage, nrow = 1,
                   scales = if (cmp) "fixed" else "free_y") +
        cd_scale_fill(length(cond_lev), levels = cond_lev, cd = cd, breaks = cond_lev) +
        labs(x = NULL, y = "Total signal per cell, log1p", fill = NULL,
             title = CD_ASSAY_LABELS[[a]] %|% a,
             caption = cd_wrap(paste(c(
               if (cmp) paste(
                 "Both panels are log1p of the per-cell total on the count",
                 "scale, on one axis: a well that sat high or low before",
                 "and sits with the rest after is a well the size factor",
                 "corrected."
               ) else paste(
                 "Pearson residuals carry no count-scale total, so the",
                 "right panel is a different quantity on its own axis and",
                 "the two cannot be read against each other."
               ),
               if (nflat > 0L) sprintf(paste(
                 "In the normalized panel %d of %d wells show one value (a",
                 "diamond): the per-cell size factor scales every cell to the",
                 "same total, so within a well the totals are identical by",
                 "construction, and what differs between wells is the well",
                 "factor."), nflat, ntot),
               paste("Drawn on at most", cd_n(PLOT_MAX_CELLS), "cells;",
                     "the statistics in the table use every cell.")),
               collapse = " "), 100)) +
        cd_theme() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              legend.position = "top")
    }
    build_meanvar_for <- function(a, labels = FALSE, what = "This panel") {
      ph <- need_norm(what); if (!is.null(ph)) return(ph)
      cd <- shared$cd
      if (is.null(a) || is.null(cd$norm$assays[[a]]))
        return(cd_placeholder("That assay is not normalized."))
      d <- cd_norm_meanvar(cd, a); if (is.null(d)) return(cd_placeholder("-"))
      d$Stage <- factor(d$Stage, levels = unique(d$Stage))
      p <- ggplot(d, aes(Mean, SD)) +
        geom_point(aes(colour = Stage), size = 2, alpha = 0.85)
      if (labels) {
        top <- do.call(rbind, lapply(split(d, d$Stage), function(x)
          x[order(-x$SD)[seq_len(min(8L, nrow(x)))], , drop = FALSE]))
        p <- p + ggrepel::geom_text_repel(data = top, aes(label = Target),
                                          size = 3, max.overlaps = 20,
                                          colour = "grey20",
                                          segment.colour = "grey60")
      }
      p + facet_wrap(~ Stage, nrow = 1, scales = "free") +
        cd_scale_colour(2) +
        labs(x = "Mean across cells", y = "Standard deviation across cells",
             title = CD_ASSAY_LABELS[[a]] %|% a,
             caption = cd_wrap(paste(c(
               "A rising trend means the most abundant targets still carry",
               "the most variance, and will dominate the distance metric",
               "used for clustering.",
               if (labels) paste("The eight widest-spread targets are",
                                 "labelled at each stage.")),
               collapse = " "), 95)) +
        cd_theme() + theme(legend.position = "none")
    }

    tableBoxServer("summary", function() cd_norm_summary(shared$cd),
                   registry, "norm_summary")
  })
}
