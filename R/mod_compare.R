# =====================================================================
# TetonFlow :: R/mod_compare.R
#
# Batch comparisons page.
#
# The Differential analysis tab runs one contrast and shows it in full.
# This page runs a list of them -- every time point against baseline,
# every treatment against its control -- and hands back one export
# folder per contrast plus a folder of tables that read across all of
# them. The engines are the same ones the single-contrast pages use, so
# a contrast run here gives the same numbers as the same contrast run
# there.
#
# The list is built on the page, uploaded as contrasts.csv, or carried
# by the run itself (the built-in example ships one). Every contrast is
# checked against the run's usable wells before anything is fitted: one
# that cannot run is shown with its reason and stays in the list, so the
# export says what was asked for as well as what was done.
#
# The results are kept on the page and cleared when the run's labels
# change -- a new load or a design table -- because a batch fitted on
# the old labels is not a result about the new ones. A write to the run
# from another tab leaves them alone.
# =====================================================================

CD_COMPARE_FIGS <- c(
  "Volcano"                         = "volcano",
  "Fold change against abundance"   = "ma",
  "Top targets across the wells"    = "heat",
  "Cluster composition"             = "composition",
  "DE within each cluster"          = "by_cluster",
  "Cell-state shares"               = "states",
  "Module scores"                   = "modules",
  "Morphology"                      = "morphology")

compareUI <- function(id) {
  ns <- NS(id)
  tagList(
    fluidRow(
      box(width = 12, status = "primary", solidHeader = TRUE,
          title = "Batch Comparisons",
          div(class = "cd-note",
              cd_wrap(paste(
                "Run a list of contrasts in one go. Each contrast compares two",
                "levels of a well-level factor with the well as the replicate,",
                "exactly as the Differential analysis tab does, and adds the",
                "cluster composition, a contrast within each cluster, cell-state",
                "and module-score shifts, and morphology. The export holds one",
                "folder per contrast and a 00_all_comparisons folder of the",
                "tables that read across them."), 150)))
    ),
    fluidRow(
      box(width = 5, status = "primary", solidHeader = TRUE,
          title = "Build the contrast list", collapsible = TRUE,
          uiOutput(ns("factor_ui")),
          uiOutput(ns("ref_ui")),
          actionButton(ns("add_all"), "Add every level against this reference",
                       icon = icon("list-check")),
          tags$hr(),
          uiOutput(ns("pair_ui")),
          actionButton(ns("add_one"), "Add this contrast", icon = icon("plus")),
          tags$hr(),
          fileInput(ns("ctfile"), "Or upload a contrast table",
                    accept = c(".csv", ".tsv", ".txt", ".xlsx")),
          div(class = "cd-note",
              cd_wrap(paste(
                "Columns: contrast, group1, group2 (and optionally factor).",
                "group1 is the group tested and group2 the one it is compared",
                "against, so a positive log2 fold change means higher in",
                "group1. A contrast.csv inside an uploaded run is read",
                "automatically."), 92)),
          actionButton(ns("clear"), "Clear the list", icon = icon("trash"))),
      box(width = 7, status = "primary", solidHeader = TRUE,
          title = "The contrast list", collapsible = TRUE,
          uiOutput(ns("list_note")),
          DT::DTOutput(ns("ctlist")),
          actionButton(ns("drop_sel"), "Remove the selected rows",
                       icon = icon("xmark")))
    ),
    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Run", collapsible = TRUE,
          checkboxGroupInput(ns("analyses"), "Analyses per contrast",
                             choices = CD_BATCH_ANALYSES,
                             selected = unname(CD_BATCH_ANALYSES)),
          uiOutput(ns("assay_ui")),
          numericInput(ns("alpha"), "FDR threshold", value = FDR_ALPHA,
                       min = 0.001, max = 0.25, step = 0.01),
          checkboxInput(ns("labels"), "Show labels on the figures", TRUE),
          cd_run_button(ns("go"), "Run every contrast"),
          uiOutput(ns("run_note"))),
      tableBoxUI(ns("overview"), "Every contrast, one row each", width = 8)
    ),
    fluidRow(
      plotBoxUI(ns("deov"), "Significant targets per contrast and assay",
                height = 420, width = 6),
      plotBoxUI(ns("pca"), "The wells, across every assay", height = 420, width = 6)
    ),
    fluidRow(
      box(width = 12, status = "primary", solidHeader = TRUE,
          title = "One contrast", collapsible = TRUE,
          fluidRow(
            column(6, uiOutput(ns("show_ui"))),
            column(6, selectInput(ns("fig"), "Figure", choices = CD_COMPARE_FIGS))),
          plotBoxUI(ns("one"), NULL, height = 520, width = 12))
    ),
    fluidRow(tableBoxUI(ns("onetab"), "The table behind that figure", width = 12))
  )
}

compareServer <- function(id, shared, registry, goto) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    # The page's own boxes draw from a private registry. Everything that
    # leaves in the export is registered by cd_batch_register() into the
    # session's registry, under one folder per contrast; registering the
    # viewer boxes as well would export each figure twice.
    private <- new_registry()

    empty_list <- function()
      data.frame(Contrast = character(0), Group1 = character(0),
                 Group2 = character(0), Factor = character(0),
                 stringsAsFactors = FALSE)
    clist <- reactiveVal(empty_list())
    batch <- reactiveVal(NULL)
    reg_names <- reactiveVal(character(0))
    list_msg <- reactiveVal(NULL)
    show_lab <- reactive(isTRUE(input$labels %|% TRUE))

    factors <- reactive({
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt)) character(0) else cd_de_factors(cd)
    })
    fac <- reactive({
      f <- factors()
      sel <- input$factor
      if (!is.null(sel) && sel %in% f) sel else if (length(f)) unname(f[[1]]) else "Group"
    })
    levels_r <- reactive({
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt)) character(0) else cd_de_levels(cd, fac())
    })

    output$factor_ui <- renderUI({
      f <- factors()
      if (!length(f))
        return(div(class = "cd-note cd-warn", cd_wrap(paste(
          "No well-level column has two levels with two usable wells each,",
          "so no contrast can be built on this run."), 80)))
      selectInput(ns("factor"), "Compare levels of", choices = f,
                  selected = isolate(fac()))
    })
    output$ref_ui <- renderUI({
      lv <- levels_r(); req(length(lv) >= 2L)
      selectInput(ns("ref"), "Reference level", choices = lv, selected = lv[1])
    })
    output$pair_ui <- renderUI({
      lv <- levels_r(); req(length(lv) >= 2L)
      tagList(
        selectInput(ns("g1"), "Group 1 (tested)", choices = lv, selected = lv[2]),
        selectInput(ns("g2"), "Group 2 (compared against)", choices = lv,
                    selected = lv[1]))
    })
    output$assay_ui <- renderUI({
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt)) return(NULL)
      av <- cd_assays(cd)
      checkboxGroupInput(ns("assays"), "Assays",
                         choices = stats::setNames(av$assay, av$label),
                         selected = av$assay, inline = TRUE)
    })

    # ---- the run changes: a new load resets the list, any label change
    #      clears the batch ---------------------------------------------
    seen <- reactiveVal(NULL)
    observe({
      cd <- shared$cd
      key <- cd_labels_key(cd)
      load <- format(as.numeric(cd$loaded_at %||% 0), digits = 15)
      old <- seen()
      seen(c(key = key, load = load))
      if (!is.null(old) && identical(unname(old["key"]), key)) return()
      isolate({
        if (length(reg_names())) {
          cd_batch_unregister(registry, reg_names()); reg_names(character(0))
        }
        batch(NULL)
        if (is.null(old) || !identical(unname(old["load"]), load)) {
          ct <- cd$contrasts
          clist(if (is.data.frame(ct) && nrow(ct)) ct[, c("Contrast", "Group1", "Group2", "Factor")]
                else empty_list())
          list_msg(if (is.data.frame(ct) && nrow(ct))
            sprintf("%d contrast(s) read from %s, which came with the run.",
                    nrow(ct), attr(ct, "source") %||% "the run's contrast table")
            else NULL)
        }
      })
    })

    # ---- building the list --------------------------------------------
    append_ct <- function(new) {
      cur <- clist()
      new <- as.data.frame(new, stringsAsFactors = FALSE)
      if (is.null(new$Factor)) new$Factor <- NA_character_
      # A blank factor means "the factor this page compares". Filled in
      # before merging, or a row read from a file (no factor) and the
      # same contrast built here (factor named) would look like two
      # different contrasts sharing one name, and the merge would refuse.
      cur$Factor[is.na(cur$Factor) | !nzchar(cur$Factor)] <- fac()
      new$Factor[is.na(new$Factor) | !nzchar(new$Factor)] <- fac()
      both <- rbind(cur, new[, names(cur)])
      out <- tryCatch(cd_contrasts_normalise(both), error = function(e) e)
      if (inherits(out, "error")) {
        list_msg(conditionMessage(out)); cd_notify(conditionMessage(out), "error")
        return(invisible(FALSE))
      }
      added <- nrow(out) - nrow(cur)
      clist(out[, c("Contrast", "Group1", "Group2", "Factor")])
      list_msg(sprintf("%d contrast(s) added; %d in the list.", added, nrow(out)))
      invisible(TRUE)
    }
    observeEvent(input$add_all, {
      out <- tryCatch(cd_contrasts_vs_ref(shared$cd, fac(), input$ref),
                      error = function(e) e)
      if (inherits(out, "error")) {
        cd_notify(conditionMessage(out), "error"); return()
      }
      append_ct(out)
    })
    observeEvent(input$add_one, {
      g1 <- input$g1; g2 <- input$g2
      if (is.null(g1) || is.null(g2)) return()
      if (identical(g1, g2)) {
        cd_notify("Pick two different groups.", "warning"); return()
      }
      append_ct(data.frame(Contrast = paste0(g1, "_vs_", g2), Group1 = g1,
                           Group2 = g2, Factor = fac(), stringsAsFactors = FALSE))
    })
    observeEvent(input$ctfile, {
      f <- input$ctfile
      out <- tryCatch(cd_read_contrasts(f$datapath), error = function(e) e)
      if (inherits(out, "error")) {
        msg <- paste0(f$name, " was not read: ", conditionMessage(out))
        list_msg(msg); cd_notify(msg, "error"); return()
      }
      append_ct(out)
    })
    observeEvent(input$clear, { clist(empty_list()); list_msg("The list is empty.") })
    observeEvent(input$drop_sel, {
      s <- input$ctlist_rows_selected
      if (!length(s)) return()
      cur <- clist(); clist(cur[-s, , drop = FALSE])
      list_msg(sprintf("%d contrast(s) removed.", length(s)))
    })

    checked <- reactive({
      cd <- shared$cd
      ct <- clist()
      if (is.null(cd) || is.null(cd$dt) || !nrow(ct)) return(NULL)
      cd_contrasts_check(cd, ct, fac())
    })
    output$ctlist <- DT::renderDT({
      ck <- checked()
      if (is.null(ck)) return(DT::datatable(
        data.frame(note = "No contrast yet. Build one on the left or upload a table."),
        rownames = FALSE, options = list(dom = "t")))
      d <- data.frame(Contrast = ck$Contrast, `Group 1` = ck$Group1,
                      `Group 2` = ck$Group2, Factor = ck$Factor,
                      Wells = sprintf("%s vs %s", ck$WellsGroup1, ck$WellsGroup2),
                      Runs = ifelse(ck$Runnable, "yes", "no"),
                      Reason = ck$Reason, check.names = FALSE)
      DT::datatable(d, rownames = FALSE, selection = "multiple",
                    options = list(dom = "tp", pageLength = 12, scrollX = TRUE))
    })
    output$list_note <- renderUI({
      ck <- checked()
      msg <- list_msg()
      parts <- c(if (!is.null(msg)) msg,
                 if (!is.null(ck)) sprintf("%d of %d can run on this run.",
                                           sum(ck$Runnable), nrow(ck)))
      if (!length(parts)) return(NULL)
      div(class = "cd-note", paste(parts, collapse = " "))
    })

    # ---- running the batch ---------------------------------------------
    observeEvent(input$go, {
      cd <- shared$cd
      ct <- clist()
      if (is.null(cd) || is.null(cd$dt)) {
        cd_notify("Load a run first -- the Data Upload tab.", "warning"); return()
      }
      if (!nrow(ct)) {
        cd_notify("Add at least one contrast to the list first.", "warning"); return()
      }
      an <- input$analyses %||% unname(CD_BATCH_ANALYSES)
      if (!length(an)) {
        cd_notify("Tick at least one analysis.", "warning"); return()
      }
      out <- withProgress(message = cd_progress_msg("compare", "Run the contrasts"), value = 0.01, {
        with_runlog(shared, tryCatch(
          cd_batch_run(cd, ct, factor = fac(), assays = input$assays,
                       analyses = an, alpha = input$alpha %|% FDR_ALPHA,
                       progress = function(frac, what)
                         setProgress(value = max(0.01, min(0.99, frac)), detail = what)),
          error = function(e) e))
      })
      if (inherits(out, "error")) {
        cd_notify(paste("The batch could not run:", conditionMessage(out)), "error")
        return()
      }
      cd_batch_unregister(registry, reg_names())
      reg_names(cd_batch_register(registry, out, cd = cd, alpha = out$meta$alpha,
                                  labels = show_lab()))
      batch(out)
      nerr <- sum(vapply(out$results, function(r) length(r$errors), integer(1)))
      det <- sprintf("%d of %d contrast(s) run, factor %s, FDR %s%s",
                     out$meta$n_run, out$meta$n_listed, fac(), format(out$meta$alpha),
                     if (nerr) sprintf("; %d analysis step(s) failed", nerr) else "")
      shared$cd <- stage_mark(shared$cd, "compare", detail = det)
      runlog_note(shared, paste("batch comparisons:", det), level = "CMP")
      cd_notify(if (nerr) paste0("Batch done with ", nerr,
                                 " failed step(s); the table says which.")
                else sprintf("%d contrast(s) run.", out$meta$n_run),
                if (nerr) "warning" else "message")
    })

    # The label toggle re-registers the export closures, so the zip
    # matches what the page shows.
    observeEvent(input$labels, {
      b <- batch(); if (is.null(b)) return()
      cd_batch_unregister(registry, reg_names())
      reg_names(cd_batch_register(registry, b, cd = shared$cd, alpha = b$meta$alpha,
                                  labels = show_lab()))
    }, ignoreInit = TRUE)

    output$run_note <- renderUI({
      b <- batch()
      if (is.null(b)) return(div(class = "cd-note", cd_wrap(paste(
        "Nothing run yet. The FDR applies when the batch runs; change it",
        "and run again to re-call significance."), 70)))
      div(class = "cd-note", sprintf(
        "%d of %d contrast(s) run at FDR %s; %s item(s) registered for the export.",
        b$meta$n_run, b$meta$n_listed, format(b$meta$alpha), length(reg_names())))
    })

    # ---- what the page shows -------------------------------------------
    tableBoxServer("overview", function() {
      b <- batch(); if (is.null(b)) return(NULL)
      cd_batch_overview(b)
    }, private, "comparisons_overview_view", register = FALSE)

    NEED <- cd_wrap("Run the contrast list to see this.", 44)
    plotBoxServer("deov", function() {
      b <- batch(); if (is.null(b)) return(cd_placeholder(NEED))
      cd_try_plot(cd_de_overview_plot(b$all$de_summary, b$meta$alpha,
                                      labels = show_lab()), "The overview")
    }, private, "deov")
    plotBoxServer("pca", function() {
      b <- batch(); if (is.null(b)) return(cd_placeholder(NEED))
      if (is.null(b$all$pca)) return(cd_placeholder(
        "The well PCA needs at least three usable wells."))
      cd_try_plot(cd_well_pca_plot(b$all$pca, shared$cd, labels = show_lab()),
                  "The well PCA")
    }, private, "pca")

    output$show_ui <- renderUI({
      b <- batch(); if (is.null(b)) return(NULL)
      selectInput(ns("show"), "Contrast", choices = names(b$results))
    })
    # The contrast shown: the picker's choice, or the first contrast until
    # the picker reports -- the server draws the picker, so its value comes
    # one round trip after the batch, and the first contrast is its
    # default. Held in a value that changes only when the contrast does,
    # set before the page draws (priority), so the figure and its table are
    # drawn once: drawn twice in quick succession, a server-side table kept
    # the first version (Batch comparisons, headless Firefox, 2026-10-20).
    show_sel <- reactiveVal(NULL)
    observe({
      b <- batch(); nms <- if (is.null(b)) character(0) else names(b$results)
      nm <- input$show
      v <- if (!is.null(nm) && nm %in% nms) nm else if (length(nms)) nms[[1]] else NULL
      if (!identical(v, isolate(show_sel()))) show_sel(v)
    }, priority = 100)
    one <- reactive({
      b <- batch(); nm <- show_sel()
      if (is.null(b) || is.null(nm) || !nm %in% names(b$results)) return(NULL)
      b$results[[nm]]
    })
    # What a missing component of one contrast has to say for itself.
    why_not <- function(r, what) {
      lab <- names(CD_COMPARE_FIGS)[CD_COMPARE_FIGS == what]
      key <- switch(what, volcano = , ma = , heat = "differential analysis",
                    composition = "cluster composition",
                    by_cluster = "DE within each cluster",
                    states = "cell-state shares", modules = "module scores",
                    morphology = "morphology")
      msg <- r$errors[[key]] %||% r$skipped[[key]]
      cd_placeholder(cd_wrap(if (!is.null(msg))
        sprintf("%s for this contrast: %s.", lab, msg) else
          sprintf("%s was not part of this batch.", lab), 60))
    }
    plotBoxServer("one", function() {
      r <- one(); if (is.null(r)) return(cd_placeholder(NEED))
      b <- batch(); al <- b$meta$alpha; lab <- show_lab()
      ref <- r$contrast$Group2; alt <- r$contrast$Group1
      f <- input$fig %||% "volcano"
      p <- switch(f,
        volcano = if (!is.null(r$de)) cd_de_volcano_plot(r$de, alpha = al, labels = lab),
        ma = if (!is.null(r$de)) cd_de_ma_plot(r$de, alpha = al, labels = lab),
        heat = if (!is.null(r$de)) cd_de_well_heatmap(r$de, topn = 20L),
        composition = if (!is.null(r$composition))
          cd_shares_plot(r$composition, ref, alt, al),
        by_cluster = if (!is.null(r$by_cluster))
          cd_de_by_cluster_plot(r$by_cluster, al, labels = lab),
        states = if (!is.null(r$states)) cd_shares_plot(r$states, ref, alt, al),
        modules = if (!is.null(r$modules))
          cd_contrast_effect_plot(r$modules, ref, alt, al, what = "module", labels = lab),
        morphology = if (!is.null(r$morphology))
          cd_contrast_effect_plot(r$morphology, ref, alt, al,
                                  what = "morphology feature", labels = lab))
      if (is.null(p)) return(why_not(r, f))
      cd_try_plot(p, "This figure")
    }, private, "one")
    tableBoxServer("onetab", function() {
      r <- one()
      if (is.null(r))
        return(data.frame(note = if (is.null(batch()))
          "Run the contrast list (Run every contrast) to see the table behind each figure." else
          "No contrast of this batch produced results: run the list again after fixing the contrasts it reports."))
      f <- input$fig %||% "volcano"
      tb <- switch(f,
             volcano = , ma = r$de$table, heat = r$features_by_well,
             composition = r$composition, by_cluster = r$by_cluster,
             states = r$states, modules = r$modules, morphology = r$morphology)
      # The reason the figure gives, for a component this contrast lacks.
      if (is.null(tb)) data.frame(note = attr(why_not(r, f), "cd_message")) else tb
    }, private, "onetab", register = FALSE)

    invisible(NULL)
  })
}
