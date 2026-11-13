# =====================================================================
# TetonFlow :: R/mod_export.R
#
# Bulk Downloads page, in the same format as XeniumFlow's and GeomxFlow's
# (R/dashboard.R xs_bulk_page, scripts/helpers_dashboard.R
# gdsp_bulk_page):
#
#   * Bulk Results Download (left): Image format (one per ZIP; JPG by
#     default), Image resolution (dpi), and Download completed results
#     ZIP, which builds the ZIP and starts the download when it is ready
#     (Download ZIP stays on the page to fetch it again).
#   * Progress (right): a bar and status that move tab by tab while the
#     ZIP is built, and the completed outputs available.
#   * Included Analysis Sections: one row per page, with Refresh table.
#   * Processed object and per-cell data (left): the run as a Seurat
#     object, an AnnData file, 10x matrices and a cell table, prepared and
#     downloaded in one click; Export inventory (right, collapsed): the
#     last export's log and every registered figure, table and file.
#
# Every other page registers its figures and tables with the shared
# export registry as it produces them. This page hands the whole
# collection over as one zip, a folder per tab, with EXPORT_LOG.txt and
# RUN_REPORT.txt (the settings each step ran with) at the root, the Run
# Log (CONSOLE_LOG.txt and run-log.csv) and Session Info. Figures are
# written in the chosen format, tables as CSV. (The self-contained HTML
# report that used to be built here was removed: it repeated the zip and
# rebuilt every figure a second time.)
#
# Two things this page refuses to do. It does not silently skip an item
# it could not write: the log names every item in one of three buckets
# and a failure carries the underlying error. And it does not build the
# figures to tell you what is ready -- that would make opening the page
# as slow as an export -- so the inventory reports readiness from what
# each tab has run, and says that the log is the authoritative record.
#
# The prepare-then-download split is not decoration. A download handler
# runs outside the websocket session, so a long build inside one gives
# the user a frozen button and no progress bar; here the click builds
# the file with progress (and can be stopped with Cancel running
# analysis on the Run Log page), then starts the download itself.
# =====================================================================

exportUI <- function(id) {
  ns <- NS(id)
  tagList(

    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Bulk Results Download",
          selectInput(ns("fmt"), "Image format", choices = EXPORT_FORMATS,
                      selected = EXPORT_DEFAULT),
          numericInput(ns("dpi"), "Image resolution (dpi)", value = EXPORT_DPI,
                       min = 72, max = 600),
          helpText(paste(
            "Each figure keeps the width and height it was drawn at, or more when its",
            "content needs the room. Raster formats (JPG, PNG, TIFF, BMP) use the",
            "selected dpi; PDF, SVG, EPS and PS are vector. Tables are written as CSV.")),
          cd_run_button(ns("build"), "Download completed results ZIP", icon = icon("download")),
          shinyjs::hidden(div(id = ns("dl_wrap"), style = "margin-top:8px;",
              downloadButton(ns("dl"), "Download ZIP", class = "btn-success btn-block"))),
          uiOutput(ns("zipnote"))),

      box(width = 8, status = "primary", solidHeader = TRUE, title = "Progress",
          div(class = "progress cd-rp-track",
              div(id = ns("bar"), class = "progress-bar progress-bar-info", role = "progressbar",
                  `aria-valuenow` = "0", `aria-valuemin` = "0", `aria-valuemax` = "100",
                  style = "width: 0%; min-width: 3em;", "0%")),
          tags$b("Status"),
          tags$pre(id = ns("status"), class = "cd-rl-field", "Idle\nNo bulk download has started."),
          tags$b("Available completed outputs"),
          verbatimTextOutput(ns("ready"), placeholder = TRUE),
          div(class = "cd-small cd-dim",
              "The ZIP holds a folder per page (tables as CSV, figures in the selected format), ",
              "EXPORT_LOG.txt at the top (every file written, what was not run and what failed, with ",
              "the reason), RUN_REPORT.txt (the settings each step ran with), the Run Log ",
              "(CONSOLE_LOG.txt and run-log.csv) and Session Info. A long export can be stopped with ",
              "Cancel running analysis on the Run Log page."))
    ),

    fluidRow(
      .cd_box_kind(box(width = 12, status = "primary", solidHeader = TRUE, collapsible = TRUE,
          title = "Included Analysis Sections",
          div(class = "cd-result-actions",
              shinyWidgets::actionBttn(ns("refresh"), "Refresh table", style = "unite",
                                       color = "primary", icon = icon("refresh"), size = "sm")),
          withSpinner(DT::DTOutput(ns("sections")), type = 4)), "table")
    ),

    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Processed object and per-cell data",
          helpText(paste(
            "The run's cells in formats other tools read as they are: a Seurat object and an",
            "AnnData file with the normalized values, components and clusters (and cell states,",
            "once annotated), the measured values per assay in the 10x layout, a cell table and",
            "every morphology measurement as Parquet. manifest.csv lists every file. Kept out of",
            "the results ZIP because a full run is millions of values.")),
          radioButtons(ns("pccells"), "Cells in the cell table and matrices",
                       c("The cells QC kept" = "kept",
                         "Every segmented cell, with the QC verdict" = "all"),
                       selected = "kept"),
          checkboxGroupInput(ns("pcfmt"), "What to write",
                             choices = .cd_pc_choices(),
                             selected = unname(CD_PC_FORMATS)),
          cd_run_button(ns("pcbuild"), "Prepare and download per-cell data",
                        icon = icon("box-archive")),
          shinyjs::hidden(div(id = ns("pcdl_wrap"), style = "margin-top:8px;",
              downloadButton(ns("pcdl"), "Download per-cell data", class = "btn-success btn-block"))),
          uiOutput(ns("pcnote"))),

      box(width = 8, status = "primary", solidHeader = TRUE, collapsible = TRUE, collapsed = TRUE,
          title = "Export inventory",
          div(class = "cd-note",
              cd_wrap(paste(
                "The last export's log, the authoritative record: an item that is",
                "not in EXPORTED is in NOT RUN or FAILED, with the reason. Below it,",
                "every figure, table and file the ZIP can hold, tab by tab."), 104)),
          verbatimTextOutput(ns("log"), placeholder = TRUE),
          withSpinner(DT::DTOutput(ns("inv")), type = 4))
    )
  )
}


# The format choices, each naming the package it needs when that
# package is missing, so the reason is visible before the click.
.cd_pc_choices <- function() {
  need <- c(flat = NA, seurat = "SeuratObject", h5ad = "hdf5r")
  lab <- names(CD_PC_FORMATS)
  for (i in seq_along(CD_PC_FORMATS)) {
    p <- need[[CD_PC_FORMATS[[i]]]]
    if (!is.na(p) && !requireNamespace(p, quietly = TRUE))
      lab[i] <- sprintf("%s -- needs the %s package", lab[i], p)
  }
  stats::setNames(unname(CD_PC_FORMATS), lab)
}

exportServer <- function(id, shared, registry, goto) {
  moduleServer(id, function(input, output, session) {

    zip_path <- reactiveVal(NULL)     # built file, waiting to be served
    zip_log  <- reactiveVal(NULL)     # the three buckets from the build

    fmts <- reactive({
      f <- input$fmt
      if (!length(f) || !nzchar(f[1]) || !f[1] %in% EXPORT_FORMATS) EXPORT_DEFAULT else f[1]
    })
    dpi <- reactive({
      d <- suppressWarnings(as.numeric(input$dpi))
      if (!length(d) || !is.finite(d) || d < 72) EXPORT_DPI else min(d, 600)
    })

    # Refresh table re-reads the registry too: a page registers its items
    # when it is first opened, which changes nothing the run records.
    inventory <- reactive({
      input$refresh
      cd_export_inventory(registry, shared$cd)
    })

    # The page's progress bar and status (as XeniumFlow's and GeomxFlow's
    # bulk download progress): a custom message, written to the browser at
    # once, so it moves while the ZIP is built (www/tetondavis.js).
    bulk_msg <- function(percent, text, state = "running")
      .cd_console_send(session, "cd_bulk_progress", list(
        bar = session$ns("bar"), status = session$ns("status"),
        percent = max(0, min(100, round(percent))), text = text, state = state,
        at = format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

    # One row per page: what the ZIP will carry from it (Included Analysis
    # Sections), in the sidebar's order, with the Run Log and Session Info
    # that every ZIP carries.
    sections <- reactive({
      inv <- inventory()
      menu <- tryCatch(vapply(names(CD_TAB_LABELS), page_folder, ""), error = function(e) character(0))
      tabs <- unique(inv$Tab)
      tabs <- tabs[order(match(tabs, menu), tabs, na.last = TRUE)]
      rows <- lapply(tabs, function(t) {
        x <- inv[inv$Tab == t, , drop = FALSE]; ok <- x$Ready == "ready"
        data.frame(Section = t, Folder = t,
                   Status = if (any(ok)) "Results available" else "Not run yet",
                   Tables = sum(ok & x$Kind == "table"), Figures = sum(ok & x$Kind == "figure"),
                   Files = sum(ok & x$Kind %in% c("text", "html")), `Not run yet` = sum(!ok),
                   check.names = FALSE, stringsAsFactors = FALSE)
      })
      always <- data.frame(
        Section = c(CD_TAB_LABELS[["runlog"]], "Run record and export log"),
        Folder = c(page_folder("runlog"), "RUN_REPORT.txt, EXPORT_LOG.txt, CONSOLE_LOG.txt"),
        Status = "Always included", Tables = c(1L, 0L), Figures = 0L, Files = c(1L, 3L),
        `Not run yet` = 0L, check.names = FALSE, stringsAsFactors = FALSE)
      rows <- Filter(function(r) !identical(r$Section, always$Folder[1]), rows)
      do.call(rbind, c(rows, list(always)))
    })
    output$sections <- DT::renderDT({
      DT::datatable(sections(), rownames = FALSE, selection = "none",
                    options = list(scrollX = TRUE, pageLength = 25, dom = "lfrtip"))
    })

    # Every registered item, for the Export inventory box (collapsed). A
    # view of the registry, not a result of the run, so it is not itself
    # registered for export -- EXPORT_LOG.txt is the record of an export
    # and says strictly more.
    output$inv <- DT::renderDT({
      DT::datatable(inventory(), rownames = FALSE, selection = "none",
                    options = list(scrollX = TRUE, pageLength = 15, dom = "lfrtip"))
    })

    output$ready <- renderText({
      inv <- inventory()
      if (!nrow(inv))
        return(paste("No completed analyses are available for bulk download yet.",
                     "The ZIP always includes the Run Log and Session Info.", sep = "\n"))
      ok <- inv$Ready == "ready"
      secs <- length(unique(inv$Tab[ok]))
      if (!secs)
        return(paste(sprintf(paste("%s item(s) are registered, from tabs that have not been run yet;",
                                   "they are listed under NOT RUN in the export log."), cd_n(nrow(inv))),
                     "The ZIP always includes the Run Log and Session Info.", sep = "\n"))
      paste0(secs, " section(s) with results: ", sum(ok & inv$Kind == "table"), " table(s) and ",
             sum(ok & inv$Kind == "figure"), " figure(s) in the selected image format",
             if (sum(!ok)) sprintf("; %d item(s) from tabs not run yet are skipped", sum(!ok)) else "",
             ".\nThe ZIP also includes RUN_REPORT.txt, EXPORT_LOG.txt, the Run Log ",
             "(CONSOLE_LOG.txt, run-log.csv) and Session Info.")
    })

    # A prepared ZIP no longer matches once its settings change.
    observeEvent(list(input$fmt, input$dpi), {
      zip_path(NULL); zip_log(NULL)
      shinyjs::hide("dl_wrap")
    }, ignoreInit = TRUE)

    # ---- bulk zip ---------------------------------------------------
    # One click builds the ZIP (live progress here, in the Run Log and in
    # the bottom-right notification) and then starts the download.
    observeEvent(input$build, {
      inv <- inventory()
      if (!nrow(inv)) {
        cd_notify("Nothing is registered to export yet.", "warning"); return()
      }
      f <- file.path(tempdir(), bulk_zip_filename())
      zip_path(NULL); zip_log(NULL)
      shinyjs::hide("dl_wrap")
      bulk_msg(2, sprintf("Preparing the export: %d item(s), figures as %s at %g dpi, tables as CSV.",
                          nrow(inv), toupper(fmts()), dpi()))
      last <- 2
      out <- withProgress(message = cd_progress_msg("export", "Prepare results ZIP"), value = 0.02, {
        with_runlog(shared, tryCatch({
          runlog_note(shared, sprintf(
            "export: %d item(s), figures as %s at %g dpi, tables as csv",
            nrow(inv), fmts(), dpi()), level = "EXPORT")
          # A progress line per tab goes to the Run Log console as the
          # export runs, and CONSOLE_LOG.txt -- the session's whole console
          # log, export included -- is written at the top of the zip, last.
          build_bulk_zip(registry, fmts(), dpi(), f,
                         progress = function(frac, what) {
                           setProgress(value = max(0.02, frac), detail = what)
                           last <<- max(2, 100 * frac)
                           bulk_msg(last, what)
                         },
                         cd = shared$cd, table_fmt = "csv",
                         log_note = function(msg) runlog_note(shared, msg, level = "EXPORT"),
                         console_log = shared$logfile)
        }, error = function(e) e),
        on_cancel = function() {
          unlink(f)
          bulk_msg(last, "Cancelled from the Run Log; no ZIP was written.", "cancelled")
        })
      })
      if (inherits(out, "error")) {
        bulk_msg(last, paste("The export failed:", conditionMessage(out)), "failed")
        runlog_note(shared, paste("export failed:", conditionMessage(out)),
                    level = "FAIL")
        cd_notify(paste("The export failed:", conditionMessage(out)), "error")
        return()
      }
      zip_path(f); zip_log(out)
      bulk_msg(100, sprintf(paste("%d item(s) written, %d not run, %d failed; the ZIP is %.1f MB.",
                                  "The download has started; Download ZIP fetches it again."),
                            length(out$exported), length(out$not_run), length(out$failed),
                            file.info(f)$size / 1e6), "completed")
      runlog_note(shared, sprintf(
        "export ready: %d written, %d not run, %d failed (%.1f MB zip)",
        length(out$exported), length(out$not_run), length(out$failed),
        file.info(f)$size / 1e6), level = "EXPORT")
      shinyjs::show("dl_wrap")
      shinyjs::click("dl")
      cd_notify(sprintf("Export ready: %d item(s) written. The download has started.",
                        length(out$exported)), "message")
    })

    output$zipnote <- renderUI({
      lg <- zip_log()
      if (is.null(lg))
        return(div(class = "cd-note", style = "margin-top:8px;",
                   cd_wrap(paste("The ZIP is built when you press the button, and its",
                                 "download starts by itself when it is ready."), 96)))
      sz <- tryCatch(file.info(zip_path())$size, error = function(e) NA)
      div(class = "cd-small", style = "margin-top:8px;",
          HTML(sprintf(paste("%d item(s) written%s%s.%s"),
                       length(lg$exported),
                       if (length(lg$not_run))
                         sprintf(", %d skipped as not run", length(lg$not_run))
                       else "",
                       if (length(lg$failed))
                         sprintf(", <strong>%d failed</strong>",
                                 length(lg$failed)) else "",
                       if (is.finite(sz))
                         sprintf(" Zip is %.1f MB.", sz / 1e6) else "")))
    })

    output$dl <- downloadHandler(
      filename = function() basename(zip_path() %||% bulk_zip_filename()),
      content  = cd_log_download("download the export zip", function(file) {
        p <- zip_path()
        if (is.null(p) || !file.exists(p))
          stop("The export file is no longer there; prepare it again.")
        file.copy(p, file, overwrite = TRUE)
      }))
    # The hidden download links are clicked from the server once their file
    # is ready, so their URLs must be sent even while they are hidden.
    outputOptions(output, "dl", suspendWhenHidden = FALSE)

    # ---- per-cell data ----------------------------------------------
    pc_path <- reactiveVal(NULL)
    pc_man  <- reactiveVal(NULL)
    observeEvent(list(input$pccells, input$pcfmt), {
      pc_path(NULL); pc_man(NULL)
      shinyjs::hide("pcdl_wrap")
    }, ignoreInit = TRUE)
    observeEvent(input$pcbuild, {
      cd <- shared$cd
      if (is.null(cd)) { cd_notify("Load a run first.", "warning"); return() }
      fm <- input$pcfmt %||% character(0)
      if (!length(fm)) { cd_notify("Choose at least one thing to write.", "warning"); return() }
      f <- file.path(tempdir(), sprintf("TetonFlow_percell_%s.zip",
                                        format(Sys.time(), "%Y%m%d_%H%M%S")))
      pc_path(NULL); pc_man(NULL); shinyjs::hide("pcdl_wrap")
      out <- withProgress(message = cd_progress_msg("export", "Prepare per-cell data"), value = 0.02, {
        with_runlog(shared, tryCatch(
          cd_percell_zip(cd, f, cells = input$pccells %||% "kept", formats = fm,
                         registry = registry,
                         progress = function(frac, what) {
                           setProgress(value = max(0.02, frac), detail = what)
                           cd_cancel_point()
                         }),
          error = function(e) e),
          on_cancel = function() unlink(f))
      })
      if (inherits(out, "error")) {
        runlog_note(shared, paste("per-cell export failed:", conditionMessage(out)),
                    level = "FAIL")
        cd_notify(paste("The per-cell export failed:", conditionMessage(out)), "error")
        return()
      }
      pc_path(f); pc_man(out)
      runlog_note(shared, sprintf("per-cell data: %d file(s), %.1f MB", nrow(out),
                                  file.info(f)$size / 1e6), level = "EXPORT")
      shinyjs::show("pcdl_wrap")
      shinyjs::click("pcdl")
      cd_notify("Per-cell data ready. The download has started.", "message")
    })

    output$pcnote <- renderUI({
      m <- pc_man()
      if (is.null(m))
        return(div(class = "cd-note", style = "margin-top:8px;", cd_wrap(paste(
          "Prepared when you press the button; the download starts by itself",
          "when the file is ready."), 60)))
      sz <- tryCatch(file.info(pc_path())$size, error = function(e) NA)
      skipped <- m$File[grepl("^not written", m$Note)]
      div(class = "cd-small", style = "margin-top:8px;",
          sprintf("%d file(s)%s.%s", sum(!grepl("^not written", m$Note)),
                  if (is.finite(sz)) sprintf(", %.1f MB zipped", sz / 1e6) else "",
                  if (length(skipped)) sprintf(" Not written (package missing): %s.",
                                               paste(skipped, collapse = ", ")) else ""))
    })

    output$pcdl <- downloadHandler(
      filename = function() basename(pc_path() %||% "TetonFlow_percell.zip"),
      content  = cd_log_download("download the per-cell data", function(file) {
        p <- pc_path()
        if (is.null(p) || !file.exists(p))
          stop("The per-cell file is no longer there; prepare it again.")
        file.copy(p, file, overwrite = TRUE)
      }))
    outputOptions(output, "pcdl", suspendWhenHidden = FALSE)

    # ---- the log ----------------------------------------------------
    output$log <- renderText({
      lg <- zip_log()
      if (is.null(lg))
        return("No export has been run in this session yet.")
      paste(c(
        sprintf("EXPORTED (%d)", length(lg$exported)),
        if (length(lg$exported)) paste0("  ", sort(lg$exported)) else "  (none)",
        "",
        sprintf("NOT RUN (%d)", length(lg$not_run)),
        if (length(lg$not_run)) paste0("  ", sort(lg$not_run)) else "  (none)",
        "",
        sprintf("FAILED (%d)", length(lg$failed)),
        if (length(lg$failed)) paste0("  ", lg$failed) else "  (none)"),
        collapse = "\n")
    })

    # The run record is registered as a text artifact, so every bulk
    # export carries it as RUN_REPORT.txt at the root of the zip: what ran,
    # with which settings, the methods text and the package versions.
    registerText(registry, "RUN_REPORT",
                 function(file) {
                   if (is.null(shared$cd)) return(FALSE)
                   cd_report_txt(shared$cd, file); TRUE
                 }, session, ext = "txt")
  })
}
