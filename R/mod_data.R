# =====================================================================
# TetonFlow :: R/mod_data.R  --  Data input
#
# The three ways a run gets into the app, and the one report that says
# whether it worked:
#
#   example  the bundled public run                  (no upload)
#   zip      one .zip of a Cells2Stats output folder (the usual route)
#   files    the individual files, picked by hand
#
# Nothing is loaded until the validation report has been rendered, so a
# user whose upload is short a file sees which file, what it is for, and
# whether the app can proceed without it -- rather than a stack trace
# from a reader three functions deep.
# =====================================================================

CD_LOAD_CAPS <- c("All cells (needs the most memory)" = "0",
                  "250,000 cells" = "250000",
                  "100,000 cells" = "100000",
                  "50,000 cells (quickest)" = "50000")

dataUI <- function(id) {
  ns <- NS(id)
  tagList(

    fluidRow(
      box(width = 7, status = "primary", solidHeader = TRUE,
          title = "Choose a run",
          radioButtons(ns("route"), NULL, width = "100%",
            choices = c(
              "The built-in example run"                        = "example",
              "Upload a .zip of a Cells2Stats output folder"     = "zip",
              "Upload the individual files"                      = "files"),
            selected = "example"),
          tags$hr(style = "margin:10px 0"),
          uiOutput(ns("route_panel")),
          tags$hr(style = "margin:10px 0"),
          fluidRow(
            column(7, selectInput(ns("cap"), "How much to load",
                                  choices = CD_LOAD_CAPS, selected = "0",
                                  width = "100%")),
            column(5, div(style = "margin-top:25px;",
                   cd_run_button(ns("go"), "Validate and load")))
          ),
          div(class = "cd-small cd-dim",
              paste0("A cap takes a stratified sample -- proportional within ",
                     "every well, so the run design survives. Statistics are ",
                     "computed on whatever is loaded; the cap is a memory ",
                     "control, not a filter.")),
          br(),
          pageStatusUI(ns, "go")
      ),
      box(width = 5, status = "info", solidHeader = TRUE,
          title = "What this format is",
          div(class = "cd-small", style = "line-height:1.75;",
              HTML(paste0(
                "Cells2Stats is the output of an AVITI24 cytoprofiling run. ",
                "One row per segmented cell; columns hold the panel counts ",
                "(protein, phospho, RNA), the cell-painting channels, ",
                "several hundred morphology features, the guide call, and ",
                "the cell's position in its well.<br/><br/>",
                "The one file the app cannot do without is ",
                "<code>RawCellStats.parquet</code> (or <code>.csv</code>). ",
                "Everything else improves the analysis rather than enabling ",
                "it -- the table below says what each one adds."))),
          div(class = "cd-note", style = "margin-top:6px;",
              HTML(paste0("Upload limit in this build: <strong>",
                          cd_fmt_bytes(MAX_UPLOAD_MB * 1024^2),
                          "</strong>. Raise it with ",
                          "<code>TETONDAVIS_MAX_UPLOAD_MB</code>."))),
          div(class = "cd-small cd-dim", style = "margin-top:8px;",
              HTML(paste0("Per-tile images are skipped on the way out of a ",
                          "ZIP, so a multi-gigabyte run folder extracts to ",
                          "the few files that matter.")))
      )
    ),

    fluidRow(tableBoxUI(ns("vrep"), "Validation report", width = 12)),
    fluidRow(uiOutput(ns("loaded"))),
    uiOutput(ns("design_ui"))
  )
}


dataServer <- function(id, shared, registry, goto) {
  moduleServer(id, function(input, output, session) {

    vrep_r  <- reactiveVal(NULL)
    stage_d <- file.path(tempdir(),
                         paste0("cd_up_", substr(session$token, 1, 10)))

    # ---- the panel that changes with the route ---------------------
    output$route_panel <- renderUI({
      ns <- session$ns
      switch(input$route %|% "example",

        example = {
          ids <- cd_example_ids()
          labs <- vapply(ids, function(i) cd_example_info(i)$label, "")
          tagList(
            radioButtons(ns("example_id"), "Which example", width = "100%",
                         choices = stats::setNames(ids, labs),
                         selected = isolate(input$example_id) %||% cd_example_default()),
            uiOutput(ns("example_state"))
          )
        },

        zip = tagList(
          fileInput(ns("zip"), "Cells2Stats folder, zipped",
                    accept = c(".zip", "application/zip"), width = "100%",
                    placeholder = "no archive chosen"),
          div(class = "cd-small cd-dim",
              paste0("Zip the run folder itself or its parent -- members are ",
                     "found at any depth, and the shallowest copy of each ",
                     "wins so a stray backup cannot shadow the real file."))
        ),

        files = tagList(
          fileInput(ns("files"), "Select the files (several at once)",
                    multiple = TRUE, width = "100%",
                    placeholder = "no files chosen"),
          div(class = "cd-small cd-dim",
              HTML(paste0("Keep the vendor's file names -- every member is ",
                          "recognised by name. At minimum ",
                          "<code>RawCellStats.parquet</code>; add ",
                          "<code>RunManifest.json</code> to get real well ",
                          "labels and <code>RunStats.json</code> for the ",
                          "vendor's own per-well QC.")))
        )
      )
    })

    # ---- the built-in examples: which one, and where it stands -------
    example_id <- reactive({
      id <- input$example_id %||% ""
      if (id %in% cd_example_ids()) id else cd_example_default()
    })
    ex_tick <- reactiveVal(0)
    output$example_state <- renderUI({
      ex_tick()
      id <- example_id()
      av <- cd_example_available(EXAMPLE_DIR(id), id = id, action = "Validate and load")
      s <- av$status
      if (!is.null(s) && identical(s$state, "downloading")) invalidateLater(1000)
      tagList(
        div(class = if (isTRUE(av$ok)) "cd-note cd-good" else "cd-note cd-warn",
            HTML(av$msg), if (!is.null(s)) cd_example_progress_bar(s)),
        div(class = "cd-small cd-dim", style = "margin-top:8px;",
            HTML(htmltools::htmlEscape(cd_example_caption(id))))
      )
    })

    # ---- an example chosen before it is on this computer ------------
    # Validate and load (or the front page's example button) with an
    # example that is not here starts its download and waits for it, the
    # way VisiumFlow and GeomxFlow fetch theirs: the example box shows
    # the download's progress bar, the bottom-right notification its
    # percentage, and the run loads by itself when the download is done.
    # The download is a row of its own in the Run Log, from the click to
    # the end of the download; the load that follows is another.
    ex_wait <- reactiveVal(NULL)
    end_wait <- function(w, failed = NULL, note = NULL) {
      try(w$prog$close(), silent = TRUE)
      if (!is.null(failed)) { w$rec$failed <- TRUE; w$rec$fail_msg <- failed }
      if (!is.null(note)) w$rec$note <- note
      .cd_action_close(session, w$rec)
      ex_wait(NULL)
    }
    wait_for_example <- function(id) {
      s <- cd_example_status(id)
      if (s$state %in% c("missing", "failed")) s <- cd_example_download(id, force_retry = TRUE)
      if (!identical(s$state, "downloading"))
        stop(if (identical(s$state, "unavailable")) "no download address is set for the example data"
             else paste("the example data could not be downloaded:", s$error %||% s$state))
      w <- isolate(ex_wait())
      if (!is.null(w) && identical(w$id, id)) return(invisible(w))
      if (!is.null(w)) end_wait(w, note = "another example was chosen; this one goes on downloading")
      info <- cd_example_info(id)
      rec <- .cd_action_new(length(session$userData$cd_actions) + 1L, "",
                            sprintf("Download the example data (%s)", info$short %||% id),
                            unname(CD_TAB_LABELS[["data"]]), kind = "download")
      runlog_note(shared, sprintf("example data: downloading %s (%s) from %s", info$file %||% id,
                                  cd_fmt_bytes(info$bytes %||% NA), info$url), level = "LOAD")
      prog <- shiny::Progress$new(session, min = 0, max = 1)
      prog$set(value = 0, message = "Downloading the example data",
               detail = cd_example_progress_text(s))
      w <- list(id = id, rec = rec, prog = prog)
      ex_wait(w)
      bump_example()
      invisible(w)
    }
    # The example's state changed: redraw this page's example box, and
    # tell the front page's card (shared$example_tick).
    bump_example <- function() {
      n <- isolate(ex_tick()) + 1
      ex_tick(n); shared$example_tick <- n
    }
    observe({
      w <- ex_wait(); req(w)
      invalidateLater(1000)
      s <- cd_example_status(w$id)
      if (identical(s$state, "downloading")) {
        w$prog$set(value = if (is.finite(s$frac %||% NA)) s$frac else 0,
                   detail = cd_example_progress_text(s))
        return(invisible())
      }
      isolate({
        bump_example()
        if (!identical(s$state, "installed")) {
          msg <- paste("the example data could not be downloaded:", s$error %||% s$state)
          end_wait(w, failed = msg)
          runlog_note(shared, msg, level = "FAIL")
          mark_failed(session, msg)
          showNotification(HTML(paste0(
            "<strong>The example data could not be downloaded.</strong><br/>",
            htmltools::htmlEscape(s$error %||% ""), "<br/>The example box on Data Upload says ",
            "how to install it by hand.")), type = "error", duration = 30)
          return(invisible())
        }
        end_wait(w)
        runlog_note(shared, sprintf("example data: %s is ready in %s", w$id, s$dir), level = "LOAD")
        report_load(function() cd_action_run(
          sprintf("Load the example run (%s), after its download", cd_example_info(w$id)$short %||% w$id),
          with_runlog(shared, do_load("example", ex = w$id)), session = session))
      })
    })
    # Load an installed example now; download one that is not here, then
    # load it (above).
    choose_example <- function(id) {
      if (identical(cd_example_status(id)$state, "installed"))
        return(report_load(function() with_runlog(shared, do_load("example", ex = id))))
      ok <- tryCatch({ wait_for_example(id); TRUE }, error = function(e) {
        msg <- conditionMessage(e)
        runlog_note(shared, msg, level = "FAIL"); mark_failed(session, msg)
        showNotification(HTML(paste0("<strong>Could not load the example.</strong><br/>",
                                     htmltools::htmlEscape(msg))), type = "error", duration = 20)
        FALSE
      })
      if (isTRUE(ok))
        showNotification(paste("The example data is downloading -- please wait until it completes.",
                               "The run loads by itself when it is done; the example box on Data",
                               "input shows how far it has got."), type = "message", duration = 12)
      invisible(ok)
    }

    # ---- locate the members for the chosen route -------------------
    locate <- function(route, progress = NULL, ex = NULL) {
      switch(route,
        example = {
          id <- ex %||% example_id()
          av <- cd_example_available(EXAMPLE_DIR(id), id = id)
          if (!isTRUE(av$ok)) {
            s <- av$status
            stop(switch(s$state %||% "",
              downloading = sprintf(paste("the example data is still downloading%s -- please",
                                          "wait until it completes"),
                                    if (is.finite(s$frac %||% NA)) sprintf(" (%.0f%%)", 100 * s$frac) else ""),
              failed = paste("the example data could not be downloaded:", s$error),
              "the example data is not on this computer yet -- press Validate and load to download it"))
          }
          cd_locate_bundle(EXAMPLE_DIR(id))
        },
        zip = {
          if (is.null(input$zip))
            stop("choose a .zip first, or switch to the built-in example")
          cd_unzip_bundle(input$zip$datapath, progress = progress)
        },
        files = {
          if (is.null(input$files))
            stop("choose the files first, or switch to the built-in example")
          cd_note(progress, sprintf("staging %d uploaded file(s)",
                                    nrow(input$files)))
          cd_locate_bundle(cd_stage_upload_files(
            input$files$name, input$files$datapath, stage_d))
        },
        stop("unknown input route: ", route)
      )
    }

    src_label <- function(route, ex = NULL) switch(route,
      example = paste0("built-in example (", cd_example_run(ex %||% example_id()), ")"),
      zip     = paste0("upload: ", input$zip$name %|% "archive.zip"),
      files   = sprintf("upload: %d file(s)", nrow(input$files)),
      route)

    # ---- validate, then load ---------------------------------------
    do_load <- function(route, ex = NULL) {
      if (identical(route, "example")) ex <- ex %||% example_id()
      cap <- suppressWarnings(as.numeric(input$cap %|% "0"))
      if (!is.finite(cap) || cap <= 0) cap <- NULL

      withProgress(message = cd_progress_msg("data", "Read the run"), value = 0.05, {
        note <- function(msg) {
          incProgress(0.08, detail = msg)
          runlog_note(shared, msg, level = "LOAD")
        }

        found <- locate(route, progress = note, ex = ex)

        note("checking which files are present")
        vrep <- cd_validate_bundle(found, source_label = src_label(route, ex))
        vrep_r(vrep)
        if (!isTRUE(attr(vrep, "ok"))) {
          miss <- vrep$File[vrep$Status == "MISSING"]
          stop("cannot load -- missing: ", paste(miss, collapse = ", "),
               ". The validation report below lists what each file is for.")
        }

        run <- cd_load_run(found, max_cells = cap,
                           source_label = src_label(route, ex), progress = note)
        run$name <- if (route == "example") cd_example_label(ex) else
                    tools::file_path_sans_ext(basename(
                      input$zip$name %|% "uploaded run"))

        # A design table inside the upload is applied before the run is
        # handed to the other tabs, so nothing is ever computed on the
        # manifest's labels first. One that cannot be applied leaves the
        # manifest's labels in force and says why, rather than failing
        # the load: the run itself is fine.
        design_note(NULL)
        if (!is.null(found$design)) {
          note("applying the design table that came with the run")
          pal <- if (!is.null(found$palette))
            tryCatch(cd_read_palette(found$palette), error = function(e) NULL)
          out <- tryCatch(cd_apply_design(run, cd_read_design(found$design),
                                          source = basename(found$design),
                                          palette = pal),
                          error = function(e) e)
          if (inherits(out, "error")) {
            design_note(paste0("The design table in the upload (",
                               basename(found$design), ") was not applied: ",
                               conditionMessage(out)))
            runlog_note(shared, paste("design not applied:", conditionMessage(out)),
                        level = "FAIL")
          } else {
            run <- out
            runlog_note(shared, paste("design applied:", cd_design_phrase(run)),
                        level = "LOAD")
          }
        }
        # A contrast list inside the upload pre-fills the batch
        # comparisons page. Read here so a malformed one is reported at
        # load, beside the file that carried it.
        if (!is.null(found$contrasts)) {
          ctl <- tryCatch(cd_read_contrasts(found$contrasts), error = function(e) e)
          if (inherits(ctl, "error"))
            runlog_note(shared, paste0("contrast list ", basename(found$contrasts),
                                       " not read: ", conditionMessage(ctl)), level = "FAIL")
          else {
            run$contrasts <- ctl
            attr(run$contrasts, "source") <- basename(found$contrasts)
            runlog_note(shared, sprintf("contrast list: %d contrast(s) from %s",
                                        nrow(ctl), basename(found$contrasts)), level = "LOAD")
          }
        }
        run <- stage_mark(run, "load")
        runlog_note(shared, sprintf("loaded %s cells x %s columns from %s",
                                    cd_n(run$n_cells), cd_n(run$n_cols),
                                    run$source))
        # Last, after the final line: a cancel (Run Log) can only stop the
        # load before the run is handed to the other pages, never after.
        shared$cd <- run
        run
      })
    }

    # Run a load (`fun`), saying how it went: on the page, in the Run Log
    # and in a notification.
    report_load <- function(fun) {
      ok <- tryCatch({ fun(); TRUE },
        error = function(e) {
          # Cancelled from the Run Log: already reported, nothing loaded.
          if (cd_is_cancel(e)) return(NA)
          msg <- conditionMessage(e)
          runlog_note(shared, paste("load failed:", msg), level = "FAIL")
          mark_failed(session, msg)
          showNotification(HTML(paste0("<strong>Could not load the run.</strong><br/>",
                                       htmltools::htmlEscape(msg))),
                           type = "error", duration = 20)
          FALSE
        })
      if (isTRUE(ok)) {
        mark_done(session)
        showNotification(sprintf("Loaded %s cells. Quality Control is ready.",
                                 cd_n(nrow(shared$cd$dt))),
                         type = "message", duration = 8)
      }
      invisible(ok)
    }

    observeEvent(input$go, {
      route <- input$route %|% "example"
      if (identical(route, "example")) return(choose_example(example_id()))
      # An upload loaded while an example downloads: the download goes on,
      # for later, but the example will not replace this run when it lands.
      w <- ex_wait()
      if (!is.null(w)) end_wait(w, note = paste("an upload was loaded meanwhile; the example",
                                                "goes on downloading, for later"))
      report_load(function() with_runlog(shared, do_load(route)))
    })

    # The front page's example button lands here, so the two entry points
    # share this one code path rather than each having their own idea of
    # how a run is loaded. A run already loaded is not replaced from the
    # front page; Validate and load here does that.
    observeEvent(shared$autoload_example, {
      req(shared$autoload_example)
      if (!is.null(shared$cd)) {
        showNotification(paste("A run is already loaded. To replace it with the example,",
                               "press Validate and load with the built-in example chosen."),
                         type = "message", duration = 10)
        return(invisible())
      }
      a <- shared$autoload_example
      id <- if (is.list(a) && !is.null(a$id) && a$id %in% cd_example_ids()) a$id else cd_example_default()
      updateRadioButtons(session, "route", selected = "example")
      choose_example(id)
    }, ignoreInit = TRUE)

    # ---- validation report -----------------------------------------
    # Shown before any load has been attempted too, as the format's
    # file list: what is required, what is optional, what each adds.
    vrep_df <- reactive({
      v <- vrep_r()
      if (is.null(v)) {
        sp <- cd_bundle_spec()
        v <- data.frame(File = sp$label,
                        Pattern = sub("^\\^", "", sub("\\$$", "", sp$rx)),
                        Role = sp$role, Status = "not checked yet",
                        Detail = sp$gives, stringsAsFactors = FALSE)
      }
      v
    })
    tableBoxServer("vrep", vrep_df, registry, "validation_report")

    # ---- what actually loaded --------------------------------------
    output$loaded <- renderUI({
      cd <- shared$cd
      ns <- session$ns
      if (is.null(cd))
        return(box(width = 12, status = "warning", solidHeader = TRUE,
                   title = "Nothing loaded yet",
                   div(class = "cd-note",
                       HTML(paste0("Pick a route above and press ",
                                   "<strong>Validate and load</strong>. The ",
                                   "analysis tabs stay greyed out until a run ",
                                   "is in memory.")))))
      tagList(
        box(width = 5, status = "primary", solidHeader = TRUE,
            title = "Run loaded",
            tableOutput(ns("summary")),
            # Which assays the run holds, and plainly which it does not: a
            # run with no RNA panel shows none anywhere, and the pages
            # cannot say why on their own.
            local({
              an <- cd_assay_note(cd)
              div(class = "cd-note", style = "margin-bottom:8px;",
                  HTML(paste0(
                    "<strong>Assays in this run:</strong> ",
                    if (length(an$have)) paste(htmltools::htmlEscape(an$have), collapse = ", ")
                    else "none with two or more targets", ".",
                    if (length(an$missing)) sprintf(paste0(
                      " <strong>No %s panel in this run</strong>, so none appears on",
                      " the analysis pages. A run that carries one shows it here, and",
                      " every assay picker ticks it by default."),
                      paste(an$missing, collapse = " or ")) else "")))
            }),
            if (isTRUE(cd$subsampled))
              div(class = "cd-note cd-warn",
                  HTML(paste0("<strong>This is a stratified subsample.</strong> ",
                              "Proportional within every well, so the design ",
                              "is intact, but absolute cell counts are not the ",
                              "run's. Reload with <em>All cells</em> for ",
                              "count-level work."))),
            actionButton(ns("to_qc"), "Continue to Quality Control",
                         icon = icon("arrow-right", verify_fa = FALSE),
                         class = "btn-default btn-block")
        ),
        box(width = 7, status = "info", solidHeader = TRUE,
            title = "Wells in this run", collapsible = TRUE,
            div(style = "max-height:420px;overflow:auto;",
                tableOutput(ns("wells"))))
      )
    })

    output$summary <- renderTable(
      { req(shared$cd); cd_load_summary(shared$cd) },
      colnames = FALSE, spacing = "xs", width = "100%")

    output$wells <- renderTable({
      req(shared$cd)
      w <- as.data.frame(shared$cd$wells)
      keep <- intersect(c("Well", "WellLabel", "OldLabel", "Stim", "TimeH",
                          "Rep", "Replicate", "CellType", "Cells"), names(w))
      w <- w[order(w$Well), keep, drop = FALSE]
      w$Cells <- cd_n(w$Cells)
      w
    }, spacing = "xs", width = "100%", align = "l")

    observeEvent(input$to_qc, goto("qc"))

    # ================================================================
    # The experimental design (R/01b_design.R).
    # ================================================================
    design_note <- reactiveVal(NULL)

    # The design section is rebuilt on a new load only. Rebuilt on every
    # write to the run -- applying the design is one -- it would empty
    # the file inputs the user just filled.
    load_key <- reactiveVal(NULL)
    observe({
      k <- if (is.null(shared$cd)) NULL else sub(":.*$", "", cd_labels_key(shared$cd))
      if (!identical(k, isolate(load_key()))) load_key(k)
    })

    output$design_ui <- renderUI({
      if (is.null(load_key())) return(NULL)
      ns <- session$ns
      tagList(
        fluidRow(
          box(width = 12, status = "primary", solidHeader = TRUE,
              title = "Sample sheet: the group details of every well", collapsible = TRUE,
              div(class = "cd-note",
                  HTML(paste0(
                    "One row per well. <strong>Click a cell and type</strong>: ",
                    "<kbd>Enter</kbd> saves it and moves down, <kbd>Tab</kbd> moves ",
                    "right, <kbd>Esc</kbd> cancels. Give each well its ",
                    "<strong>condition</strong> (its group) and <strong>replicate</strong>, ",
                    "and add a column for anything else you know -- treatment, time, ",
                    "dose, cell line, batch. <strong>From Excel:</strong> copy a column ",
                    "of values and paste it into the first cell (the cells below are ",
                    "filled), or copy a whole table with a Well column and paste it ",
                    "into any cell (the sheet is filled well by well). To give many ",
                    "wells the same value, use <strong>Fill</strong>. Nothing changes ",
                    "until you press <strong>Apply the sample sheet</strong>; it then ",
                    "works exactly as uploading a design table below does: the plate ",
                    "map and the mismatch report update, and results computed on the ",
                    "old labels are cleared and named. Well, manifest label and cell ",
                    "count describe the run and cannot be edited (grey)."))),
              fluidRow(style = "margin-top:10px;",
                column(3, textInput(ns("sheet_newcol"), NULL,
                                    placeholder = "New column, e.g. Treatment")),
                column(2, actionButton(ns("sheet_addcol"), "Add column",
                                       icon = icon("plus"), class = "btn-default btn-block")),
                column(2, actionButton(ns("sheet_reset"), "Reset to the manifest",
                                       icon = icon("rotate-left", verify_fa = FALSE),
                                       class = "btn-default btn-block")),
                column(2, downloadButton(ns("sheet_dl"), "Download the sheet (CSV)",
                                         class = "btn-default btn-block")),
                column(3, cd_run_button(ns("sheet_apply"), "Apply the sample sheet"))),
              uiOutput(ns("fill_ui")),
              div(class = "cd-sheet", DT::DTOutput(ns("sheet"))),
              uiOutput(ns("sheet_status")))),
        fluidRow(
          box(width = 12, status = "primary", solidHeader = TRUE,
              title = "Experimental design from a file (optional)", collapsible = TRUE,
              fluidRow(
                column(5,
                  fileInput(ns("design"), "Design table (CSV, TSV or XLSX)",
                            accept = c(".csv", ".tsv", ".txt", ".xlsx"),
                            width = "100%", placeholder = "none -- manifest labels in use"),
                  fileInput(ns("palette"), "Condition colours (optional, JSON or CSV)",
                            accept = c(".json", ".csv"), width = "100%",
                            placeholder = "app palette"),
                  uiOutput(ns("design_runs")),
                  fluidRow(
                    column(6, cd_run_button(ns("apply_design"), "Apply the design")),
                    column(6, actionButton(ns("drop_design"), "Use the manifest's labels",
                                           icon = icon("rotate-left", verify_fa = FALSE),
                                           class = "btn-default btn-block"))),
                  checkboxInput(ns("design_labels"), "Show labels on the plate figures",
                                value = TRUE)),
                column(7,
                  div(class = "cd-note",
                      HTML(paste0(
                        "The run manifest's <code>WellLabel</code> decides which ",
                        "condition each well belongs to, everywhere in the app. ",
                        "When it is wrong -- labels entered down the plate's ",
                        "columns while the conditions run across its rows, or a ",
                        "replicate number baked into every label so no two wells ",
                        "share a condition -- every condition-level result is ",
                        "computed on the wrong groups. A design table replaces ",
                        "the labels: one row per well with at least a well and a ",
                        "condition column; replicate, plate, cell type, a colour ",
                        "and any further covariates are optional. A <code>run</code> ",
                        "column lets one table describe several runs.<br/><br/>",
                        "Results computed on the old labels -- differential ",
                        "analysis, phospho contrasts, the integrative, spatial ",
                        "and morphology pages, and markers tested on a well-level ",
                        "grouping -- are cleared when a design is applied, and ",
                        "the cleared steps are named. A design file inside the ",
                        "uploaded zip (<code>design.csv</code>) is applied on load."))),
                  uiOutput(ns("design_status"))))
          )),
        fluidRow(
          plotBoxUI(ns("platemap"), "Plate map", height = "430px", width = 6),
          plotBoxUI(ns("mismatch"), "Manifest labels against the design",
                    height = "430px", width = 6)),
        fluidRow(
          tableBoxUI(ns("mismatch_tab"), "Label mismatch", width = 6),
          tableBoxUI(ns("design_tab"), "Design in force, per well", width = 6))
      )
    })

    design_in <- reactive({
      f <- input$design
      if (is.null(f)) return(NULL)
      tryCatch(cd_read_design(f$datapath, f$name), error = function(e) e)
    })
    palette_in <- reactive({
      f <- input$palette
      if (is.null(f)) return(NULL)
      tryCatch(cd_read_palette(f$datapath, f$name), error = function(e) e)
    })

    # A table describing several runs asks which rows are this run's,
    # with the best match preselected and the reason shown.
    output$design_runs <- renderUI({
      d <- design_in()
      if (is.null(d) || inherits(d, "error") || is.null(d$Run)) return(NULL)
      runs <- unique(d$Run)
      if (length(runs) < 2L) return(NULL)
      mr <- tryCatch(cd_design_match_run(isolate(shared$cd), d),
                     error = function(e) NULL)
      lab <- if (is.null(mr)) runs else stats::setNames(runs, vapply(runs, function(r) {
        s <- mr$scores[mr$scores$Run == r, ]
        sprintf("%s  (%s%s)", r,
                if (isTRUE(s$Covers)) "covers every well" else "misses wells",
                if (is.finite(s$LabelAgreement %||% NA))
                  sprintf(", %.0f%% of its old labels match", 100 * s$LabelAgreement) else "")
      }, character(1)))
      selectInput(session$ns("design_run"), "Rows describing this run",
                  choices = lab, selected = mr$run %||% runs[1], width = "100%")
    })

    observeEvent(input$apply_design, {
      d <- design_in()
      if (is.null(d)) { cd_notify("Choose a design table first.", "warning"); return() }
      if (inherits(d, "error")) {
        design_note(paste("The design table could not be read:", conditionMessage(d)))
        cd_notify(design_note(), "error"); return()
      }
      pal <- palette_in()
      if (inherits(pal, "error")) {
        design_note(paste("The colour file could not be read:", conditionMessage(pal)))
        cd_notify(design_note(), "error"); return()
      }
      run_rows <- if (!is.null(d$Run) && length(unique(d$Run)) > 1L)
        input$design_run else NULL
      out <- with_runlog(shared, tryCatch(cd_apply_design(shared$cd, d, run = run_rows,
                                                          source = input$design$name,
                                                          palette = pal),
                                          error = function(e) e))
      if (inherits(out, "error")) {
        design_note(paste("The design was not applied:", conditionMessage(out)))
        runlog_note(shared, design_note(), level = "FAIL")
        cd_notify(design_note(), "error"); return()
      }
      shared$cd <- out
      design_note(NULL)
      runlog_note(shared, paste("design applied:", cd_design_phrase(out)), level = "LOAD")
      cl <- out$design$cleared
      cd_notify(paste0("Design applied: ", nlevels(out$wells$Group), " condition(s).",
                       if (length(cl)) paste0(" Cleared, because they were computed",
                                              " on the old labels: ",
                                              paste(cl, collapse = ", "), ".") else ""),
                "message")
    })

    observeEvent(input$drop_design, {
      if (!cd_has_design(shared$cd)) {
        cd_notify("The manifest's labels are already in use.", "message"); return()
      }
      out <- cd_remove_design(shared$cd)
      shared$cd <- out
      runlog_note(shared, "design removed: manifest labels restored", level = "LOAD")
      cl <- out$design$cleared
      cd_notify(paste0("Manifest labels restored.",
                       if (length(cl)) paste0(" Cleared: ", paste(cl, collapse = ", "), ".")
                       else ""), "message")
    })

    output$design_status <- renderUI({
      cd <- shared$cd; if (is.null(cd)) return(NULL)
      msg <- design_note()
      tagList(
        if (!is.null(msg)) div(class = "cd-note cd-warn", style = "margin-top:8px;",
                               htmltools::htmlEscape(msg)),
        div(class = if (cd_has_design(cd)) "cd-note cd-good" else "cd-note",
            style = "margin-top:8px;",
            HTML(paste0("<strong>In force:</strong> ",
                        htmltools::htmlEscape(cd_design_phrase(cd)),
                        if (length(cd$design$cleared))
                          paste0("<br/><strong>Cleared on the last change:</strong> ",
                                 htmltools::htmlEscape(paste(cd$design$cleared,
                                                             collapse = ", ")))
                        else "",
                        if (length(cd$design$absent))
                          paste0("<br/>Design rows for wells this run does not ",
                                 "have (ignored): ",
                                 htmltools::htmlEscape(paste(cd$design$absent,
                                                             collapse = ", ")))
                        else ""))))
    })

    # ---- the sample sheet ---------------------------------------------
    # Filled in from the labels in force on every new load and after any
    # design change (from a file, from this sheet, or removed) -- keyed on
    # the labels key, so the other tabs writing to the run do not reset a
    # sheet the user is part-way through.
    sheet <- reactiveVal(NULL)
    sheet_shape <- reactiveVal(0L)     # bumped when rows or columns change
    sheet_note <- reactiveVal(NULL)
    sheet_key <- reactiveVal(NULL)
    observe({
      k <- if (is.null(shared$cd)) NULL else cd_labels_key(shared$cd)
      if (!identical(k, isolate(sheet_key()))) sheet_key(k)
    })
    observeEvent(sheet_key(), {
      sheet(cd_sample_sheet(isolate(shared$cd)))
      sheet_shape(isolate(sheet_shape()) + 1L)
    }, ignoreNULL = FALSE)

    # The table lives in the browser (server = FALSE), every well on one
    # scrolling page. Served from the server, each saved cell made the
    # server redraw the table, and the redraw closed whatever cell the
    # user had opened next: typing down a column lost every other value
    # (found driving the page in Firefox). The keyboard -- a click opens a
    # cell with its text selected, Enter saves and moves down, Tab right,
    # Esc cancels, a pasted block goes to the server -- is
    # www/tetondavis.js, on the .cd-sheet container.
    output$sheet <- DT::renderDT({
      sheet_shape()
      s <- isolate(sheet()); req(s)
      locked <- which(names(s) %in% CD_SHEET_LOCKED) - 1L
      DT::datatable(s, rownames = FALSE, selection = "none", class = "cell-border compact",
                    editable = list(target = "cell", disable = list(columns = locked)),
                    options = list(paging = FALSE, dom = "ti", scrollX = TRUE,
                                   scrollY = if (nrow(s) > 16L) "560px" else NULL,
                                   scrollCollapse = TRUE, ordering = FALSE,
                                   language = list(info = "_TOTAL_ wells"),
                                   columnDefs = list(list(className = "cd-locked",
                                                          targets = locked))))
    }, server = FALSE)

    observeEvent(input$sheet_cell_edit, {
      info <- input$sheet_cell_edit
      s <- sheet(); req(s)
      col <- names(s)[info$col + 1L]
      if (!length(col) || is.na(col) || col %in% CD_SHEET_LOCKED) {
        sheet_shape(sheet_shape() + 1L)            # redraw what the run has
        cd_notify(sprintf("%s describes the run and cannot be edited.", col %||% "That column"),
                  "warning")
        return()
      }
      s[info$row, col] <- trimws(as.character(info$value))
      sheet(s)          # the browser already shows the new value: no redraw
    })

    # A block pasted from a spreadsheet (several cells, or a table with a
    # Well column), sent by the browser with the cell it landed on.
    observeEvent(input$sheet_paste, {
      p <- input$sheet_paste; s <- sheet(); req(s, p$text)
      out <- tryCatch(cd_sheet_paste(s, row = as.integer(p$row), col = as.integer(p$col) + 1L,
                                     text = p$text), error = function(e) e)
      if (inherits(out, "error")) {
        cd_notify(paste("Not pasted:", sub("^\\[TetonFlow\\] *", "", conditionMessage(out))), "error")
        return()
      }
      sheet(out$sheet); sheet_shape(sheet_shape() + 1L)
      runlog_note(shared, paste("sample sheet: pasted", out$what, "(not yet applied)"), level = "DESIGN")
      cd_notify(sprintf("Pasted %s. Press Apply the sample sheet to use it.", out$what), "message")
    })

    # ---- Fill: one value into one column for many wells -------------------------
    output$fill_ui <- renderUI({
      sheet_shape(); s <- isolate(sheet()); req(s)
      ns <- session$ns
      ed <- cd_sheet_editable(s)
      col0 <- isolate(input$fill_col)
      if (is.null(col0) || !col0 %in% ed) col0 <- if ("Condition" %in% ed) "Condition" else ed[[1]]
      fluidRow(class = "cd-fill-row",
        column(2, selectInput(ns("fill_col"), "Fill the column", choices = ed, selected = col0)),
        column(3, textInput(ns("fill_val"), "with the value", value = isolate(input$fill_val) %||% "",
                            placeholder = "e.g. Treated")),
        column(5, selectizeInput(ns("fill_wells"), "for the wells", choices = cd_sheet_well_choices(s),
                                 multiple = TRUE,
                                 options = list(plugins = list("remove_button"),
                                                placeholder = paste("All wells, a plate row or column,",
                                                                    "a manifest group, or single wells")))),
        column(2, div(class = "cd-fill-go",
                      actionButton(ns("fill_go"), "Fill", icon = icon("fill-drip", verify_fa = FALSE),
                                   class = "btn-default btn-block"))))
    })

    observeEvent(input$fill_go, {
      s <- sheet(); req(s)
      w <- cd_sheet_resolve_wells(s, input$fill_wells)
      if (!length(w)) { cd_notify("Pick the wells to fill first.", "warning"); return() }
      col <- input$fill_col %||% ""; val <- trimws(input$fill_val %||% "")
      out <- tryCatch(cd_sheet_fill(s, col, val, w), error = function(e) e)
      if (inherits(out, "error")) {
        cd_notify(sub("^\\[TetonFlow\\] *", "", conditionMessage(out)), "error"); return()
      }
      sheet(out); sheet_shape(sheet_shape() + 1L)
      updateSelectizeInput(session, "fill_wells", selected = character(0))
      msg <- sprintf("%s set to '%s' in %d well(s): %s", col, val, length(w),
                     paste(utils::head(w, 12), collapse = ", "))
      runlog_note(shared, paste("sample sheet:", msg, "(not yet applied)"), level = "DESIGN")
      cd_notify(paste0(msg, ". Press Apply the sample sheet to use it."), "message")
    })

    observeEvent(input$sheet_addcol, {
      s <- sheet(); req(s)
      nm <- trimws(input$sheet_newcol %||% "")
      if (!nzchar(nm)) { cd_notify("Type a name for the new column first.", "warning"); return() }
      if (tolower(nm) %in% tolower(names(s))) {
        cd_notify(sprintf("There is already a column called %s.", nm), "warning"); return()
      }
      s[[nm]] <- ""
      sheet(s); sheet_shape(sheet_shape() + 1L)
      updateTextInput(session, "sheet_newcol", value = "")
      runlog_note(shared, sprintf("sample sheet: column '%s' added", nm), level = "DESIGN")
    })

    # Back to the manifest's own labels, whatever is applied; nothing
    # changes in the run until the sheet is applied.
    observeEvent(input$sheet_reset, {
      sheet(cd_sample_sheet(shared$cd, from = "manifest")); sheet_shape(sheet_shape() + 1L)
      sheet_note(NULL)
      runlog_note(shared, "sample sheet reset to the manifest's labels (not yet applied)",
                  level = "DESIGN")
    })

    output$sheet_dl <- downloadHandler(
      filename = function() sprintf("sample_sheet_%s.csv", format(Sys.time(), "%Y%m%d_%H%M%S")),
      content = cd_log_download("download the sample sheet", function(file)
        utils::write.csv(sheet() %||% data.frame(), file, row.names = FALSE)))

    observeEvent(input$sheet_apply, {
      s <- sheet()
      if (is.null(s)) { cd_notify("Load a run first.", "warning"); return() }
      out <- with_runlog(shared, tryCatch(
        cd_apply_design(shared$cd, cd_sheet_to_design(s), source = "sample sheet"),
        error = function(e) e))
      if (inherits(out, "error")) {
        sheet_note(paste("The sample sheet was not applied:", conditionMessage(out)))
        runlog_note(shared, sheet_note(), level = "FAIL")
        cd_notify(sheet_note(), "error"); return()
      }
      shared$cd <- out
      sheet_note(NULL)
      runlog_note(shared, paste("design applied from the sample sheet:", cd_design_phrase(out)),
                  level = "LOAD")
      cl <- out$design$cleared
      cd_notify(paste0("Sample sheet applied: ", nlevels(out$wells$Group), " condition(s).",
                       if (length(cl)) paste0(" Cleared, because they were computed on the",
                                              " old labels: ", paste(cl, collapse = ", "), ".")
                       else ""), "message")
    })

    output$sheet_status <- renderUI({
      n <- sheet_note()
      cd <- shared$cd
      if (!is.null(n)) return(div(class = "cd-note cd-warn", style = "margin-top:8px;", n))
      if (is.null(cd)) return(NULL)
      pd <- cd_sheet_pending(sheet(), cd)
      tagList(
        if (pd[["cells"]] > 0L)
          div(class = "cd-note cd-pending", style = "margin-top:8px;",
              HTML(sprintf(paste("<strong>Edited, not yet applied:</strong> %d cell(s) in %d",
                                 "well(s). Press <strong>Apply the sample sheet</strong> to use",
                                 "them; until then every page uses the labels in force."),
                           pd[["cells"]], pd[["wells"]]))),
        div(class = "cd-small cd-dim", style = "margin-top:8px;",
            if (cd_has_design(cd)) sprintf("In force: %s.", cd_design_phrase(cd))
            else "In force: the manifest's labels (no design applied)."))
    })

    show_dlab <- reactive(isTRUE(input$design_labels %|% TRUE))
    plotBoxServer("platemap", function() cd_plate_map_plot(shared$cd, labels = show_dlab()),
                  registry, "design_plate_map")
    plotBoxServer("mismatch", function() cd_label_mismatch_plot(shared$cd, labels = show_dlab()),
                  registry, "design_label_mismatch")

    # With no design applied, both tables show the labels the app is
    # using -- each manifest group as one condition -- and say so, rather
    # than a one-line note: what is in use is worth seeing before
    # deciding whether a design is needed.
    tableBoxServer("mismatch_tab", function() {
      cd <- shared$cd
      mm <- cd$design$mismatch
      none <- is.null(mm) || !nrow(mm)
      if (none) mm <- cd_manifest_groups(cd)
      if (is.null(mm) || !nrow(mm))
        return(data.frame(note = "Load a run to see its labels."))
      data.frame(`Manifest group` = mm$OldGroup, Condition = mm$Condition,
                 Wells = mm$Wells, Cells = mm$Cells,
                 `% of manifest group` = round(mm$PctOfOldGroup, 1),
                 `Well list` = mm$WellList,
                 Source = if (none) "manifest (no design applied)" else
                   paste("design:", cd$design$source %||% "design table"),
                 check.names = FALSE)
    }, registry, "label_mismatch")

    tableBoxServer("design_tab", function() {
      cd <- shared$cd
      if (is.null(cd)) return(data.frame(note = "Load a run to see its wells."))
      if (!cd_has_design(cd)) {
        w <- as.data.frame(cd$wells)
        keep <- intersect(c("Well", "WellLabel", "Replicate", "Cells", "TimeH", "CellType"), names(w))
        out <- w[order(w$Well), keep, drop = FALSE]
        names(out)[names(out) == "WellLabel"] <- "Condition"
        names(out)[names(out) == "TimeH"] <- "Time (h, parsed from the label)"
        out$Source <- "manifest (no design applied)"
        return(out)
      }
      w <- as.data.frame(cd$wells)
      keep <- c("Well", "WellLabel", "Replicate", "OldLabel", "Cells",
                intersect(c("ConditionName", "Plate", "CellType",
                            cd$design$covariates %||% character(0)), names(w)))
      out <- w[order(w$Well), unique(keep), drop = FALSE]
      names(out)[names(out) == "WellLabel"] <- "Condition"
      names(out)[names(out) == "OldLabel"] <- "Manifest label"
      out
    }, registry, "design_wells")

    # What the app made of the input: every column's classification and
    # the panel as parsed. Audit tables, so export-only.
    register_tables(registry, session, list(
      column_classes   = function() cd_column_classes_table(shared$cd),
      panel_annotation = function() cd_panel_table(shared$cd)))
  })
}