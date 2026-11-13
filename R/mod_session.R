# =====================================================================
# TetonFlow :: R/mod_session.R
#
# Session info page.
#
# The question this page answers is "what produced this result, and
# would it produce it again". So it reports the four things that decide
# that and are otherwise invisible: which packages are actually
# installed and at which versions, which settings this deployment has
# overridden, what the run has been through, and what the app has done
# since it started.
#
# It is one of the three pages that work with nothing loaded (home,
# data input, this one) -- a deployment that will not load a file is
# exactly when somebody needs to read the environment.
#
# The run log used to be shown here; it now lives, with a live console
# and the timing of every click, on the Run Log page (mod_runlog.R).
# The run log was included because a long step's own account of itself
# is the only record of a run that failed halfway, and it is the first
# thing to ask for when someone reports that a tab did nothing.
# =====================================================================

sessionUI <- function(id) {
  ns <- NS(id)
  tagList(

    # The Session Info page of the other five apps (XeniumFlow's layout): the
    # R version, the main package and the memory in use, then the R session
    # and its download (R/davis_common.R).
    davis_session_value_boxes_ui(ns),
    fluidRow(
      box(width = 12, status = "primary", solidHeader = TRUE, title = "R session", collapsible = TRUE,
          div(class = "cd-result-actions",
              shinyWidgets::downloadBttn(ns("dlinfo"), "Download session-info.txt", style = "unite",
                                         color = "primary", size = "sm")),
          withSpinner(verbatimTextOutput(ns("sinfo"), placeholder = TRUE), type = 4))
    ),

    fluidRow(
      box(width = 6, status = "primary", solidHeader = TRUE,
          title = "This application",
          uiOutput(ns("identity"))),
      box(width = 6, status = "primary", solidHeader = TRUE,
          title = "This session",
          uiOutput(ns("runtime")))
    ),

    fluidRow(
      .cd_box_kind(box(width = 12, status = "primary", solidHeader = TRUE, collapsible = TRUE,
          title = "What this run has been through",
          div(class = "cd-note",
              cd_wrap(paste(
                "Recorded by each page as it finishes, with the",
                "parameters it used. \"ran, nothing to show\" means the",
                "step executed and had no result to give -- which is a",
                "statement about the data, not a failure. Every click, with",
                "its start, finish and settings, is on the Run Log page."), 150)),
          uiOutput(ns("stagenote")),
          DT::DTOutput(ns("stages"))), "table")
    ),

    fluidRow(
      tableBoxUI(ns("pkgs"), "Packages", width = 6),
      tableBoxUI(ns("env"), "Settings overridden in this deployment",
                 width = 6)
    )
  )
}


sessionServer <- function(id, shared, registry, goto) {
  moduleServer(id, function(input, output, session) {
    # the value boxes sit in the page's own namespace (davis_session_value_boxes_ui)
    davis_session_value_boxes(output, session, "data.table")

    output$identity <- renderUI({
      tagList(
        div(class = "cd-small",
            HTML(paste0("<strong>", .esc(APP_NAME), "</strong> ",
                        .esc(APP_VERSION), "<br/>",
                        .esc(APP_TAGLINE)))),
        div(class = "cd-note", style = "margin-top:10px;",
            HTML(paste0("<strong>Reads:</strong> ", .esc(PLATFORM_NAME),
                        " output, via ", .esc(PLATFORM_TOOL), "."))),
        div(class = "cd-note", style = "margin-top:10px;",
            HTML(paste0("<strong>Cite as:</strong> ",
                        .esc(APP_CITATION)))),
        div(class = "cd-small cd-dim", style = "margin-top:6px;",
            HTML(paste0("app directory: <code>",
                        .esc(APP_DIR), "</code>"))))
    })

    output$runtime <- renderUI({
      # A slow tick, so the idle countdown is live without the page
      # re-rendering constantly. The countdown matters: this app closes
      # itself, and a user should be able to see how long they have.
      invalidateLater(10000, session)
      idle <- tryCatch(cd_idle_seconds(), error = function(e) NA)
      left <- if (isTRUE(IDLE_ENABLED) && is.finite(idle))
        max(0, IDLE_LIMIT_MIN * 60 - idle) else NA
      rows <- c(
        sprintf("R: %s", R.version.string),
        sprintf("platform: %s %s", Sys.info()[["sysname"]],
                Sys.info()[["release"]]),
        sprintf("library: %s", .libPaths()[1]),
        sprintf("threads: %s", tryCatch(data.table::getDTthreads(),
                                        error = function(e) "?")),
        sprintf("uptime: %s", cd_fmt_dur(cd_uptime_seconds())),
        sprintf("sessions open: %d", cd_n_sessions()),
        sprintf("you are visitor #%s of %s", cd_n(shared$visits %||% NA),
                cd_n(cd_visitor_peek())))
      tagList(
        div(class = "cd-small", HTML(paste(vapply(rows, .esc, character(1)),
                                           collapse = "<br/>"))),
        div(class = if (isTRUE(IDLE_ENABLED)) "cd-note" else "cd-note cd-warn",
            style = "margin-top:10px;",
            if (!isTRUE(IDLE_ENABLED))
              cd_wrap(paste("The idle watchdog is disabled in this",
                            "deployment, so the app will not close itself."),
                      96)
            else cd_wrap(sprintf(paste(
              "Idle policy: after %s without interaction the app shows a",
              "notice and shuts down. Idle for %s now%s."),
              cd_idle_phrase(), cd_fmt_dur(idle),
              if (is.finite(left))
                sprintf("; %s left", cd_fmt_dur(left)) else ""), 96)))
    })

    # ---- what ran ---------------------------------------------------
    stages <- reactive({
      cd <- shared$cd
      tb <- cd_stage_table(cd)
      tb[, c("Step", "Outcome", "When", "Parameters")]
    })

    output$stages <- DT::renderDT(
      DT::datatable(stages(), rownames = FALSE,
                    options = list(pageLength = 10, scrollX = TRUE,
                                   dom = "t", ordering = FALSE)))

    output$stagenote <- renderUI({
      if (is.null(shared$cd))
        return(div(class = "cd-note cd-warn",
                   "Nothing is loaded, so no step has run yet."))
      tb <- cd_stage_table(shared$cd)
      done <- sum(tb$Outcome == "done")
      empty <- sum(tb$Outcome == "ran, nothing to show")
      div(class = "cd-small",
          HTML(sprintf(paste("<strong>%d of %d</strong> step(s) done%s."),
                       done, nrow(tb),
                       if (empty) sprintf(", %d ran with nothing to show",
                                          empty) else "")))
    })

    # Both tables are registered, so a bulk export carries the
    # environment its numbers came out of.
    tableBoxServer("pkgs", reactive(cd_pkg_table()), registry,
                   "session_packages")
    tableBoxServer("env", reactive({
      e <- cd_env_overrides()
      if (!nrow(e))
        data.frame(Note = paste("No setting was overridden; every default",
                                "is in force."), stringsAsFactors = FALSE)
      else e
    }), registry, "session_settings")

    output$sinfo <- renderText(
      paste(utils::capture.output(utils::sessionInfo()), collapse = "\n"))

    # session-info.txt: sessionInfo(), as GeomxFlow writes it, then the
    # run's own record (what ran, with which settings).
    output$dlinfo <- downloadHandler(
      filename = function() sprintf("TetonFlow_session-info_%s.txt",
                                    format(Sys.time(), "%Y-%m-%d_%H-%M-%S")),
      content = cd_log_download("download session info", function(file) {
        rec <- tempfile(fileext = ".txt"); on.exit(unlink(rec), add = TRUE)
        ok <- tryCatch({ cd_report_txt(shared$cd, rec); TRUE }, error = function(e) FALSE)
        writeLines(c(sprintf("%s %s -- session info, %s", APP_NAME, APP_VERSION,
                             format(Sys.time(), "%Y-%m-%d %H:%M:%S")), "",
                     utils::capture.output(utils::sessionInfo()), "",
                     "---- this run ----",
                     if (ok) readLines(rec, warn = FALSE) else "No run is loaded."),
                   file, useBytes = TRUE)
      }), contentType = "text/plain")

    registerText(registry, "session_info", function(file) {
      writeLines(utils::capture.output(utils::sessionInfo()), file); TRUE
    }, session, ext = "txt")
  })
}
