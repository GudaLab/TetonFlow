# =====================================================================
# TetonFlow :: R/mod_runlog.R
#
# The Run Log page, laid out as GeomxFlow's (scripts/helpers_dashboard.R
# gdsp_runlog_page):
#
#   * Current Run: the page, the button, its status, when it started and
#     when it finished.
#   * Progress: a bar with the percentage inside -- striped while a step
#     runs, green when it is done, red when it failed -- that mirrors the
#     bottom-right progress notification long steps show; the running
#     status with the elapsed time; and the settings the page had at the
#     click.
#   * Cancel running analysis (as XeniumFlow): stops the running step at its
#     next safe point; nothing from that run is applied, so the previous
#     results stay (R/00_console.R).
#   * Live Console: every line the app prints, coloured by kind, streamed
#     while the step that printed it is still running (R/00_console.R),
#     with auto-scroll, wrapping, a filter, Clear screen, Download log
#     (.txt) and a line count. It is a plain element the browser appends
#     to, as GeomxFlow's and VisiumFlow's are, not a Shiny output: Shiny
#     greys an output out while it waits to redraw it, which for the whole
#     of a run made the console look as if it filled only at the end.
#   * Run History: one row per click and per download, newest first, with
#     its start, completion, duration, outcome and settings (Download
#     run-log.csv), and the selected run's settings and messages.
#
# The browser keeps the first two boxes and the console up to date
# (www/tetondavis.js), so they move while a long step runs: a Shiny
# output cannot redraw before the observer running the step returns.
# Works with nothing loaded: a load that fails is exactly when someone
# needs to read what happened.
# =====================================================================

.cd_rl_field <- function(id, value = "") tags$pre(id = id, class = "cd-rl-field", value)

runlogUI <- function(id) {
  ns <- NS(id)
  legend <- c(out = "Output", message = "Message", warning = "Warning", error = "Error",
              click = "Button / download", success = "Completed", nav = "Navigation",
              event = "Progress", log = "Workflow log")
  tagList(
    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE, title = "Current Run",
          tags$b("Section"),  .cd_rl_field("cd-rl-section", "Idle"),
          tags$b("Action"),   .cd_rl_field("cd-rl-action", "Waiting for user input"),
          tags$b("Status"),   .cd_rl_field("cd-rl-status", "Idle"),
          tags$b("Started"),  .cd_rl_field("cd-rl-started"),
          tags$b("Finished"), .cd_rl_field("cd-rl-finished")),
      box(width = 8, status = "primary", solidHeader = TRUE, title = "Progress",
          div(class = "cd-run-progress", `data-state` = "idle", role = "status", `aria-live` = "polite",
              div(class = "progress cd-rp-track",
                  div(id = "cd-rl-bar", class = "progress-bar progress-bar-info", role = "progressbar",
                      `aria-valuemin` = "0", `aria-valuemax` = "100", `aria-valuenow` = "0",
                      style = "width: 0%; min-width: 3em;", "0%"))),
          tags$b("Running status"), .cd_rl_field("cd-rl-detail", "No analysis is currently running."),
          tags$b("Latest selected parameters"), .cd_rl_field("cd-rl-params", "No parameters captured yet."),
          # As XeniumFlow: red, bordered, a stop icon, under the parameters.
          # A plain button, not a Shiny input -- Shiny reads no input while
          # a step runs -- that calls the session's cancel URL
          # (www/tetondavis.js, R/00_console.R). Enabled only while a run
          # can be cancelled.
          div(class = "cd-cancel-row",
              tags$button(id = "cd-cancel-run", type = "button", disabled = NA,
                          class = "bttn bttn-bordered bttn-sm bttn-danger bttn-no-outline cd-cancel-run",
                          title = paste("Stops the running analysis at its next safe point.",
                                        "Nothing from that run is applied; earlier results are kept."),
                          icon("stop"), tags$span(class = "cd-cancel-label", "Cancel running analysis")),
              tags$span(class = "cd-cancel-note", role = "status", `aria-live` = "polite", "")),
          # read by screen readers; the same text the header indicator holds
          div(id = "cd-run-now", class = "cd-run-now cd-idle sr-only",
              "Idle. Nothing has run in this session yet."))),
    fluidRow(
      box(width = 12, status = "primary", solidHeader = TRUE, title = "Live Console",
          p(class = "cd-console-note",
            "Everything this session does, as it happens: page changes, button clicks with the settings ",
            "used, each step's progress, and the output, messages, warnings and errors shown in the R ",
            "console. The full log is in the Bulk Downloads ZIP as CONSOLE_LOG.txt."),
          div(class = "cd-console-toolbar",
              tags$label(tags$input(type = "checkbox", id = "cd-console-follow", checked = "checked"),
                         "Auto-scroll"),
              tags$label(tags$input(type = "checkbox", id = "cd-console-wrap", checked = "checked"),
                         "Wrap long lines"),
              tags$select(id = "cd-console-filter", class = "form-control input-sm", `aria-label` = "Show lines",
                          tags$option(value = "all", "Show everything"),
                          tags$option(value = "actions", "Clicks, navigation and status"),
                          tags$option(value = "issues", "Warnings and errors")),
              tags$button(type = "button", id = "cd-console-clear", class = "btn btn-default btn-sm",
                          title = "Clears the screen only; the downloaded log keeps every line.",
                          icon("eraser"), "Clear screen"),
              shinyWidgets::downloadBttn(ns("dl_log"), "Download log (.txt)", style = "unite",
                                         color = "primary", size = "sm"),
              tags$span(id = "cd-console-count", class = "cd-console-count", "0 lines")),
          div(class = "cd-console-legend",
              lapply(names(legend), function(k) tags$span(class = paste0("cl-", k), legend[[k]]))),
          div(id = "cd-live-console", class = "cd-console", `data-cd-console` = "1", role = "log",
              tabindex = "0"))),
    fluidRow(
      tableBoxUI(ns("actions"), "Run History", width = 12, dl_label = "Download run-log.csv")),
    fluidRow(
      box(width = 6, status = "primary", solidHeader = TRUE, title = "Selected Run Parameters",
          verbatimTextOutput(ns("sel_params"), placeholder = TRUE)),
      box(width = 6, status = "primary", solidHeader = TRUE, title = "Selected Run Messages",
          verbatimTextOutput(ns("sel_msgs"), placeholder = TRUE)))
  )
}

runlogServer <- function(id, shared, registry, goto) {
  moduleServer(id, function(input, output, session) {
    ud <- session$userData
    version <- function() { v <- ud$cd_runlog_version; if (is.function(v)) v() else 0L }

    history <- reactive({
      version()
      tb <- cd_action_table(session)
      if (is.null(tb)) NULL else tb[rev(seq_len(nrow(tb))), , drop = FALSE]
    })
    tableBoxServer("actions", function() {
      h <- history()
      if (is.null(h)) data.frame(note = "No button has been pressed in this session yet.") else h
    }, registry, "run_actions", filename = "run-log.csv", selection = "single",
    truncate = c(Parameters = 70, Note = 90))

    # The run picked in the history: its settings, and what it logged.
    picked <- reactive({
      h <- history(); i <- input[["actions-tbl_rows_selected"]]
      if (is.null(h) || !length(i) || i[1] > nrow(h)) NULL else h[i[1], , drop = FALSE]
    })
    output$sel_params <- renderText({
      r <- picked()
      if (is.null(r)) return("Select a run in the Run History table to see the settings it ran with.")
      p <- strsplit(r$Parameters, "; ", fixed = TRUE)[[1]]
      paste(c(sprintf("#%s  %s  [%s]", r$`#`, r$Action, r$Tab),
              sprintf("started %s, completed %s (%s s), %s", r$Started, r$Completed,
                      r$`Duration (s)`, r$Outcome), "",
              if (length(p) && any(nzchar(p))) p else "No settings were recorded for this run."),
            collapse = "\n")
    })
    output$sel_msgs <- renderText({
      r <- picked()
      if (is.null(r)) return("Select a run in the Run History table to see the lines it logged.")
      ln <- cd_action_lines(shared$logfile, r)
      if (!length(ln)) "Nothing was logged while this run was going." else paste(ln, collapse = "\n")
    })

    # The console itself is filled by the browser as the lines arrive
    # (cd_console messages, R/00_console.R); each session has its own log
    # file from its first line, so there is nothing to draw here.

    output$dl_log <- downloadHandler(
      filename = function() sprintf("TetonFlow_runlog_%s.txt",
                                    format(Sys.time(), "%Y%m%d_%H%M%S")),
      content = function(file) {
        lf <- shared$logfile
        if (is.null(lf) || !file.exists(lf))
          writeLines("Nothing has been logged in this session.", file)
        else file.copy(lf, file, overwrite = TRUE)
      })

    # The log goes into the bulk export too. It declines when there is
    # nothing logged, which is what puts it in the export log's NOT RUN
    # bucket rather than writing an empty file.
    registerText(registry, "run_log", function(file) {
      lf <- shared$logfile
      if (is.null(lf) || !file.exists(lf) ||
          !length(readLines(lf, warn = FALSE))) return(FALSE)
      file.copy(lf, file, overwrite = TRUE)
    }, session, ext = "txt")
  })
}
