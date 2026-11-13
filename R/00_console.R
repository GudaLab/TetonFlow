# =====================================================================
# TetonFlow :: R/00_console.R
#
# The live console, Cancel running analysis, and the click timings behind
# the Run Log page.
#
# Everything the app prints while it works -- its own progress lines
# (cd_msg), the run log (runlog_note), progress-bar notes (cd_note),
# notifications, message() and warning() from any package, and what a
# step prints to the R console (print(), cat()) inside a step wrapped in
# with_runlog -- goes through cd_console_emit(), which
#
#   1. appends the line to the session's log file, the one record, and
#   2. sends it to the browser as a custom message, at once (printed
#      output is batched for a fraction of a second).
#
# Step 2 is what makes the console live. A Shiny output cannot redraw
# while an observer is still running, but a custom message is written to
# the websocket immediately -- the same path a progress bar uses -- so
# the lines of a long step reach the Run Log while the step runs. The
# console on the Run Log page is a plain element that www/tetondavis.js
# appends to, as in GeomxFlow and VisiumFlow. (It used to be a Shiny
# output re-drawn from the log file: Shiny greys an output out while
# anything it depends on is invalidated, so for the whole of a run the
# lines arrived in a faded box and only looked right once the run ended.)
#
# Printed output. with_runlog() tees the R console's output into the
# console (sink(split = TRUE): the R / RStudio console still shows it),
# moved across whenever a line is logged and at every safe point.
#
# Cancel running analysis (Run Log page, as in XeniumFlow). Shiny reads no
# input while an observer runs, so the button calls a session-specific
# URL instead (session$registerDataObj). A run started by with_runlog()
# is cancelable: at every safe point -- every console line, every
# progress note, every loop step the analysis code marks with
# cd_cancel_point() -- R answers waiting requests (later::run_now) and,
# when Cancel was pressed, stops the run there. The run's results are
# not applied, so the previous results stay, and the run is recorded as
# Cancelled. A single long calculation (one UMAP, one model fit)
# finishes first.
#
# Click timings. The browser reports every action-button click as input
# cd_click, in the same input batch as the button's own value (the JS
# sends it from the same click event). The server stamps Started in an
# observer that outranks every other (priority 1e6), and Completed in
# session$onFlushed() -- after every observer and output that click set
# off has run. So "completed" means the server has finished everything
# the click caused, not merely that the click was received.
# =====================================================================

CD_CONSOLE_TAIL      <- .env_int("TETONDAVIS_CONSOLE_TAIL", 400L)   # lines the server renders
CD_CONSOLE_DEDUP_SEC <- 2                                           # same line twice: keep one
CD_CONSOLE_FAIL      <- c("FAIL", "ERROR")
# The console's colour for each level, GeomxFlow's classes (cl-<class>,
# www/tetondavis.css); a level not listed -- a page's own tag, LOAD,
# CLUSTER, DE ... -- is the workflow log. www/tetondavis.js holds the
# same table (LEVEL_CLASS); tests/test_runlog.R checks they agree.
CD_CONSOLE_CLASS <- c(CLICK = "click", DOWNLOAD = "click", DONE = "success",
                      FAIL = "error", ERROR = "error", WARN = "warning",
                      CANCEL = "warning",
                      MSG = "message", NOTE = "message", PROGRESS = "event",
                      NAV = "nav", SESSION = "nav", INFO = "out", OUT = "out")
cd_console_class <- function(level) {
  k <- unname(CD_CONSOLE_CLASS[toupper(as.character(level))])
  ifelse(is.na(k), "log", k)
}
# A click whose button never reports its value (not a Shiny input) is
# closed after this many seconds, with a note. Read at call time from the
# option, so a test can shorten it.
CD_ACTION_WAIT_SEC   <- .env_num("TETONDAVIS_ACTION_WAIT_SEC", 15)

# The session the current code runs for, or NULL outside one (startup,
# figure scripts) -- where emitting is a no-op. Only a session the app's
# own server set up has a console (server.R sets cd_logfile); a module
# tested on its own runs in a mock session with none.
.cd_console_session <- function() {
  d <- tryCatch(shiny::getDefaultReactiveDomain(), error = function(e) NULL)
  ud <- if (is.null(d)) NULL else tryCatch(d$userData, error = function(e) NULL)
  if (is.null(ud) || is.null(ud$cd_logfile)) NULL else d
}

.cd_console_send <- function(session, type, msg) {
  if (is.null(session)) return(invisible(NULL))
  # Lines still waiting in the batch go first, so the console, the
  # Current Run box and the page's own messages arrive in the order they
  # happened.
  if (!identical(type, "cd_console")) .cd_console_flush(session)
  send <- session$userData$cd_send
  if (is.function(send)) return(invisible(try(send(type, msg), silent = TRUE)))
  # A test session has no browser to send to (and warns if asked).
  root <- tryCatch(session$rootScope(), error = function(e) session)
  if (inherits(root, "MockShinySession")) return(invisible(NULL))
  if (isTRUE(tryCatch(session$isClosed(), error = function(e) FALSE))) return(invisible(NULL))
  invisible(try(session$sendCustomMessage(type, msg), silent = TRUE))
}

# ---- the batch of console lines ---------------------------------------
# Lines the app logs are sent at once; printed output (OUT) and package
# messages (MSG) are collected for up to CD_CONSOLE_BATCH_SEC, so a step
# that prints a table does not send one websocket message per row.
CD_CONSOLE_BATCH_SEC <- 0.25
CD_CONSOLE_MAX_CHARS <- 4000L          # longer lines are cut in the browser (not in the log)

.cd_console_queue <- function(session, entry, now = FALSE) {
  ud <- session$userData
  ud$cd_pending <- c(ud$cd_pending, list(entry))
  t <- as.numeric(Sys.time())
  if (isTRUE(now) || length(ud$cd_pending) >= 200L ||
      t - (ud$cd_last_send %||% 0) >= CD_CONSOLE_BATCH_SEC) {
    .cd_console_flush(session)
  } else if (!isTRUE(ud$cd_flush_armed)) {
    # Nothing else may be logged for a while: send the rest shortly.
    ud$cd_flush_armed <- TRUE
    later::later(function() {
      ud$cd_flush_armed <- FALSE
      .cd_console_flush(session)
    }, CD_CONSOLE_BATCH_SEC + 0.05)
  }
  invisible(TRUE)
}

.cd_console_flush <- function(session) {
  ud <- tryCatch(session$userData, error = function(e) NULL)
  if (is.null(ud)) return(invisible(FALSE))
  p <- ud$cd_pending
  if (!length(p)) return(invisible(FALSE))
  ud$cd_pending <- list()
  ud$cd_last_send <- as.numeric(Sys.time())
  .cd_console_send(session, "cd_console", list(entries = p))
  invisible(TRUE)
}

#' Write one line to the session's log and stream it to the browser.
#'
#' The same text twice within CD_CONSOLE_DEDUP_SEC is kept once: a step
#' that both logs a note and passes it to the progress bar would
#' otherwise print every line twice. Returns TRUE when the line was
#' recorded. Every line is also a safe point for Cancel running analysis
#' (cd_cancel_point()), and moves the printed output that came before it
#' across first, so the console keeps the order things happened in.
cd_console_emit <- function(text, level = "INFO", session = .cd_console_session()) {
  if (is.null(session) || is.null(session$userData$cd_logfile)) return(invisible(FALSE))
  ud <- session$userData
  if (!identical(level, "OUT")) cd_console_pump()
  text <- paste(as.character(text), collapse = " ")
  text <- iconv(enc2utf8(text), from = "UTF-8", to = "UTF-8", sub = "?")
  if (is.na(text)) return(invisible(FALSE))
  text <- sub("\\s+$", "", text)
  if (!nzchar(text)) return(invisible(FALSE))
  now <- Sys.time()
  if (identical(ud$cd_last_text, text) && !is.null(ud$cd_last_time) &&
      as.numeric(difftime(now, ud$cd_last_time, units = "secs")) < CD_CONSOLE_DEDUP_SEC)
    return(invisible(FALSE))
  ud$cd_last_text <- text; ud$cd_last_time <- now
  ts <- format(now, "%Y-%m-%d %H:%M:%S")
  lf <- ud$cd_logfile
  if (!is.null(lf))
    try(cat(sprintf("[%s] [%s] %s\n", ts, level, text), file = lf, append = TRUE),
        silent = TRUE)
  a <- ud$cd_action
  if (is.environment(a)) {
    a$lines <- a$lines + 1L
    if (identical(level, "WARN")) {
      a$warnings <- a$warnings + 1L
      # The first thing the user was warned about, for the action's Note:
      # a run refused with a warning ("Tick at least one analysis") would
      # otherwise read as completed with nothing to say why it was quick.
      if (is.null(a$warn_msg)) a$warn_msg <- text
    }
    if (level %in% CD_CONSOLE_FAIL) {
      a$failed <- TRUE
      if (is.null(a$fail_msg)) a$fail_msg <- text
    }
  }
  shown <- if (nchar(text) > CD_CONSOLE_MAX_CHARS)
    paste(substr(text, 1L, CD_CONSOLE_MAX_CHARS), "... [line cut here; the log has all of it]") else text
  .cd_console_queue(session, list(t = ts, level = level, text = shown),
                    now = !level %in% c("OUT", "MSG"))
  cd_cancel_point(session)
  invisible(TRUE)
}

cd_fmt_secs <- function(s) {
  if (!is.finite(s)) return("")
  if (s < 60) return(sprintf("%.1f s", s))
  sprintf("%d min %02d s", as.integer(s %/% 60), as.integer(round(s %% 60)))
}

# ---------------------------------------------------------------------
# Actions: one row per click (and per download), with its timings
# ---------------------------------------------------------------------

.cd_action_new <- function(n, id, label, tab, kind = "click", params = NULL) {
  rec <- new.env()
  rec$n <- as.integer(n); rec$id <- as.character(id %||% "")
  rec$label <- as.character(label %||% id %||% ""); rec$tab <- as.character(tab %||% "")
  rec$kind <- kind; rec$start <- Sys.time(); rec$end <- NULL
  # The page's settings at the click ("label = value", www/tetondavis.js).
  p <- as.character(unlist(params %||% character(0)))
  rec$params <- p[nzchar(p)]
  rec$lines <- 0L; rec$warnings <- 0L; rec$failed <- FALSE; rec$fail_msg <- NULL
  rec$cancelled <- FALSE
  rec
}

# What became of an action: cancelled (Cancel running analysis), failed
# (an error was logged) or completed.
.cd_action_outcome <- function(rec)
  if (isTRUE(rec$cancelled)) "cancelled" else if (isTRUE(rec$failed)) "failed" else "completed"

.cd_action_row <- function(rec) {
  dur <- as.numeric(difftime(rec$end, rec$start, units = "secs"))
  data.frame(`#` = rec$n, Tab = rec$tab, Action = rec$label,
             Kind = rec$kind,
             Started = format(rec$start, "%Y-%m-%d %H:%M:%S"),
             Completed = format(rec$end, "%Y-%m-%d %H:%M:%S"),
             `Duration (s)` = round(dur, 2),
             Outcome = .cd_action_outcome(rec),
             `Lines logged` = rec$lines, Warnings = rec$warnings,
             Note = if (isTRUE(rec$cancelled)) rec$note %||% "cancelled by the user"
                    else rec$fail_msg %||% rec$note %||% rec$warn_msg %||% "",
             Parameters = paste(rec$params %||% character(0), collapse = "; "),
             check.names = FALSE, stringsAsFactors = FALSE)
}

.cd_action_close <- function(session, rec) {
  if (isTRUE(rec$closed)) return(invisible(NULL))
  rec$closed <- TRUE
  ud <- session$userData
  if (identical(ud$cd_action, rec)) ud$cd_action <- NULL
  rec$end <- Sys.time()
  row <- .cd_action_row(rec)
  cd_console_emit(sprintf("%s: %s%s, %s", row$Outcome, rec$label,
                          if (nzchar(rec$tab)) sprintf(" [%s]", rec$tab) else "",
                          cd_fmt_secs(row$`Duration (s)`)),
                  switch(row$Outcome, cancelled = "CANCEL", failed = "FAIL", "DONE"), session)
  ud$cd_actions[[length(ud$cd_actions) + 1L]] <- row
  v <- ud$cd_runlog_version
  if (is.function(v)) try(v(isolate(v()) + 1L), silent = TRUE)
  .cd_console_send(session, "cd_action_done", list(
    n = rec$n, started = row$Started, completed = row$Completed,
    duration = cd_fmt_secs(row$`Duration (s)`), outcome = row$Outcome,
    lines = row$`Lines logged`, warnings = row$Warnings, note = row$Note,
    label = rec$label, tab = rec$tab, kind = rec$kind))
  invisible(row)
}

#' Start timing every action-button click in this session. Call once,
#' from the server function.
cd_track_actions <- function(input, session) {
  ud <- session$userData
  ud$cd_actions <- list()
  ud$cd_runlog_version <- reactiveVal(0L)
  observeEvent(input$cd_click, {
    a <- input$cd_click
    rec <- .cd_action_new(a$n %||% (length(ud$cd_actions) + 1L), a$id, a$label, a$tab,
                          params = a$params)
    ud$cd_action <- rec
    cd_console_emit(sprintf("started: %s%s", rec$label,
                            if (nzchar(rec$tab)) sprintf(" [%s]", rec$tab) else ""),
                    "CLICK", session)
    if (length(rec$params))
      cd_console_emit(paste("settings:", paste(rec$params, collapse = "; ")), "CLICK", session)
    .cd_console_send(session, "cd_action_start", list(
      n = rec$n, started = format(rec$start, "%Y-%m-%d %H:%M:%S"),
      label = rec$label, tab = rec$tab, params = as.list(rec$params)))
    # The action stays open until the button's own value has reached the
    # one the browser reported for this click: the button's observer has
    # then run, and by the end of that flush everything it set off has
    # been drawn. The two normally arrive together (www/tetondavis.js), and
    # this closes at the end of the first flush; arriving apart -- a real
    # click before that change -- the first flush no longer closes it. A
    # button whose value never comes is closed after CD_ACTION_WAIT_SEC.
    rec$val <- suppressWarnings(as.numeric(a$val %||% NA_real_))
    rec$bound <- isTRUE(a$bound) && length(rec$val) == 1L && is.finite(rec$val) && nzchar(rec$id)
    rec$v0 <- if (rec$bound) .cd_input_num(input, rec$id) else NA_real_
    .cd_action_arm(session, input, rec)
    wait <- getOption("tetondavis.action_wait", CD_ACTION_WAIT_SEC)
    if (rec$bound) {
      give_up <- function() {
        if (isTRUE(rec$closed)) return()
        # A run that lets R answer the Cancel button (cd_cancel_point) also
        # lets this timer fire while it is still going: that is a run in
        # progress, not a button that never reported, so look again later.
        cc <- session$userData$cd_cancel
        if ((is.environment(cc) && isTRUE(cc$scope > 0L)) || .cd_action_reached(input, rec))
          return(later::later(give_up, wait))
        rec$note <- sprintf("closed after %g s: the button's own value never reached the server", wait)
        .cd_action_close(session, rec)
      }
      later::later(give_up, wait)
    }
    # Not ignoreInit: the input is NULL until the first click, which
    # observeEvent already ignores, and ignoreInit would skip the first
    # click itself wherever the first flush comes after it.
  }, priority = 1e6)
  invisible(TRUE)
}

.cd_input_num <- function(input, id) {
  v <- tryCatch(shiny::isolate(input[[id]]), error = function(e) NULL)
  v <- suppressWarnings(as.numeric(v))
  if (length(v) == 1L && is.finite(v)) v else NA_real_
}

#' Has the clicked button's value reached the server? Either it now holds
#' the value reported with the click, or it has changed since the click
#' was recorded (a button drawn afresh restarts from 0).
.cd_action_reached <- function(input, rec) {
  if (!isTRUE(rec$bound)) return(TRUE)
  cur <- .cd_input_num(input, rec$id)
  is.finite(cur) && (cur == rec$val || !identical(cur, rec$v0))
}

#' Close the action at the end of the first flush in which its button's
#' value has arrived; until then, check again after every flush.
.cd_action_arm <- function(session, input, rec) {
  session$onFlushed(function() {
    if (isTRUE(rec$closed)) return()
    if (.cd_action_reached(input, rec)) .cd_action_close(session, rec)
    else .cd_action_arm(session, input, rec)
  }, once = TRUE)
}

#' The console lines an action logged: those stamped from its start to its
#' completion (the log has whole seconds, so a line of the same second
#' just before or after can be included). `row` is a row of
#' cd_action_table().
cd_action_lines <- function(lf, row) {
  if (is.null(lf) || !file.exists(lf) || is.null(row) || !nrow(row)) return(character(0))
  ln <- tryCatch(readLines(lf, warn = FALSE), error = function(e) character(0))
  ts <- sub("^\\[([0-9]{4}-[0-9]{2}-[0-9]{2} [0-9:]{8})\\].*$", "\\1", ln)
  keep <- grepl("^[0-9]{4}-", ts) & ts >= row$Started[1] & ts <= row$Completed[1]
  ln[keep]
}

#' Every completed action so far, oldest first.
cd_action_table <- function(session) {
  rows <- session$userData$cd_actions
  if (!length(rows)) return(NULL)
  do.call(rbind, rows)
}

#' Wrap a download's content function so the download is logged and
#' timed like a click. A download does not go through the websocket, so
#' the click tracker never sees it; it is timed where it runs.
cd_log_download <- function(label, content, session = shiny::getDefaultReactiveDomain()) {
  # The session is taken now, where the handler is defined -- the page's
  # own (module) session -- because the download itself runs in the app's
  # root session, which does not say which page it came from.
  force(label); force(content); force(session)
  function(file) {
    s <- .cd_console_session() %||% session
    if (is.null(s)) return(content(file))
    rec <- .cd_action_new(length(s$userData$cd_actions) + 1L, "", label,
                          .cd_page_label(session, s), kind = "download")
    prev <- s$userData$cd_action; s$userData$cd_action <- rec
    cd_console_emit(sprintf("download started: %s", label), "DOWNLOAD", s)
    out <- tryCatch(content(file), error = function(e) {
      if (!cd_is_cancel(e))
        cd_console_emit(sprintf("download failed: %s -- %s", label, conditionMessage(e)), "FAIL", s)
      stop(e)
    }, finally = {
      .cd_action_close(s, rec)
      if (!is.null(prev) && is.null(s$userData$cd_action)) s$userData$cd_action <- prev
    })
    out
  }
}

# The menu name of the page a session belongs to ("" when none does):
# the first of the sessions given that is a page's module session.
.cd_page_label <- function(...) {
  for (x in list(...)) {
    id <- tryCatch(.page_of(x), error = function(e) NA_character_)
    if (length(id) == 1L && !is.na(id) && id %in% names(CD_TAB_LABELS))
      return(unname(CD_TAB_LABELS[[id]]))
  }
  ""
}

#' Time work that no click starts directly -- the load that follows an
#' example's download -- as an action of its own, of kind `kind`. Lines
#' logged meanwhile are counted against it; an error marks it failed, with
#' the error as its Note, and is re-raised.
cd_action_run <- function(label, expr, kind = "auto", session = shiny::getDefaultReactiveDomain()) {
  s <- .cd_console_session() %||% session
  if (is.null(s)) return(expr)
  rec <- .cd_action_new(length(s$userData$cd_actions) + 1L, "", label,
                        .cd_page_label(s, session), kind = kind)
  prev <- s$userData$cd_action; s$userData$cd_action <- rec
  cd_console_emit(sprintf("started: %s", label), "STEP", s)
  tryCatch(expr, error = function(e) {
    if (cd_is_cancel(e)) rec$cancelled <- TRUE
    else { rec$failed <- TRUE; rec$fail_msg <- rec$fail_msg %||% conditionMessage(e) }
    stop(e)
  }, finally = {
    .cd_action_close(s, rec)
    if (!is.null(prev) && is.null(s$userData$cd_action)) s$userData$cd_action <- prev
  })
}

#' Evaluate `expr`, copying every message and warning it raises into the
#' session's console. Nothing is muffled: the R console still shows them.
cd_with_console <- function(expr, session = .cd_console_session()) {
  if (is.null(session)) return(expr)
  withCallingHandlers(expr,
    message = function(m) cd_console_emit(trimws(conditionMessage(m)), "MSG", session),
    warning = function(w) cd_console_emit(conditionMessage(w), "WARN", session))
}

#' A render function that copies what it prints into the console.
#'
#' A figure's statistics are computed when it is drawn -- after the
#' builder has returned it, inside the render function -- so that is
#' where package messages and warnings are raised (a bandwidth note, a
#' dropped group). The wrapper keeps every attribute of the original,
#' so Shiny treats it as the same output (brushing and clicks included).
cd_console_render <- function(rf) {
  force(rf)
  w <- function(...) cd_with_console(rf(...))
  attributes(w) <- attributes(rf)
  w
}

#' The last `n` lines of a log file, with a note of what was left out.
cd_log_tail <- function(lf, n = CD_CONSOLE_TAIL) {
  if (is.null(lf) || !file.exists(lf)) return("Nothing has been logged in this session yet.")
  ln <- tryCatch(readLines(lf, warn = FALSE),
                 error = function(e) paste("The log could not be read:", conditionMessage(e)))
  if (!length(ln)) return("Nothing has been logged in this session yet.")
  if (length(ln) > n)
    c(sprintf("... %s earlier line(s) omitted; use Download the log for all of it",
              cd_n(length(ln) - n)), utils::tail(ln, n))
  else ln
}


# ---------------------------------------------------------------------
# Printed output: the R console's output, teed into the live console
# ---------------------------------------------------------------------
# One tee for the R process (sink() is process-wide), opened by the
# outermost run and moved into the console of the session that opened
# it. Output is teed, not redirected (split = TRUE), so the R / RStudio
# console still shows everything it showed before.
.cd_tee <- new.env(parent = emptyenv())
.cd_tee$depth <- 0L          # > 0 while a run's output is captured
.cd_tee$tc <- NULL           # the text connection receiving it
.cd_tee$buf <- NULL          # the environment holding the captured lines
.cd_tee$level <- NA_integer_ # sink.number() of our sink
.cd_tee$session <- NULL      # whose console the lines go to
.cd_tee$pumping <- FALSE     # TRUE while lines are being moved across
.cd_tee$polling <- FALSE     # TRUE while cd_cancel_point() lets R answer requests

.cd_tee_open <- function() {
  .cd_tee$buf <- new.env(parent = baseenv())
  .cd_tee$tc <- eval(quote(textConnection("captured", open = "w", local = TRUE)), .cd_tee$buf)
  sink(.cd_tee$tc, split = TRUE, type = "output")
  .cd_tee$level <- sink.number()
  invisible(TRUE)
}

.cd_tee_close <- function() {
  if (is.null(.cd_tee$tc)) return(character(0))
  if (!is.na(.cd_tee$level))
    while (sink.number() >= .cd_tee$level) sink(type = "output")
  try(close(.cd_tee$tc), silent = TRUE)
  out <- .cd_tee$buf$captured
  .cd_tee$tc <- NULL; .cd_tee$buf <- NULL; .cd_tee$level <- NA_integer_
  if (is.null(out)) character(0) else out
}

# The captured lines as console lines (OUT). The app's own echo of a line
# it has already logged ("[TetonFlow] ...", from cd_msg and runlog_note)
# is left out; progress bars that redraw a line keep their last state.
.cd_tee_emit <- function(lines, session) {
  if (!length(lines) || is.null(session)) return(invisible(FALSE))
  lines <- iconv(enc2utf8(as.character(lines)), from = "UTF-8", to = "UTF-8", sub = "?")
  lines <- lines[!is.na(lines)]
  lines <- gsub("\033\\[[0-9;]*[A-Za-z]", "", lines, perl = TRUE)
  lines <- sub("^.*\r", "", sub("\r+$", "", lines))
  lines <- lines[nzchar(trimws(lines)) & !startsWith(lines, paste0("[", APP_NAME, "]"))]
  for (l in lines) cd_console_emit(l, "OUT", session)
  invisible(TRUE)
}

#' Move what the running step has printed so far into the live console.
cd_console_pump <- function() {
  if (.cd_tee$depth < 1L || is.null(.cd_tee$tc) || isTRUE(.cd_tee$pumping)) return(invisible(FALSE))
  # Only when our sink is on top: capture.output() and the like push their
  # own sink above it, and theirs is not ours to close.
  if (!identical(sink.number(), .cd_tee$level)) return(invisible(FALSE))
  .cd_tee$pumping <- TRUE
  on.exit(.cd_tee$pumping <- FALSE, add = TRUE)
  sink(type = "output")
  try(close(.cd_tee$tc), silent = TRUE)
  lines <- .cd_tee$buf$captured
  .cd_tee_open()
  .cd_tee_emit(lines, .cd_tee$session)
}

#' Evaluate `expr` with what it prints teed into the live console.
cd_with_stdout <- function(expr, session = .cd_console_session()) {
  if (is.null(session)) return(expr)
  outer <- .cd_tee$depth < 1L
  if (outer) {
    ok <- tryCatch({ .cd_tee_open(); TRUE }, error = function(e) FALSE)
    if (!ok) return(expr)
    .cd_tee$session <- session
  }
  .cd_tee$depth <- .cd_tee$depth + 1L
  on.exit({
    .cd_tee$depth <- max(0L, .cd_tee$depth - 1L)
    if (outer) {
      lines <- .cd_tee_close()
      .cd_tee$pumping <- TRUE
      try(.cd_tee_emit(lines, session), silent = TRUE)
      .cd_tee$pumping <- FALSE
      .cd_tee$session <- NULL
      .cd_tee$depth <- 0L
    }
  }, add = TRUE)
  expr
}


# ---------------------------------------------------------------------
# Cancel running analysis
# ---------------------------------------------------------------------
# A run is cancelable while it is inside cd_cancelable() (with_runlog()
# puts every run button's work there). The Run Log button calls the
# session's cancel URL (.cd_cancel_request); the run looks for the
# request in cd_cancel_point() and stops there with a "cd_cancelled"
# condition. The condition is not an error, so the tryCatch(error = ...)
# fallbacks in the analysis code do not swallow it; the outermost
# cd_cancelable() catches it, records the run as cancelled and ends the
# button's observer quietly, so none of the run's results are applied.

#' Set up Cancel running analysis for a session. Call once, from the
#' server function, after cd_track_actions().
cd_cancel_init <- function(session) {
  cc <- new.env(parent = emptyenv())
  cc$scope <- 0L; cc$requested <- FALSE; cc$raised <- FALSE; cc$polled <- 0
  cc$session <- session
  session$userData$cd_cancel <- cc
  cc$url <- tryCatch(session$registerDataObj("cd_cancel_run", cc, .cd_cancel_request),
                     error = function(e) NULL)
  if (!is.null(cc$url)) .cd_console_send(session, "cd_cancel_url", list(url = cc$url))
  invisible(cc)
}

# The cancel URL's handler (session$registerDataObj). R answers it at once
# when idle, and at the running step's next safe point otherwise.
.cd_cancel_request <- function(data, req) {
  cc <- data
  running <- isTRUE(cc$scope > 0L)
  if (running && !isTRUE(cc$requested)) {
    cc$requested <- TRUE
    try(cd_console_emit(paste("Cancel running analysis pressed: the run stops at its next safe point;",
                              "the previous results are kept."), "CLICK", cc$session), silent = TRUE)
  }
  shiny::httpResponse(
    status = 200L, content_type = "application/json",
    content = sprintf('{"running":%s}', if (running) "true" else "false"),
    headers = list("Cache-Control" = "no-store"))
}

#' Is this condition a cancelled run (or the quiet stop that follows one)?
cd_is_cancel <- function(e) inherits(e, c("cd_cancelled", "cd_cancel_abort"))

# The quiet stop: ends the observer that ran the cancelled step without an
# error message (Shiny ignores a silent error in an observer, as for req()).
cd_cancel_abort <- function()
  stop(structure(class = c("cd_cancel_abort", "shiny.silent.error", "validation", "error", "condition"),
                 list(message = "", call = NULL)))

#' Run `expr` so that Cancel running analysis can stop it. On a cancel,
#' on_cancel(condition) is called and the calling observer then ends
#' quietly (cd_cancel_abort): the run's results are never applied.
cd_cancelable <- function(expr, session = .cd_console_session(), on_cancel = NULL) {
  cc <- if (is.null(session)) NULL else tryCatch(session$userData$cd_cancel, error = function(e) NULL)
  if (!is.environment(cc)) return(expr)
  outer <- !isTRUE(cc$scope > 0L)
  if (outer) { cc$requested <- FALSE; cc$raised <- FALSE }
  cc$scope <- cc$scope + 1L
  .cd_console_send(session, "cd_cancelable", list(on = TRUE))
  on.exit({
    cc$scope <- max(0L, cc$scope - 1L)
    if (cc$scope == 0L) {
      cc$requested <- FALSE; cc$raised <- FALSE
      .cd_console_send(session, "cd_cancelable", list(on = FALSE))
    }
  }, add = TRUE)
  if (!outer) return(expr)
  tryCatch(expr, cd_cancelled = function(cond) {
    if (is.function(on_cancel)) try(on_cancel(cond), silent = TRUE)
    cd_cancel_abort()
  })
}

#' A safe point: lets R answer waiting requests (at most every
#' CD_CANCEL_POLL_SEC), so a click on Cancel running analysis is seen, and
#' stops the run here if it was. Cheap, and a no-op outside a cancelable
#' run, so the analysis code can call it in any loop.
CD_CANCEL_POLL_SEC <- 0.25
cd_cancel_point <- function(session = .cd_console_session()) {
  if (isTRUE(.cd_tee$polling) || isTRUE(.cd_tee$pumping) || is.null(session)) return(invisible(FALSE))
  cc <- tryCatch(session$userData$cd_cancel, error = function(e) NULL)
  if (!is.environment(cc) || !isTRUE(cc$scope > 0L) || isTRUE(cc$raised)) return(invisible(FALSE))
  if (!isTRUE(cc$requested)) {
    now <- as.numeric(Sys.time())
    if (now - (cc$polled %||% 0) < CD_CANCEL_POLL_SEC) return(invisible(FALSE))
    cc$polled <- now
    cd_console_pump()
    .cd_console_flush(session)
    .cd_tee$polling <- TRUE
    # httpuv hands a request to R in more than one step (headers, then the
    # request itself), so after something ran, wait briefly for the rest.
    tryCatch({
      ran <- later::run_now(0)
      k <- 0L
      while (isTRUE(ran) && k < 10L && !isTRUE(cc$requested)) {
        ran <- later::run_now(0.05); k <- k + 1L
      }
    }, error = function(e) NULL, finally = .cd_tee$polling <- FALSE)
    if (!isTRUE(cc$requested)) return(invisible(FALSE))
  }
  cc$raised <- TRUE
  cd_console_emit("Cancel request received: the run stops here.", "CANCEL", session)
  stop(structure(class = c("cd_cancelled", "condition"),
                 list(message = "Analysis cancelled by the user.", call = NULL)))
}
