# =====================================================================
# TetonFlow :: R/00_session.R
#
# Two pieces of app-level bookkeeping:
#
#   1. A visitor counter, shown on the front page. Concurrency-safe, so
#      two people opening the app at the same second get 41 and 42 rather
#      than both getting 41.
#
#   2. An idle watchdog. When nobody has interacted with the app for
#      IDLE_LIMIT_MIN (24 h by default), every open session is shown a
#      farewell notice and the process then exits.
#
# Both are deliberately file-backed and dependency-light: the app has to
# work when launched by double-click on a laptop with no server, no
# database and no scheduler.
# =====================================================================

# ---------------------------------------------------------------------
# Shared mutable app state. One environment, created once at startup;
# not a reactiveValues because the watchdog runs outside any session.
# ---------------------------------------------------------------------
.CD <- new.env(parent = emptyenv())
.CD$started_at    <- Sys.time()
.CD$last_activity <- Sys.time()
.CD$sessions      <- list()      # token -> session object
.CD$watchdog_on   <- FALSE
.CD$shutting_down <- FALSE
.CD$visits        <- NA_integer_

# ---------------------------------------------------------------------
# Visitor counter
# ---------------------------------------------------------------------
# Where the counter lives. TETONDAVIS_VISITS overrides, otherwise it sits
# beside the app so the folder stays self-contained and portable. If the
# app directory is read-only (a common container layout), fall back to a
# per-user location rather than failing.
cd_visitor_file <- function() {
  if (nzchar(VISITOR_FILE_ENV)) return(VISITOR_FILE_ENV)
  f <- cd_file("visitor_count.txt")
  d <- dirname(f)
  if (file.access(d, 2L) == 0L) return(f)
  alt <- file.path(tools::R_user_dir("TetonDAVis", "data"))
  cd_dir_ensure(alt)
  file.path(alt, "visitor_count.txt")
}

# Increment and return the new visitor number.
#
# Atomicity: filelock gives a real cross-process advisory lock, which is
# what makes the count correct under concurrent access. When filelock is
# not installed the function still works -- it just degrades to a
# read-modify-write that can lose a simultaneous increment, which is an
# acceptable failure mode for a page counter and is never allowed to
# take the app down with it.
cd_visitor_bump <- function(file = cd_visitor_file()) {
  read_n <- function(f) {
    if (!file.exists(f)) return(0L)
    v <- suppressWarnings(as.integer(trimws(readLines(f, n = 1L, warn = FALSE))[1]))
    if (length(v) != 1L || is.na(v) || v < 0L) 0L else v
  }
  bump <- function() {
    n <- read_n(file) + 1L
    tmp <- paste0(file, ".tmp", Sys.getpid())
    writeLines(as.character(n), tmp)
    # Rename is atomic on the same filesystem, so a reader never sees a
    # half-written counter.
    if (!file.rename(tmp, file)) { file.copy(tmp, file, overwrite = TRUE); unlink(tmp) }
    n
  }
  out <- tryCatch({
    if (requireNamespace("filelock", quietly = TRUE)) {
      lk <- filelock::lock(paste0(file, ".lock"), timeout = 5000)
      if (is.null(lk)) bump() else { on.exit(filelock::unlock(lk), add = TRUE); bump() }
    } else bump()
  }, error = function(e) { cd_warn("visitor counter: ", conditionMessage(e)); NA_integer_ })
  .CD$visits <- out
  out
}

# Read without incrementing.
cd_visitor_peek <- function(file = cd_visitor_file()) {
  if (!file.exists(file)) return(0L)
  v <- suppressWarnings(as.integer(trimws(readLines(file, n = 1L, warn = FALSE))[1]))
  if (length(v) != 1L || is.na(v)) 0L else v
}

# ---------------------------------------------------------------------
# Activity tracking
# ---------------------------------------------------------------------
cd_touch <- function() {
  .CD$last_activity <- Sys.time()
  invisible(.CD$last_activity)
}

cd_idle_seconds <- function()
  as.numeric(difftime(Sys.time(), .CD$last_activity, units = "secs"))

cd_uptime_seconds <- function()
  as.numeric(difftime(Sys.time(), .CD$started_at, units = "secs"))

cd_session_register <- function(session) {
  .CD$sessions[[session$token]] <- session
  cd_touch()
  session$onSessionEnded(function() {
    .CD$sessions[[session$token]] <- NULL
    # A session ending is itself activity: it stops the watchdog from
    # counting a long analysis as idle time just because the user closed
    # one browser tab.
    cd_touch()
  })
  invisible(length(.CD$sessions))
}

cd_n_sessions <- function() length(.CD$sessions)

# ---------------------------------------------------------------------
# Idle watchdog
#
# Runs on later::later in the main R event loop, so it keeps ticking when
# no session is connected -- which is exactly the state it exists to
# detect. Started once, from global.R.
# ---------------------------------------------------------------------
cd_watchdog_start <- function() {
  if (!IDLE_ENABLED) {
    cd_msg("idle watchdog disabled (TETONDAVIS_IDLE_ENABLED=0)")
    return(invisible(FALSE))
  }
  if (isTRUE(.CD$watchdog_on)) return(invisible(FALSE))
  if (!requireNamespace("later", quietly = TRUE)) {
    cd_warn("package 'later' is missing, so the idle watchdog is inactive")
    return(invisible(FALSE))
  }
  .CD$watchdog_on <- TRUE
  cd_msg(sprintf("idle watchdog armed: %s limit, checked every %d s",
                 cd_fmt_dur(IDLE_LIMIT_MIN * 60), IDLE_CHECK_SEC))

  tick <- function() {
    if (!isTRUE(.CD$watchdog_on)) return(invisible(NULL))
    idle <- cd_idle_seconds()
    if (!isTRUE(.CD$shutting_down) && idle >= IDLE_LIMIT_MIN * 60) {
      cd_shutdown_idle(idle)
    } else {
      later::later(tick, IDLE_CHECK_SEC)
    }
    invisible(NULL)
  }
  later::later(tick, IDLE_CHECK_SEC)
  invisible(TRUE)
}

cd_watchdog_stop <- function() { .CD$watchdog_on <- FALSE; invisible(TRUE) }

# The message shown to anyone still connected, and printed to the console
# for whoever reads the server log.
cd_idle_message <- function(idle_sec = cd_idle_seconds()) {
  list(
    title = sprintf("%s has closed", APP_NAME),
    body = paste0(
      "This session was idle for ", cd_fmt_dur(idle_sec),
      ", which reached the ", cd_idle_phrase(),
      " inactivity limit, so the application shut itself down to free the ",
      "machine it was running on."),
    hint = paste0(
      "Nothing was lost that you had already downloaded. Anything still ",
      "held in the session -- loaded data, filters, clustering -- is gone, ",
      "because it lived in memory only. Start ", APP_NAME,
      " again to continue."),
    restart = "Restart with:  Rscript run_app.R",
    visits  = .CD$visits,
    uptime  = cd_fmt_dur(cd_uptime_seconds())
  )
}

cd_shutdown_idle <- function(idle_sec = cd_idle_seconds()) {
  if (isTRUE(.CD$shutting_down)) return(invisible(FALSE))
  .CD$shutting_down <- TRUE
  msg <- cd_idle_message(idle_sec)

  cd_msg(strrep("-", 68))
  cd_msg(msg$title)
  cd_msg("  idle for      : ", cd_fmt_dur(idle_sec))
  cd_msg("  limit         : ", cd_fmt_dur(IDLE_LIMIT_MIN * 60))
  cd_msg("  uptime        : ", msg$uptime)
  cd_msg("  open sessions : ", cd_n_sessions())
  cd_msg(strrep("-", 68))

  # Tell every open browser first, so a user who left a tab open sees an
  # explanation instead of a dead page.
  for (s in .CD$sessions) {
    try(s$sendCustomMessage("cd_shutdown", msg), silent = TRUE)
  }

  finish <- function() {
    for (s in .CD$sessions) try(s$close(), silent = TRUE)
    if (IDLE_STOP_PROCESS) {
      cd_msg("stopping.")
      try(shiny::stopApp(), silent = TRUE)
      # stopApp() returns control to whatever called runApp(); when the
      # app was launched from Rscript there is nothing after it, so quit
      # explicitly. Deferred so the close frames reach the browser.
      if (!interactive()) later::later(function() quit(save = "no", status = 0L), 2)
    } else {
      cd_msg("sessions closed; process left running (TETONDAVIS_IDLE_STOP_PROCESS=0)")
      .CD$shutting_down <- FALSE
      cd_touch()
      later::later(function() { .CD$watchdog_on <- FALSE; cd_watchdog_start() }, 1)
    }
  }
  if (requireNamespace("later", quietly = TRUE))
    later::later(finish, max(1, IDLE_GRACE_SEC)) else finish()
  invisible(TRUE)
}

# ---------------------------------------------------------------------
# Wire a session into both systems. Called once per session from
# server.R.
# ---------------------------------------------------------------------
cd_session_init <- function(input, output, session) {
  cd_session_register(session)
  n <- cd_visitor_bump()

  # Client heartbeat. The browser reports interaction at most once every
  # 30 s (see www/tetondavis.js), which is frequent enough for a 24 h
  # limit and cheap enough to ignore.
  shiny::observeEvent(input$.cd_ping, cd_touch(), ignoreInit = TRUE)
  # Any input change is also activity -- covers a user who is only
  # clicking controls, and keeps long computations from ageing out.
  shiny::observe({
    shiny::reactiveValuesToList(input)
    cd_touch()
  })

  # Hand the client its own idle parameters so it can show a local
  # countdown warning before the server-side limit is reached.
  session$sendCustomMessage("cd_idle_config", list(
    limit_min = IDLE_LIMIT_MIN,
    warn_min  = max(1, min(10, IDLE_LIMIT_MIN %/% 10)),
    enabled   = IDLE_ENABLED
  ))

  invisible(n)
}
