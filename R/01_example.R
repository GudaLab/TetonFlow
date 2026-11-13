# =====================================================================
# TetonFlow :: R/01_example.R  --  the built-in examples
#
# Two public Element Biosciences runs are the built-in examples, each in
# its own folder under example_data/:
#
#   hela_lpp     HeLa, untreated vs lambda phosphatase (run ACE-3376):
#                RNA, protein, phospho-protein, Cell Painting, morphology
#                and images. The default.
#   a549_crispr  A549 IL-1beta time course x CRISPR screen (WHTF-1078):
#                no RNA, but guide identities.
#
# Each folder is a real Cells2Stats output laid out like a user's own
# upload, so loading an example runs the same loader and validator as
# real data. They are too large for the code repository (GitHub) and are
# not in it: each is one zip in the lab's example folder,
#   https://www.gudalab-rtools.net/TetonFlow/example/<zip>
# (config/example_download.json), as GeomxFlow and VisiumFlow keep
# theirs. When an example is chosen -- Validate and load on Data input,
# or the front page's example button -- it is used at once if it is on
# this computer; otherwise its zip is downloaded and unpacked, once, with
# a progress bar, and the run loads by itself when that is done
# (R/mod_data.R). Nothing is downloaded before an example is chosen.
# Each zip's SHA-256 is checked, the
# archive is checked before anything is unpacked (no absolute paths, no
# "..", one top-level folder, a size cap), it is unpacked beside its
# destination and moved into place in one step, so a half-written
# example never exists. An existing folder is never overwritten.
#
# The download runs in a separate R process, so the app stays usable,
# and writes its progress to a status file that the pages poll: the
# front page and Data input say the example is downloading and ask the
# user to wait, with a bar of how much has arrived. One download per example at a
# time, across sessions and processes (a lock file, held by the
# downloading process for as long as it runs).
#
# Settings (environment variable, or config.yml):
#   TETONDAVIS_EXAMPLE_URL    the folder the zips are served from
#   TETONDAVIS_EXAMPLE_AUTO   also download the default example at startup
#                             (0, the default: only when it is chosen)
#   TETONDAVIS_EXAMPLE_DIR    where example folders live (default:
#                             example_data/ in the app folder, else a
#                             per-user data folder if that is read-only)
#   TETONDAVIS_EXAMPLE        which example is the default
#   TETONDAVIS_EXAMPLE_CONFIG another example list (tests use this)
#
# Provenance, licence and citation: example_data/<id>/SOURCE.md.
# =====================================================================

CD_EXAMPLE_MAX_UNPACK <- 4e9    # bytes: refuse an archive that would unpack to more
CD_EXAMPLE_MAX_ENTRIES <- 20000L

cd_example_config <- local({
  cache <- NULL; stamp <- NULL
  function() {
    f <- Sys.getenv("TETONDAVIS_EXAMPLE_CONFIG", cd_file("config", "example_download.json"))
    st <- paste(f, if (file.exists(f)) as.numeric(file.info(f)$mtime) else NA_real_)
    if (is.null(cache) || !identical(stamp, st)) {
      cfg <- if (file.exists(f))
        tryCatch(jsonlite::fromJSON(f, simplifyDataFrame = FALSE), error = function(e) NULL)
      if (is.null(cfg)) cfg <- list(base_url = "", default = "hela_lpp", examples = list())
      cache <<- cfg; stamp <<- st
    }
    cache
  }
})

cd_example_ids <- function()
  vapply(cd_example_config()$examples, function(e) as.character(e$id), "")

cd_example_default <- function() {
  ids <- cd_example_ids()
  d <- Sys.getenv("TETONDAVIS_EXAMPLE", "")
  if (!nzchar(d)) d <- as.character(cd_example_config()$default %||% "")
  if (d %in% ids) d else if (length(ids)) ids[[1]] else "hela_lpp"
}

#' One example's settings from config/example_download.json, with its
#' download URL resolved (TETONDAVIS_EXAMPLE_URL overrides base_url).
cd_example_info <- function(id = cd_example_default()) {
  ex <- Filter(function(e) identical(as.character(e$id), id), cd_example_config()$examples)
  if (!length(ex)) cd_stop("there is no built-in example called '", id, "'")
  e <- ex[[1]]
  base <- Sys.getenv("TETONDAVIS_EXAMPLE_URL", "")
  if (!nzchar(base)) base <- as.character(cd_example_config()$base_url %||% "")
  if (nzchar(base) && !grepl("/$", base)) base <- paste0(base, "/")
  e$url <- if (nzchar(base) && length(e$file)) paste0(base, e$file) else NA_character_
  e$label <- e$label %||% id
  e
}

# ---------------------------------------------------------------------
# Where the examples live
# ---------------------------------------------------------------------
.cd_example_roots <- function() {
  r <- c(Sys.getenv("TETONDAVIS_EXAMPLE_DIR", ""), cd_file("example_data"),
         file.path(tools::R_user_dir("TetonDAVis", "data"), "example_data"))
  unique(normalizePath(r[nzchar(r)], mustWork = FALSE))
}
.cd_has_cells <- function(dir)
  any(file.exists(file.path(dir, c("RawCellStats.parquet", "RawCellStats.csv",
                                   "RawCellStats.csv.gz"))))

# The folder to download into: the first root that is writable.
.cd_example_target_root <- function() {
  for (r in .cd_example_roots()) {
    if (!dir.exists(r)) suppressWarnings(dir.create(r, recursive = TRUE, showWarnings = FALSE))
    if (dir.exists(r) && file.access(r, 2L) == 0L) return(r)
  }
  .cd_example_roots()[[1]]
}

#' The folder of one example: where it is installed, or else where it
#' will be downloaded to.
EXAMPLE_DIR <- function(id = cd_example_default()) {
  for (r in .cd_example_roots()) if (.cd_has_cells(file.path(r, id))) return(file.path(r, id))
  file.path(.cd_example_target_root(), id)
}

# Files the bundle is expected to contain. The cell table is whichever
# of the two forms is present: Parquet when arrow is installed (10x
# smaller and far faster), CSV as the portable fallback.
cd_example_paths <- function(dir = EXAMPLE_DIR()) {
  pick <- function(...) {
    for (f in c(...)) if (file.exists(file.path(dir, f))) return(file.path(dir, f))
    NA_character_
  }
  list(
    dir      = dir,
    cells    = pick("RawCellStats.parquet", "RawCellStats.csv",
                    "RawCellStats.csv.gz"),
    manifest = pick("RunManifest.json", "RunManifest.csv"),
    panel    = pick("Panel.json"),
    runstats = pick("RunStats.json"),
    targets  = pick("TargetCounts.json"),
    assign   = pick("TargetCellAssignmentManifest.csv"),
    wellavg  = pick("AverageNormWellStats.csv"),
    source   = pick("SOURCE.md"),
    meta     = pick("bundle.json"),
    images   = pick(file.path("images", "images.json"))
  )
}

# ---------------------------------------------------------------------
# Download state
# ---------------------------------------------------------------------
.cd_dl_files <- function(id, root = .cd_example_target_root())
  list(status = file.path(root, sprintf(".download_%s.json", id)),
       lock   = file.path(root, sprintf(".download_%s.lock", id)),
       part   = file.path(root, sprintf(".download_%s.zip.part", id)),
       unpack = file.path(root, sprintf(".unpack_%s", id)),
       root   = root)

# Is a download of this example running (in any process)? The worker
# holds an exclusive lock on the lock file for as long as it runs, and
# the operating system drops the lock if the process dies.
.cd_dl_running <- function(id) {
  # This process's own download first: while it is alive the lock is not
  # touched, so a status poll can never take the lock from under a worker
  # that is just starting.
  job <- .cd_dl_jobs[[id]]
  if (!is.null(job) && isTRUE(tryCatch(job$is_alive(), error = function(e) FALSE))) return(TRUE)
  f <- .cd_dl_files(id)
  if (!file.exists(f$lock) || !requireNamespace("filelock", quietly = TRUE)) return(FALSE)
  l <- tryCatch(filelock::lock(f$lock, exclusive = TRUE, timeout = 0), error = function(e) NULL)
  if (is.null(l)) return(TRUE)     # held by a download in another process
  filelock::unlock(l)
  FALSE
}
.cd_dl_jobs <- new.env(parent = emptyenv())

.cd_read_status <- function(path)
  if (file.exists(path)) tryCatch(jsonlite::fromJSON(path), error = function(e) NULL) else NULL

#' Where one example stands: "installed", "downloading", "failed",
#' "missing" (not here, no download yet) or "unavailable" (no URL).
#' Returns a list with state, done/total bytes, a fraction, the URL, the
#' error if any, and `msg`: one HTML sentence for the user.
cd_example_status <- function(id = cd_example_default()) {
  info <- tryCatch(cd_example_info(id), error = function(e) NULL)
  dir <- EXAMPLE_DIR(id)
  out <- list(id = id, state = "missing", done = NA_real_, total = info$bytes %||% NA_real_,
              frac = NA_real_, url = info$url %||% NA_character_, error = NULL, dir = dir,
              label = info$label %||% id)
  if (.cd_has_cells(dir)) { out$state <- "installed"; return(out) }
  f <- .cd_dl_files(id)
  st <- .cd_read_status(f$status)
  running <- .cd_dl_running(id)
  if (running) {
    out$state <- "downloading"
    done <- suppressWarnings(as.numeric(st$done %||% NA))
    if (!is.finite(done) && file.exists(f$part)) done <- file.size(f$part)
    tot <- suppressWarnings(as.numeric(st$total %||% out$total))
    out$done <- done; out$total <- tot
    out$frac <- if (is.finite(done) && is.finite(tot) && tot > 0) min(1, done / tot) else NA_real_
    out$stage <- st$stage %||% "downloading"
  } else if (!is.null(st) && identical(st$state, "failed")) {
    out$state <- "failed"; out$error <- st$error %||% "the download failed"
  } else if (!is.null(st) && st$state %in% c("downloading", "verifying", "unpacking")) {
    out$state <- "failed"
    out$error <- "the download stopped before it finished (its process ended)"
  } else if (is.na(out$url)) {
    out$state <- "unavailable"
  }
  out
}

#' Start downloading an example in the background, unless it is already
#' installed or being downloaded. Returns the status.
cd_example_download <- function(id = cd_example_default(), force_retry = FALSE) {
  s <- cd_example_status(id)
  if (s$state %in% c("installed", "downloading")) return(invisible(s))
  if (identical(s$state, "failed") && !isTRUE(force_retry)) return(invisible(s))
  info <- cd_example_info(id)
  if (is.na(info$url)) return(invisible(s))
  f <- .cd_dl_files(id)
  dest <- file.path(f$root, id)
  args <- list(id = id, url = info$url, sha256 = info$sha256 %||% "",
               bytes = as.numeric(info$bytes %||% NA), unpacked = as.numeric(info$unpacked_bytes %||% NA),
               cells = as.numeric(info$cells %||% NA), dest = dest, files = f,
               max_unpack = CD_EXAMPLE_MAX_UNPACK, max_entries = CD_EXAMPLE_MAX_ENTRIES)
  .cd_write_status(f$status, list(state = "downloading", stage = "starting", done = 0,
                                  total = args$bytes, url = info$url,
                                  started = format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  cd_msg(sprintf("[example] downloading %s from %s", id, info$url))
  job <- if (requireNamespace("callr", quietly = TRUE))
    tryCatch(callr::r_bg(cd_example_download_worker, args = args, supervise = TRUE,
                         package = FALSE,
                         stdout = file.path(f$root, sprintf(".download_%s.log", id)),
                         stderr = "2>&1"),
             error = function(e) e)
  else simpleError("the callr package is not installed")
  if (inherits(job, "error")) {
    .cd_write_status(f$status, list(state = "failed", error = paste(
      "could not start the download:", conditionMessage(job)), url = info$url))
  } else assign(id, job, envir = .cd_dl_jobs)
  invisible(cd_example_status(id))
}

.cd_write_status <- function(path, x) {
  tmp <- paste0(path, ".tmp")
  writeLines(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null"), tmp)
  file.rename(tmp, path)
}

#' The download itself, run in a separate R process by callr: it refers
#' to nothing in the app, only to base R and package::function calls.
#' Writes its state to files$status throughout.
cd_example_download_worker <- function(id, url, sha256, bytes, unpacked, cells, dest, files,
                                       max_unpack, max_entries) {
  status <- function(...) {
    x <- list(...)
    tmp <- paste0(files$status, ".tmp")
    writeLines(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null"), tmp)
    file.rename(tmp, files$status)
  }
  started <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  lk <- if (requireNamespace("filelock", quietly = TRUE))
    filelock::lock(files$lock, exclusive = TRUE, timeout = 5000) else TRUE
  if (is.null(lk)) return(invisible("another process is downloading this example"))
  if (any(file.exists(file.path(dest, c("RawCellStats.parquet", "RawCellStats.csv"))))) {
    if (!isTRUE(lk)) filelock::unlock(lk)
    return(invisible("already installed"))
  }
  # The network's own wording, in plain language for the page.
  reason <- function(msg) {
    msg <- gsub("\\s+", " ", msg)
    code <- regmatches(msg, regexpr("(?<=returned error: )[0-9]{3}", msg, perl = TRUE))
    if (length(code))
      return(sprintf("the server answered HTTP %s for this address%s", code,
                     if (code == "404") " -- the file is not there (yet)" else ""))
    if (grepl("resolve host|Could not resolve|Couldn't resolve", msg, ignore.case = TRUE))
      return("this computer could not reach the server (no internet connection, or a proxy or firewall blocks it)")
    if (grepl("timed out|Timeout|too slow", msg, ignore.case = TRUE))
      return("the connection stalled and was given up after two minutes without progress")
    msg
  }
  fail <- function(msg) {
    msg <- reason(msg)
    unlink(files$part); unlink(files$unpack, recursive = TRUE)
    status(state = "failed", error = msg, url = url, started = started,
           finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
    invisible(msg)
  }
  out <- tryCatch({
    unlink(files$part); unlink(files$unpack, recursive = TRUE)
    last <- 0
    h <- curl::new_handle()
    curl::handle_setopt(h, failonerror = TRUE, followlocation = TRUE, connecttimeout = 30,
                        low_speed_limit = 1000, low_speed_time = 120, noprogress = FALSE,
                        progressfunction = function(down, up) {
                          now <- as.numeric(Sys.time())
                          if (now - last >= 0.5) {
                            last <<- now
                            tot <- if (is.finite(bytes)) bytes else if (down[[1]] > 0) down[[1]] else NA
                            status(state = "downloading", stage = "downloading", done = down[[2]],
                                   total = tot, url = url, started = started)
                          }
                          TRUE
                        })
    status(state = "downloading", stage = "connecting", done = 0, total = bytes, url = url, started = started)
    curl::curl_fetch_disk(url, files$part, handle = h)
    got <- file.size(files$part)
    if (is.finite(bytes) && !identical(as.numeric(got), as.numeric(bytes)))
      stop(sprintf("the file is %s bytes, %s expected: the download is incomplete or the server holds a different file",
                   format(got, big.mark = ","), format(bytes, big.mark = ",")))
    status(state = "downloading", stage = "verifying", done = got, total = got, url = url, started = started)
    if (nzchar(sha256)) {
      h2 <- digest::digest(file = files$part, algo = "sha256")
      if (!identical(tolower(h2), tolower(sha256)))
        stop("the file's SHA-256 is ", h2, ", not ", sha256,
             ": it is not the file this version of the app expects")
    }
    ls <- utils::unzip(files$part, list = TRUE)
    nm <- ls$Name
    bad <- nm[grepl("^(/|\\\\|[A-Za-z]:)", nm) | grepl("(^|/|\\\\)\\.\\.(/|\\\\|$)", nm) | grepl("\\\\", nm)]
    if (length(bad)) stop("the archive holds unsafe paths, e.g. ", bad[[1]])
    if (!all(startsWith(nm, paste0(id, "/"))))
      stop("the archive does not hold a single folder named ", id)
    if (nrow(ls) > max_entries) stop("the archive holds ", nrow(ls), " entries")
    total_un <- sum(as.numeric(ls$Length))
    cap <- min(max_unpack, if (is.finite(unpacked)) 1.5 * unpacked else max_unpack)
    if (total_un > cap) stop("the archive would unpack to ", round(total_un / 1e6), " MB")
    status(state = "downloading", stage = "unpacking", done = got, total = got, url = url, started = started)
    dir.create(files$unpack, recursive = TRUE, showWarnings = FALSE)
    utils::unzip(files$part, exdir = files$unpack)
    src <- file.path(files$unpack, id)
    if (!any(file.exists(file.path(src, c("RawCellStats.parquet", "RawCellStats.csv")))))
      stop("the archive has no cell table (RawCellStats.parquet)")
    meta <- tryCatch(jsonlite::fromJSON(file.path(src, "bundle.json")), error = function(e) NULL)
    if (is.finite(cells) && !is.null(meta$cells) && !identical(as.numeric(meta$cells), as.numeric(cells)))
      stop("the archive holds ", meta$cells, " cells, ", cells, " expected")
    if (dir.exists(dest) && length(list.files(dest, all.files = TRUE, no.. = TRUE)))
      stop(dest, " already holds files; this app never overwrites them -- move that folder ",
           "away to download the example again")
    if (dir.exists(dest)) unlink(dest, recursive = TRUE)
    if (!file.rename(src, dest)) stop("could not move the example into ", dest)
    unlink(files$unpack, recursive = TRUE); unlink(files$part)
    status(state = "done", url = url, started = started, done = got, total = got,
           finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
    "done"
  }, error = function(e) fail(conditionMessage(e)))
  if (!isTRUE(lk)) filelock::unlock(lk)
  invisible(out)
}

# ---------------------------------------------------------------------
# What the pages show
# ---------------------------------------------------------------------

# Is the bundle usable, and if not, why? Returns a list the front page
# and the Data input tab can both render, so the two never disagree.
cd_example_available <- function(dir = EXAMPLE_DIR(), id = basename(dir),
                                 action = "Validate and load") {
  p <- cd_example_paths(dir)
  meta <- if (!is.na(p$meta))
    tryCatch(jsonlite::fromJSON(p$meta), error = function(e) NULL) else NULL

  if (is.na(p$cells)) {
    s <- cd_example_status(id)
    return(list(ok = FALSE, cells = NULL, meta = meta, paths = p, status = s,
                msg = cd_example_status_html(s, action)))
  }

  if (grepl("\\.parquet$", p$cells) && !isTRUE(CD_HAS[["arrow"]]))
    return(list(ok = FALSE, cells = meta$cells, meta = meta, paths = p, msg = paste0(
      "<strong>The example is Parquet, but the <code>arrow</code> ",
      "package is not installed.</strong> Install arrow, then restart the app.")))

  size <- cd_fmt_bytes(file.info(p$cells)$size)
  n    <- meta$cells %|% NA
  list(ok = TRUE, cells = n, meta = meta, paths = p, msg = paste0(
    "<strong>Ready.</strong> ", basename(p$cells), ", ", size,
    if (!is.na(n)) paste0(", ", cd_n(n), " cells") else "",
    if (!is.null(meta$cells_in_run))
      paste0(" -- one whole imaging field per well, with its Cell Painting images and",
             " segmentation masks, from a run of ", cd_n(meta$cells_in_run), " cells.")
    else "."))
}

#' One HTML note for an example that is not installed: downloading (with
#' how far it has got), failed (with the error, the URL and the manual
#' route), or not started (what pressing `action`, the button that
#' chooses it on that page, will do).
cd_example_status_html <- function(s, action = "Validate and load") {
  esc <- htmltools::htmlEscape
  act <- paste0("<strong>", esc(action), "</strong>")
  manual <- paste0(
    "To install it by hand, download <code>", esc(basename(s$url %||% "the zip")),
    "</code>", if (!is.na(s$url %||% NA)) paste0(" from <code>", esc(s$url), "</code>") else "",
    " and unzip it into <code>", esc(dirname(s$dir)), "</code>, or build it from ",
    "Element's public bucket with <code>python setup/make_example_data.py ",
    "example_data/", esc(s$id), " --example ", esc(s$id), "</code>. ",
    "Uploading your own run does not need the example.")
  switch(s$state,
    downloading = paste0(
      "<strong>The example data is downloading &mdash; please wait until it completes.</strong> ",
      esc(cd_example_progress_text(s)), ". ",
      "The run loads by itself when it is done. This happens once; the app keeps working ",
      "meanwhile, and you can upload your own run."),
    failed = paste0(
      "<strong>The example data could not be downloaded:</strong> ", esc(s$error %||% ""),
      ". Address: <code>", esc(s$url %||% "(none)"), "</code>. Press ", act,
      " to try again. ", manual),
    unavailable = paste0(
      "<strong>No download address is set for the example data.</strong> ", manual),
    paste0("<strong>The example data is not on this computer yet.</strong> When you press ", act,
           ", <code>", esc(basename(s$url %||% "the zip")), "</code> (",
           cd_fmt_bytes(s$total %||% NA), ") is downloaded once from <code>",
           esc(sub("[^/]*$", "", s$url %||% "")), "</code> and unpacked, with a progress bar, ",
           "and the run then loads by itself. Uploading your own run does not need the example."))
}

#' How far a download has got, in words: "45.2 MB of 132.6 MB (34%)", or
#' the stage after the last byte (checking, unpacking).
cd_example_progress_text <- function(s) {
  st <- s$stage %||% "downloading"
  if (identical(st, "verifying")) return("Checking the download")
  if (identical(st, "unpacking")) return("Unpacking")
  if (is.finite(s$done %||% NA) && is.finite(s$total %||% NA) && s$done > 0)
    return(sprintf("%s of %s (%.0f%%)", cd_fmt_bytes(s$done), cd_fmt_bytes(s$total),
                   100 * (s$frac %|% 0)))
  "Connecting"
}

#' A progress bar for a download in progress (NULL otherwise): Bootstrap's,
#' striped while it runs, with the percentage in it -- full, and labelled
#' with the stage, while the download is checked and unpacked.
cd_example_progress_bar <- function(s) {
  if (!identical(s$state, "downloading")) return(NULL)
  late <- (s$stage %||% "") %in% c("verifying", "unpacking")
  pct <- if (late) 100L else if (is.finite(s$frac %||% NA)) as.integer(round(100 * s$frac)) else 0L
  div(class = "progress cd-dl-progress",
      div(class = "progress-bar progress-bar-striped active", role = "progressbar",
          `aria-valuenow` = pct, `aria-valuemin` = 0, `aria-valuemax` = 100,
          style = sprintf("width:%d%%;", pct),
          if (late) cd_example_progress_text(s) else sprintf("%d%%", pct)))
}

# One-line description of an example, used in captions and in the
# exported report so a figure made from it is never mistaken for the
# user's own data.
cd_example_caption <- function(id = cd_example_default()) {
  e <- cd_example_info(id)
  paste0(e$label, " -- ", e$readouts %||% "", ". Preprint doi:", e$doi %||% "", ".")
}

#' The run name and source label an example is loaded under.
cd_example_label <- function(id = cd_example_default()) cd_example_info(id)$label
cd_example_run <- function(id = cd_example_default()) cd_example_info(id)$run %||% id

#' Say at startup where the default example stands. It is downloaded when
#' it is chosen; at startup only if TETONDAVIS_EXAMPLE_AUTO is on (a
#' server that should have it ready before anyone asks).
cd_example_autostart <- function() {
  id <- cd_example_default()
  s <- tryCatch(cd_example_status(id), error = function(e) NULL)
  if (is.null(s)) return(invisible(NULL))
  if (identical(s$state, "installed")) {
    cd_msg("  example     : ", id, " (", s$dir, ")")
  } else if (.env_lgl("TETONDAVIS_EXAMPLE_AUTO", FALSE)) {
    # A failed attempt from an earlier start is retried once per start.
    s <- cd_example_download(id, force_retry = TRUE)
    cd_msg("  example     : ", id, " -- ", s$state, " (from ", s$url %||% "no address", ")")
  } else {
    cd_msg("  example     : ", id, " -- not on this computer; downloaded when it is chosen, from ",
           s$url %||% "no address")
  }
  invisible(s)
}
