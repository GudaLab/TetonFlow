# =====================================================================
# TetonFlow :: R/download_helpers.R  (export registry, ported from ScMDAVis)
# Multi-format image export + table export, with a shared registry so
# every figure/table can be downloaded individually OR in bulk (.zip).
# Supported image formats: PNG, JPG, TIFF, PDF, SVG, BMP, EPS, PS
# Tables export as CSV.
# =====================================================================

# label -> file extension (what the user picks in the dropdown)
IMG_FORMATS <- c("PNG" = "png", "JPG" = "jpg", "TIFF" = "tiff", "PDF" = "pdf",
                 "SVG" = "svg", "BMP" = "bmp", "EPS" = "eps", "PS" = "ps")

# Grouping fields offered wherever a panel says "group by". A
# cytoprofiling run always has plate-level grouping (well, well label),
# usually has a perturbation (gene / guide / control type) and gains
# cluster and annotation columns as the pipeline progresses. Returned as
# a named choice vector for selectInput(), so the labels a user sees are
# written once, here.
cluster_fields <- function(cd) {
  if (is.null(cd) || is.null(cd$dt)) return(c("Well" = "Well"))
  nm <- names(cd$dt)
  ch <- character(0)
  add <- function(ch, label, col) if (col %in% nm) c(ch, setNames(col, label)) else ch

  ch <- add(ch, "Cluster",                 "cluster")
  ch <- add(ch, "Subcluster",              "subcluster")
  ch <- add(ch, "Cell state (annotated)",  "cellstate")
  ch <- add(ch, "Cell cycle phase",        "phase")
  ch <- add(ch, "Well",                    "Well")
  ch <- add(ch, "Well label (condition)",  "WellLabel")
  ch <- add(ch, "Perturbed gene",          "Gene")
  ch <- add(ch, "Guide",                   "Guide")
  ch <- add(ch, "Control type",            "ControlType")
  ch <- add(ch, "Imaging tile",            "Tile")
  ch <- add(ch, "Time point",              "Timepoint")
  ch <- add(ch, "Replicate",               "Replicate")
  if (!length(ch)) ch <- c("Well" = "Well")
  ch
}

# TRUE once clustering has been run and written back. Gate on this before
# touching cd$dt$cluster: a run that has passed QC but not clustering has
# no such column, and a panel that assumes it shows an empty plot with no
# explanation.
has_clusters <- function(cd)
  !is.null(cd) && !is.null(cd$dt) && "cluster" %in% names(cd$dt)

# Order cluster labels numerically (0,1,2,...,10,11) instead of as strings
# (0,1,10,11,2). Also natural-sorts subcluster ids like "3_0","3_1","3_10".
sort_clusters <- function(x) {
  x <- unique(as.character(x)); x <- x[!is.na(x)]
  if (length(x) <= 1) return(x)
  num <- suppressWarnings(as.numeric(x))
  if (!any(is.na(num))) return(x[order(num)])
  # subcluster ids like "3_0","3_10": natural sort by numeric chunks; fall
  # back to a plain alphabetical sort if anything goes wrong (e.g. cell-type
  # names) so we never accidentally drop levels
  ord <- tryCatch({
    parts <- strsplit(x, "[^0-9]+")
    maxlen <- max(c(lengths(parts), 1L))
    # rbind (NOT t(vapply)) so the key is ALWAYS an n-row matrix — when every
    # label is non-numeric (e.g. cell-type names with no digits) maxlen == 1 and
    # t(vapply(...)) collapsed to a 1xN matrix, making order() return a single
    # index and dropping all but the first level. rbind keeps n rows.
    key <- do.call(rbind, lapply(parts, function(p) {
      p <- suppressWarnings(as.numeric(p)); length(p) <- maxlen
      p[is.na(p)] <- -1; p
    }))
    o <- do.call(order, c(as.data.frame(key), list(method = "radix")))
    if (length(o) != length(x)) order(x) else o
  }, error = function(e) order(x))
  if (length(ord) != length(x)) ord <- order(x)   # final safety
  x[ord]
}

# ---------------------------------------------------------------------
# Assay accessors.
#
# A TetonFlow object holds several parallel feature matrices over the
# same cells, and panels must not guess which one they are looking at:
#
#   counts      raw per-cell probe counts, as segmented
#   norm        library-size-normalised, log1p
#   scaled      z-scored per feature (for heatmaps and PCA)
#   morph       morphology / texture descriptors, z-scored
#   ratio       phospho / total protein ratios
#
# cd_assay() is the only way a module should reach a matrix, so a missing
# stage produces one clear message instead of a subscript error.
# ---------------------------------------------------------------------
CD_ASSAYS <- c(counts = "Raw counts", norm = "Normalized (log)",
               scaled = "Scaled (z-score)", morph = "Morphology features",
               ratio  = "Phospho / total ratio")

cd_assay <- function(cd, which = "norm", strict = TRUE) {
  if (is.null(cd) || is.null(cd$assays)) {
    if (strict) stop("No data loaded.", call. = FALSE) else return(NULL)
  }
  m <- cd$assays[[which]]
  if (is.null(m) && strict)
    stop(sprintf("The '%s' matrix has not been computed yet.", which), call. = FALSE)
  m
}

cd_has_assay <- function(cd, which)
  !is.null(cd) && !is.null(cd$assays) && !is.null(cd$assays[[which]])

# The best available quantitative matrix, preferring the most processed.
# Used by panels that want "whatever is ready" rather than a named stage.
cd_best_assay <- function(cd) {
  for (a in c("scaled", "norm", "counts"))
    if (cd_has_assay(cd, a)) return(a)
  NULL
}

# Assays a given tab can legitimately offer, as a selectInput() choice
# vector restricted to what exists on this object.
cd_assay_choices <- function(cd, allow = names(CD_ASSAYS)) {
  ok <- allow[vapply(allow, function(a) cd_has_assay(cd, a), logical(1))]
  if (!length(ok)) return(character(0))
  setNames(ok, unname(CD_ASSAYS[ok]))
}

# ---------------------------------------------------------------------
# Mode + regulatory-stage introspection, as seen by a results page.
#
# A page gets (obj_rv, summary_rv) and nothing else, so it used to have to
# INFER why a panel was empty — and always guessed "run the Regulatory stage",
# even when that stage had run and simply could not produce the assay. The
# engine now records both facts; these read them back.
# ---------------------------------------------------------------------
# ---------------------------------------------------------------------
# Pipeline-stage introspection, as seen by a results page.
#
# A panel gets the data object and nothing else, so without this it has
# to GUESS why it is empty -- and the guess is always "run the previous
# stage", even when that stage did run and simply could not produce the
# result (no perturbation column, a single well, a panel with no phospho
# pairs). The pipeline records both facts; these read them back, so a
# panel can say what is actually wrong.
# ---------------------------------------------------------------------
CD_STAGES <- c("load", "qc", "norm", "cluster", "markers", "de",
               "phospho", "spatial", "morph", "annot")

# Has `stage` finished?
stage_ran <- function(cd, stage) {
  d <- tryCatch(cd$stages, error = function(e) NULL)
  !is.null(d) && stage %in% d
}

# Mark a stage complete, with an optional status record explaining a
# stage that ran but produced nothing usable.
stage_mark <- function(cd, stage, ok = TRUE, reason = NULL, detail = NULL) {
  cd$stages <- union(cd$stages %||% character(0), stage)
  cd$status[[stage]] <- list(ok = isTRUE(ok), reason = reason, detail = detail,
                             at = Sys.time())
  cd
}

# Status recorded by one stage.
stage_status <- function(cd, stage) {
  st <- tryCatch(cd$status, error = function(e) NULL)
  if (is.null(st)) return(NULL)
  st[[stage]]
}

# Wrap long explanations so they fit inside a plot placeholder / help block.
wrap_msg <- function(x, width = 74) {
  if (is.null(x) || !length(x)) return(x)
  paste(vapply(strsplit(as.character(x)[1], "\n", fixed = TRUE)[[1]],
               function(ln) paste(strwrap(ln, width = width), collapse = "\n"),
               character(1)), collapse = "\n")
}

# The one message a panel should show when it has nothing to draw.
# Returns NULL when the stage DID succeed, i.e. the caller should plot.
#
#   stage - entry in CD_STAGES
#   what  - human name of the thing, e.g. "phospho/total ratios"
#   tab   - the tab label a user should open to produce it
cd_why <- function(cd, stage, what, tab = NULL) {
  if (is.null(cd) || is.null(cd$dt))
    return(wrap_msg(paste0(
      "No data loaded yet. Open the Data Upload tab and either load the ",
      "built-in example run or upload your own Cells2Stats output.")))
  st <- stage_status(cd, stage)
  if (is.null(st)) {
    where <- tab %||% unname(CD_TAB_LABELS[stage]) %||% stage
    return(wrap_msg(paste0(
      what, " has not been computed yet. Open the '", where,
      "' tab and run it.")))
  }
  if (isTRUE(st$ok)) return(NULL)
  msg <- paste0(what, " is not available.\n\nReason: ",
                st$reason %|% "not recorded")
  if (!is_blank(st$detail)) msg <- paste0(msg, "\n\n", st$detail)
  wrap_msg(msg)
}

# ---------------------------------------------------------------------
# Force a SEQUENTIAL future plan for the duration of the CALLING function.
#
# The interactive pages compute in the MAIN R process. When a multisession
# plan is active, library internals that call future_lapply()/future_sapply()
# try to spawn workers from inside an already-running reactive context and
# abort with
#     Warning: Caught FutureLaunchError. Canceling all iterations ...
# The half-started worker also inherits the ENVIRONMENT rather than
# .libPaths(), so a package the app can see is invisible inside it. Either
# way the result is a silently degenerate or failed compute.
#
# Nested parallelism is the problem, not parallelism: the heavy stages
# (clustering, marker testing, spatial statistics) parallelise inside
# themselves. This is the shared guard so every page does it the same way.
# Restores the previous plan on the CALLER's exit.
# ---------------------------------------------------------------------
use_sequential_plan <- function() {
  if (!requireNamespace("future", quietly = TRUE)) return(invisible(FALSE))
  old <- tryCatch(future::plan("sequential"), error = function(e) NULL)
  if (is.null(old)) return(invisible(FALSE))
  # bquote() inlines the plan OBJECT: a bare quote(old) would be looked up in
  # the caller's frame after this function has already returned.
  expr <- bquote(try(future::plan(.(old)), silent = TRUE))
  do.call(on.exit, list(expr, add = TRUE), envir = parent.frame())
  invisible(TRUE)
}

# ---------------------------------------------------------------------
# Per-page run status. Put pageStatusUI(ns, c("go", ...)) at the top of a
# page (lists the page's Run-button id(s)). Clicking any of those buttons
# flips the status to "Running..." instantly (client-side JS, so it shows
# even though the compute then blocks the session). Call mark_done() /
# mark_failed() from the server when the compute finishes.
# ---------------------------------------------------------------------
pageStatusUI <- function(ns, btn_ids = "go") {
  pid <- ns("pstatus")
  binds <- paste(vapply(btn_ids, function(b) paste0(
    "$(document).on('click', '#", ns(b), "', function(){",
    "var e=document.getElementById('", pid, "');",
    "if(e){e.innerHTML='<span style=\"color:#e67e22\">&#9203; Running\\u2026 open the Run Log tab to follow live progress.</span>';}});"),
    character(1)), collapse = "\n")
  tagList(
    tags$div(id = pid,
             style = "padding:6px 10px;border-radius:4px;background:#f4f6f9;font-weight:bold;color:#888",
             "Status: idle"),
    tags$script(HTML(binds)))
}
# Target the status div by explicit CSS id selector. (shinyjs::html() auto-
# namespaces a bare `id` inside a module, so passing session$ns(...) as the id
# would double-namespace and update nothing; `selector` is taken literally.)
# Append a timestamped line to the shared Run Log file. In the session the
# log belongs to, the line also streams to the Run Log's live console at
# once, while the step that wrote it is still running (cd_console_emit,
# R/00_console.R). `shared` may be NULL (no-op).
runlog_note <- function(shared, msg, level = "STEP") {
  if (is.null(shared)) return(invisible())
  lf <- shared$logfile
  line <- sprintf("[%s] [%s] %s\n",
                  format(Sys.time(), "%Y-%m-%d %H:%M:%S"), level, msg)
  cat("[TetonFlow] ", line, sep = ""); flush.console()
  # In the session this log belongs to, the console writes the line and
  # streams it to the Run status tab; anywhere else it is written here.
  s <- .cd_console_session()
  if (!is.null(s) && identical(s$userData$cd_logfile, lf)) cd_console_emit(msg, level, s)
  else if (!is.null(lf)) try(cat(line, file = lf, append = TRUE), silent = TRUE)
  invisible()
}

# Tee the messages and warnings `expr` emits into `logfile`, without
# swallowing them: withCallingHandlers does not unwind, and no restart is
# invoked, so each condition continues to the console (and to any outer
# handler) exactly as it would have. A failure to write the log must never
# take the analysis down with it, hence the try().
with_log_tee <- function(logfile, expr) {
  if (is.null(logfile) || !nzchar(logfile)) return(expr)
  put <- function(tag, m) {
    txt <- sub("\n$", "", conditionMessage(m))
    s <- .cd_console_session()
    if (!is.null(s) && identical(s$userData$cd_logfile, logfile))
      cd_console_emit(txt, tag, s)            # log file + live console
    else try(cat(sprintf("[%s] [%s] %s\n",
                         format(Sys.time(), "%Y-%m-%d %H:%M:%S"), tag, txt),
                 file = logfile, append = TRUE), silent = TRUE)
  }
  withCallingHandlers(expr,
    message = function(m) put("MSG", m),
    warning = function(w) put("WARN", w))
}

# Run one button's work for the Run Log: every message and warning it
# raises (with_log_tee) and everything it prints (cd_with_stdout) goes to
# the live console as it happens, and the run can be stopped with Cancel
# running analysis (cd_cancelable, R/00_console.R). A cancelled run ends
# the button's observer quietly, so none of its results are applied;
# on_cancel() is called first, for a page that shows its own progress
# (Bulk Downloads). No-op wrapper when there is no logfile yet.
with_runlog <- function(shared, expr, on_cancel = NULL) {
  on.exit(cd_release_memory_soon(), add = TRUE)
  lf <- if (!is.null(shared)) shared$logfile else NULL
  if (is.null(lf)) return(expr)
  s <- .cd_console_session()
  cd_cancelable(cd_with_stdout(with_log_tee(lf, expr), s), s,
                on_cancel = function(cond) {
                  cd_run_cancelled(s)
                  if (is.function(on_cancel)) try(on_cancel(), silent = TRUE)
                })
}

# Memory (R/davis_common.R): once the page has taken the result of a run, the
# memory the run used goes back to the system (garbage collection, then on
# Linux malloc_trim) and the live console says what this R session now uses.
# Runs that end close together are released once.
.cd_mem <- new.env(parent = emptyenv())
cd_release_memory_soon <- function(session = .cd_console_session(), delay = 2) {
  if (!exists("davis_release_memory", mode = "function") || isTRUE(.cd_mem$pending)) return(invisible(FALSE))
  .cd_mem$pending <- TRUE
  later::later(function() {
    .cd_mem$pending <- FALSE
    davis_release_memory(log = function(text) {
      if (!is.null(session) && !isTRUE(tryCatch(session$isClosed(), error = function(e) TRUE)))
        cd_console_emit(paste("[Memory]", text), "INFO", session)
    })
  }, delay)
  invisible(TRUE)
}

# A run stopped with Cancel running analysis: the click is recorded as
# cancelled, the page's status line and a notification say so.
cd_run_cancelled <- function(session) {
  if (is.null(session)) return(invisible())
  a <- session$userData$cd_action
  if (is.environment(a)) {
    a$cancelled <- TRUE
    a$note <- "cancelled by the user; nothing from this run was applied"
  }
  cd_console_emit(paste("cancelled by the user: nothing from this run was applied;",
                        "the previous results are kept"), "CANCEL", session)
  mark_cancelled(session)
  try(showNotification(paste("Analysis cancelled. Nothing from this run was applied;",
                             "the previous results are kept."),
                       type = "warning", duration = 10, session = session), silent = TRUE)
  invisible()
}

mark_done <- function(session)
  shinyjs::html(selector = paste0("#", session$ns("pstatus")),
    html = "<span style='color:#27ae60'>&#10004; Completed</span>")
mark_cancelled <- function(session)
  try(shinyjs::html(selector = paste0("#", session$ns("pstatus")),
    html = "<span style='color:#c0392b'>&#9632; Cancelled: the previous results are kept</span>"),
    silent = TRUE)
mark_failed <- function(session, msg = NULL) {
  cd_console_emit(paste("failed:", msg %||% "see the page"), "FAIL")
  shinyjs::html(selector = paste0("#", session$ns("pstatus")),
    html = paste0("<span style='color:#c0392b'>&#10008; Failed",
           if (!is.null(msg)) paste0(": ", substr(msg, 1, 90)) else "", "</span>"))
}

# ---------------------------------------------------------------------
# Render any plot (ggplot/patchwork or a base-R recordedPlot) to `file`
# in the requested format. Raster formats honor dpi; vector formats
# (pdf/svg/eps/ps) are resolution-independent.
# ---------------------------------------------------------------------
render_plot_to_file <- function(plot, file, fmt,
                                width = 8, height = 6, dpi = 300) {
  fmt <- tolower(fmt)
  is_gg <- inherits(plot, c("ggplot", "patchwork"))
  if (is_gg) plot <- cd_reflow(plot, width * 72)   # text to the file's own width

  if (is_gg) {
    # ggsave device names differ slightly from our extensions
    dev_map <- c(png = "png", jpg = "jpeg", jpeg = "jpeg", tiff = "tiff",
                 bmp = "bmp", pdf = "pdf", svg = "svg", eps = "eps", ps = "ps")
    device <- dev_map[[fmt]]
    # prefer svglite for cleaner SVG when available
    if (fmt == "svg" && requireNamespace("svglite", quietly = TRUE))
      device <- svglite::svglite
    ggplot2::ggsave(filename = file, plot = plot, device = device,
                    width = width, height = height, dpi = dpi,
                    units = "in", limitsize = FALSE)
    return(invisible(file))
  }

  # ---- base graphics / recordedPlot path ----
  open_dev <- function() {
    switch(fmt,
      png  = grDevices::png(file, width = width, height = height, units = "in", res = dpi),
      jpg  = ,
      jpeg = grDevices::jpeg(file, width = width, height = height, units = "in", res = dpi, quality = 95),
      tiff = grDevices::tiff(file, width = width, height = height, units = "in", res = dpi, compression = "lzw"),
      bmp  = grDevices::bmp(file, width = width, height = height, units = "in", res = dpi),
      pdf  = grDevices::pdf(file, width = width, height = height),
      svg  = grDevices::svg(file, width = width, height = height),
      eps  = grDevices::postscript(file, width = width, height = height,
                                   horizontal = FALSE, onefile = FALSE, paper = "special"),
      ps   = grDevices::postscript(file, width = width, height = height,
                                   horizontal = FALSE, onefile = FALSE, paper = "special"),
      stop("Unsupported format: ", fmt))
  }
  open_dev()
  on.exit(grDevices::dev.off())
  if (inherits(plot, "recordedplot")) grDevices::replayPlot(plot)
  else if (is.function(plot)) plot()
  else print(plot)
  invisible(file)
}

# Strip characters that are illegal in a Windows path / zip entry, so a tab
# label can be used verbatim as a folder name without breaking the archive.
# (None of the current labels need it — this just keeps a future rename safe.)
.safe_dirname <- function(x) {
  x <- gsub('[<>:"/\\\\|?*]', "-", as.character(x))
  x <- gsub("[[:cntrl:]]", "", x)
  x <- trimws(gsub("[ .]+$", "", x))          # no trailing spaces or dots
  if (!nzchar(x)) "misc" else x
}

# Map a page/module id (first token of the Shiny namespace) to the folder used
# to group bulk-download files by tab. The name is the TAB'S OWN LABEL, taken
# from CD_TAB_LABELS in global.R — the same vector that builds the sidebar
# menu — so an exported folder always reads exactly like the menu entry the
# user clicked ("Differential analysis", not "DE_and_abundance").
page_folder <- function(id) {
  id <- id %||% "misc"
  lbl <- NULL
  if (exists("CD_TAB_LABELS", inherits = TRUE)) {
    m <- get("CD_TAB_LABELS", inherits = TRUE)
    if (id %in% names(m)) lbl <- unname(m[[id]])
  }
  .safe_dirname(lbl %||% id)
}
# the page id is the first token of a module's namespace ("qc-vln_rna-plot")
.page_of <- function(session)
  tryCatch(strsplit(session$ns("x"), "-", fixed = TRUE)[[1]][1],
           error = function(e) "misc")

# A process-wide registry of exportable figures and tables. Modules add
# their plot/table closures here; the bulk-download handler iterates it.
# *_pages map each reg_name to the page id, so the bulk zip can group files
# into per-tab folders.
new_registry <- function() {
  reactiveValues(plots = list(), tables = list(),
                 plot_pages = list(), table_pages = list(),
                 plot_subs = list(), table_subs = list(),
                 # arbitrary HTML artifacts (e.g. interactive visNetwork): each
                 # is a function(file) that writes the .html and returns TRUE,
                 # or returns FALSE when there is nothing to export yet.
                 htmls = list(), html_pages = list(), html_subs = list(),
                 # plain-text artifacts (e.g. the full session report). Same
                 # contract as htmls; the file extension is per-item.
                 texts = list(), text_pages = list(), text_subs = list(),
                 text_ext = list())
}

# Register an HTML artifact for bulk export. `save_fun` is a function(file) that
# writes a self-contained .html to `file` and returns TRUE (or FALSE/NULL when
# there's nothing to write). Call from inside a module so the page is tagged.
# ---------------------------------------------------------------------
# Register ONE export item per option of a plot-type dropdown, so the bulk
# zip carries every view of a figure instead of only whichever option the
# user happened to leave selected when they hit Download. This is the same
# contract the enrichment pages already use (enrich_register_all_plots) —
# generalised so the Feature, DE and Condition pages can use it too.
#
#   plot_fun(view)  builds the figure for one dropdown value
#   views           named vector  c("Dot plot" = "dot", Violin = "violin", ...)
#                   names become the file name, values are passed to plot_fun
# Item names are "<base_name>_<Label>" with non-alphanumerics collapsed to "_".
# Call from inside a module so the tab is tagged from the session namespace.
# ---------------------------------------------------------------------
register_view_variants <- function(registry, session, base_name, plot_fun,
                                   views, subgroup = NULL) {
  labs <- names(views); if (is.null(labs)) labs <- as.character(views)
  isolate(for (i in seq_along(views)) local({
    v  <- unname(views[[i]])
    nm <- paste0(base_name, "_", gsub("^_+|_+$", "",
                                      gsub("[^A-Za-z0-9]+", "_", labs[[i]])))
    registry$plots[[nm]]      <- function() plot_fun(v)
    registry$plot_pages[[nm]] <- .page_of(session)
    if (!is.null(subgroup)) registry$plot_subs[[nm]] <- subgroup
  }))
  invisible(TRUE)
}

# Tables that go into the export without a box on the page: the data
# behind a figure, or a table too long to serve to a browser. `tables` is
# a named list of functions returning a data frame (NULL: not run).
register_tables <- function(registry, session, tables, subgroup = NULL) {
  isolate(for (nm in names(tables)) local({
    f <- tables[[nm]]; n <- nm
    registry$tables[[n]]      <- function() f()
    registry$table_pages[[n]] <- .page_of(session)
    if (!is.null(subgroup)) registry$table_subs[[n]] <- subgroup
  }))
  invisible(TRUE)
}

registerHtml <- function(registry, reg_name, save_fun, session, subgroup = NULL) {
  isolate({
    registry$htmls[[reg_name]] <- save_fun
    registry$html_pages[[reg_name]] <- .page_of(session)
    if (!is.null(subgroup)) registry$html_subs[[reg_name]] <- subgroup
  })
}

# Register a PLAIN-TEXT artifact for bulk export (e.g. the full session
# report, which belongs in a .txt — not squeezed into a CSV). `save_fun` is a
# function(file) that writes the text and returns TRUE, or FALSE/NULL when
# there is nothing to write yet.
registerText <- function(registry, reg_name, save_fun, session,
                         subgroup = NULL, ext = "txt") {
  isolate({
    registry$texts[[reg_name]] <- save_fun
    registry$text_pages[[reg_name]] <- .page_of(session)
    registry$text_ext[[reg_name]] <- ext
    if (!is.null(subgroup)) registry$text_subs[[reg_name]] <- subgroup
  })
}

# ---------------------------------------------------------------------
# Reusable PLOT panel (module). Shows the plot, a format dropdown, size
# inputs and a per-figure download button; also registers the figure
# for bulk export.
# ---------------------------------------------------------------------
#' A button that starts a computation. Every one in the app looks the
#' same -- one colour, a play icon, the width of its panel -- and the
#' panel holding it takes that colour in its header (.cd-run-box in
#' www/tetondavis.css, set by www/tetondavis.js), so what runs something
#' can be told at a glance on every tab. Buttons that navigate, edit a
#' list or download stay neutral.
cd_run_button <- function(id, label, ..., block = TRUE, icon = shiny::icon("play"))
  shinyWidgets::actionBttn(id, label, icon = icon, style = "unite",
                           color = "primary", size = "md", block = isTRUE(block),
                           class = "cd-run", ...)

plotBoxUI <- function(id, title, height = "500px", width = 6,
                      status = "primary") {
  ns <- NS(id)
  .cd_box_kind(box(
    title = title, width = width, status = status, solidHeader = TRUE,
    collapsible = TRUE,
    # As in GeomxFlow and VisiumFlow: "Download plot" above the figure
    # opens a dialog for the file's size, resolution and format
    # (plotBoxServer). JPG is the default format across the app.
    div(class = "cd-result-actions",
        shinyWidgets::actionBttn(ns("dlg"), "Download plot", style = "unite", color = "primary",
                                 icon = icon("download"), size = "sm")),
    # "What this shows", above the figure, when the page supplies one
    # (plotBoxServer's `about`); empty otherwise.
    uiOutput(ns("about")),
    # let the plot fill the width; box grows with its content
    withSpinner(plotOutput(ns("plot"), height = height, width = "100%"), type = 4)
  ), "figure")
}

# ---- the "Download plot" dialog ----------------------------------------------
.cd_clamp <- function(x, lo, hi, default) {
  x <- suppressWarnings(as.numeric(x))
  if (length(x) != 1L || !is.finite(x)) return(default)
  min(max(x, lo), hi)
}
.cd_fmt <- function(f) {
  f <- tolower(as.character(f %||% ""))
  if (length(f) == 1L && f %in% IMG_FORMATS) f else "jpg"
}
#' What the dialog opens with: the figure's size as drawn on the page (in
#' inches, as the bulk export sizes it), 300 dpi, JPG.
cd_plot_dialog_defaults <- function(reg_name) {
  d <- .rendered_dims(reg_name)
  list(w = .cd_clamp(round(d$w %||% 8, 1), 1, 49, 8), h = .cd_clamp(round(d$h %||% 6, 1), 1, 49, 6),
       dpi = 300, fmt = "jpg")
}
cd_plot_dialog <- function(ns, reg_name) {
  d <- cd_plot_dialog_defaults(reg_name)
  modalDialog(
    title = tags$strong(paste("Download", gsub("_", " ", reg_name))),
    numericInput(ns("h"), h5("Figure height (up to 49 inches)"), value = d$h, min = 1, max = 49, width = "300px"),
    numericInput(ns("w"), h5("Figure width (up to 49 inches)"), value = d$w, min = 1, max = 49, width = "300px"),
    numericInput(ns("dpi"), h5("Figure resolution (dpi: 72 to 600)"), value = d$dpi, min = 72, max = 600,
                 width = "300px"),
    selectInput(ns("fmt"), "Image format", choices = IMG_FORMATS, selected = d$fmt, width = "300px"),
    shinyWidgets::downloadBttn(ns("dl"), "Download", style = "unite", color = "primary"),
    size = "s", easyClose = TRUE, footer = modalButton("Close"))
}

# Mark a box (the column shinydashboard::box() returns) as a figure or a
# table box, as GeomxFlow's gdsp_box_kind() does: the class colours it
# and tells the page layout where it goes.
.cd_box_kind <- function(b, kind = c("figure", "table")) {
  kind <- match.arg(kind)
  inner <- b$children[[1]]
  inner$attribs$class <- paste(inner$attribs$class, paste0("cd-box-", kind))
  b$children[[1]] <- inner
  b
}

# plot_fun: a zero-arg function (or reactive) returning a plot object.
# height_fun (optional): a zero-arg function returning a pixel height, so a
# page can auto-size the canvas to the amount of content (e.g. number of
# genes/panels selected). When NULL the fixed UI height is used.
# What an unfilled table box says: the coloured buttons are the only
# controls that start a computation, so this is always the way forward.
CD_TABLE_NOT_YET <- paste("Nothing to show yet: run this tab's analysis (its coloured Run button) to fill this table.")

# The figure's alt text, which Shiny reads from the plot (labs(alt = ...))
# for the <img> it draws: what a screen reader announces, and how a browser
# check tells a figure from a message. A placeholder says "Not drawn:" and
# its message; a figure without alt text of its own gets its title.
cd_plot_alt <- function(p, fallback = "") {
  if (!inherits(p, "ggplot")) return(p)
  alt <- if (isTRUE(attr(p, "cd_placeholder"))) {
    paste("Not drawn:", attr(p, "cd_message") %||% "no result yet")
  } else {
    own <- tryCatch(ggplot2::get_alt_text(p), error = function(e) "")
    if (length(own) && nzchar(own[1])) return(p)
    t <- tryCatch(p$labels$title, error = function(e) NULL)
    paste("Figure:", if (is.character(t) && length(t) && nzchar(t[1])) gsub("\\s+", " ", t[1]) else fallback)
  }
  tryCatch(p + ggplot2::labs(alt = alt), error = function(e) p)
}

plotBoxServer <- function(id, plot_fun, registry, reg_name, height_fun = NULL,
                          subgroup = NULL, about = NULL) {
  moduleServer(id, function(input, output, session) {
    # `about`: a function returning text or tags that says what the figure
    # shows, drawn above it as "What this shows".
    # A figure without such text still gets the (empty) output: one the
    # page draws but the server never fills stays "recalculating" for good.
    output$about <- renderUI({
      if (!is.function(about)) return(NULL)
      a <- tryCatch(about(), error = function(e) NULL)
      if (is.null(a) || (is.character(a) && !any(nzchar(a)))) return(NULL)
      div(class = "cd-about", tags$strong("What this shows. "),
          if (is.character(a)) HTML(paste(htmltools::htmlEscape(a), collapse = " ")) else a)
    })
    # bg = "white": force the plotting-device background white so panels whose
    # ggplot plot.background is transparent don't show the dark page behind
    # them (the "black after white" seen on some Condition-tab plots).
    # draw(), not plot_fun(), so every render also records the size the
    # panel was drawn at -- that is what the bulk export sizes each file by
    # The text is re-flowed to the width the panel is drawn at (cd_reflow),
    # so a caption written for a full-width box does not run off a half-
    # width one on a narrow screen.
    draw <- function() {
      p <- plot_fun(); .remember_plot_dims(reg_name)
      d <- tryCatch(grDevices::dev.size("in"), error = function(e) NULL)
      if (length(d) == 2L && all(is.finite(d))) p <- cd_reflow(p, d[[1]] * 72)
      cd_plot_alt(p, reg_name)
    }
    # cd_console_render: what the figure prints while it is drawn (package
    # messages, warnings) reaches the Run status console too.
    if (is.null(height_fun))
      output$plot <- cd_console_render(renderPlot(draw(), bg = "white"))
    else output$plot <- cd_console_render(renderPlot(draw(), height = height_fun, bg = "white"))
    # "Download plot": GeomxFlow's dialog -- height and width (1-49 in),
    # resolution (72-600 dpi) and format -- opening with the figure's own
    # size as drawn on the page, 300 dpi and JPG.
    observeEvent(input$dlg, showModal(cd_plot_dialog(session$ns, reg_name)), ignoreInit = TRUE)
    output$dl <- downloadHandler(
      filename = function() paste0(reg_name, ".", .cd_fmt(input$fmt)),
      content  = cd_log_download(paste("download", reg_name), function(file) {
        d <- cd_plot_dialog_defaults(reg_name)
        render_plot_to_file(plot_fun(), file, .cd_fmt(input$fmt),
                            .cd_clamp(input$w, 1, 49, d$w), .cd_clamp(input$h, 1, 49, d$h),
                            .cd_clamp(input$dpi, 72, 600, d$dpi))
      })
    )
    # register for bulk export (store the closure + which tab it belongs to)
    isolate({
      registry$plots[[reg_name]] <- plot_fun
      registry$plot_pages[[reg_name]] <- .page_of(session)
      if (!is.null(subgroup)) registry$plot_subs[[reg_name]] <- subgroup
    })
  })
}

# ---------------------------------------------------------------------
# Reusable TABLE panel (module). Interactive DT + CSV download +
# registration for bulk export.
# ---------------------------------------------------------------------
tableBoxUI <- function(id, title, width = 12, status = "info", dl_label = "Download as csv") {
  ns <- NS(id)
  .cd_box_kind(box(
    title = title, width = width, status = status, solidHeader = TRUE,
    collapsible = TRUE,
    # "Download as csv" above the table, as in GeomxFlow and VisiumFlow.
    div(class = "cd-result-actions",
        shinyWidgets::downloadBttn(ns("dl"), dl_label, style = "unite", color = "primary",
                                   size = "sm")),
    withSpinner(DT::DTOutput(ns("tbl")), type = 4)
  ), "table")
}

# df_fun: zero-arg function/reactive returning a data.frame.
# register = FALSE keeps the on-page table + its own CSV button but leaves the
# item OUT of the bulk zip (used where the bulk export ships a nicer format).
tableBoxServer <- function(id, df_fun, registry, reg_name, subgroup = NULL,
                           register = TRUE, filename = NULL, selection = "multiple",
                           truncate = NULL) {
  moduleServer(id, function(input, output, session) {
    # DT is handed positional column names (c1, c2, ...) and shown the real
    # ones as the header. Its server-side handler looks up every column the
    # browser asks for by name and checks only the column COUNT, so a table
    # whose column names follow a control -- the groups table's first column
    # is "Cluster" or "Condition" -- failed with "The column name 'Cluster'
    # is not found in data" whenever the table still on screen asked for a
    # page after the control changed (found driving the app in Firefox).
    # The copy/CSV buttons read the header, the download button df_fun().
    output$tbl <- DT::renderDT({
      d <- df_fun()
      if (inherits(d, "data.table")) d <- as.data.frame(d)
      opts <- list(pageLength = 10, scrollX = TRUE, dom = "Bfrtip", buttons = c("copy", "csv"))
      # Nothing to show yet: a one-row note saying what fills the table.
      # DT was once handed NULL here, which makes a widget with no columns
      # and no table; drawn on a tab hidden at the time, it never recovered
      # when the data came, and the box stayed empty (Batch comparisons,
      # headless Firefox, 2026-10-20). df_fun() is unchanged, so the export
      # still lists such a table as NOT RUN.
      if (!is.data.frame(d) || !ncol(d))
        d <- data.frame(note = attr(d, "cd_message") %||% CD_TABLE_NOT_YET, check.names = FALSE)
      # `truncate`: column -> characters shown on the page; the download
      # (df_fun) keeps the full text.
      for (k in intersect(names(truncate), names(d))) {
        x <- as.character(d[[k]]); n <- truncate[[k]]
        long <- !is.na(x) & nchar(x) > n
        x[long] <- paste0(substr(x[long], 1, n - 1L), "\u2026")
        d[[k]] <- x
      }
      shown <- names(d)
      names(d) <- sprintf("c%d", seq_len(ncol(d)))
      DT::datatable(d, rownames = FALSE, filter = "top", colnames = shown,
                    extensions = "Buttons", options = opts, selection = selection)
    })
    output$dl <- downloadHandler(
      filename = function() filename %||% paste0(reg_name, ".csv"),
      content  = cd_log_download(paste("download", reg_name), function(file)
        utils::write.csv(cd_flatten_list_cols(df_fun()), file,
                         row.names = FALSE))
    )
    if (isTRUE(register)) isolate({
      registry$tables[[reg_name]] <- df_fun
      registry$table_pages[[reg_name]] <- .page_of(session)
      if (!is.null(subgroup)) registry$table_subs[[reg_name]] <- subgroup
    })
  })
}

# ---------------------------------------------------------------------
# Bulk export: zip every registered figure (in the chosen format(s))
# and every registered table (CSV).
# ---------------------------------------------------------------------
# Derive a sensible figure size (inches) from the plot itself, so bulk
# exports are auto-sized instead of forced to one fixed width/height. Multi-
# panel patchwork objects (CoveragePlot, multi-gene Vln/Feature) grow with
# their panel grid; single ggplots use a clean default.
# Size each exported figure from the figure itself, in two steps.
#
# 1. THE SIZE IT WAS DRAWN AT. The device inside renderPlot() *is* the
#    on-screen panel, so dev.size("in") taken during a render is the true
#    generated-image size (panel px / 72). plotBoxServer() records it per
#    registered name; the bulk export reuses it, so a wide panel exports
#    wide and a tall one exports tall instead of every figure being forced
#    into one 8 x 6 in shape.
# 2. WHAT THE CONTENT NEEDS. A facet grid, a long discrete axis (dot plots
#    over 60 genes, GO bar plots over 30 terms) or a patchwork panel grid
#    needs more paper than the browser box it was squeezed into, so those
#    raise the size. Nothing ever shrinks below what the content needs.
#
# One store for the whole process: the app is single-user, and a stale entry
# is only ever a size hint that the content minimum can still override.
.PLOT_DIMS <- new.env(parent = emptyenv())

.remember_plot_dims <- function(reg_name) {
  d <- tryCatch(grDevices::dev.size("in"), error = function(e) NULL)
  if (length(d) == 2L && all(is.finite(d)) && all(d > 0.5))
    assign(reg_name, list(w = d[[1]], h = d[[2]]), envir = .PLOT_DIMS)
  invisible(NULL)
}

.rendered_dims <- function(reg_name) {
  if (!is.character(reg_name) || length(reg_name) != 1L) return(NULL)
  if (exists(reg_name, envir = .PLOT_DIMS, inherits = FALSE))
    get(reg_name, envir = .PLOT_DIMS, inherits = FALSE) else NULL
}

# Facet grid + discrete-axis category counts of a ggplot, or NULL.
.gg_shape <- function(p) {
  b <- tryCatch(ggplot2::ggplot_build(p), error = function(e) NULL)
  if (is.null(b)) return(NULL)
  lay <- tryCatch(b$layout$layout, error = function(e) NULL)
  nc <- if (is.null(lay$COL)) 1L else max(1L, length(unique(lay$COL)))
  nr <- if (is.null(lay$ROW)) 1L else max(1L, length(unique(lay$ROW)))
  ncat <- function(sc) {
    if (is.null(sc) || !inherits(sc, "ScaleDiscretePosition")) return(0L)
    length(tryCatch(sc$get_limits(), error = function(e) character(0)))
  }
  list(nc = nc, nr = nr,
       nx = ncat(tryCatch(b$layout$panel_scales_x[[1]], error = function(e) NULL)),
       ny = ncat(tryCatch(b$layout$panel_scales_y[[1]], error = function(e) NULL)))
}

.auto_dims <- function(p, rendered = NULL) {
  # --- what the content needs (NA = no demand, use the drawn size) ---
  cw <- NA_real_; ch <- NA_real_
  if (inherits(p, "patchwork")) {
    n <- tryCatch(length(p$patches$plots) + 1L, error = function(e) NA_integer_)
    if (is.na(n) || n < 1) n <- 4L
    nc <- ceiling(sqrt(n)); nr <- ceiling(n / nc)
    cw <- max(7, nc * 4.5); ch <- max(5, nr * 3.5)
  } else if (inherits(p, "ggplot")) {
    g <- .gg_shape(p)
    if (!is.null(g)) {
      # per-panel inches: 3.2 wide / 2.6 tall, plus 0.13 in per category on a
      # discrete axis (a 60-gene x axis needs ~7.8 in of panel, not 3.2)
      pw <- max(3.2, 0.13 * g$nx); ph <- max(2.6, 0.13 * g$ny)
      if (g$nc > 1L || g$nr > 1L || g$nx > 20L || g$ny > 20L) {
        cw <- 1.4 + g$nc * pw; ch <- 1.1 + g$nr * ph
      }
    }
  }
  # --- the size it was actually drawn at, else the old default ---
  w <- 8; h <- 6
  if (!is.null(rendered) && all(is.finite(c(rendered$w, rendered$h)))) {
    w <- rendered$w; h <- rendered$h
  }
  if (is.finite(cw)) w <- max(w, cw)
  if (is.finite(ch)) h <- max(h, ch)
  list(w = min(max(w, 3), 40), h = min(max(h, 3), 40))
}
# Capture a BASE-graphics figure (dendrogram, correlogram, hub-gene network,
# module co-expression UMAP) as a recordedplot.
#
# recordPlot() needs a device whose display list is ON. Inside renderPlot()
# shiny provides one, so these panels draw fine on screen -- but the bulk
# export calls the same closure with no device open, R opens the default
# device with its display list OFF, and recordPlot() fails with "invalid
# graphics state". That is how hdWGCNA_hub_network reached the FAILED bucket
# of an export whose on-screen panel was fine. Open an off-screen device when
# there is none, and enable the display list either way.
record_base_plot <- function(draw, width = 1400, height = 1000, res = 110) {
  if (grDevices::dev.cur() == 1L) {                 # null device: export path
    tf <- tempfile(fileext = ".png")
    grDevices::png(tf, width = width, height = height, res = res)
    on.exit({ grDevices::dev.off(); unlink(tf) }, add = TRUE)
  }
  try(grDevices::dev.control("enable"), silent = TRUE)
  draw()
  grDevices::recordPlot()
}

# A figure closure that yields an empty_plot() placeholder (analysis not run /
# not finished / failed) is tagged so we can skip it — and thus its folder.
.is_placeholder <- function(p) isTRUE(attr(p, "cd_placeholder"))

# A results table that only carries an explanatory "note" column is a
# placeholder too (e.g. "No DEGs passed FDR ..."), not a real result.
.is_note_table <- function(d)
  is.data.frame(d) && ncol(d) == 1 && identical(tolower(names(d)[1]), "note")

# Write ONE figure, with a second chance.
# ggsave() aborts on some otherwise-valid plots (ggrepel label overflow,
# "Need to specify at least n colors", odd grid grobs). Those failures used to
# be swallowed by try(silent = TRUE), so the figure just vanished from the zip
# with no explanation. Retry by printing into a raw graphics device — passing a
# FUNCTION makes render_plot_to_file take its base-graphics path — and return
# the error message if both attempts fail.
.render_with_fallback <- function(p, path, fmt, w, h, dpi) {
  good <- function() file.exists(path) && file.info(path)$size > 0
  e1 <- tryCatch({ render_plot_to_file(p, path, fmt, w, h, dpi); NULL },
                 error = function(e) conditionMessage(e))
  if (is.null(e1) && good()) return(NULL)
  unlink(path)
  e2 <- tryCatch({ render_plot_to_file(function() print(p), path, fmt, w, h, dpi)
                   NULL }, error = function(e) conditionMessage(e))
  if (is.null(e2) && good()) return(NULL)
  unlink(path)
  paste(c(e1, e2), collapse = " | ") %||% "produced an empty file"
}

# Remove directories that ended up with no files (an item was registered but
# every render failed), so the zip has no misleading empty folders.
.prune_empty_dirs <- function(root) {
  dirs <- list.dirs(root, recursive = TRUE, full.names = TRUE)
  for (d in rev(dirs[dirs != root]))
    if (length(list.files(d, all.files = TRUE, no.. = TRUE)) == 0)
      unlink(d, recursive = TRUE)
}

# ---------------------------------------------------------------------
# Build the bulk-export ZIP.
#
# Split out of bulk_download_handler() so the Downloads page can build the
# zip inside withProgress(): a progress bar started INSIDE a downloadHandler
# content function never reaches the browser, because the download is a
# plain HTTP request handled outside the websocket session. The page now
# prepares the file on a button click (with progress) and then triggers the
# hidden download button.
#
#   fmts      image formats to write, e.g. c("jpg", "pdf")
#   dpi       raster DPI
#   file      destination .zip path (absolute)
#   progress  optional function(fraction, detail) called once per item
# Returns the three log buckets invisibly.
# ---------------------------------------------------------------------
build_bulk_zip <- function(registry, fmts, dpi, file, progress = NULL,
                           cd = NULL, table_fmt = "csv",
                           log_note = NULL, console_log = NULL) {
      if (length(fmts) == 0) fmts <- "jpg"   # app-wide default image format
      if (is.null(dpi) || length(dpi) == 0 || !is.finite(dpi)) dpi <- 300
      table_fmt <- tolower(table_fmt %||% "csv")[1]
      if (!table_fmt %in% c("csv", "tsv", "xlsx")) table_fmt <- "csv"
      # xlsx needs a writer. Falling back silently would hand back a file
      # with the wrong contents for its extension, so fall back loudly.
      xlsx_note <- NULL
      if (table_fmt == "xlsx" && !requireNamespace("openxlsx", quietly = TRUE)) {
        table_fmt <- "csv"
        xlsx_note <- paste("XLSX was requested but the openxlsx package is",
                           "not installed; tables were written as CSV.")
      }
      file <- normalizePath(file, mustWork = FALSE)

      # Snapshot the registry once, with the reads isolated. A bulk
      # export is also driven headless -- the end-to-end test builds one
      # with no session at all -- and a plain reactiveValues read
      # outside a reactive context is an error, not a stale value. One
      # snapshot also means the inventory cannot shift underneath a long
      # export while a page is still registering into it.
      reg <- shiny::isolate(list(
        plots  = registry$plots,  plot_pages  = registry$plot_pages,
        plot_subs = registry$plot_subs,
        tables = registry$tables, table_pages = registry$table_pages,
        table_subs = registry$table_subs,
        texts  = registry$texts,  text_pages  = registry$text_pages,
        text_subs = registry$text_subs, text_ext = registry$text_ext,
        htmls  = registry$htmls,  html_pages  = registry$html_pages,
        html_subs = registry$html_subs))
      n_all <- length(reg$plots) + length(reg$tables) +
               length(reg$texts) + length(reg$htmls)
      i_done <- 0L
      # The progress text names the page and the item, and where it is in
      # the export ("QC and filtering -- qc_cell_level (item 12 of 187)").
      .tick <- function(what, pg = NULL) {
        cd_cancel_point()                  # Cancel running analysis: between items
        i_done <<- i_done + 1L
        if (is.function(progress))
          progress(min(1, i_done / max(1L, n_all)),
                   if (is.null(pg)) what else
                     sprintf("%s -- %s (item %d of %d)", page_folder(pg), what, i_done, n_all))
      }
      td <- file.path(tempdir(), paste0("scmdavis_bulk_", as.integer(Sys.time())))
      dir.create(td, showWarnings = FALSE, recursive = TRUE)
      # per-tab (and per-subtab) folder for a registered item. Folders are
      # only created on demand (when an item actually has content), so tabs
      # whose analysis never ran produce no folder at all.
      dir_for <- function(nm, pages, subs) {
        pg <- if (!is.null(pages[[nm]])) pages[[nm]] else "misc"
        d <- file.path(td, page_folder(pg))
        sg <- subs[[nm]]
        # A subgroup that just repeats the tab name adds a pointless extra
        # level (it produced "Gene Ontology (GO)/Gene Ontology/..." in the
        # zip). Drop it; compare loosely so "GSEA" vs "GSEA " and
        # "Gene Ontology" vs "Gene Ontology (GO)" both collapse.
        if (!is.null(sg) && nzchar(sg)) {
          .norm <- function(x) tolower(gsub("[^a-z0-9]+", "", tolower(x)))
          pf <- page_folder(pg)
          if (!(.norm(sg) == .norm(pf) || startsWith(.norm(pf), .norm(sg))))
            d <- file.path(d, sg)                               # subtab folder
        }
        dir.create(d, showWarnings = FALSE, recursive = TRUE); d
      }

      # Track every registered item so nothing can go missing silently. The
      # three buckets are written to EXPORT_LOG.txt at the end of the zip.
      # ---- what was written, per item and per tab ------------------------
      # The three buckets keep the shape they always had (the item name
      # first); `recs` adds the tab and the kind, for the per-tab progress
      # lines and for EXPORT_LOG.txt, whose NOT RUN lines name the tab to run.
      done_items <- character(0)   # written
      not_run    <- character(0)   # placeholder / empty -> analysis not run yet
      failed     <- character(0)   # had content but could not be written
      not_appl   <- character(0)   # the run has no data of that kind
      recs <- list(); cur_page <- "misc"
      add <- function(bucket, nm, kind, line, why = NULL) {
        # A placeholder that says the run has no data of its kind (no guide
        # calls, no time course) is not something a user can run: it is
        # listed apart, so NOT RUN holds only what a button would produce.
        if (identical(bucket, "not_run") && length(why) && grepl(CD_NOT_APPLICABLE_RX, why[1], perl = TRUE))
          bucket <- "na"
        switch(bucket,
          exported = { done_items <<- c(done_items, line) },
          not_run  = { not_run    <<- c(not_run, line) },
          na       = { not_appl   <<- c(not_appl, line) },
          failed   = { failed     <<- c(failed, line) })
        recs[[length(recs) + 1L]] <<- list(bucket = bucket, name = nm, kind = kind,
                                           page = cur_page, line = line,
                                           why = gsub("\\s+", " ", paste(why %||% "", collapse = " ")))
        invisible(NULL)
      }
      note <- function(msg) if (is.function(log_note)) try(log_note(msg), silent = TRUE)
      tab_label <- function(pg) {
        m <- if (exists("CD_TAB_LABELS", inherits = TRUE)) get("CD_TAB_LABELS", inherits = TRUE) else NULL
        if (!is.null(m) && pg %in% names(m)) unname(m[[pg]]) else pg
      }

      write_plot <- function(nm) {
        p <- tryCatch(reg$plots[[nm]](), error = function(e)
          structure(conditionMessage(e), class = "cd_export_error"))
        if (inherits(p, "cd_export_error"))
          return(add("failed", nm, "figure", sprintf("%s  (building the figure): %s", nm, p)))
        if (is.null(p) || .is_placeholder(p)) {
          why <- attr(p, "cd_message")
          return(add("not_run", nm, "figure",
                     if (is.null(why)) nm else sprintf("%s  — %s", nm, gsub("\n", " ", why)),
                     why = why))
        }
        dims <- .auto_dims(p, .rendered_dims(nm))
        d <- dir_for(nm, reg$plot_pages, reg$plot_subs)
        wrote_any <- FALSE
        for (f in fmts) {
          err <- .render_with_fallback(p, file.path(d, paste0(nm, ".", f)),
                                       f, dims$w, dims$h, dpi)
          if (is.null(err)) wrote_any <- TRUE
          else add("failed", nm, "figure", sprintf("%s  [%s]: %s", nm, f, err))
        }
        if (wrote_any)
          add("exported", nm, "figure", sprintf("%s  [%.1f x %.1f in @ %g dpi]",
                                                nm, dims$w, dims$h, dpi))
      }

      write_table <- function(nm) {
        d0 <- tryCatch(reg$tables[[nm]](), error = function(e)
          structure(conditionMessage(e), class = "cd_export_error"))
        if (inherits(d0, "cd_export_error"))
          return(add("failed", nm, "table", sprintf("%s  (building the table): %s", nm, d0)))
        if (is.null(d0) || NROW(d0) == 0 || .is_note_table(d0))
          return(add("not_run", nm, "table", nm,
                     why = if (.is_note_table(d0) && NROW(d0)) as.character(d0[[1]][1])))
        if (!is.data.frame(d0))
          return(add("failed", nm, "table", sprintf(
            "%s  [%s]: registered as a table but returns %s (%s)", nm,
            table_fmt, paste(class(d0), collapse = "/"),
            if (is.list(d0)) paste("names:",
              paste(utils::head(names(d0), 6), collapse = ", ")) else
              sprintf("length %d", length(d0)))))
        d <- dir_for(nm, reg$table_pages, reg$table_subs)
        path <- file.path(d, paste0(nm, ".", table_fmt))
        err <- tryCatch({
          d0 <- cd_flatten_list_cols(d0)
          switch(table_fmt,
            csv  = utils::write.csv(d0, path, row.names = FALSE),
            tsv  = utils::write.table(d0, path, sep = "\t", row.names = FALSE,
                                      quote = FALSE),
            xlsx = openxlsx::write.xlsx(as.data.frame(d0), path))
          NULL }, error = function(e) conditionMessage(e))
        if (is.null(err)) add("exported", nm, "table", nm)
        else add("failed", nm, "table", sprintf("%s  [%s]: %s", nm, table_fmt, err))
      }

      # A text or html writer returns TRUE when it wrote the file, FALSE
      # when it declines (nothing to export yet). Every item lands in
      # exactly one bucket, on every path: an item missing from the zip is
      # always explained in EXPORT_LOG.txt.
      write_file_item <- function(nm, fun, ext, pages, subs, kind) {
        tmp <- tempfile(fileext = paste0(".", ext))
        on.exit(unlink(tmp), add = TRUE)
        ok <- tryCatch(isTRUE(fun(tmp)), error = function(e) {
          add("failed", nm, kind, sprintf("%s  [%s]: %s", nm, ext, conditionMessage(e)))
          NA })
        if (isTRUE(ok) && file.exists(tmp) && file.info(tmp)$size > 0) {
          d <- dir_for(nm, pages, subs)
          cerr <- tryCatch(
            if (isTRUE(file.copy(tmp, file.path(d, paste0(nm, ".", ext)),
                                 overwrite = TRUE))) NULL else "could not copy into the zip",
            error = function(e) conditionMessage(e))
          if (is.null(cerr)) add("exported", nm, kind, nm)
          else add("failed", nm, kind, sprintf("%s  [%s]: %s", nm, ext, cerr))
        } else if (isTRUE(ok)) {
          add("failed", nm, kind, sprintf("%s  [%s]: writer produced no file", nm, ext))
        } else if (!is.na(ok)) {
          add("not_run", nm, kind, nm)
        }
      }
      write_text <- function(nm)
        write_file_item(nm, reg$texts[[nm]], reg$text_ext[[nm]] %||% "txt",
                        reg$text_pages, reg$text_subs, "text")
      write_html <- function(nm)
        write_file_item(nm, reg$htmls[[nm]], "html", reg$html_pages, reg$html_subs, "html")
      writer <- list(plot = write_plot, table = write_table, text = write_text, html = write_html)

      # ---- the items, tab by tab, in the app's tab order ------------------
      # The Run status tab goes last: its action table and its copy of the
      # console log are written after everything else, so they include
      # this export's own lines.
      pg_of <- function(pages, nms)
        vapply(nms, function(n) as.character(pages[[n]] %||% "misc"), character(1), USE.NAMES = FALSE)
      kinds <- list(plot = names(reg$plots), table = names(reg$tables),
                    text = names(reg$texts), html = names(reg$htmls))
      pgs <- list(plot = reg$plot_pages, table = reg$table_pages,
                  text = reg$text_pages, html = reg$html_pages)
      items <- do.call(rbind, lapply(names(kinds), function(k) {
        nn <- kinds[[k]] %||% character(0)
        if (!length(nn)) return(NULL)
        data.frame(kind = k, name = nn, page = pg_of(pgs[[k]], nn), stringsAsFactors = FALSE)
      }))
      if (is.null(items)) items <- data.frame(kind = character(0), name = character(0),
                                              page = character(0), stringsAsFactors = FALSE)
      LAST <- "runlog"
      tab_ids <- if (exists("CD_TAB_LABELS", inherits = TRUE))
        names(get("CD_TAB_LABELS", inherits = TRUE)) else character(0)
      rank <- match(items$page, setdiff(tab_ids, LAST))
      rank[is.na(rank)] <- length(tab_ids) + 1L
      rank[items$page %in% LAST] <- length(tab_ids) + 2L
      items <- items[order(rank, match(items$kind, names(kinds)), seq_len(nrow(items))), , drop = FALSE]

      .plural <- function(n, what) if (n) sprintf("%d %s%s", n, what, if (n == 1L) "" else "s")
      page_line <- function(pg) {
        r <- Filter(function(x) identical(x$page, pg), recs)
        un <- function(bucket, kind = NULL)
          unique(vapply(Filter(function(x) x$bucket == bucket && (is.null(kind) || x$kind == kind), r),
                        function(x) x$name, character(1)))
        parts <- c(.plural(length(un("exported", "figure")), "figure"),
                   .plural(length(un("exported", "table")), "table"),
                   .plural(length(un("exported", "text")), "text file"),
                   .plural(length(un("exported", "html")), "HTML file"))
        nr <- un("not_run"); nf <- un("failed"); na <- un("na")
        paste0(sprintf("export: %s -- %s", tab_label(pg),
                       if (length(parts)) paste(parts, collapse = ", ") else "nothing written"),
               if (length(nr)) sprintf("; %d not run yet (%s%s)", length(nr),
                                       paste(utils::head(nr, 4), collapse = ", "),
                                       if (length(nr) > 4) ", ..." else "") else "",
               if (length(na)) sprintf("; %d do not apply to this run", length(na)) else "",
               if (length(nf)) sprintf("; %d FAILED (%s)", length(nf),
                                       paste(utils::head(nf, 4), collapse = ", ")) else "")
      }
      run_page <- function(pg) {
        cur_page <<- pg
        for (i in which(items$page == pg)) {
          .tick(items$name[i], pg)
          writer[[items$kind[i]]](items$name[i])
        }
      }
      pages <- unique(items$page)
      for (pg in setdiff(pages, LAST)) { run_page(pg); note(page_line(pg)) }

      # RUN_REPORT.txt at the zip root: the parameters each step actually
      # ran with, the package versions, and sessionInfo. It sits beside
      # the log rather than inside a tab folder because it describes the
      # whole export, and a reader opening the zip should meet it first.
      report_line <- character(0)
      if (!is.null(cd)) {
        rerr <- tryCatch({ cd_report_txt(cd, file.path(td, "RUN_REPORT.txt"))
                           NULL }, error = function(e) conditionMessage(e))
        report_line <- if (is.null(rerr))
          "Run record (parameters, package versions, sessionInfo): RUN_REPORT.txt"
        else paste("Run record could not be written:", rerr)
      }

      # The last line logged before the Run Log files and the console
      # log are copied, so all three end with it.
      un_all <- function(v) length(unique(sub("  .*$", "", v)))
      note(sprintf(paste("export: the tab folders are written (%d item(s), %d not run yet, %d failed);",
                         "the Run Log tables and CONSOLE_LOG.txt are written last, so they",
                         "include this export"),
                   un_all(done_items), un_all(not_run), un_all(failed)))
      for (pg in intersect(LAST, pages)) run_page(pg)

      # drop folders whose every item failed, so the zip has no empty dirs
      .prune_empty_dirs(td)

      # CONSOLE_LOG.txt: everything the R console printed in this session
      # -- the same lines as the Run Log page -- up to this point of the
      # export. Copied last, so the export's own progress lines are in it.
      console_line <- character(0)
      if (!is.null(console_log)) {
        cl_path <- file.path(td, "CONSOLE_LOG.txt")
        if (nzchar(console_log) && file.exists(console_log) &&
            isTRUE(file.copy(console_log, cl_path, overwrite = TRUE))) {
          nl <- length(readLines(cl_path, warn = FALSE))
          console_line <- c(
            sprintf(paste("Console log (every line the R console printed in this session, up to",
                          "the end of this export; %d lines): CONSOLE_LOG.txt"), nl),
            paste("  The export's own button is still running while the zip is written, so",
                  "the log shows it started; its completion time is on the Run Log page."))
        } else {
          console_line <- "Console log: nothing has been logged in this session"
        }
      }

      # EXPORT_LOG.txt — an inventory so a missing file is never a mystery.
      by_tab <- function(bucket) {
        r <- Filter(function(x) x$bucket == bucket, recs)
        if (!length(r)) return("  (none)")
        o <- order(match(vapply(r, function(x) x$page, ""), c(setdiff(tab_ids, LAST), LAST)),
                   vapply(r, function(x) x$name, ""))
        vapply(r[o], function(x) {
          if (bucket %in% c("not_run", "na"))
            sprintf("  [%s] %s (%s)%s", tab_label(x$page), x$name, x$kind,
                    if (nzchar(x$why)) paste0(" — ", x$why) else "")
          else sprintf("  [%s] %s", tab_label(x$page), x$line)
        }, character(1))
      }
      writeLines(c(
        "TetonFlow bulk export",
        paste("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
        paste("Image format(s):", paste(fmts, collapse = ", "),
              "  DPI:", dpi, "  Tables:", table_fmt),
        if (!is.null(xlsx_note)) xlsx_note else character(0),
        report_line,
        console_line,
        "",
        sprintf("EXPORTED (%d item%s)", length(done_items),
                if (length(done_items) == 1) "" else "s"),
        if (length(done_items)) paste0("  ", sort(done_items)) else "  (none)",
        "",
        sprintf(paste("NOT RUN (%d) — no results yet; open the tab named in brackets, run it,",
                      "then export again"), length(not_run)),
        by_tab("not_run"),
        "",
        sprintf("DOES NOT APPLY TO THIS RUN (%d) — the run has no data of that kind",
                length(not_appl)),
        by_tab("na"),
        "",
        sprintf("FAILED (%d) — had results but could not be written", length(failed)),
        by_tab("failed"),
        if (length(failed))
          c("", "Report the FAILED lines above — each one names the item and the",
            "underlying error, so the cause can be fixed at the source.") else
          character(0)),
        file.path(td, "EXPORT_LOG.txt"))
      # zip from inside td so the per-tab folder structure is preserved
      owd <- setwd(td); on.exit(setwd(owd), add = TRUE)
      entries <- list.files(".", recursive = FALSE)
      if (requireNamespace("zip", quietly = TRUE))
        zip::zipr(file, files = entries)            # recurses into folders
      else
        utils::zip(file, files = list.files(".", recursive = TRUE))
      invisible(list(exported = done_items, not_run = not_run,
                     failed = failed, not_applicable = not_appl))
}

bulk_zip_filename <- function()
  paste0("TetonFlow_export_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip")

# Thin wrapper kept for any direct downloadButton wiring (no progress bar).
bulk_download_handler <- function(registry, fmts_input, width = 8,
                                  height = 6, dpi = 300) {
  downloadHandler(
    filename = bulk_zip_filename,
    content = cd_log_download("download the export zip", function(file)
      build_bulk_zip(registry, fmts_input(),
                     if (is.function(dpi)) dpi() else dpi, file)))
}
