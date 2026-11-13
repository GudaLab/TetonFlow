# =====================================================================
# TetonFlow :: global.R
#
# Loaded once when the app starts: library paths, dependency check,
# libraries, options, then every module in R/.
#
# This folder is self-contained -- ui.R, server.R, global.R, R/,
# config.yml, example_data/, www/ and the visitor counter all live here,
# so it can be copied or moved anywhere and launched on its own.
# =====================================================================

# ---------------------------------------------------------------------
# 1. Library paths, pinned before anything else.
#
# Same guard as ScMDAVis, and for the same two reasons: a bare
# `Rscript run_app.R` from a shell that does not export R_LIBS_SITE
# leaves .libPaths() at the base library only, and PSOCK workers inherit
# the ENVIRONMENT rather than .libPaths(), so a package visible to the
# app is invisible inside a worker unless R_LIBS_SITE is exported too.
# ---------------------------------------------------------------------
cd_pin_libpaths <- function() {
  cand <- unique(c(.libPaths(), "/usr/local/lib/R/site-library",
                   strsplit(Sys.getenv("R_LIBS_SITE"), .Platform$path.sep)[[1]],
                   strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep)[[1]]))
  cand <- cand[nzchar(cand) & dir.exists(cand)]
  own <- cand[vapply(cand, function(d) dir.exists(file.path(d, "shiny")), logical(1))]
  suppressWarnings(.libPaths(unique(c(own, cand))))
  site <- setdiff(.libPaths(), file.path(R.home(), "library"))
  if (length(site))
    Sys.setenv(R_LIBS_SITE = paste(site, collapse = .Platform$path.sep))
  invisible(.libPaths())
}
cd_pin_libpaths()

# An empty EDITOR makes utils' .onLoad fail on options(editor = ""), and
# every subsequent library() call then reports the package as missing.
# One line here saves a very confusing bug report.
if (!nzchar(Sys.getenv("EDITOR"))) Sys.setenv(EDITOR = "vi")

# ---------------------------------------------------------------------
# 2. Where the app lives. Resolved before anything reads a file, so
# every path in the app is relative to this folder rather than to the
# caller's working directory.
# ---------------------------------------------------------------------
APP_DIR <- local({
  d <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile, mustWork = FALSE)),
                error = function(e) NA_character_)
  if (is.na(d) || !nzchar(d) || !file.exists(file.path(d, "global.R"))) {
    a <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    d <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]), mustWork = FALSE))
         else getwd()
  }
  if (!file.exists(file.path(d, "global.R")) && file.exists("global.R")) d <- getwd()
  normalizePath(d, mustWork = FALSE)
})

# ---------------------------------------------------------------------
# 3. Configuration, loaded BEFORE anything that could be configured.
#
# R/00_config.R resolves config.yml and the TETONDAVIS_* environment
# variables into constants. It has to run here rather than with the
# other modules in section 7, because the dependency check, the option
# block and the thread count below all read settings it defines -- if it
# loaded later, config.yml would silently fail to affect them.
# ---------------------------------------------------------------------
source(file.path(APP_DIR, "R", "00_config.R"), local = FALSE)

# ---------------------------------------------------------------------
# 4. Dependency check.
#
# Only MISSING packages are installed, so a provisioned machine pays
# almost nothing. Core packages are required; optional ones power
# individual tabs and degrade to an "install <pkg>" placeholder.
#
# Skip with TETONDAVIS_SKIP_DEPCHECK=1 on a locked-down server.
# ---------------------------------------------------------------------
# CD_PKGS_CORE / CD_PKGS_OPT are declared in R/00_config.R, which is
# already sourced above, so setup/install_R_packages.R can read the
# same lists without booting the app.

# Optional packages whose install failed are not retried for a week (the
# same memory as the other SpatioProfiler apps' scripts/davis_packages.R), so one that
# does not build on this computer -- monocle3 from GitHub without compilers,
# say -- does not slow down every start. DAVIS_RETRY_OPTIONAL=1 retries now.
cd_failed_file <- function()
  file.path(tryCatch(tools::R_user_dir("DAVis", which = "cache"), error = function(e) tempdir()),
            "optional-install-failed_TetonFlow.csv")
cd_failed_recent <- function(days = 7) {
  d <- tryCatch(utils::read.csv(cd_failed_file(), stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.data.frame(d) || !all(c("package", "time") %in% names(d))) return(character(0))
  when <- suppressWarnings(as.POSIXct(d$time, tz = "UTC"))
  d$package[!is.na(when) & difftime(Sys.time(), when, units = "days") < days]
}
cd_failed_save <- function(failed) {
  keep <- setdiff(cd_failed_recent(), failed)
  d <- tryCatch(utils::read.csv(cd_failed_file(), stringsAsFactors = FALSE), error = function(e) NULL)
  d <- if (is.data.frame(d) && "package" %in% names(d)) d[d$package %in% keep, c("package", "time"), drop = FALSE] else NULL
  if (length(failed)) d <- rbind(d, data.frame(package = failed, time = format(Sys.time(), tz = "UTC")))
  try({
    dir.create(dirname(cd_failed_file()), recursive = TRUE, showWarnings = FALSE)
    if (is.null(d) || !nrow(d)) unlink(cd_failed_file()) else utils::write.csv(d, cd_failed_file(), row.names = FALSE)
  }, silent = TRUE)
}

cd_check_dependencies <- function() {
  if (nzchar(Sys.getenv("TETONDAVIS_SKIP_DEPCHECK")) ||
      tolower(Sys.getenv("DAVIS_SKIP_DEPCHECK")) %in% c("1", "true", "yes")) return(invisible())
  have <- function(p) requireNamespace(p, quietly = TRUE)
  miss_core <- names(CD_PKGS_CORE)[!vapply(names(CD_PKGS_CORE), have, logical(1))]
  miss_opt  <- names(CD_PKGS_OPT)[!vapply(names(CD_PKGS_OPT),  have, logical(1))]
  if (length(miss_opt) && !tolower(Sys.getenv("DAVIS_RETRY_OPTIONAL")) %in% c("1", "true", "yes")) {
    recent <- intersect(miss_opt, cd_failed_recent())
    if (length(recent))
      cat(sprintf("[TetonFlow] not retried this week (their install failed): %s; set DAVIS_RETRY_OPTIONAL=1 to try again\n",
                  paste(recent, collapse = ", ")))
    miss_opt <- setdiff(miss_opt, recent)
  }
  if (!length(miss_core) && !length(miss_opt)) return(invisible())

  cat(sprintf("[TetonFlow] %d core and %d optional package(s) missing; installing\n",
              length(miss_core), length(miss_opt)))
  repos <- getOption("repos")
  if (is.null(repos[["CRAN"]]) || repos[["CRAN"]] == "@CRAN@")
    repos["CRAN"] <- "https://cloud.r-project.org"
  lib <- .libPaths()[1]

  inst <- function(pkgs, src) {
    for (p in pkgs) {
      ok <- tryCatch({
        if (startsWith(src[[p]], "github:")) {
          # GitHub packages (monocle3) with their Bioconductor dependencies
          if (!requireNamespace("remotes", quietly = TRUE))
            utils::install.packages("remotes", repos = repos, lib = lib, quiet = TRUE)
          gh_repos <- if (requireNamespace("BiocManager", quietly = TRUE)) BiocManager::repositories() else repos
          remotes::install_github(sub("^github:", "", src[[p]]), lib = lib, upgrade = "never",
                                  repos = gh_repos, build_vignettes = FALSE, quiet = TRUE)
        } else if (src[[p]] == "Bioc" && requireNamespace("BiocManager", quietly = TRUE))
          BiocManager::install(p, ask = FALSE, update = FALSE, lib = lib)
        else
          utils::install.packages(p, repos = repos, lib = lib, quiet = TRUE)
        requireNamespace(p, quietly = TRUE)
      }, error = function(e) FALSE, warning = function(w) requireNamespace(p, quietly = TRUE))
      cat(sprintf("[TetonFlow]   %-18s %s\n", p, if (isTRUE(ok)) "installed" else "FAILED"))
    }
  }
  if (length(miss_core)) {
    if (any(CD_PKGS_CORE[miss_core] == "Bioc") && !requireNamespace("BiocManager", quietly = TRUE))
      try(utils::install.packages("BiocManager", repos = repos, lib = lib, quiet = TRUE), silent = TRUE)
    inst(miss_core, CD_PKGS_CORE)
  }
  if (length(miss_opt)) {
    if (any(CD_PKGS_OPT[miss_opt] == "Bioc" | startsWith(CD_PKGS_OPT[miss_opt], "github:")) &&
        !requireNamespace("BiocManager", quietly = TRUE))
      try(utils::install.packages("BiocManager", repos = repos, lib = lib, quiet = TRUE), silent = TRUE)
    inst(miss_opt, CD_PKGS_OPT)
    cd_failed_save(miss_opt[!vapply(miss_opt, have, logical(1))])
  }
  still <- names(CD_PKGS_CORE)[!vapply(names(CD_PKGS_CORE), have, logical(1))]
  if (length(still))
    stop("[TetonFlow] cannot start: required package(s) unavailable -- ",
         paste(still, collapse = ", "),
         "\nInstall them, or set TETONDAVIS_SKIP_DEPCHECK=1 to bypass this check.",
         call. = FALSE)
  invisible()
}
cd_check_dependencies()

# ---------------------------------------------------------------------
# 5. Libraries
# ---------------------------------------------------------------------
suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(shinyWidgets)
  library(shinycssloaders)
  library(shinyjs)
  library(DT)
  library(ggplot2)
  library(dplyr)
  library(data.table)
  library(jsonlite)
})

# Record which optional packages are usable, once, so modules can ask
# CD_HAS[["uwot"]] instead of calling requireNamespace() in a reactive.
CD_HAS <- local({
  p <- unique(c(names(CD_PKGS_OPT), "EBImage", "future", "promises",
                "msigdbdf"))   # data package for msigdbr; not on CRAN
  setNames(vapply(p, function(x) requireNamespace(x, quietly = TRUE), logical(1)), p)
})

# ---------------------------------------------------------------------
# 6. Options
# ---------------------------------------------------------------------
options(
  shiny.maxRequestSize = 8 * 1024^3,        # 8 GB uploads: runs are large
  shiny.sanitize.errors = FALSE,
  stringsAsFactors = FALSE,
  dplyr.summarise.inform = FALSE,
  DT.options = list(pageLength = 15, scrollX = TRUE,
                    dom = "Bfrtip", deferRender = TRUE)
)
# data.table threads. 0, unset or unparseable all mean "auto" (the
# machine minus a core) -- config.yml documents threads: 0 as auto, so
# reading it as a literal thread count would give exactly 1 thread.
local({
  n <- suppressWarnings(as.integer(Sys.getenv("TETONDAVIS_THREADS", "0")))
  if (length(n) != 1L || is.na(n) || n <= 0L)
    n <- max(1L, parallel::detectCores() - 1L)
  data.table::setDTthreads(n)
})

# ---------------------------------------------------------------------
# 7. Modules. 00_* first (config, utils, session), then the rest in
# filename order, so numbering controls load order.
# ---------------------------------------------------------------------
local({
  fs <- list.files(file.path(APP_DIR, "R"), pattern = "\\.R$", full.names = TRUE)
  # 00_config.R already ran in section 3; sourcing it twice would re-apply
  # config.yml over environment variables it had itself just set.
  fs <- fs[basename(fs) != "00_config.R"]
  fs <- fs[order(!grepl("/00_", fs), basename(fs))]
  for (f in fs) source(f, local = FALSE)
  cat(sprintf("[TetonFlow] loaded %d module file(s) from R/\n", length(fs)))
})

# ---------------------------------------------------------------------
# 8. Startup banner, config, and the idle watchdog.
# ---------------------------------------------------------------------
cd_msg(strrep("=", 68))
cd_msg(sprintf("%s %s  --  %s", APP_NAME, APP_VERSION, APP_TAGLINE))
cd_msg("  app dir     : ", APP_DIR)
cd_msg("  R           : ", R.version.string)
cd_msg("  libPaths[1] : ", .libPaths()[1])
cd_msg("  threads     : ", data.table::getDTthreads())
cd_msg("  visitors    : ", cd_visitor_peek(), " so far")
cd_msg("  optional    : ", sum(CD_HAS), "/", length(CD_HAS), " packages available")
if (any(!CD_HAS))
  cd_msg("  missing     : ", paste(names(CD_HAS)[!CD_HAS], collapse = ", "))
# The built-in example is not in the code repository: on first start it is
# downloaded in the background while the app opens (R/01_example.R).
tryCatch(cd_example_autostart(), error = function(e)
  cd_msg("  example     : could not start the download -- ", conditionMessage(e)))
cd_msg(strrep("=", 68))

cd_watchdog_start()
