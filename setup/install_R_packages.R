# =====================================================================
# TetonFlow :: setup/install_R_packages.R
#
# Installs everything the app needs, ahead of time.
#
# The app installs missing packages itself on first start, which is
# convenient on a workstation and wrong on a server: the first visitor
# would wait through a compile. Run this once at provisioning time and
# the app starts in seconds.
#
# Usage
#   Rscript setup/install_R_packages.R              # core + optional
#   Rscript setup/install_R_packages.R --core-only  # minimum to start
#   Rscript setup/install_R_packages.R --dry-run    # just report
#
# Options
#   --lib=/path      install into a specific library
#   --repo=URL       CRAN mirror (default cloud.r-project.org)
#
# The package lists live in R/00_config.R, so this script and the app
# can never disagree about what is required.
# =====================================================================

args    <- commandArgs(trailingOnly = TRUE)
flag    <- function(x) any(args == x)
optval  <- function(pfx, default) {
  m <- grep(paste0("^", pfx), args, value = TRUE)
  if (length(m)) sub(paste0("^", pfx), "", m[1]) else default
}
CORE_ONLY <- flag("--core-only")
DRY       <- flag("--dry-run")
REPO      <- optval("--repo=", "https://cloud.r-project.org")

# Where the app lives, whichever way this script was started.
.script_path <- function() {
  ca <- commandArgs(trailingOnly = FALSE)
  m  <- grep("^--file=", ca, value = TRUE)
  if (length(m)) return(sub("^--file=", "", m[1]))
  i <- which(ca == "-f")
  if (length(i) && length(ca) > i[1]) return(ca[i[1] + 1L])
  if (sys.nframe() > 0L) {
    of <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
    if (!is.null(of)) return(of)
  }
  NA_character_
}
APP_DIR <- Sys.getenv("TETONDAVIS_APP_DIR", "")
if (!nzchar(APP_DIR)) {
  sp <- .script_path()
  APP_DIR <- if (!is.na(sp))
    normalizePath(file.path(dirname(sp), ".."), mustWork = FALSE) else getwd()
}
cfg <- file.path(APP_DIR, "R", "00_config.R")
if (!file.exists(cfg))
  stop("cannot find R/00_config.R -- run this from the TetonFlow folder, ",
       "or set TETONDAVIS_APP_DIR")
source(cfg)

LIB <- optval("--lib=", .libPaths()[1])
say <- function(...) cat("[install]", ..., "\n")

wanted <- if (CORE_ONLY) CD_PKGS_CORE else c(CD_PKGS_CORE, CD_PKGS_OPT)
have   <- vapply(names(wanted), function(p) requireNamespace(p, quietly = TRUE),
                 logical(1))
miss   <- wanted[!have]

say("library     :", LIB)
say("repository  :", REPO)
say(sprintf("required    : %d core%s", length(CD_PKGS_CORE),
            if (CORE_ONLY) " (optional skipped)"
            else sprintf(" + %d optional", length(CD_PKGS_OPT))))
say(sprintf("installed   : %d of %d", sum(have), length(wanted)))

if (!length(miss)) { say("nothing to do"); quit(save = "no", status = 0) }

say("missing     :", paste(names(miss), collapse = ", "))
if (DRY) { say("dry run -- nothing installed"); quit(save = "no", status = 0) }

if (!dir.exists(LIB)) dir.create(LIB, recursive = TRUE, showWarnings = FALSE)
if (any(miss == "Bioc" | startsWith(miss, "github:")) && !requireNamespace("BiocManager", quietly = TRUE))
  try(install.packages("BiocManager", repos = REPO, lib = LIB, quiet = TRUE),
      silent = TRUE)

for (p in names(miss)) {
  ok <- tryCatch({
    if (startsWith(miss[[p]], "github:")) {
      if (!requireNamespace("remotes", quietly = TRUE))
        install.packages("remotes", repos = REPO, lib = LIB, quiet = TRUE)
      gh_repos <- if (requireNamespace("BiocManager", quietly = TRUE)) BiocManager::repositories() else REPO
      remotes::install_github(sub("^github:", "", miss[[p]]), lib = LIB, upgrade = "never",
                              repos = gh_repos, build_vignettes = FALSE)
    } else if (miss[[p]] == "Bioc" && requireNamespace("BiocManager", quietly = TRUE))
      BiocManager::install(p, ask = FALSE, update = FALSE, lib = LIB)
    else
      install.packages(p, repos = REPO, lib = LIB)
    requireNamespace(p, quietly = TRUE)
  }, error = function(e) FALSE)
  say(sprintf("  %-18s %s", p, if (isTRUE(ok)) "ok" else "FAILED"))
}

# Report, and fail loudly only if a CORE package is still missing --
# a missing optional package disables one tab, not the app.
still_core <- names(CD_PKGS_CORE)[
  !vapply(names(CD_PKGS_CORE), function(p) requireNamespace(p, quietly = TRUE),
          logical(1))]
still_opt <- if (CORE_ONLY) character(0) else names(CD_PKGS_OPT)[
  !vapply(names(CD_PKGS_OPT), function(p) requireNamespace(p, quietly = TRUE),
          logical(1))]

if (length(still_opt))
  say("optional still missing (those tabs will show an install hint):",
      paste(still_opt, collapse = ", "))
if (length(still_core)) {
  say("CORE STILL MISSING:", paste(still_core, collapse = ", "))
  quit(save = "no", status = 1)
}
say("done -- the app can start")
