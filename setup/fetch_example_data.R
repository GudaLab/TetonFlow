# =====================================================================
# TetonFlow :: setup/fetch_example_data.R
#
# Rebuilds a built-in example, with its cell images, from Element
# Biosciences' public bucket instead of downloading the packed zip. The
# work is done by setup/make_example_data.py; this wrapper finds Python
# and runs it.
#
# Usage
#   Rscript setup/fetch_example_data.R [--example=hela_lpp|a549_crispr]
#                                      [--python=/path/to/python]
#
# Needs Python 3 with numpy, pyarrow and Pillow (a549_crispr also needs
# numcodecs), and about 1.1-1.3 GB of download. See
# example_data/<example>/SOURCE.md for what is built.
# =====================================================================
args <- commandArgs(trailingOnly = TRUE)
py <- sub("^--python=", "", grep("^--python=", args, value = TRUE)[1])
if (is.na(py)) py <- Sys.which(c("python3", "python"))[nzchar(Sys.which(c("python3", "python")))][1]
if (is.na(py) || !nzchar(py)) stop("no Python found; pass --python=/path/to/python", call. = FALSE)
app <- Sys.getenv("TETONDAVIS_APP_DIR", "")
if (!nzchar(app)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  app <- if (!is.na(f)) normalizePath(file.path(dirname(f), "..")) else getwd()
}
id <- sub("^--example=", "", grep("^--example=", args, value = TRUE)[1])
if (is.na(id)) id <- "hela_lpp"
ex <- file.path(app, "example_data", id)
st <- system2(py, shQuote(c(file.path(app, "setup", "make_example_data.py"), ex,
                            "--example", id, "--cache", file.path(app, "cache"))))
if (!identical(st, 0L)) quit(save = "no", status = 1)
cat("[fetch] done -- start the app and choose \"Load the built-in example\"\n")
