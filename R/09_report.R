# =====================================================================
# TetonFlow :: R/09_report.R
#
# The run record (RUN_REPORT.txt), the methods text, and the export
# inventory.
#
# Two things a finished run has to be able to leave behind:
#
#   1. WHAT RAN. cd_stage_table() reads the stage marks the pages write
#      as they finish, so the record comes from the run itself and not
#      from a list someone has to remember to update.
#   2. WHAT IT WAS ASKED TO DO. Every page records its own parameters in
#      the stage detail, and the methods text quotes those recorded
#      values rather than the defaults -- the two stop being the same
#      thing the moment a user touches a control, and a methods section
#      that reports the default is worse than none.
#
# The record is plain text (cd_report_txt(), RUN_REPORT.txt in the bulk
# zip): it diffs, it greps and it pastes into a methods section. The
# figures and tables travel as files in the same zip, so nothing has to
# be embedded or rebuilt to read it. (A self-contained HTML report used
# to be built here as well; it was removed because it only repeated the
# zip and rebuilt every figure a second time.)
# =====================================================================


# ---------------------------------------------------------------------
# Escaping for the HTML the Session info page writes: a run name, a well
# label or a file path can carry angle brackets.
# ---------------------------------------------------------------------
.esc <- function(x) htmltools::htmlEscape(as.character(x %||% ""))


# ---------------------------------------------------------------------
# What ran, from the run object itself.
#
# Returns one row per pipeline stage whatever happened, so a report
# reader can see the steps that were NOT run as easily as the ones that
# were. "ran, nothing to show" is a real outcome and a different one
# from "pending": it means the page executed and had no result to give,
# which is information about the data.
# ---------------------------------------------------------------------
cd_stage_table <- function(cd) {
  rows <- lapply(names(CD_STAGE_LABELS), function(s) {
    ran <- isTRUE(tryCatch(stage_ran(cd, s), error = function(e) FALSE))
    st  <- tryCatch(stage_status(cd, s), error = function(e) NULL)
    data.frame(
      Stage      = s,
      Step       = unname(CD_STAGE_LABELS[[s]]),
      Outcome    = if (!ran) "pending"
                   else if (!is.null(st) && !isTRUE(st$ok)) "ran, nothing to show"
                   else "done",
      When       = if (!is.null(st$at))
                     format(st$at, "%Y-%m-%d %H:%M:%S") else "",
      Parameters = st$detail %||% "",
      Note       = st$reason %||% "",
      stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}


# ---------------------------------------------------------------------
# Standing methods sentences, one per stage.
#
# These describe what the app does -- the choices that do not change
# between runs, which is exactly the part a methods section needs and
# the part a user cannot reconstruct from the screen. The per-run
# numbers come from the stage detail and are appended as "As run".
#
# Deliberately written as prose a methods section can absorb, not as
# bullet points about the interface.
# ---------------------------------------------------------------------
CD_METHODS_TEXT <- list(
  load = paste(
    "Per-cell measurements were read from a Cells2Stats run directory.",
    "Barcoding batches were discovered from column-name suffixes; target",
    "columns were split into RNA, protein, phospho and cell-painting",
    "morphology classes, with nuclear-compartment duplicates and",
    "unassigned reagents excluded from the default normalization target",
    "set, following the vendor's own conventions."),
  qc = paste(
    "Cells were filtered on an ordered cascade of cell area, assigned",
    "counts and assignment rate. The vendor's -999 sentinel was",
    "converted to a missing value at read time rather than being",
    "carried into any statistic. Under-seeded wells were flagged by",
    "cell count and excluded on request rather than silently."),
  norm = paste(
    "Counts were normalized per well by median-of-ratios over the",
    "aggregated barcoding-batch counts; protein and phospho intensities",
    "by centred log-ratio within cell. Normalization is per assay, so a",
    "count-based and an intensity-based assay are never put on one",
    "scale."),
  cluster = paste(
    "Normalized features were reduced by principal components, and a",
    "shared-nearest-neighbour graph was built on the retained",
    "components. Cells were clustered with the method named below --",
    "Leiden or Louvain community detection over a resolution sweep, fast",
    "greedy modularity, or k-means, Ward linkage or a Gaussian mixture",
    "on the components over a range of cluster numbers -- with every",
    "partition's modularity measured on the same graph. Cells were",
    "embedded with UMAP for display only -- every statistic is computed",
    "in the component space, never from embedding coordinates."),
  markers = paste(
    "Marker features per group were tested with a tie-corrected",
    "rank-sum test, with p-values adjusted by the Benjamini-Hochberg",
    "procedure. Module scores were computed over curated sets",
    "intersected against the features this panel actually measures; a",
    "set the panel carries too few members of is dropped rather than",
    "reported short."),
  de = paste(
    "Differential analyses treat the well as the experimental unit, not",
    "the cell. Counts were aggregated to per-well pseudobulk and tested",
    "with DESeq2 using shrunken fold changes; intensity assays were",
    "tested with limma on well means; cluster composition was tested",
    "with a per-cluster quasi-binomial generalised linear model.",
    "Significance is reported on a false-discovery basis and the fold",
    "change is reported as its own column rather than used as a filter,",
    "because a targeted panel compresses fold changes."),
  phospho = paste(
    "Matched phospho and total antibody pairs were detected from panel",
    "names, and the per-cell log phospho-to-total ratio was treated as",
    "a derived assay. Contrasts were tested on well-level means so that",
    "the replicate structure is the plate's, not the cell's."),
  spatial = paste(
    "Spatial statistics used a k-nearest-neighbour graph built inside",
    "each imaging field in micron coordinates; fields were never joined,",
    "because their coordinates are local to the field. Feature",
    "autocorrelation was measured per well by Moran's I and Geary's C on",
    "the row-standardised graph, with analytical variances under",
    "randomisation, Benjamini-Hochberg adjustment across features within",
    "each well, and per-feature evidence combined across wells by",
    "Stouffer's method. Neighbourhood enrichment between cluster pairs",
    "was tested by permuting cluster labels within fields, reported as a",
    "z-score against the permuted distribution."),
  morph = paste(
    "Cell-painting and shape features were grouped into families and",
    "reduced by principal components. Separation between groups was",
    "tested by permutation rather than by an assumed null, and",
    "per-feature discrimination was summarised by the area under the",
    "receiver operating characteristic curve with false-discovery",
    "adjustment."),
  annot = paste(
    "Groups were scored against curated cell-state modules, intersected",
    "against the measured panel. A group is labelled only when its",
    "leading module clears the runner-up by a stated margin and the",
    "group holds enough cells to score; otherwise it is reported as",
    "ambiguous and keeps its own identifier. No reference atlas is",
    "used: a targeted panel has no atlas behind it, and a label from",
    "one would be an assertion the data cannot support."),
  go = paste(
    "Gene Ontology over-representation was tested with clusterProfiler",
    "(enrichGO, hypergeometric test, Benjamini-Hochberg adjustment) on the",
    "genes passing the stated cut in the contrast or cluster tested. The",
    "background was the genes this run measured, restricted to those with",
    "a GO annotation, never the genome: a targeted panel is designed around",
    "particular pathways, and against the genome those would appear",
    "enriched whatever the experiment did. Antibody targets, when",
    "included, were mapped to genes through the alias table exported with",
    "the result."),
  kegg = paste(
    "Pathway over-representation was tested with clusterProfiler",
    "(enricher, hypergeometric test, Benjamini-Hochberg adjustment)",
    "against MSigDB pathway collections (msigdbr; the version is recorded",
    "with the gene sets), with the measured genes that carry at least one",
    "pathway annotation as the background and set sizes counted within",
    "them."),
  gsea = paste(
    "Gene-set enrichment was tested by fgsea's multilevel procedure",
    "through clusterProfiler, on every measured gene ranked by its signed",
    "statistic, with a fixed seed and set sizes counted within the",
    "measured genes; no gene cut-off is involved. The normalized",
    "enrichment score is positive when a set's genes rank towards the",
    "higher-in-the-first-group end.")
)

# The methods text for the stages that actually ran, as a named list of
# paragraphs. A stage that did not run contributes nothing -- a methods
# section should not describe an analysis the run does not contain.
cd_methods_paragraphs <- function(cd) {
  tb <- cd_stage_table(cd)
  tb <- tb[tb$Outcome != "pending", , drop = FALSE]
  if (!nrow(tb)) return(list())
  out <- list()
  for (i in seq_len(nrow(tb))) {
    s <- tb$Stage[i]
    body <- CD_METHODS_TEXT[[s]]
    if (is.null(body)) next
    det <- tb$Parameters[i]
    out[[tb$Step[i]]] <- paste0(
      body,
      if (nzchar(det)) paste0(" As run: ", det, ".") else "",
      if (identical(tb$Outcome[i], "ran, nothing to show"))
        paste(" This step ran and produced no result;",
              "the run record gives the reason.") else "")
  }
  out
}


# ---------------------------------------------------------------------
# Export inventory: what is registered, which tab owns it, and whether
# the tab has been run.
#
# Deliberately does NOT build the figures. Readiness is taken from the
# stage marks, because building every registered figure to find out
# whether it is a placeholder would make simply opening the export page
# as expensive as an export. The authoritative record is EXPORT_LOG.txt
# in the zip, which reports what was actually written, skipped or
# failed -- this table is the cheap forecast of it.
# ---------------------------------------------------------------------
cd_export_inventory <- function(registry, cd = NULL) {
  isolate({
    buckets <- list(
      list(nm = names(registry$plots),  pg = registry$plot_pages,  kind = "figure"),
      list(nm = names(registry$tables), pg = registry$table_pages, kind = "table"),
      list(nm = names(registry$texts),  pg = registry$text_pages,  kind = "text"),
      list(nm = names(registry$htmls),  pg = registry$html_pages,  kind = "html"))
    rows <- list()
    for (b in buckets) for (nm in b$nm) {
      pg <- b$pg[[nm]] %||% "misc"
      stage <- if (identical(pg, "data")) "load" else pg
      ready <- if (is.null(cd)) FALSE
               else if (!stage %in% names(CD_STAGE_LABELS)) TRUE
               else isTRUE(tryCatch(stage_ran(cd, stage),
                                    error = function(e) FALSE))
      rows[[length(rows) + 1L]] <- data.frame(
        Item = nm, Kind = b$kind, Tab = page_folder(pg),
        Ready = if (ready) "ready" else "tab not run yet",
        stringsAsFactors = FALSE)
    }
    if (!length(rows))
      return(data.frame(Item = character(0), Kind = character(0),
                        Tab = character(0), Ready = character(0),
                        stringsAsFactors = FALSE))
    out <- do.call(rbind, rows)
    out[order(out$Tab, out$Kind, out$Item), , drop = FALSE]
  })
}


# ---------------------------------------------------------------------
# The environment a result came out of.
# ---------------------------------------------------------------------
# Which settings were overridden, and from where. A deployment that
# sets TETONDAVIS_IDLE_MIN in .Renviron and a user who exported it in a
# shell are indistinguishable to the app, and both differ from the
# default -- so the report states the value and that it is not default,
# which is the part that affects a result.
cd_env_overrides <- function() {
  vars <- unname(.CFG_MAP)
  set <- vapply(vars, function(v) nzchar(Sys.getenv(v)), logical(1))
  data.frame(
    Setting  = names(.CFG_MAP)[set],
    Variable = vars[set],
    Value    = vapply(vars[set], Sys.getenv, character(1), USE.NAMES = FALSE),
    stringsAsFactors = FALSE)
}

# Package inventory with installed versions. Role separates the
# packages the app refuses to start without from the ones that only
# turn a capability on, because "optional and absent" explains a
# missing tab and "core and absent" explains nothing running at all.
cd_pkg_table <- function() {
  one <- function(p, src, role) {
    v <- tryCatch(as.character(utils::packageVersion(p)),
                  error = function(e) NA_character_)
    data.frame(Package = p, Role = role, Source = src,
               Installed = if (is.na(v)) "not installed" else v,
               stringsAsFactors = FALSE)
  }
  core <- Map(one, names(CD_PKGS_CORE), unname(CD_PKGS_CORE), "core")
  opt  <- Map(one, names(CD_PKGS_OPT),  unname(CD_PKGS_OPT),  "optional")
  out <- do.call(rbind, c(core, opt))
  rownames(out) <- NULL
  out
}

# One row per fact about the machine and the process. Kept as a table
# rather than a paragraph so it can be exported and diffed between two
# runs that disagree.
cd_run_environment <- function(cd = NULL) {
  kv <- function(k, v) data.frame(Item = k, Value = as.character(v),
                                  stringsAsFactors = FALSE)
  pk <- cd_pkg_table()
  do.call(rbind, list(
    kv("Application", paste(APP_NAME, APP_VERSION)),
    kv("Platform read", PLATFORM_NAME),
    kv("R version", R.version.string),
    kv("Operating system", paste(Sys.info()[["sysname"]],
                                 Sys.info()[["release"]])),
    kv("Library path", .libPaths()[1]),
    kv("data.table threads", tryCatch(data.table::getDTthreads(),
                                      error = function(e) NA)),
    kv("Packages installed", sprintf("%d of %d (%d core, %d optional)",
                                     sum(pk$Installed != "not installed"),
                                     nrow(pk), sum(pk$Role == "core"),
                                     sum(pk$Role == "optional"))),
    kv("Settings overridden", nrow(cd_env_overrides())),
    kv("Report generated", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))))
}

# What was loaded. NULL-safe so the report can be generated (and tested)
# before any run exists.
cd_run_summary <- function(cd) {
  kv <- function(k, v) data.frame(Item = k, Value = as.character(v),
                                  stringsAsFactors = FALSE)
  if (is.null(cd)) return(kv("Run", "nothing loaded"))
  rows <- list(
    kv("Run", cd$name %|% "run"),
    kv("Cells", cd_n(nrow(cd$dt))),
    kv("Columns", cd_n(ncol(cd$dt))),
    kv("Wells", length(unique(cd$dt$Well))),
    kv("Well labels", cd_design_phrase(cd)))
  tgt <- tryCatch(length(cd_all_targets(cd)), error = function(e) NA)
  if (!is.na(tgt)) rows <- c(rows, list(kv("Panel targets", tgt)))
  if (isTRUE(cd_has_emb(cd)))
    rows <- c(rows, list(kv("Embedded cells", cd_n(length(cd$emb$cells)))),
              list(kv("Clusters",
                      length(unique(as.character(cd$emb$clusters))))))
  do.call(rbind, rows)
}


# ---------------------------------------------------------------------
# The run record as plain text, for the bulk export (RUN_REPORT.txt).
#
# A text file is what survives: it diffs, it greps, and it can be
# pasted into a methods section without a browser in between.
# ---------------------------------------------------------------------
cd_report_txt <- function(cd, file) {
  sec <- function(title) c("", strrep("=", 70), title, strrep("=", 70), "")
  tb <- cd_stage_table(cd)
  meth <- cd_methods_paragraphs(cd)
  df_lines <- function(d) {
    if (is.null(d) || !NROW(d)) return("  (nothing to show)")
    paste0("  ", utils::capture.output(print(as.data.frame(d),
                                             row.names = FALSE)))
  }
  out <- c(
    paste(APP_NAME, APP_VERSION, "session report"),
    paste("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    strwrap(APP_TAGLINE, 70),
    sec("THE RUN"), df_lines(cd_run_summary(cd)),
    sec("WHAT RAN"),
    df_lines(tb[, c("Step", "Outcome", "When")]),
    "",
    "Parameters, per step that ran:",
    if (any(nzchar(tb$Parameters)))
      unlist(lapply(which(nzchar(tb$Parameters)), function(i)
        c("", paste0("  ", tb$Step[i], ":"),
          paste0("    ", strwrap(tb$Parameters[i], 66)))))
    else "  (none recorded)",
    sec("METHODS"),
    if (!length(meth)) "  (no analysis has been run in this session)"
    else unlist(lapply(names(meth), function(k)
      c(paste0("  ", k), paste0("    ", strwrap(meth[[k]], 66)), ""))),
    sec("ENVIRONMENT"), df_lines(cd_run_environment(cd)),
    "",
    "Settings overridden:",
    if (nrow(cd_env_overrides())) df_lines(cd_env_overrides())
    else "  (none; every default is in force)",
    sec("PACKAGES"), df_lines(cd_pkg_table()),
    sec("SESSION INFO"),
    tryCatch(utils::capture.output(utils::sessionInfo()),
             error = function(e) paste("  sessionInfo() failed:",
                                       conditionMessage(e))),
    sec("CITATION"), paste0("  ", APP_CITATION))
  writeLines(out, file)
  invisible(TRUE)
}
