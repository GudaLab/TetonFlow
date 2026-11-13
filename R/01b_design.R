# =====================================================================
# TetonFlow :: R/01b_design.R
#
# The experimental design: which condition each well actually holds.
#
# The manifest's WellLabel is the default, and for the public example it
# is right. It is not right in general, and when it is wrong every
# condition-level result in the app is computed on the wrong groups with
# nothing on screen to say so. Two real runs this was checked against
# carry the same mistake: the labels were entered DOWN the plate's
# columns (A1, B1, C1, D1 = "Mito_1".."Mito_4") while the conditions
# were laid out ACROSS row pairs (A1, A2, B1, B2 = the four Mito
# replicates). In one of them 76% of the cells in the manifest's "C"
# group belong to another condition. A second, quieter failure sits
# beside it: labels that carry a replicate number ("C1", "Mito_3") make
# every well its own group under the manifest parser, so no contrast has
# a replicate at all.
#
# So a design table, when supplied, replaces the manifest's labels:
#
#   - keyed by well, and optionally by run, so one table can describe
#     several runs. Runs are told apart by the manifest labels the table
#     says it replaces, then by name -- a folder name carries no
#     guarantee, a matching set of old labels does;
#   - refused, with the wells named, when a well that produced cells is
#     missing or appears twice: a partial design silently drops wells
#     from every contrast;
#   - recorded: the manifest label stays as OldLabel, a mismatch table
#     says how far the two disagree, and RUN_REPORT names the table;
#   - versioned: applying one bumps cd$design$rev, which the pages that
#     keep results fold into their guard keys, and the results stored on
#     the run that were computed against the old labels are cleared with
#     their stage marks. Nothing computed on the old labels survives
#     under the new ones.
#
# The design is applied to the wells table only. cd$dt keeps the
# vendor's per-cell WellLabel; every grouping in the app resolves
# condition through cd$wells, which is what makes one assignment here
# sufficient.
# =====================================================================

# Canonical column -> accepted spellings, compared after lower-casing and
# dropping everything that is not a letter or a digit. First hit wins,
# in the order listed, which is why well_location precedes well: tables
# that carry both ("A1" and "WellA1") are checked to agree, not guessed
# between.
CD_DESIGN_ALIASES <- list(
  Run           = c("run", "runid", "runname"),
  Well          = c("welllocation", "well", "wellid", "wellposition",
                    "position"),
  Condition     = c("condition", "group", "treatment", "welllabel"),
  ConditionName = c("conditionname", "displayname"),
  Replicate     = c("replicate", "rep", "replicateid"),
  Plate         = c("plate", "plateid"),
  CellType      = c("celltype", "cellline"),
  Colour        = c("colour", "color", "hex"),
  TimeH         = c("timeh", "time", "hours", "timepoint"),
  OldLabel      = c("oldwelllabel", "manifestlabel", "oldlabel"),
  OldGroup      = c("oldgroup", "manifestgroup")
)

# "WellA1", "well_a01", " a1 " -> "A1". The same function is applied to
# the run's wells, so the two sides meet in one spelling.
.cd_norm_well <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- sub("^WELL[ _-]?", "", x)
  sub("^([A-Z]+)0+([0-9]+)$", "\\1\\2", x)
}

# The grouping a manifest label implies: the label with a trailing
# replicate index removed. "C3" -> "C", "Doxo_Mito_2" -> "Doxo_Mito",
# "IL_48hr" -> "IL_48hr" (no trailing index, so the label is the group).
.cd_old_group <- function(lab) sub("[ _-]?[0-9]+$", "", as.character(lab))

# Read a design table from CSV, TSV or XLSX into canonical columns. Every
# column the table carries beyond the canonical ones is kept, so a
# covariate the design names (a panel, a passage number) is available to
# the pages as a well-level grouping.
cd_read_design <- function(path, name = basename(path)) {
  if (is.null(path) || !file.exists(path)) cd_stop("design table not found")
  ext <- tolower(tools::file_ext(name))
  d <- if (ext %in% c("xlsx", "xls")) {
    if (!requireNamespace("openxlsx", quietly = TRUE))
      cd_stop("reading an .xlsx design needs the openxlsx package; ",
              "save the table as CSV instead")
    openxlsx::read.xlsx(path, sheet = 1L)
  } else {
    as.data.frame(data.table::fread(path, colClasses = "character",
                                    na.strings = c("", "NA")))
  }
  if (!nrow(d)) cd_stop("the design table is empty")
  cd_design_normalise(d)
}

cd_design_normalise <- function(d) {
  d <- as.data.frame(d, stringsAsFactors = FALSE)
  key <- gsub("[^a-z0-9]", "", tolower(names(d)))
  out <- list(); used <- character(0)
  for (canon in names(CD_DESIGN_ALIASES)) {
    hit <- which(key %in% CD_DESIGN_ALIASES[[canon]] & !names(d) %in% used)
    if (!length(hit)) next
    hit <- hit[order(match(key[hit], CD_DESIGN_ALIASES[[canon]]))]
    if (identical(canon, "Well") && length(hit) > 1L) {
      a <- .cd_norm_well(d[[hit[1]]]); b <- .cd_norm_well(d[[hit[2]]])
      if (any(a != b, na.rm = TRUE))
        cd_stop(sprintf("the design's '%s' and '%s' columns disagree on %d row(s)",
                        names(d)[hit[1]], names(d)[hit[2]], sum(a != b, na.rm = TRUE)))
      used <- c(used, names(d)[hit[2]])        # the duplicate is not a covariate
    }
    out[[canon]] <- d[[hit[1]]]
    used <- c(used, names(d)[hit[1]])
  }
  if (is.null(out$Well))
    cd_stop("the design table needs a well column (well_location, Well or WellLocation)")
  if (is.null(out$Condition))
    cd_stop("the design table needs a condition column (condition, group or treatment)")
  res <- data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
  res$Well <- .cd_norm_well(res$Well)
  res$Condition <- trimws(as.character(res$Condition))
  blank <- is.na(res$Condition) | !nzchar(res$Condition)
  if (any(blank))
    cd_stop(sprintf("%d design row(s) have no condition: well(s) %s",
                    sum(blank), paste(res$Well[blank], collapse = ", ")))
  if (!is.null(res$Run)) res$Run <- trimws(as.character(res$Run))
  # The remaining columns, under their own names, as covariates.
  extra <- setdiff(names(d), used)
  for (nm in extra) if (!nm %in% names(res)) res[[nm]] <- d[[nm]]
  attr(res, "extra") <- extra
  res
}

# Which run's rows describe this run.
#
# Scored on three things, in this order: whether the rows cover every
# well that produced cells, how many of the rows' OldLabel values equal
# the manifest label of the same well, and whether the run's name or
# source path carries the run id as a whole token ("RunA" does not match
# a path through "RunA2"). Two candidates that tie are only a problem
# when they assign different conditions -- a table that repeats one run
# under two names (a run and a re-processed copy of it) is not ambiguous.
cd_design_match_run <- function(cd, design) {
  runs <- unique(design$Run %||% NA_character_)
  runs <- runs[!is.na(runs)]
  w <- as.data.frame(cd$design$wells_before %||% cd$wells)
  wid <- .cd_norm_well(w$Well)
  live <- wid[w$Cells > 0]
  if (!length(runs))
    return(list(run = NA_character_, ambiguous = FALSE, scores = NULL))
  hay <- unique(c(cd$name, cd$source, unlist(cd$files, use.names = FALSE)))
  hay <- hay[!is.na(hay)]
  sc <- do.call(rbind, lapply(runs, function(r) {
    rows <- design[design$Run == r, , drop = FALSE]
    m <- match(wid, rows$Well)
    agree <- if (!is.null(rows$OldLabel)) {
      ok <- !is.na(m)
      if (any(ok)) mean(trimws(as.character(rows$OldLabel[m[ok]])) ==
                          trimws(as.character(w$WellLabel[ok]))) else 0
    } else NA_real_
    # A whole-token match, by splitting rather than by regex: a run id
    # is free text and may carry characters a pattern would read as
    # syntax. "RunA" is not a token of ".../RunA2/cells2stats".
    toks <- unique(unlist(strsplit(hay, "[^A-Za-z0-9]+")))
    data.frame(Run = r, Wells = nrow(rows),
               Covers = all(live %in% rows$Well),
               LabelAgreement = agree,
               NameMatch = tolower(r) %in% tolower(toks),
               stringsAsFactors = FALSE)
  }))
  sc$Score <- 100 * sc$Covers + 10 * ifelse(is.na(sc$LabelAgreement), 0,
                                            sc$LabelAgreement) + sc$NameMatch
  sc <- sc[order(-sc$Score), , drop = FALSE]
  best <- sc$Run[1]
  tied <- sc$Run[abs(sc$Score - sc$Score[1]) < 1e-9]
  same <- function(a, b) {
    ra <- design[design$Run == a, ]; rb <- design[design$Run == b, ]
    identical(ra$Condition[match(live, ra$Well)], rb$Condition[match(live, rb$Well)])
  }
  amb <- length(tied) > 1L && !all(vapply(tied[-1], same, logical(1), a = best))
  list(run = best, ambiguous = amb, covers = isTRUE(sc$Covers[1]), scores = sc)
}

# A stable colour per condition: the design's own where it gives one,
# the app's colour-blind-safe palette in design order for the rest.
cd_design_palette <- function(levels, given = NULL) {
  levels <- as.character(levels)
  ok_col <- function(x) !is.na(x) & nzchar(x) &
    vapply(x, function(z) !inherits(try(grDevices::col2rgb(z), silent = TRUE),
                                    "try-error"), logical(1))
  out <- stats::setNames(rep(NA_character_, length(levels)), levels)
  if (!is.null(given)) {
    given <- given[!is.na(names(given))]
    hit <- levels[levels %in% names(given)]
    keep <- hit[ok_col(given[hit])]
    out[keep] <- given[keep]
  }
  todo <- is.na(out)
  if (any(todo)) {
    pool <- setdiff(cd_pal(length(levels) + sum(!todo)), out[!todo])
    out[todo] <- pool[seq_len(sum(todo))]
  }
  out
}

# Read a palette file: JSON {"condition": "#hex"} or a two-column CSV.
cd_read_palette <- function(path, name = basename(path)) {
  ext <- tolower(tools::file_ext(name))
  if (ext == "json") {
    p <- jsonlite::fromJSON(path)
    return(stats::setNames(as.character(unlist(p)), names(p)))
  }
  d <- as.data.frame(data.table::fread(path, colClasses = "character"))
  if (ncol(d) < 2L) cd_stop("a palette CSV needs a condition and a colour column")
  stats::setNames(as.character(d[[2]]), as.character(d[[1]]))
}

# Clear what was computed against the condition labels, and say what.
.cd_design_clear <- function(cd) {
  cleared <- character(0)
  for (nm in c("de", "phospho")) if (!is.null(cd[[nm]])) {
    cd[[nm]] <- NULL; cleared <- c(cleared, nm)
  }
  # Marker results depend on the design only when they were computed on
  # a well-level grouping; cluster markers do not see condition labels.
  g <- tryCatch(attr(cd$markers, "run")$group, error = function(e) NULL)
  # The spatial and morphology pages keep their results locally and
  # clear them on a design change (see their guards), so their stage
  # marks go too -- a home page reporting a stage the page no longer
  # shows is the inconsistency the stage record exists to prevent.
  unmark <- c("de", "phospho", "integrative", "spatial", "morph", "compare")
  if (!is.null(cd$markers) && !is.null(g) && !g %in% c("Cluster", "Guide")) {
    cd$markers <- NULL; cd$enrich <- NULL
    cleared <- c(cleared, "markers"); unmark <- c(unmark, "markers")
  }
  sg <- attr(cd$score_summary, "group")
  if (!is.null(cd$score_summary) && (is.null(sg) || !sg %in% c("Cluster", "Guide"))) {
    cd$score_summary <- NULL; cleared <- c(cleared, "module score summary")
  }
  was <- intersect(unmark, cd$stages %||% character(0))
  cd$stages <- setdiff(cd$stages %||% character(0), unmark)
  for (s in unmark) cd$status[[s]] <- NULL
  attr(cd, "cleared") <- unique(c(cleared, was))
  cd
}

# How far the manifest's labels disagree with the design: for each group
# the manifest implies, the share of its cells that each design condition
# actually holds. A group mapping to one condition at 100% is a relabel;
# a group holding two or more conditions is a mix-up, and every cell in
# it would have been blended by a result grouped on the manifest's labels
# (see the counting rule below for why it is not the cells outside the
# group's majority).
cd_label_mismatch <- function(wells) {
  w <- as.data.frame(wells)
  if (is.null(w$OldLabel)) return(NULL)
  d <- data.table::data.table(OldGroup = .cd_old_group(w$OldLabel),
                              OldLabel = as.character(w$OldLabel),
                              Condition = as.character(w$WellLabel),
                              Well = as.character(w$Well),
                              Cells = as.integer(w$Cells))
  ord_w <- function(x) x[order(sub("[0-9]+$", "", x),
                               suppressWarnings(as.integer(sub("^[A-Za-z]+", "", x))))]
  out <- d[, .(Wells = .N, Cells = sum(Cells),
               WellList = paste(ord_w(Well), collapse = ",")),
           by = .(OldGroup, Condition)]
  out[, PctOfOldGroup := if (sum(Cells) > 0) 100 * Cells / sum(Cells) else NA_real_,
      by = OldGroup]
  out[, ConditionsInGroup := data.table::uniqueN(Condition), by = OldGroup]
  data.table::setorderv(out, c("OldGroup", "PctOfOldGroup"), c(1L, -1L))
  # Counted as the cells in manifest groups that MIX conditions, not as
  # the cells outside each group's majority. The majority is not the
  # group's intended identity: when a plate was labelled down its columns
  # but laid out across its rows, a "control" group can be three quarters
  # treated wells, and a majority rule would call exactly the misplaced
  # cells correct.
  g <- out[, .(N = data.table::uniqueN(Condition), Cells = sum(Cells)), by = OldGroup]
  data.table::setattr(out, "groups", nrow(g))
  data.table::setattr(out, "mixed", sum(g$N > 1L))
  data.table::setattr(out, "cells_mixed", sum(g$Cells[g$N > 1L]))
  data.table::setattr(out, "cells_all", sum(g$Cells))
  out[]
}

# Apply a design (already read with cd_read_design) to a loaded run.
cd_apply_design <- function(cd, design, run = NULL, source = "design table",
                            palette = NULL) {
  if (is.null(cd) || is.null(cd$wells)) cd_stop("load a run before applying a design")
  design <- cd_design_normalise(design)
  if (is.null(run)) {
    mr <- cd_design_match_run(cd, design)
    if (isTRUE(mr$ambiguous))
      cd_stop(sprintf(paste("the design describes runs %s, and %s assign",
                            "different conditions to this run's wells with",
                            "nothing to tell them apart; choose the run's rows"),
                      paste(unique(design$Run), collapse = ", "),
                      paste(mr$scores$Run[abs(mr$scores$Score - mr$scores$Score[1]) < 1e-9],
                            collapse = " and ")))
    run <- mr$run
  }
  rows <- if (!is.na(run) && !is.null(design$Run))
    design[design$Run == run, , drop = FALSE] else design
  if (!nrow(rows)) cd_stop(sprintf("the design has no rows for run %s", run))
  dup <- unique(rows$Well[duplicated(rows$Well)])
  if (length(dup))
    cd_stop(sprintf("well(s) listed twice in the design: %s",
                    paste(dup, collapse = ", ")))

  w0 <- as.data.frame(cd$design$wells_before %||% cd$wells)
  wid <- .cd_norm_well(w0$Well)
  miss <- w0$Well[w0$Cells > 0 & !wid %in% rows$Well]
  if (length(miss))
    cd_stop(sprintf(paste("the design has no row for %d well(s) that produced",
                          "cells: %s. Every such well needs a condition, or",
                          "it would drop out of every contrast unannounced."),
                    length(miss), paste(miss, collapse = ", ")))
  absent <- setdiff(rows$Well, wid)

  m <- match(wid, rows$Well)
  w <- w0
  w$OldLabel <- as.character(w0$WellLabel)
  cond <- as.character(rows$Condition[m])
  cond[is.na(cond)] <- as.character(w0$WellLabel)[is.na(cond)]   # empty wells
  w$WellLabel <- cond
  w$Stim <- cond
  lev <- unique(c(rows$Condition[rows$Condition %in% cond], cond))
  w$Group <- factor(cond, levels = lev)
  w$Replicate <- if (!is.null(rows$Replicate))
    suppressWarnings(as.integer(rows$Replicate[m])) else NA_integer_
  if (all(is.na(w$Replicate)))
    w$Replicate <- stats::ave(seq_along(cond), cond, FUN = seq_along)
  # A condition name is not a time course: "Mito_100" must not become
  # 100 hours because the manifest parser reads a number out of a label.
  # The design's own time column wins; without one, the manifest's
  # parsed time is kept only where the design leaves the label as it
  # was -- a design that merely adds replicates or colours to a time
  # course must not erase the time axis.
  w$TimeH <- if (!is.null(rows$TimeH))
    suppressWarnings(as.numeric(rows$TimeH[m])) else
    ifelse(cond == as.character(w0$WellLabel), w0$TimeH, NA_real_)
  for (nm in c("ConditionName", "Plate", "CellType"))
    if (!is.null(rows[[nm]])) w[[nm]] <- as.character(rows[[nm]][m])
  skipped <- character(0)
  for (nm in attr(design, "extra") %||% character(0)) {
    if (nm %in% names(w)) { skipped <- c(skipped, nm); next }
    w[[nm]] <- rows[[nm]][m]
  }
  w <- w[order(as.integer(w$Group), w$Replicate, w$Well), , drop = FALSE]
  rownames(w) <- NULL

  given <- if (!is.null(rows$Colour))
    stats::setNames(as.character(rows$Colour), rows$Condition) else NULL
  if (!is.null(palette)) given <- c(palette, given[!names(given) %in% names(palette)])
  pal <- cd_design_palette(levels(w$Group), given)

  rev <- (cd$design$rev %||% 0L) + 1L
  cd <- .cd_design_clear(cd)
  cleared <- attr(cd, "cleared"); attr(cd, "cleared") <- NULL
  cd$wells <- w
  cd$design <- list(
    source = source, run = run, rev = rev, applied_at = Sys.time(),
    table = rows, wells_before = w0, palette = pal,
    mismatch = cd_label_mismatch(w), absent = absent,
    covariates = setdiff(attr(design, "extra") %||% character(0), skipped),
    skipped = skipped, cleared = cleared)
  cd
}

# Back to the manifest's labels. Also a design change, so it also clears.
cd_remove_design <- function(cd) {
  if (is.null(cd$design$wells_before)) return(cd)
  rev <- (cd$design$rev %||% 0L) + 1L
  cd <- .cd_design_clear(cd)
  cleared <- attr(cd, "cleared"); attr(cd, "cleared") <- NULL
  # Exactly the table the load produced, not a re-parse of it.
  cd$wells <- cd$design$wells_before
  cd$design <- list(rev = rev, removed_at = Sys.time(), cleared = cleared)
  cd
}

cd_has_design <- function(cd) !is.null(cd$design$wells_before) &&
  !is.null(cd$design$table)

# ---------------------------------------------------------------------
# With no design applied: the manifest's own grouping
# ---------------------------------------------------------------------

#' The label-mismatch table's shape, for the labels in use when no design
#' is applied: each manifest group is one condition. What the app is
#' using is worth seeing before deciding whether a design is needed, and
#' an empty table says nothing.
cd_manifest_groups <- function(cd) {
  if (is.null(cd) || is.null(cd$wells)) return(NULL)
  w <- as.data.frame(cd$wells)
  d <- data.table::data.table(OldGroup = as.character(w$WellLabel),
                              Condition = as.character(w$WellLabel),
                              Well = as.character(w$Well), Cells = as.integer(w$Cells))
  ord_w <- function(x) x[order(sub("[0-9]+$", "", x),
                               suppressWarnings(as.integer(sub("^[A-Za-z]+", "", x))))]
  out <- d[, .(Wells = .N, Cells = sum(Cells), WellList = paste(ord_w(Well), collapse = ",")),
           by = .(OldGroup, Condition)]
  out[, PctOfOldGroup := 100]
  out[, ConditionsInGroup := 1L]
  lev <- levels(cd$wells$Group) %||% sort(unique(out$OldGroup))
  out <- out[order(match(OldGroup, lev))]
  data.table::setattr(out, "manifest_only", TRUE)
  out[]
}

# ---------------------------------------------------------------------
# The sample sheet: the design, typed in rather than uploaded
# ---------------------------------------------------------------------

CD_SHEET_LOCKED <- c("Well", "Manifest label", "Cells")

#' One row per well. `from = "in_force"` fills it from the labels in
#' force -- the design's when one is applied, so editing carries on from
#' it; `from = "manifest"` from the run manifest's own labels, as loaded.
cd_sample_sheet <- function(cd, from = c("in_force", "manifest")) {
  from <- match.arg(from)
  if (is.null(cd) || is.null(cd$wells)) return(NULL)
  w <- as.data.frame(if (identical(from, "manifest") && !is.null(cd$design$wells_before))
                       cd$design$wells_before else cd$wells)
  ord <- order(sub("[0-9]+$", "", w$Well),
               suppressWarnings(as.integer(sub("^[A-Za-z]+", "", w$Well))))
  w <- w[ord, , drop = FALSE]
  out <- data.frame(Well = as.character(w$Well),
                    `Manifest label` = as.character(w$OldLabel %||% w$WellLabel),
                    Cells = as.integer(w$Cells),
                    Condition = as.character(w$WellLabel),
                    Replicate = as.character(w$Replicate %||% NA),
                    check.names = FALSE, stringsAsFactors = FALSE)
  extra <- if (identical(from, "manifest")) character(0) else
    intersect(c("ConditionName", "Plate", "CellType",
                cd$design$covariates %||% character(0)), names(w))
  for (k in extra) out[[k]] <- as.character(w[[k]])
  out[is.na(out$Replicate), "Replicate"] <- ""
  out
}

#' A sample sheet as a design table, checked.
#'
#' Refused, naming the wells: a well that produced cells but has no
#' condition (blank), and a column name that is empty or repeated. The
#' locked columns are dropped -- Cells and the manifest label describe
#' the run, they are not part of the design.
cd_sheet_to_design <- function(sheet) {
  if (is.null(sheet) || !nrow(sheet)) cd_stop("the sample sheet is empty")
  s <- as.data.frame(sheet, stringsAsFactors = FALSE, check.names = FALSE)
  nm <- trimws(names(s))
  if (any(!nzchar(nm)) || anyDuplicated(tolower(nm)))
    cd_stop("every sample-sheet column needs a name of its own")
  names(s) <- nm
  cond <- trimws(as.character(s$Condition))
  blank <- (is.na(cond) | !nzchar(cond)) & as.integer(s$Cells %||% 1L) > 0
  if (any(blank))
    cd_stop(sprintf(paste("%d well(s) that produced cells have no condition in the",
                          "sample sheet: %s"), sum(blank), paste(s$Well[blank], collapse = ", ")))
  keep <- setdiff(names(s), setdiff(CD_SHEET_LOCKED, "Well"))
  out <- s[!(is.na(cond) | !nzchar(cond)), keep, drop = FALSE]
  out$Condition <- trimws(as.character(out$Condition))
  for (k in setdiff(names(out), c("Well", "Condition")))
    out[[k]] <- trimws(as.character(out[[k]]))
  # an all-blank optional column carries nothing
  drop <- vapply(setdiff(names(out), c("Well", "Condition")), function(k)
    all(is.na(out[[k]]) | !nzchar(out[[k]])), logical(1))
  out[, setdiff(names(out), names(drop)[drop]), drop = FALSE]
}

# ---------------------------------------------------------------------
# Editing the sample sheet: many wells at once, and pasting from a
# spreadsheet. Pure functions on the sheet data frame; the page calls
# them (R/mod_data.R) and nothing reaches the run until the sheet is
# applied.
# ---------------------------------------------------------------------

#' The columns a user may write to.
cd_sheet_editable <- function(s) setdiff(names(s), CD_SHEET_LOCKED)

.cd_sheet_rc <- function(s) {
  id <- .cd_norm_well(as.character(s$Well))
  list(well = as.character(s$Well), id = id,
       row = sub("[0-9]+$", "", id), col = sub("^[A-Z]+", "", id))
}

#' Well picks for the Fill tool, as selectize option groups: every well,
#' a plate row, a plate column, a manifest group, or single wells. The
#' values are "all", "row:A", "col:1", "grp:<manifest label>" or a well.
#' Each group is a list, so that a group of one stays a group.
cd_sheet_well_choices <- function(s) {
  if (is.null(s) || !nrow(s)) return(list())
  p <- .cd_sheet_rc(s)
  nw <- function(x) sprintf("%d well%s", x, ifelse(x == 1L, "", "s"))
  rows <- unique(p$row)
  cols <- unique(p$col); cols <- cols[order(suppressWarnings(as.integer(cols)))]
  grp  <- unique(as.character(s[["Manifest label"]]))
  tr <- table(p$row); tc <- table(p$col); tg <- table(as.character(s[["Manifest label"]]))
  list(
    `Quick picks` = as.list(c(
      stats::setNames("all", sprintf("All wells (%d)", nrow(s))),
      stats::setNames(paste0("row:", rows), sprintf("Plate row %s (%s)", rows, nw(as.integer(tr[rows])))),
      stats::setNames(paste0("col:", cols), sprintf("Plate column %s (%s)", cols, nw(as.integer(tc[cols])))))),
    `Manifest groups` = as.list(stats::setNames(paste0("grp:", grp),
                                                sprintf("%s (%s)", grp, nw(as.integer(tg[grp]))))),
    Wells = as.list(stats::setNames(p$well, p$well)))
}

#' The wells those picks stand for, in sheet order, each once.
cd_sheet_resolve_wells <- function(s, picks) {
  picks <- as.character(unlist(picks) %||% character(0))
  if (is.null(s) || !length(picks)) return(character(0))
  p <- .cd_sheet_rc(s)
  hit <- rep(FALSE, nrow(s))
  for (k in picks) {
    hit <- hit | (if (identical(k, "all")) TRUE
                  else if (startsWith(k, "row:")) p$row == sub("^row:", "", k)
                  else if (startsWith(k, "col:")) p$col == sub("^col:", "", k)
                  else if (startsWith(k, "grp:")) as.character(s[["Manifest label"]]) == sub("^grp:", "", k)
                  else p$id == .cd_norm_well(k))
  }
  p$well[hit]
}

#' One value into one column for those wells. A locked column is refused.
cd_sheet_fill <- function(s, col, value, wells) {
  if (!length(col) || !nzchar(col %||% "") || !col %in% names(s))
    cd_stop(sprintf("the sample sheet has no column called '%s'", col %||% ""))
  if (col %in% CD_SHEET_LOCKED)
    cd_stop(sprintf("%s describes the run and cannot be edited", col))
  i <- which(as.character(s$Well) %in% wells)
  if (!length(i)) cd_stop("none of those wells is in the sample sheet")
  s[i, col] <- trimws(as.character(value %||% ""))
  s
}

.cd_sheet_key <- function(x) gsub("[^a-z0-9]", "", tolower(x))

# A pasted header -> the sheet column it means: the same name (case and
# punctuation ignored) first, then a design alias of a sheet column
# (CD_DESIGN_ALIASES: "group" -> Condition, "rep" -> Replicate ...).
.cd_sheet_target <- function(h, sheet_names, taken) {
  k <- .cd_sheet_key(h)
  same <- sheet_names[.cd_sheet_key(sheet_names) == k & !sheet_names %in% taken]
  if (length(same)) return(same[[1]])
  for (canon in names(CD_DESIGN_ALIASES))
    if (k %in% CD_DESIGN_ALIASES[[canon]] && canon %in% sheet_names && !canon %in% taken)
      return(canon)
  NA_character_
}

#' Text pasted from a spreadsheet, written into the sample sheet.
#'
#' Two shapes. A TABLE -- a header row naming a well column (Well,
#' well_location, ...) and rows under it -- fills the sheet well by well:
#' each other column goes to the sheet column it names (.cd_sheet_target)
#' or is added as a new one; wells not in this run are ignored and named.
#' Anything else is a BLOCK, placed from the cell it was pasted into --
#' rows downwards, columns to the right -- as a spreadsheet pastes. A
#' block copied together with the sheet's own header row has that row
#' dropped; one that would write into a locked column is refused, naming
#' it; rows past the last well are dropped and counted.
#' `row` is the sheet row (1-based), `col` the sheet column (1-based).
#' Returns list(sheet, what): what was written, in words.
cd_sheet_paste <- function(s, row, col, text) {
  lines <- strsplit(gsub("\r\n?", "\n", paste(as.character(text), collapse = "\n")),
                    "\n", fixed = TRUE)[[1]]
  while (length(lines) && !nzchar(trimws(lines[length(lines)]))) lines <- lines[-length(lines)]
  if (!length(lines)) cd_stop("there was nothing to paste")
  split1 <- function(l, sep) trimws(strsplit(l, sep, fixed = TRUE)[[1]])
  tabbed <- any(grepl("\t", lines, fixed = TRUE))
  sep <- if (tabbed) "\t" else ","
  hdr <- split1(lines[1], sep)
  wk <- which(.cd_sheet_key(hdr) %in% CD_DESIGN_ALIASES$Well)

  # ---- a table with a well column: by well -------------------------------
  if (length(lines) >= 2L && length(wk) >= 1L && length(hdr) >= 2L) {
    wk <- wk[order(match(.cd_sheet_key(hdr[wk]), CD_DESIGN_ALIASES$Well))][1]
    nc <- length(hdr)
    m <- do.call(rbind, lapply(lines[-1], function(l) {
      x <- split1(l, sep); x <- c(x, rep("", nc)); x[seq_len(nc)] }))
    m <- m[nzchar(m[, wk]), , drop = FALSE]
    sid <- .cd_norm_well(as.character(s$Well))
    hit <- match(.cd_norm_well(m[, wk]), sid)
    unknown <- unique(m[is.na(hit), wk])
    taken <- character(0); added <- character(0); skipped <- character(0); n_val <- 0L
    for (j in setdiff(seq_len(nc), wk)) {
      h <- hdr[j]; if (!nzchar(h)) next
      tgt <- .cd_sheet_target(h, names(s), taken)
      if (!is.na(tgt) && tgt %in% CD_SHEET_LOCKED) { skipped <- c(skipped, h); next }
      if (is.na(tgt)) { tgt <- h; s[[tgt]] <- ""; added <- c(added, tgt) }
      taken <- c(taken, tgt)
      ok <- !is.na(hit)
      s[hit[ok], tgt] <- m[ok, j]
      n_val <- n_val + sum(ok)
    }
    if (!sum(!is.na(hit)))
      cd_stop(sprintf("none of the pasted wells (%s) is in this run",
                      paste(utils::head(unknown, 6), collapse = ", ")))
    what <- paste0(sprintf("a table: %d value(s) for %d well(s)", n_val, length(unique(stats::na.omit(hit)))),
                   if (length(added)) sprintf("; new column(s) %s", paste(added, collapse = ", ")) else "",
                   if (length(skipped)) sprintf("; %s left as the run has it", paste(skipped, collapse = ", ")) else "",
                   if (length(unknown)) sprintf("; not in this run, ignored: %s", paste(unknown, collapse = ", ")) else "")
    return(list(sheet = s, what = what))
  }

  # ---- a block, from the cell it was pasted into ------------------------------
  cells <- lapply(lines, split1, sep = "\t")
  if (length(cells) > 1L) {
    h <- .cd_sheet_key(cells[[1]])
    own <- .cd_sheet_key(names(s))[col - 1L + seq_along(h)]
    if (length(h) && all(!is.na(own)) && identical(h, own)) cells <- cells[-1]
  }
  nr <- length(cells); nc <- max(lengths(cells))
  if (!is.finite(row) || row < 1L || row > nrow(s) || !is.finite(col) || col < 1L || col > ncol(s))
    cd_stop("the paste did not land on a cell of the sheet")
  cols <- col - 1L + seq_len(nc)
  if (max(cols) > ncol(s))
    cd_stop(sprintf(paste("the pasted block is %d column(s) wide and runs past the sheet's",
                          "last column; add the column first, or paste a table with a header row"), nc))
  lk <- intersect(names(s)[cols], CD_SHEET_LOCKED)
  if (length(lk))
    cd_stop(sprintf("the pasted block would write into %s, which describe(s) the run and cannot be edited",
                    paste(lk, collapse = ", ")))
  rows <- row - 1L + seq_len(nr)
  over <- sum(rows > nrow(s)); rows <- rows[rows <= nrow(s)]
  for (k in seq_along(rows)) {
    v <- c(cells[[k]], rep("", nc))[seq_len(nc)]
    for (j in seq_len(nc)) s[rows[k], cols[j]] <- v[j]
  }
  what <- paste0(sprintf("%d value(s) into %s, from well %s down to %s", length(rows) * nc,
                         paste(names(s)[cols], collapse = " + "), s$Well[row], s$Well[max(rows)]),
                 if (over) sprintf("; %d pasted row(s) ran past the last well and were dropped", over) else "")
  list(sheet = s, what = what)
}

#' How much of the sheet is edited but not applied: cells (and wells)
#' whose value differs from the labels in force.
cd_sheet_pending <- function(s, cd) {
  if (is.null(s) || is.null(cd) || is.null(cd$wells)) return(c(cells = 0L, wells = 0L))
  ref <- cd_sample_sheet(cd)
  m <- match(as.character(s$Well), as.character(ref$Well))
  d <- vapply(cd_sheet_editable(s), function(k) {
    a <- trimws(as.character(s[[k]])); a[is.na(a)] <- ""
    b <- if (k %in% names(ref)) trimws(as.character(ref[[k]][m])) else rep("", nrow(s))
    b[is.na(b)] <- ""
    a != b
  }, logical(nrow(s)))
  d <- matrix(d, nrow = nrow(s))
  c(cells = as.integer(sum(d)), wells = as.integer(sum(rowSums(d) > 0)))
}

# The design revision every result guard folds into its key. 0 = the
# manifest's labels, never changed.
cd_design_rev <- function(cd) as.integer(cd$design$rev %||% 0L)

# What a page's stored result was computed against: this load of this
# run, under this design. A guard keyed on it clears on a new load and
# on a design change, and on nothing else -- in particular not on the
# writes other tabs make to the run, which is the defect the guards
# exist to prevent.
cd_labels_key <- function(cd) {
  if (is.null(cd)) return("none")
  paste(format(as.numeric(cd$loaded_at %||% 0), digits = 15),
        cd_design_rev(cd), sep = ":")
}

# Rows and columns of the plate, for the plate map.
cd_plate_layout <- function(wells) {
  w <- as.data.frame(wells)
  wid <- .cd_norm_well(w$Well)
  data.frame(Well = w$Well,
             Row = sub("[0-9]+$", "", wid),
             Col = suppressWarnings(as.integer(sub("^[A-Z]+", "", wid))),
             Cells = w$Cells,
             Condition = as.character(w$WellLabel),
             OldLabel = as.character(w$OldLabel %||% w$WellLabel),
             OldGroup = .cd_old_group(w$OldLabel %||% w$WellLabel),
             Replicate = w$Replicate %||% NA_integer_,
             stringsAsFactors = FALSE)
}

# A one-line account of the design in force, for the report and the log.
cd_design_phrase <- function(cd) {
  ds <- cd$design
  if (!cd_has_design(cd)) return("manifest labels (no design table applied)")
  mm <- ds$mismatch
  sprintf(paste("%s%s: %d condition(s) over %d well(s); the manifest's labels",
                "implied %d group(s), %d of which mix conditions (%s of %s",
                "cells sit in a mixed group)"),
          ds$source, if (!is.na(ds$run %||% NA)) paste0(" (rows for ", ds$run, ")") else "",
          nlevels(cd$wells$Group), nrow(cd$wells),
          attr(mm, "groups") %||% NA_integer_, attr(mm, "mixed") %||% NA_integer_,
          cd_n(attr(mm, "cells_mixed") %||% 0), cd_n(attr(mm, "cells_all") %||% 0))
}


# ---------------------------------------------------------------------
# The two design figures.
# ---------------------------------------------------------------------

# Black or white text, whichever reads on this fill. Chosen per tile
# from the fill's luminance, so a label never goes dark-on-dark on the
# deeper colours of a palette.
.cd_ink <- function(fill) {
  rgb <- grDevices::col2rgb(fill) / 255
  lum <- 0.2126 * rgb[1, ] + 0.7152 * rgb[2, ] + 0.0722 * rgb[3, ]
  ifelse(lum > 0.55, "#1a1a1a", "white")
}

# The plate as it was loaded: every well in its row and column, filled
# with the condition it holds. When a design is in force each tile also
# names the label the manifest gave it, so a mix-up is visible as the
# same manifest group scattered across two colours.
cd_plate_map_plot <- function(cd, labels = TRUE) {
  if (is.null(cd) || is.null(cd$wells))
    return(cd_placeholder("Load a run to see its plate.", "Plate map"))
  pl <- cd_plate_layout(cd$wells)
  if (!nrow(pl) || all(is.na(pl$Col)))
    return(cd_placeholder("The well names do not follow a row-letter,
column-number layout, so there is no plate to draw.", "Plate map"))
  rows <- sort(unique(pl$Row), decreasing = TRUE)
  pl$Row <- factor(pl$Row, levels = rows)
  lev <- levels(cd$wells$Group) %||% sort(unique(pl$Condition))
  pl$Condition <- factor(pl$Condition, levels = unique(c(lev, pl$Condition)))
  pal <- cd_level_colours(levels(pl$Condition), cd)
  pl$Ink <- .cd_ink(pal[as.character(pl$Condition)])
  has <- cd_has_design(cd)
  pl$Text <- if (has)
    sprintf("%s\n%s\nwas %s", pl$Well, cd_n(pl$Cells), pl$OldLabel) else
    sprintf("%s\n%s", pl$Well, cd_n(pl$Cells))
  p <- ggplot2::ggplot(pl, ggplot2::aes(factor(Col), Row)) +
    ggplot2::geom_tile(ggplot2::aes(fill = Condition), colour = "white",
                       linewidth = 1.2, width = 0.96, height = 0.94) +
    ggplot2::scale_fill_manual(values = pal, drop = FALSE, name = NULL) +
    ggplot2::coord_fixed(ratio = 0.62) +
    ggplot2::labs(x = "Column", y = "Row",
      title = if (has) "Plate map: conditions from the design table" else
        "Plate map: conditions from the run manifest",
      caption = cd_wrap(if (has) paste(
        "Each well is coloured by the condition the design table assigns it;",
        "the third line is the label the run manifest gave the same well.",
        "Wells sharing a manifest group but differing in colour are the",
        "mix-up the label-mismatch table counts.") else paste(
        "Conditions as the run manifest labels them. If the manifest is",
        "wrong -- labels entered down columns when the conditions run",
        "across rows, say -- apply a design table on the data page."), 88)) +
    cd_theme() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   legend.position = "right",
                   # Anchored to the plot, not the panel: a plate with two
                   # columns makes a narrow panel, and a caption that starts
                   # at the panel's edge runs off the figure.
                   plot.title.position = "plot",
                   plot.caption.position = "plot")
  if (isTRUE(labels))
    p <- p + ggplot2::geom_text(ggplot2::aes(label = Text, colour = Ink),
                                size = 2.9, lineheight = 0.9,
                                show.legend = FALSE) +
      ggplot2::scale_colour_identity()
  p
}

# Each manifest group's cells, split by the condition they actually
# hold. A bar that is one colour is a relabel; a bar in two colours is a
# group whose results were a blend of two conditions.
# With no design applied: the labels in use, one bar per manifest group.
.cd_manifest_groups_plot <- function(cd, labels = TRUE) {
  mg <- cd_manifest_groups(cd)
  if (is.null(mg) || !nrow(mg))
    return(cd_placeholder("Load a run to see its labels.", "Label mismatch"))
  d <- data.table::copy(mg)
  d[, OldGroup := factor(OldGroup, levels = rev(unique(OldGroup)))]
  pal <- cd_level_colours(unique(as.character(mg$Condition)), cd)
  d[, Ink := .cd_ink(pal[as.character(Condition)])]
  p <- ggplot2::ggplot(d, ggplot2::aes(Cells, OldGroup, fill = Condition)) +
    ggplot2::geom_col(width = 0.7, colour = "white") +
    ggplot2::scale_fill_manual(values = pal, guide = "none") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.04))) +
    ggplot2::labs(x = "Cells", y = "Manifest group",
                  title = "The manifest's labels, in use (no design applied)",
                  caption = cd_wrap(sprintf(paste(
                    "No design is applied, so each of the %d manifest groups is one",
                    "condition, as drawn. To compare these labels with the real",
                    "layout, fill in the sample sheet or upload a design table; this",
                    "panel then shows how each manifest group splits across the",
                    "conditions it really holds."), nrow(mg)), 80)) +
    cd_theme() +
    ggplot2::theme(plot.title.position = "plot", plot.caption.position = "plot")
  # Inside the bar, from its base, in ink that reads on the bar's colour:
  # outside the bar the longest label ran off the panel.
  if (isTRUE(labels))
    p <- p + ggplot2::geom_text(ggplot2::aes(x = 0, label = sprintf("  %s wells, %s cells (%s)",
                                                                     Wells, cd_n(Cells), WellList),
                                             colour = I(Ink)),
                                hjust = 0, size = 3.1)
  p
}

cd_label_mismatch_plot <- function(cd, labels = TRUE) {
  mm <- cd$design$mismatch
  if (!cd_has_design(cd) || is.null(mm) || !nrow(mm))
    return(.cd_manifest_groups_plot(cd, labels))
  d <- data.table::copy(mm)
  lev <- levels(cd$wells$Group)
  d[, Condition := factor(Condition, levels = unique(c(lev, Condition)))]
  grp_ord <- d[, .(Mixed = data.table::uniqueN(Condition) > 1L), by = OldGroup][
    order(-Mixed, OldGroup)]
  # Segments laid out explicitly: x from the running share in condition
  # order, y from the group's row. A stacked geom_col with a text layer
  # stacked on top of it put each label over the WRONG segment -- the
  # text layer's own colour mapping became part of its grouping, so the
  # two layers stacked in different orders.
  d[, Row := match(OldGroup, rev(grp_ord$OldGroup))]
  data.table::setorderv(d, c("Row", "Condition"))
  d[, `:=`(X1 = cumsum(PctOfOldGroup) - PctOfOldGroup, X2 = cumsum(PctOfOldGroup)),
    by = Row]
  pal <- cd_level_colours(levels(d$Condition), cd)
  d[, Ink := .cd_ink(pal[as.character(Condition)])]
  d[, Lab := ifelse(PctOfOldGroup >= 9,
                    sprintf("%s  %.0f%%\n%s", Condition, PctOfOldGroup, WellList), "")]
  nmix <- attr(mm, "mixed") %||% 0L
  p <- ggplot2::ggplot(d) +
    ggplot2::geom_rect(ggplot2::aes(xmin = X1, xmax = X2, ymin = Row - 0.36,
                                    ymax = Row + 0.36, fill = Condition),
                       colour = "white", linewidth = 0.6) +
    ggplot2::scale_fill_manual(values = pal, drop = FALSE, name = "Condition") +
    ggplot2::scale_x_continuous(expand = c(0, 0), limits = c(0, 100.5),
                                breaks = seq(0, 100, 25),
                                labels = function(x) paste0(x, "%")) +
    ggplot2::scale_y_continuous(breaks = seq_len(nrow(grp_ord)),
                                labels = rev(grp_ord$OldGroup),
                                expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::labs(x = "share of the manifest group's cells",
                  y = "manifest group",
                  title = sprintf("%d of %d manifest group(s) mix conditions",
                                  nmix, attr(mm, "groups") %||% 0L),
                  caption = cd_wrap(sprintf(paste(
                    "Manifest groups are the run manifest's well labels with",
                    "the replicate index removed (\"C3\" -> \"C\"). %s of",
                    "%s cells sit in a group that mixes conditions, and every",
                    "result grouped by the manifest's labels would have",
                    "blended them. Design: %s."),
                    cd_n(attr(mm, "cells_mixed") %||% 0),
                    cd_n(attr(mm, "cells_all") %||% 0),
                    cd$design$source %||% "design table"), 100)) +
    cd_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   legend.position = "bottom",
                   plot.title.position = "plot",
                   plot.caption.position = "plot")
  if (isTRUE(labels))
    p <- p + ggplot2::geom_text(ggplot2::aes(x = (X1 + X2) / 2, y = Row,
                                             label = Lab, colour = Ink),
                                size = 2.8, lineheight = 0.9, show.legend = FALSE) +
      ggplot2::scale_colour_identity()
  p
}
