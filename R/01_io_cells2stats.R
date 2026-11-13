# =====================================================================
# TetonFlow :: R/01_io_cells2stats.R
#
# Reading a Cells2Stats output directory -- the analysis folder an
# Element AVITI24 / Teton cytoprofiling run produces.
#
# Everything the app knows about the vendor's file layout lives here, so
# the analysis modules never touch a path or parse a name. Three ingest
# routes, one result:
#
#   route A  the built-in example bundle in example_data/
#   route B  individual files the user picks (parquet/csv + JSONs)
#   route C  one ZIP of a Cells2Stats folder, members found at any depth
#
# All three end in cd_load_run(), which returns the "run object" used by
# every downstream module (see cd_run_skeleton() for its shape).
#
# Column naming, as it actually appears in a run (verified against the
# public A549 DISS run, 385,666 cells x 695 columns):
#
#   Cell, Well, WellLabel, Tile, X, Y, Xum, Yum,
#   Area, NuclearArea, AreaUm, NuclearAreaUm      per-cell metadata
#   AreaShape_*                                   17 shape features
#   <field>.<TargetSite>.B01                      guide / CRISPR assignment
#   <target>.B05, <target>_Nuclear.B05            antibody panel
#   <feature>.CP01 / .CP02                        cell painting
#
# The official cytoprofiling package excludes "Unassigned" and the
# "_Nuclear" duplicates when it picks normalisation targets; both
# conventions are reproduced exactly (cd_default_norm_targets).
# =====================================================================

# -999 is the vendor's "not applicable" marker in RunStats per-well
# batch stats (cell-painting batches report it for count-based fields).
# Read as a number it would silently poison every mean.
CD_NA_SENTINEL <- -999

# ---------------------------------------------------------------------
# 1. What a bundle is made of.
#
# `role`:  required  -- cannot analyse without it
#          expected  -- analysis works, but something visible is lost
#          optional  -- enriches a panel or a QC page
# `rx`:    matched against the BASENAME, case-insensitively, so a member
#          is found wherever it sits inside a ZIP.
# ---------------------------------------------------------------------
cd_bundle_spec <- function() {
  data.frame(
    key   = c("cellstats", "manifest", "runstats", "assignment",
              "panel", "wellstats", "targetcounts", "runparams", "versions",
              "design", "palette", "contrasts", "images"),
    label = c("Per-cell statistics", "Run manifest", "Run statistics",
              "Target cell-assignment manifest", "Panel definition",
              "Per-well normalized averages", "Target counts",
              "Run parameters", "Software versions",
              "Design table", "Condition colours", "Contrast list", "Cell images"),
    rx    = c("^RawCellStats\\.(parquet|csv|csv\\.gz|tsv)$",
              "^RunManifest\\.(json|csv)$",
              "^RunStats\\.json$",
              "^TargetCellAssignmentManifest\\.(csv|json)$",
              "^Panel\\.json$",
              "^AverageNormWellStats\\.csv$",
              "^TargetCounts\\.json$",
              "^RunParameters\\.json$",
              "^Versions\\.json$",
              "^(design|design_table|well_design)([_-]?v?[0-9]+)?\\.(csv|tsv|xlsx)$",
              "^(condition_)?palette\\.(json|csv)$",
              "^contrasts?([_-]?v?[0-9]+)?\\.(csv|tsv)$",
              "^images\\.json$"),
    role  = c("required", "expected", "expected", "optional",
              "optional", "optional", "optional", "optional", "optional",
              "optional", "optional", "optional", "optional"),
    gives = c("one row per cell: coordinates, areas, panel counts, morphology",
              "well labels and cell type, so wells get their real names",
              "vendor QC: confluency, assignment rates, panel barcodes",
              "guide sequences and gene per target, for control labelling",
              "target names and types when RunStats is absent",
              "vendor per-well normalized means, for cross-checking",
              "per-target count totals",
              "instrument, flowcell and cycle settings, quoted in the methods text",
              "Cells2Stats version, recorded in the export log",
              "well -> condition and replicate; replaces the manifest's labels",
              "one colour per condition, used on every page",
              "the comparisons to run as a batch (contrast, group1, group2)",
              "stain images and segmentation masks per imaging field (images/ folder)"),
    stringsAsFactors = FALSE
  )
}

# ---------------------------------------------------------------------
# 2. Finding members.
#
# Recursive, because a Cells2Stats folder can be nested inside a ZIP at
# any depth, and users routinely zip the parent folder. The shallowest
# match wins, so a stray copy in a subfolder cannot shadow the real one.
# ---------------------------------------------------------------------
cd_locate_bundle <- function(root, max_depth = 6L) {
  spec <- cd_bundle_spec()
  if (length(root) == 1L && dir.exists(root)) {
    files <- list.files(root, recursive = TRUE, full.names = TRUE,
                        all.files = FALSE, no.. = TRUE)
    # Depth by prefix arithmetic rather than a regex: list.files() always
    # returns root-prefixed paths, and a root containing regex characters
    # would otherwise have to be escaped.
    rel   <- substring(files, nchar(root) + 2L)
    depth <- lengths(strsplit(rel, "/", fixed = TRUE))
    files <- files[depth <= max_depth]
  } else {
    files <- root[file.exists(root)]                       # explicit file list
  }
  files <- files[!dir.exists(files)]

  found <- setNames(vector("list", nrow(spec)), spec$key)
  for (i in seq_len(nrow(spec))) {
    hit <- files[grepl(spec$rx[i], basename(files), ignore.case = TRUE)]
    if (!length(hit)) next
    # shallowest, then largest -- a truncated stub loses to the real file
    ord <- order(lengths(strsplit(hit, "/")), -file.size(hit))
    found[[i]] <- hit[ord][1]
  }
  found[!vapply(found, is.null, logical(1))]
}

# ---------------------------------------------------------------------
# 3. ZIP ingest.
#
# Extracted to a per-session temp folder, never next to the upload, so
# two users cannot collide and nothing survives the session.
# ---------------------------------------------------------------------
cd_unzip_bundle <- function(zip_path, dest = NULL, progress = NULL) {
  if (!file.exists(zip_path)) stop("the uploaded ZIP is not readable")
  if (is.null(dest))
    dest <- file.path(tempdir(), paste0("cd_zip_", as.integer(runif(1, 1e6, 9e6))))
  dir.create(dest, showWarnings = FALSE, recursive = TRUE)

  cd_note(progress, "reading the archive index")
  members <- tryCatch(utils::unzip(zip_path, list = TRUE),
                      error = function(e)
                        stop("that file is not a readable ZIP archive (",
                             conditionMessage(e), ")"))
  if (!nrow(members)) stop("the ZIP archive is empty")

  # Only pull out members we can use. A Cells2Stats folder also holds
  # per-tile images and intermediate files that can run to many GB.
  spec <- cd_bundle_spec()
  keep <- members$Name[Reduce(`|`, lapply(spec$rx, function(rx)
    grepl(rx, basename(members$Name), ignore.case = TRUE)))]
  if (!length(keep))
    stop("the ZIP holds no Cells2Stats files.\n",
         "Expected at least RawCellStats.parquet (or .csv) somewhere inside.\n",
         "Found instead: ",
         paste(utils::head(basename(members$Name), 6), collapse = ", "),
         if (nrow(members) > 6) paste0(" and ", nrow(members) - 6, " more"))

  # The images an images.json names come too -- and only those: a zip of
  # a whole instrument folder can hold many GB of raw tiles nobody asked
  # the app to read.
  ij <- members$Name[grepl("^images\\.json$", basename(members$Name), ignore.case = TRUE)]
  if (length(ij)) {
    root <- dirname(ij[1])
    pre <- if (root %in% c(".", "")) "" else paste0(root, "/")
    keep <- unique(c(keep, members$Name[startsWith(members$Name, pre) &
                                          grepl("\\.(jpe?g|png)$", members$Name, ignore.case = TRUE)]))
  }
  cd_note(progress, sprintf("extracting %d file(s)", length(keep)))
  utils::unzip(zip_path, files = keep, exdir = dest, junkpaths = FALSE)
  cd_locate_bundle(dest)
}

# ---------------------------------------------------------------------
# 3b. Staging individually-picked files.
#
# A browser upload arrives under a generated name -- Shiny writes the
# bytes to <tmp>/0.parquet, <tmp>/1.json and keeps the real name in a
# separate column. Every member of this format is identified BY its
# name, so the files have to be given their names back before
# cd_locate_bundle() can recognise any of them.
#
# Linked rather than copied: a RawCellStats.parquet is routinely over a
# gigabyte, and the upload is already on this filesystem.
# ---------------------------------------------------------------------
cd_stage_upload_files <- function(names, paths, dest = NULL) {
  stopifnot(length(names) == length(paths))
  if (is.null(dest))
    dest <- file.path(tempdir(), paste0("cd_up_", as.integer(runif(1, 1e6, 9e6))))
  dir.create(dest, showWarnings = FALSE, recursive = TRUE)
  out <- character(0)
  for (i in seq_along(paths)) {
    if (!file.exists(paths[i])) next
    tgt <- file.path(dest, basename(names[i]))
    if (file.exists(tgt) || .Platform$OS.type == "unix" &&
        nzchar(Sys.readlink(tgt))) unlink(tgt)
    ok <- suppressWarnings(tryCatch(
      file.symlink(normalizePath(paths[i]), tgt), error = function(e) FALSE))
    if (!isTRUE(ok))
      ok <- suppressWarnings(tryCatch(file.link(paths[i], tgt),
                                      error = function(e) FALSE))
    if (!isTRUE(ok)) ok <- file.copy(paths[i], tgt, overwrite = TRUE)
    if (isTRUE(ok)) out <- c(out, tgt)
  }
  if (!length(out)) stop("none of the selected files could be read")
  out
}

# ---------------------------------------------------------------------
# 4. Validation report.
#
# Rendered in the Data input tab and downloadable, so a user whose
# upload is rejected can see exactly which member is missing rather than
# reading a stack trace.
# ---------------------------------------------------------------------
cd_validate_bundle <- function(found, source_label = "upload") {
  # Accept a folder or a list of file paths as well as an already-located
  # bundle, so a caller cannot confuse the two forms.
  if (is.character(found)) found <- cd_locate_bundle(found)
  spec <- cd_bundle_spec()
  rows <- lapply(seq_len(nrow(spec)), function(i) {
    k <- spec$key[i]; p <- found[[k]]
    ok <- !is.null(p) && file.exists(p)
    data.frame(
      File    = spec$label[i],
      Pattern = sub("^\\^", "", sub("\\$$", "", spec$rx[i])),
      Role    = spec$role[i],
      Status  = if (ok) "found" else if (spec$role[i] == "required")
                  "MISSING" else "not supplied",
      Detail  = if (ok) paste0(basename(p), "  (",
                              cd_fmt_bytes(file.size(p)), ")")
                else if (spec$role[i] == "required")
                  "cannot analyse without this file"
                else spec$gives[i],
      stringsAsFactors = FALSE)
  })
  rep <- do.call(rbind, rows)
  attr(rep, "ok")     <- !any(rep$Status == "MISSING")
  attr(rep, "source") <- source_label
  rep
}

# cd_fmt_bytes() is in R/00_utils.R.

# ---------------------------------------------------------------------
# 5. Readers.
#
# Parquet is read with arrow when it is available, which also lets us
# read the schema without loading data and select columns on the way in
# -- the difference between 300 MB and 8 GB of RAM on a full run.
# ---------------------------------------------------------------------
cd_cellstats_schema <- function(path) {
  if (grepl("\\.parquet$", path, ignore.case = TRUE)) {
    if (!requireNamespace("arrow", quietly = TRUE))
      stop("reading .parquet needs the 'arrow' package; ",
           "install arrow, or export RawCellStats as .csv")
    sch <- arrow::open_dataset(path)$schema
    return(data.frame(column = names(sch),
                      type = vapply(sch$fields, function(f) f$type$ToString(),
                                    character(1)),
                      stringsAsFactors = FALSE))
  }
  hdr <- data.table::fread(path, nrows = 5L, showProgress = FALSE)
  data.frame(column = names(hdr),
             type = vapply(hdr, function(x) class(x)[1], character(1)),
             stringsAsFactors = FALSE)
}

cd_cellstats_nrow <- function(path) {
  if (grepl("\\.parquet$", path, ignore.case = TRUE) &&
      requireNamespace("arrow", quietly = TRUE))
    return(as.numeric(arrow::open_dataset(path)$num_rows))
  NA_real_
}

# Read the per-cell table. `cols` selects columns (parquet only, where it
# is free); `max_rows` takes a stratified-by-well head for a fast preview.
cd_read_cellstats <- function(path, cols = NULL, max_rows = NULL,
                              progress = NULL) {
  if (!file.exists(path)) stop("per-cell statistics file not found: ", path)
  is_pq <- grepl("\\.parquet$", path, ignore.case = TRUE)
  cd_note(progress, sprintf("reading %s (%s)", basename(path),
                            cd_fmt_bytes(file.size(path))))

  if (is_pq) {
    if (!requireNamespace("arrow", quietly = TRUE))
      stop("reading .parquet needs the 'arrow' package")
    # Read into an Arrow table rather than a data.frame first. Selecting
    # rows there costs about half the peak memory of materialising 400k
    # x 695 in R and then discarding most of it.
    avail <- names(arrow::open_dataset(path)$schema)
    sel   <- if (!is.null(cols)) intersect(unique(cols), avail) else avail
    tb <- arrow::read_parquet(path, col_select = dplyr::all_of(sel),
                              as_data_frame = FALSE)
    if (!is.null(max_rows) && tb$num_rows > max_rows) {
      cd_note(progress, sprintf("subsampling to %s cells", cd_n(max_rows)))
      grp <- if ("Well" %in% names(tb)) as.vector(tb$Well) else
             rep("all", tb$num_rows)
      tb <- tb[cd_subsample(grp, max_rows), ]
    }
    dt <- data.table::as.data.table(as.data.frame(tb))
    rm(tb)
  } else {
    dt <- data.table::fread(path, showProgress = FALSE,
                            select = if (!is.null(cols)) cols else NULL)
    if (!is.null(max_rows) && nrow(dt) > max_rows) {
      cd_note(progress, sprintf("subsampling to %s cells", cd_n(max_rows)))
      grp <- if ("Well" %in% names(dt)) dt$Well else rep("all", nrow(dt))
      dt <- dt[cd_subsample(grp, max_rows)]
    }
  }
  cd_fix_sentinels(dt)
}

# Cells2Stats writes an uncalled guide as the four-character string "NA"
# rather than a null, so in the built-in example 4,545 of 31,672 cells
# carry a gene literally named NA. Left alone that becomes an eighth "gene" in
# every grouping, table and contrast in the app. Converting the vendor's
# sentinels to real missing values once, here, is the only place this has
# to be remembered; cd_guide_label() puts a readable word back for
# display.
CD_NA_STRINGS <- c("NA", "N/A", "NaN", "None", "null", "", "-", "unknown")

cd_fix_sentinels <- function(dt, cols = NULL) {
  if (is.null(cols)) {
    chr  <- names(dt)[vapply(dt, is.character, logical(1))]
    # Only the assignment/metadata columns -- a target or morphology
    # column is numeric, and a legitimate text field elsewhere (a well
    # label, say) should keep whatever the vendor put there.
    cols <- grep("^(Gene|Guide|Target|Barcode|Sequence|CellType|Assign)",
                 chr, value = TRUE)
  }
  for (cn in cols) {
    v <- dt[[cn]]
    if (!is.character(v)) next
    bad <- trimws(v) %in% CD_NA_STRINGS
    if (any(bad)) dt[bad, (cn) := NA_character_]
  }
  dt
}

# The column holding the per-cell guide/gene call, or NULL if the run
# carries no assignment. Modules ask for this by name rather than
# grepping for it themselves.
cd_guide_col <- function(x, what = c("gene", "guide")) {
  what <- match.arg(what)
  nms  <- if (is.character(x)) x else if (!is.null(x$dt)) names(x$dt) else
          if (is.data.frame(x)) names(x) else character(0)
  rx <- if (what == "gene") "^Gene\\." else "^(Guide|TargetSite)\\."
  hit <- grep(rx, nms, value = TRUE)
  if (length(hit)) hit[1] else NULL
}

# Display label for a guide/gene vector: unassigned cells are a real and
# interesting category, so they are shown rather than dropped.
cd_guide_label <- function(v, unassigned = "Unassigned") {
  v <- as.character(v)
  v[is.na(v) | !nzchar(v)] <- unassigned
  v
}

# RunManifest.json -> per-well design. The JSON form is what a run
# produces; the CSV form is what people hand-edit, so both are read.
cd_read_manifest <- function(path) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  if (grepl("\\.json$", path, ignore.case = TRUE)) {
    j <- jsonlite::fromJSON(path, simplifyVector = FALSE)
    wl <- j$Wells %||% list()
    if (!length(wl)) return(NULL)
    d <- do.call(rbind, lapply(wl, function(w) data.frame(
      Well      = w$WellLocation %||% NA_character_,
      WellLabel = w$WellLabel    %||% NA_character_,
      CellType  = paste(unlist(w$CellType  %||% NA), collapse = "/"),
      TargetSite = paste(unlist(w$TargetSiteNames %||% NA), collapse = "/"),
      CellDiameter = as.numeric(w$CellDiameter %||% NA),
      stringsAsFactors = FALSE)))
    attr(d, "run_values") <- j$RunValues %||% list()
    return(d)
  }
  d <- as.data.frame(data.table::fread(path, showProgress = FALSE))
  names(d)[match(c("WellLocation"), names(d), nomatch = 0)] <- "Well"
  d
}

cd_read_runstats <- function(path) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  tryCatch(jsonlite::fromJSON(path, simplifyVector = FALSE),
           error = function(e) { cd_warn("RunStats.json unreadable: ",
                                         conditionMessage(e)); NULL })
}

# TargetCellAssignmentManifest.csv is a sectioned CSV: a settings block,
# then "[TARGET INFORMATION]" with its own header row. Read as text and
# split on the section markers rather than trusting read.csv with it.
cd_read_assignment_manifest <- function(path) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  ln  <- readLines(path, warn = FALSE)
  hdr <- grep("^TargetSiteName,TargetName,Gene", ln)
  if (!length(hdr)) return(NULL)
  start <- hdr[1]
  stop_ <- c(grep("^\\[", ln)[grep("^\\[", ln) > start], length(ln) + 1L)[1]
  body  <- ln[(start):(stop_ - 1L)]
  body  <- body[nzchar(gsub(",", "", body))]
  d <- utils::read.csv(text = paste(body, collapse = "\n"),
                       stringsAsFactors = FALSE, check.names = TRUE)
  d <- d[, intersect(c("TargetSiteName", "TargetName", "Gene", "Sequence"),
                     names(d)), drop = FALSE]
  d$Guides <- NA_integer_
  if ("Gene" %in% names(d)) {
    n <- table(d$Gene); d$Guides <- as.integer(n[d$Gene])
  }
  d
}

#' The panel's control probes: targets Panel.json gives a ControlType
#' (Element: "Negative Control n" for NSB_n, "Positive Control 1" for
#' GAPDH_1). Character(0) without a panel.
cd_panel_controls <- function(panel_path) {
  if (is.null(panel_path) || is.na(panel_path) || !file.exists(panel_path)) return(character(0))
  j <- tryCatch(jsonlite::fromJSON(panel_path, simplifyVector = TRUE), error = function(e) NULL)
  bt <- j$BarcodingTargets
  if (!is.data.frame(bt) || !all(c("Target", "ControlType") %in% names(bt))) return(character(0))
  ct <- as.character(bt$ControlType)
  sort(unique(as.character(bt$Target[!is.na(ct) & nzchar(ct)])))
}

#' Each barcoding target's TargetType from Panel.json ("Transcript" or
#' "Protein"), named "<Target>.<Batch>" as the cell table's columns are.
cd_panel_types <- function(panel_path) {
  if (is.null(panel_path) || is.na(panel_path) || !file.exists(panel_path)) return(character(0))
  j <- tryCatch(jsonlite::fromJSON(panel_path, simplifyVector = TRUE), error = function(e) NULL)
  bt <- j$BarcodingTargets
  if (!is.data.frame(bt) || !all(c("Target", "TargetType", "BatchName") %in% names(bt))) return(character(0))
  stats::setNames(as.character(bt$TargetType), paste0(bt$Target, ".", bt$BatchName))
}

# The antibody / RNA panel. RunStats.json carries it under
# DemuxStats$Batches[[i]]$Targets with barcode sequences and mismatch
# rates, which is richer than Panel.json, so prefer it.
cd_read_panel <- function(runstats = NULL, panel_path = NULL) {
  out <- NULL
  if (!is.null(runstats)) {
    bl <- runstats$DemuxStats$Batches %||% list()
    rows <- lapply(bl, function(b) {
      tg <- b$Targets %||% list()
      if (!length(tg)) return(NULL)
      do.call(rbind, lapply(tg, function(t) data.frame(
        Batch        = b$BatchName %||% NA_character_,
        Target       = t$TargetName %||% NA_character_,
        Sequence     = t$ExpectedSequence %||% NA_character_,
        Polonies     = as.numeric(t$NumPolonies %||% NA),
        PctMismatch  = as.numeric(t$PercentMismatch %||% NA),
        stringsAsFactors = FALSE)))
    })
    out <- do.call(rbind, rows)
  }
  if (is.null(out) && !is.null(panel_path) && file.exists(panel_path)) {
    j <- tryCatch(jsonlite::fromJSON(panel_path, simplifyVector = TRUE),
                  error = function(e) NULL)
    if (!is.null(j)) {
      d <- if (is.data.frame(j)) j else
           if (!is.null(j$Targets)) as.data.frame(j$Targets) else NULL
      if (!is.null(d)) {
        nm <- names(d)
        out <- data.frame(
          Batch  = if ("Batch" %in% nm) d$Batch else NA_character_,
          Target = d[[intersect(c("TargetName", "Target", "Name"), nm)[1]]],
          Sequence = if ("ExpectedSequence" %in% nm) d$ExpectedSequence else NA,
          Polonies = NA_real_, PctMismatch = NA_real_,
          stringsAsFactors = FALSE)
      }
    }
  }
  if (is.null(out)) return(NULL)
  # Classify the column-style name (AKT1.B05), not the bare target: the
  # modality of a ".B" batch is decided by what else the batch holds, so
  # dropping the batch token would report an antibody panel as RNA.
  nm <- ifelse(is.na(out$Batch), out$Target,
               paste0(out$Target, ".", out$Batch))
  out$Class <- unname(cd_target_class(nm))
  out[order(out$Batch, out$Target), , drop = FALSE]
}

# ---------------------------------------------------------------------
# 6. Target semantics, ported from the official cytoprofiling package.
#
# cd_classify_cols() (R/00_utils.R) is the single source of truth for
# what a column is; these are the vendor's two selection rules
# expressed against it, so there is no second copy of the naming logic:
#
#   get_all_targets()                  every measured probe column
#   get_default_normalization_targets() drops the "_Nuclear" duplicates
#      (compartment == "nucleus", which double-count a cell) and
#      "Unassigned" (class == "ambient", not a target at all)
#
# Each accepts either a column-name vector or a classification table.
# ---------------------------------------------------------------------
# .as_cls() lives in R/00_utils.R, beside cd_classify_cols().
CD_PROBE_CLASSES <- c("rna", "protein", "phospho")

cd_all_targets <- function(x, batch = NULL) {
  cls  <- .as_cls(x)
  keep <- cls$class %in% c(CD_PROBE_CLASSES, "ambient") & cls$compartment != "cytoplasm"
  if (!is.null(batch)) keep <- keep & !is.na(cls$batch) & cls$batch %in% batch
  cls$col[keep]
}

cd_default_norm_targets <- function(x, batch = NULL) {
  cls  <- .as_cls(x)
  keep <- cls$class %in% CD_PROBE_CLASSES & cls$compartment == "cell"
  if (!is.null(batch)) keep <- keep & !is.na(cls$batch) & cls$batch %in% batch
  cls$col[keep]
}

# The biological name a reference set would use: batch suffix and the
# target-site token removed (Gene.A549.B01 -> Gene, AKT1.B05 -> AKT1).
cd_target_name <- function(x) {
  cls <- .as_cls(x)
  setNames(cls$feature, cls$col)
}

# RNA / protein / phospho / cell-paint / control / ambient for display.
# Controls are guide-library names (NT, OR1I1 and friends), which live in
# the assignment columns rather than the panel, so they are matched by
# the control pattern rather than by class.
cd_target_class <- function(x) {
  cls <- .as_cls(x)
  out <- cls$class
  ctrl <- grepl(C2S_CONTROL_RX, cls$feature, perl = TRUE)
  out[ctrl] <- "control"
  nuc <- cls$compartment == "nucleus" & out %in% CD_PROBE_CLASSES
  out[nuc] <- paste(out[nuc], "(nuclear)")
  setNames(out, cls$col)
}

# ---------------------------------------------------------------------
# 7. Well design.
#
# WellLabel carries the experimental condition. The public run labels
# its time course IL_0hr, IL_0.5r, IL_1hr, IL_8hr, IL_24hr, IL_48hr --
# note "IL_0.5r", a typo for 0.5 h in the vendor manifest, which is
# exactly why the time parser is lenient rather than a lookup table.
# Replicate is a well's number among the wells that share its label, in
# plate order -- the rule the design table uses (R/01b_design.R). On the
# A549 run (rows = time points, columns = replicates) that is the column;
# on the HeLa run (column 1 untreated, column 2 LPP, rows A-F replicates)
# it is the row: numbering by column had made every untreated well
# replicate 1 and every treated well replicate 2.
# ---------------------------------------------------------------------
cd_parse_design <- function(wells) {
  lab <- wells$WellLabel %||% rep(NA_character_, nrow(wells))
  num <- suppressWarnings(as.numeric(
    sub("^[^0-9]*([0-9]+(?:\\.[0-9]+)?).*$", "\\1", lab)))
  unit <- ifelse(grepl("min", lab, ignore.case = TRUE), 1 / 60, 1)
  wells$TimeH   <- num * unit
  wells$Stim    <- sub("[_-]?[0-9].*$", "", lab)
  wells$Row     <- sub("([A-Za-z]+).*", "\\1", wells$Well)
  wells$Column  <- suppressWarnings(as.integer(sub("[A-Za-z]+", "", wells$Well)))
  key <- ifelse(is.na(lab) | !nzchar(lab), wells$Well, lab)
  po  <- order(wells$Row, wells$Column, na.last = TRUE)
  wells$Replicate <- NA_integer_
  wells$Replicate[po] <- as.integer(stats::ave(seq_along(po), key[po], FUN = seq_along))
  wells$Group   <- lab
  ord <- order(wells$TimeH, wells$Replicate, na.last = TRUE)
  wells <- wells[ord, , drop = FALSE]
  wells$Group <- factor(wells$Group, levels = unique(wells$Group))
  rownames(wells) <- NULL
  wells
}

# ---------------------------------------------------------------------
# 8. The run object.
#
# One list, built once, passed everywhere. Modules read it and never
# re-parse a file. `dt` is a data.table so downstream code can use
# by-reference grouping on 400k rows without copying.
# ---------------------------------------------------------------------
cd_run_skeleton <- function() {
  list(dt = NULL, cls = NULL, wells = NULL, panel = NULL, guides = NULL,
       runstats = NULL, manifest = NULL, batches = character(0),
       n_cells = 0L, n_cols = 0L, source = NA_character_,
       files = list(), loaded_at = Sys.time(), subsampled = FALSE,
       filters = NULL, keep = NULL, derived = list())
}

cd_load_run <- function(found, max_cells = NULL, source_label = "upload",
                        progress = NULL) {
  # A folder or file list is accepted as well as an already-located
  # bundle: the example path, the upload path and the command line all
  # have one of these in hand, and locating twice is cheap.
  if (is.character(found)) found <- cd_locate_bundle(found)
  stopifnot(is.list(found))
  if (is.null(found$cellstats))
    stop("no RawCellStats file among the supplied files")

  run <- cd_run_skeleton()
  run$source <- source_label
  run$files  <- found

  cd_note(progress, "reading run metadata")
  run$manifest <- cd_read_manifest(found$manifest)
  run$runstats <- cd_read_runstats(found$runstats)
  run$guides   <- cd_read_assignment_manifest(found$assignment)
  run$panel    <- cd_read_panel(run$runstats, found$panel)

  n_total <- cd_cellstats_nrow(found$cellstats)
  if (!is.na(n_total) && !is.null(max_cells) && n_total > max_cells)
    cd_note(progress, sprintf("run holds %s cells; loading a stratified %s",
                              cd_n(n_total), cd_n(max_cells)))

  run$dt <- cd_read_cellstats(found$cellstats, max_rows = max_cells,
                              progress = progress)
  run$n_cells <- nrow(run$dt); run$n_cols <- ncol(run$dt)
  run$subsampled <- !is.na(n_total) && run$n_cells < n_total

  cd_note(progress, "classifying columns")
  run$probe_controls <- cd_panel_controls(found$panel)
  run$cls     <- cd_classify_cols(names(run$dt), controls = run$probe_controls,
                                  types = cd_panel_types(found$panel))
  # Whole cell minus nucleus, per cell, for every target measured in both
  # (R/01e_cytoplasm.R). run$n_cols stays the input's own column count.
  cd_note(progress, "deriving the cytoplasm compartment (whole cell minus nucleus)")
  run <- cd_add_cytoplasm(run)
  run$batches <- sort(unique(na.omit(
    sub(".*\\.((?:B|CP)[0-9]{2})$", "\\1",
        grep("\\.(B|CP)[0-9]{2}$", names(run$dt), value = TRUE)))))

  # Wells: the manifest is authoritative for labels, but the table is
  # authoritative for which wells actually produced cells.
  seen <- if ("Well" %in% names(run$dt))
    as.data.frame(run$dt[, .(Cells = .N), by = Well]) else
    data.frame(Well = character(0), Cells = integer(0))
  if (!is.null(run$manifest)) {
    w <- merge(run$manifest, seen, by = "Well", all = TRUE)
  } else {
    w <- seen
    w$WellLabel <- if ("WellLabel" %in% names(run$dt))
      as.character(run$dt[match(w$Well, run$dt$Well), WellLabel]) else w$Well
  }
  w$Cells[is.na(w$Cells)] <- 0L
  run$wells <- cd_parse_design(w)

  # Vendor per-well QC, with the -999 sentinel turned into NA.
  run$wellqc <- cd_wellqc_table(run$runstats)

  # Cell images, when the bundle carries them (images/images.json). An
  # index that cannot be used leaves the run loaded without images and
  # says why, rather than failing a load whose table is fine.
  if (!is.null(found$images)) {
    cd_note(progress, "indexing cell images")
    run <- cd_images_attach(run, found$images)
  }

  cd_note(progress, "ready")
  run
}

# Per-well QC from RunStats.json: confluency, nucleated %, cell count,
# assigned counts. Returns NULL when RunStats was not supplied.
cd_wellqc_table <- function(runstats) {
  if (is.null(runstats)) return(NULL)
  wl <- runstats$CytoStats$Wells %||% list()
  if (!length(wl)) return(NULL)
  d <- do.call(rbind, lapply(wl, function(w) data.frame(
    Well             = w$WellLocation %||% NA_character_,
    PctConfluency    = as.numeric(w$PercentConfluency %||% NA),
    PctNucleated     = as.numeric(w$PercentNucleatedCells %||% NA),
    CellCount        = as.numeric(w$CellCount %||% NA),
    MeanAssignedPerCell = as.numeric(w$MeanAssignedBarcodingCountPerCell %||% NA),
    AssignedPerMM2   = as.numeric(w$AssignedCountsPerMM2 %||% NA),
    MedianDiameterUm = as.numeric(w$MedianCellDiameter %||% NA),
    stringsAsFactors = FALSE)))
  num <- vapply(d, is.numeric, logical(1))
  d[num] <- lapply(d[num], function(x) { x[x <= CD_NA_SENTINEL] <- NA; x })
  d
}

# ---------------------------------------------------------------------
# 9. The filter cascade.
#
# Element's defaults, expressed as an ordered cascade so the UI can show
# how many cells each step removes rather than one final number. Every
# threshold is user-settable; these are the starting values.
# ---------------------------------------------------------------------
cd_filter_defaults <- function() {
  list(min_area = 100, max_area = NA, min_nuclear_area = 20,
       min_assigned = 10, min_assign_rate = 0, require_nucleus = TRUE,
       drop_edge_tiles = FALSE, min_confidence = 0)
}

# Returns the keep vector plus a per-step table for the UI.
cd_apply_filters <- function(run, thr = cd_filter_defaults()) {
  dt <- run$dt; n <- nrow(dt)
  keep <- rep(TRUE, n)
  steps <- list()
  add <- function(label, ok, note = "") {
    before <- sum(keep); keep <<- keep & ok
    steps[[length(steps) + 1L]] <<- data.frame(
      Step = label, Removed = before - sum(keep), Retained = sum(keep),
      Pct = 100 * sum(keep) / max(1L, n), Note = note,
      stringsAsFactors = FALSE)
  }
  area <- if ("AreaUm" %in% names(dt)) dt$AreaUm else
          if ("Area" %in% names(dt)) dt$Area else NULL
  if (!is.null(area) && is.finite(thr$min_area))
    add(sprintf("cell area >= %g", thr$min_area), area >= thr$min_area)
  if (!is.null(area) && is.finite(thr$max_area))
    add(sprintf("cell area <= %g", thr$max_area), area <= thr$max_area)

  nuc <- if ("NuclearAreaUm" %in% names(dt)) dt$NuclearAreaUm else
         if ("NuclearArea" %in% names(dt)) dt$NuclearArea else NULL
  if (!is.null(nuc) && isTRUE(thr$require_nucleus))
    add("has a nucleus", !is.na(nuc) & nuc > 0)
  if (!is.null(nuc) && is.finite(thr$min_nuclear_area))
    add(sprintf("nuclear area >= %g", thr$min_nuclear_area),
        nuc >= thr$min_nuclear_area)

  tg <- cd_default_norm_targets(run$cls %||% names(dt))
  if (length(tg) && is.finite(thr$min_assigned)) {
    tot <- rowSums(as.matrix(dt[, ..tg]), na.rm = TRUE)
    add(sprintf("assigned counts >= %g", thr$min_assigned),
        tot >= thr$min_assigned,
        sprintf("summed over %d panel targets", length(tg)))
  }
  conf <- grep("^Confidence\\.", names(dt), value = TRUE)
  if (length(conf) && is.finite(thr$min_confidence) && thr$min_confidence > 0)
    add(sprintf("guide confidence >= %g", thr$min_confidence),
        dt[[conf[1]]] >= thr$min_confidence)

  tab <- if (length(steps)) do.call(rbind, steps) else
    data.frame(Step = "no filters applicable", Removed = 0L, Retained = n,
               Pct = 100, Note = "", stringsAsFactors = FALSE)
  list(keep = keep, table = tab, n_in = n, n_out = sum(keep), thresholds = thr)
}

# ---------------------------------------------------------------------
# 10. A one-line-per-fact summary, used on the Data input page and in
# the export log.
# ---------------------------------------------------------------------
# The cells a downstream module should analyse: the loaded table with
# the QC tab's filter applied, or the whole table when QC has not run.
# One accessor, so no module has to remember whether $keep exists.
cd_cells <- function(cd, filtered = TRUE) {
  if (is.null(cd) || is.null(cd$dt)) return(NULL)
  if (!isTRUE(filtered) || is.null(cd$keep)) return(cd$dt)
  cd$dt[cd$keep]
}

cd_n_cells <- function(cd, filtered = TRUE) {
  if (is.null(cd) || is.null(cd$dt)) return(0L)
  if (!isTRUE(filtered) || is.null(cd$keep)) return(nrow(cd$dt))
  sum(cd$keep)
}

# Named apart from the report's cd_run_summary() (R/09_report.R): the two
# shared a name, the report's was sourced later, and this one -- source,
# subsample flag, batches, phospho pairs, guide library -- never ran.
cd_load_summary <- function(run) {
  if (is.null(run) || is.null(run$dt)) return(NULL)
  cls <- run$cls
  data.frame(
    Item = c("Source", "Cells loaded", "Columns", "Wells", "Batches",
             "Panel targets", "Phospho pairs", "Morphology features",
             "Guide library", "Well labels", "Loaded"),
    Value = c(
      run$source,
      paste0(cd_n(run$n_cells), if (run$subsampled) " (subsampled)" else ""),
      cd_n(run$n_cols),
      paste0(sum(run$wells$Cells > 0), " with cells",
             if (any(run$wells$Cells == 0))
               paste0(", ", sum(run$wells$Cells == 0), " empty") else ""),
      paste(run$batches, collapse = ", "),
      cd_n(length(cd_default_norm_targets(run$cls))),
      cd_pair_phrase(run$cls),
      cd_n(sum(cls$class %in% c("morph", "cellpaint") & cls$compartment != "cytoplasm")),
      if (is.null(run$guides)) "not supplied" else
        paste0(length(unique(run$guides$Gene)), " genes, ",
               nrow(run$guides), " guides"),
      if (cd_has_design(run))
        sprintf("design table %s: %d condition(s)", run$design$source,
                nlevels(run$wells$Group))
      else "run manifest",
      format(run$loaded_at, "%Y-%m-%d %H:%M")),
    stringsAsFactors = FALSE)
}

# Phospho pairing in one phrase. Counted per protein rather than per
# column, because each protein appears twice (whole-cell and nuclear) and
# "38 pairs" would overstate a 25-plex panel.
cd_pair_phrase <- function(cls) {
  pp <- cd_phospho_pairs(cls)
  if (!nrow(pp)) return("none in this panel")
  per <- unique(pp[, c("protein", "match")])
  n <- table(factor(per$match, levels = c("exact", "partial", "none")))
  paste(c(if (n[["exact"]])   paste0(n[["exact"]], " matched")
          else "none matched",
          if (n[["partial"]]) paste0(n[["partial"]], " partial"),
          if (n[["none"]])    paste0(n[["none"]], " phospho-only")),
        collapse = ", ")
}

# Progress notes go to a Shiny progress handle when there is one, and to
# the console otherwise, so the same loader works in a script.
cd_note <- function(progress, msg) {
  # A progress note goes to the progress bar and, live, to the Run status
  # console. The console call comes second: when the page's progress
  # function also logs the note (most do), the console keeps that line
  # and drops this repeat (cd_console_emit's de-duplication).
  if (!is.null(progress) && is.function(progress)) {
    progress(msg); cd_console_emit(msg, "PROGRESS")
  } else if (!is.null(progress) && inherits(progress, "Progress")) {
    progress$set(detail = msg); cd_console_emit(msg, "PROGRESS")
  } else cd_msg("  ", msg)
  invisible(NULL)
}
