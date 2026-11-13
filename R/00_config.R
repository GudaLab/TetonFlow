# =====================================================================
# TetonFlow :: R/00_config.R
#
# Identity, tunables, palettes and the tab registry. Sourced first (the
# file name sorts ahead of every module), so everything here is visible
# to global.R, ui.R, server.R and all modules.
#
# Nothing in this file may call library() or touch the network: it is
# read before the dependency check runs.
# =====================================================================

# ---------------------------------------------------------------------
# Identity
# ---------------------------------------------------------------------
APP_NAME    <- "TetonFlow"
APP_VERSION <- "1.0.0"
APP_DATE    <- "2026-09-10"
APP_TAGLINE <- paste(
  "Interactive analysis of spatial single-cell cytoprofiling runs --",
  "RNA, protein, phospho-signalling and cell-painting morphology,",
  "in situ, on one flowcell."
)
# The developers, as the lab's other apps (VisiumFlow, GeomxFlow) credit them.
APP_AUTHORS     <- "Sankarasubramanian Jagadesan and Babu Guda"
APP_AFFILIATION <- "University of Nebraska Medical Center"
APP_LAB_NAME    <- "Gudalab-Rtools"
APP_LAB_URL     <- "https://www.gudalab-rtools.net"
APP_URL     <- ""            # set when published
APP_CITATION <- paste0(
  APP_AUTHORS, " (", substr(APP_DATE, 1, 4), "). ",
  APP_NAME, " v", APP_VERSION, "."
)


# The platform this app is built around. Used in help text and in the
# upload validator's error messages.
PLATFORM_NAME  <- "Element Biosciences AVITI24 / Teton"
PLATFORM_TOOL  <- "Cells2Stats"

# ---------------------------------------------------------------------
# Runtime tunables. Every one is overridable by environment variable so a
# server deployment can be configured without editing code -- put them in
# .Renviron (see .Renviron.example) or export them before launching.
# ---------------------------------------------------------------------
.env_num <- function(var, default) {
  v <- suppressWarnings(as.numeric(Sys.getenv(var, "")))
  if (length(v) != 1L || is.na(v)) default else v
}
.env_int <- function(var, default) as.integer(.env_num(var, default))
.env_chr <- function(var, default) {
  v <- Sys.getenv(var, "")
  if (nzchar(v)) v else default
}
.env_lgl <- function(var, default) {
  v <- tolower(trimws(Sys.getenv(var, "")))
  if (!nzchar(v)) return(default)
  v %in% c("1", "true", "yes", "on", "t", "y")
}

# ---------------------------------------------------------------------
# config.yml
#
# Settings resolve in this order, highest first:
#
#   1. environment variable   (TETONDAVIS_*)
#   2. config.yml next to this app
#   3. the built-in default written at each constant below
#
# It is implemented by copying config.yml values into the environment
# variables the constants already read, but only where the variable is
# UNSET -- so an explicitly exported variable always wins, and the whole
# mechanism collapses to nothing when the file is absent. That keeps one
# resolution path instead of two, which is what stops a setting from
# appearing to apply while something else silently overrides it.
#
# yaml is optional: without it, the file is skipped with a warning
# rather than blocking startup.
# ---------------------------------------------------------------------
.CFG_MAP <- c(
  idle_minutes        = "TETONDAVIS_IDLE_MIN",
  idle_check_seconds  = "TETONDAVIS_IDLE_CHECK_SEC",
  idle_grace_seconds  = "TETONDAVIS_IDLE_GRACE_SEC",
  idle_enabled        = "TETONDAVIS_IDLE_ENABLED",
  idle_stop_process   = "TETONDAVIS_IDLE_STOP_PROCESS",
  visitor_file        = "TETONDAVIS_VISITS",
  max_upload_mb       = "TETONDAVIS_MAX_UPLOAD_MB",
  plot_max_cells      = "TETONDAVIS_PLOT_MAX_CELLS",
  cluster_max_cells   = "TETONDAVIS_CLUSTER_MAX_CELLS",
  threads             = "TETONDAVIS_THREADS",
  workers             = "TETONDAVIS_WORKERS",
  fdr_alpha           = "TETONDAVIS_FDR",
  lfc_floor           = "TETONDAVIS_LFC_FLOOR",
  min_cells_per_well  = "TETONDAVIS_MIN_CELLS_WELL",
  export_dpi          = "TETONDAVIS_DPI",
  base_font_size      = "TETONDAVIS_BASE_SIZE",
  font_family         = "TETONDAVIS_FONT",
  skip_depcheck       = "TETONDAVIS_SKIP_DEPCHECK",
  tech_z              = "TETONDAVIS_TECH_Z",
  tech_well_fraction  = "TETONDAVIS_TECH_WELL_FRAC",
  morph_max_cells     = "TETONDAVIS_MO_MAX_CELLS",
  morph_sep_max       = "TETONDAVIS_MO_SEP_MAX",
  morph_nperm         = "TETONDAVIS_MO_NPERM",
  annot_margin_frac   = "TETONDAVIS_AN_MARGIN_FRAC",
  annot_min_cells     = "TETONDAVIS_AN_MIN_CELLS",
  example_url         = "TETONDAVIS_EXAMPLE_URL",
  example_auto_download = "TETONDAVIS_EXAMPLE_AUTO",
  example_dir         = "TETONDAVIS_EXAMPLE_DIR",
  example_default     = "TETONDAVIS_EXAMPLE"
)

# NOTE: this runs before R/00_utils.R is sourced, so it must not use any
# helper defined there (%||% among them).
.cfg_apply <- function(path = NULL) {
  if (is.null(path))
    path <- file.path(
      if (exists("APP_DIR", inherits = TRUE)) get("APP_DIR", inherits = TRUE) else ".",
      "config.yml")
  if (!file.exists(path)) return(invisible(character(0)))

  # config.yml is read before the dependency check installs anything, so
  # the yaml package may legitimately not be there yet on a fresh
  # machine. For the flat `key: value` layout this file actually uses, a
  # dozen lines of base R read it correctly; yaml is used whenever it IS
  # available, so a user who writes richer YAML still gets a real parser.
  .flat_yaml <- function(f) {
    ln <- readLines(f, warn = FALSE)
    ln <- sub("(^|\\s)#.*$", "", ln)                  # strip comments
    ln <- ln[grepl(":", ln)]
    kv <- regmatches(ln, regexec("^\\s*([A-Za-z0-9_.]+)\\s*:\\s*(.*?)\\s*$", ln))
    kv <- kv[lengths(kv) == 3L]
    if (!length(kv)) return(NULL)
    keys <- vapply(kv, `[[`, character(1), 2L)
    vals <- vapply(kv, `[[`, character(1), 3L)
    keep <- nzchar(vals)                              # drop section headers
    out <- as.list(gsub('^["\']|["\']$', "", vals[keep]))
    names(out) <- keys[keep]
    out
  }

  y <- if (requireNamespace("yaml", quietly = TRUE)) {
    tryCatch(yaml::read_yaml(path), error = function(e) {
      warning("config.yml could not be parsed (", conditionMessage(e),
              "); ignoring it.", call. = FALSE); NULL
    })
  } else {
    tryCatch(list(default = .flat_yaml(path)), error = function(e) NULL)
  }
  if (is.null(y)) return(invisible(character(0)))
  # config.yml uses the config-package layout, so honour R_CONFIG_ACTIVE
  # and fall back to `default`.
  active <- Sys.getenv("R_CONFIG_ACTIVE", "default")
  cfg <- y[[active]]
  if (is.null(cfg)) cfg <- y[["default"]]
  if (is.null(cfg)) cfg <- y
  applied <- character(0)
  for (k in intersect(names(cfg), names(.CFG_MAP))) {
    var <- .CFG_MAP[[k]]
    if (nzchar(Sys.getenv(var, ""))) next           # environment wins
    v <- cfg[[k]]
    if (is.null(v) || length(v) != 1L) next
    if (is.logical(v)) v <- if (isTRUE(v)) "1" else "0"
    v <- as.character(v)
    if (!nzchar(v)) next                            # "" means "use default"
    do.call(Sys.setenv, setNames(list(v), var))
    applied <- c(applied, k)
  }
  invisible(applied)
}
CFG_APPLIED <- .cfg_apply()

# --- idle shutdown --------------------------------------------------
# The brief: close the application, with a message, after 24 h idle (the
# same limit as the other SpatioProfiler apps).
# IDLE_LIMIT_MIN is measured from the last user interaction in ANY open
# session; the grace period is how long the farewell notice stays on
# screen before the process exits.
IDLE_LIMIT_MIN   <- .env_int("TETONDAVIS_IDLE_MIN", 24L * 60L)   # 1440 min
IDLE_CHECK_SEC   <- .env_int("TETONDAVIS_IDLE_CHECK_SEC", 60L)
IDLE_GRACE_SEC   <- .env_int("TETONDAVIS_IDLE_GRACE_SEC", 20L)
IDLE_ENABLED     <- .env_lgl("TETONDAVIS_IDLE_ENABLED", TRUE)
# Hosted deployments (Shiny Server / Posit Connect) usually want the
# warning + session close but NOT process exit, because the server
# supervises the process lifetime itself.
IDLE_STOP_PROCESS <- .env_lgl("TETONDAVIS_IDLE_STOP_PROCESS", TRUE)

# --- uploads --------------------------------------------------------
# A RawCellStats.parquet for a full flowcell is routinely 1-3 GB, and a
# whole Cells2Stats ZIP is larger still, so the default ceiling is high.
MAX_UPLOAD_MB <- .env_num("TETONDAVIS_MAX_UPLOAD_MB", 16 * 1024)

# --- compute --------------------------------------------------------
# Cells per well used for PLOTTING only. Statistics always run on every
# cell that passes filtering; this cap exists because a 250k-point
# scatter is slow to draw and no more informative than 20k points.
PLOT_MAX_CELLS   <- .env_int("TETONDAVIS_PLOT_MAX_CELLS", 60000L)
# Hard ceiling on cells carried into embedding/clustering. Above this the
# app subsamples proportionally per well and says so in the UI.
CLUSTER_MAX_CELLS <- .env_int("TETONDAVIS_CLUSTER_MAX_CELLS", 250000L)
# A cluster below this is reported but not treated as a population: the
# SNN prune leaves cells in sparse regions with no edges at all, and an
# isolated vertex is its own cluster at every resolution. Counting those
# alongside real clusters makes the resolution sweep look inert.
CLUSTER_MIN_CELLS <- .env_int("TETONDAVIS_CLUSTER_MIN_CELLS", 10L)
N_WORKERS_CAP    <- .env_int("TETONDAVIS_WORKERS", 0L)  # 0 = auto

# --- statistics defaults -------------------------------------------
FDR_ALPHA        <- .env_num("TETONDAVIS_FDR", 0.05)
# A targeted panel compresses fold changes, so a fold-change threshold is
# REPORTED but never used to filter significance. See R/mod_de.R.
LFC_REPORT_FLOOR <- .env_num("TETONDAVIS_LFC_FLOOR", 0.25)
MIN_CELLS_PER_WELL <- .env_int("TETONDAVIS_MIN_CELLS_WELL", 200L)

# --- paths ----------------------------------------------------------
# Where the visitor counter lives. Defaults to beside the app so the
# folder stays self-contained and portable, exactly as in ScMDAVis.
VISITOR_FILE_ENV <- .env_chr("TETONDAVIS_VISITS", "")

# ---------------------------------------------------------------------
# Cells2Stats file contract.
#
# MANDATORY_FILES is what the upload validator insists on; ONE of the
# cell tables and ONE of the manifests must be present. The panel file is
# mandatory in spirit but Element ships two different flavours depending
# on whether the run was a plain cytoprofiling run (Panel.json) or a
# pooled screen (TargetCellAssignmentManifest.csv), so either satisfies
# it, and the app can also infer target classes from column names alone.
# ---------------------------------------------------------------------
C2S_CELL_TABLE   <- c("RawCellStats.parquet", "RawCellStats.csv")
C2S_MANIFEST     <- c("RunManifest.json", "RunManifest.csv")
C2S_PANEL        <- c("Panel.json", "TargetCellAssignmentManifest.csv")
C2S_OPTIONAL     <- c("RunStats.json", "TargetCounts.json",
                      "RunParameters.json", "multiqc_report.html",
                      "AverageNormWellStats.csv")

# --- cell-level metadata -------------------------------------------
# Fixed columns Cells2Stats always emits. Everything else is a
# measurement. Verified against a public AVITI24 run (see man/SCHEMA.md).
C2S_META_COLS <- c("Cell", "Well", "WellLabel", "Tile",
                   "X", "Y", "Xum", "Yum",
                   "Area", "NuclearArea", "AreaUm", "NuclearAreaUm")
# Spatial coordinates, in preference order. Micron columns are preferred
# because pixel coordinates change meaning with objective/binning.
SPATIAL_X_CANDIDATES <- c("Xum", "X_um", "Cell_X_um", "CentroidX_um", "X", "CellX", "CentroidX")
SPATIAL_Y_CANDIDATES <- c("Yum", "Y_um", "Cell_Y_um", "CentroidY_um", "Y", "CellY", "CentroidY")
# Coordinates are LOCAL TO A TILE, not to a well -- measured on the
# example run, all 12 tiles of well A1 span the same 0..2607 x 0..1739 um
# box, so equal (Xum, Yum) in two tiles are different places. Every
# neighbour and density statistic is therefore computed within one tile
# (R/06_spatial.R); cd_global_coords() offsets tiles by their flowcell
# address for DISPLAY only, using a pitch estimated from the observed
# extent because the true stage step is not in the table.
SPATIAL_UNIT_UM <- TRUE
# Tile ids look like "L2R01C01S1" = Lane 2, Row 01, Column 01, Site 1.
TILE_RX <- "^L(?<lane>[0-9]+)R(?<row>[0-9]+)C(?<col>[0-9]+)S(?<site>[0-9]+)$"

# ---- Spatial analysis -----------------------------------------------
# Kernel bandwidth for local density, in microns. 150 um against a
# median nearest-neighbour distance near 100 um in this panel: narrow
# enough to show a density gradient across a tile, wide enough that the
# estimate is not one cell's own kernel.
CD_SP_SIGMA <- .env_num("TETONDAVIS_SP_SIGMA", 150)
# Neighbours per cell for the enrichment test.
CD_SP_K <- .env_int("TETONDAVIS_SP_K", 6L)
# Label permutations. 200 puts the smallest reportable two-sided p at
# 1/201, which is below any FDR threshold this app offers.
CD_SP_NPERM <- .env_int("TETONDAVIS_SP_NPERM", 200L)
# Labelled cells a cluster needs to enter the enrichment test. Below
# this the contact counts are too sparse for the permutation spread to
# mean anything, and the cluster only inflates the FDR denominator.
CD_SP_MIN_CLUSTER <- .env_int("TETONDAVIS_SP_MIN_CLUSTER", 30L)

# --- morphology page ------------------------------------------------
# Families that enter the morphology feature space by default.
# Location_* is deliberately absent: it is the intensity-weighted
# centroid *coordinate* of a stain, so it says where a cell sits in its
# field rather than what it looks like, and including it would make
# part of the embedding a map. It stays available as an opt-in.
CD_MO_FAMILIES <- c("areashape", "texture", "intensity", "granularity",
                    "radialdistribution")
# Robust z clip, in MAD units. Same reason as the assay feature matrix:
# one cell with a granularity spike otherwise defines a component.
CD_MO_CLIP <- .env_num("TETONDAVIS_MO_CLIP", 10)
# Components kept from the morphology PCA.
CD_MO_NPCS <- .env_int("TETONDAVIS_MO_NPCS", 20L)
# Cells the dense 563-column matrix is built over, stratified by well.
# A dense matrix of that width over a million cells is several GB.
CD_MO_MAX_CELLS <- .env_int("TETONDAVIS_MO_MAX_CELLS", 30000L)
# Cells the separation statistics run on. Both PERMANOVA and silhouette
# need the full n x n distance matrix, which is why this cap is an
# order of magnitude below the matrix cap.
CD_MO_SEP_MAX <- .env_int("TETONDAVIS_MO_SEP_MAX", 1500L)
# Permutations for the PERMANOVA.
CD_MO_NPERM <- .env_int("TETONDAVIS_MO_NPERM", 199L)
# Cells a group needs before it enters a per-group morphology
# statistic, matching the floor the rest of the app describes with.
CD_MO_MIN_CELLS <- .env_int("TETONDAVIS_MO_MIN_CELLS", 20L)
# Features per group in the discriminative-feature heatmap.
CD_MO_TOP <- .env_int("TETONDAVIS_MO_TOP", 6L)

# --- cell state annotation ------------------------------------------
# How far ahead of the runner-up a group's winning module must sit
# before the label is reported as a call rather than as ambiguous --
# expressed as a FRACTION of the largest z a group can attain, not as
# an absolute z.
#
# A fraction because standardising across G groups bounds the result:
# one group high and the rest equal gives exactly (G-1)/sqrt(G), which
# is 1.15 at three groups, 1.79 at five and 3.18 at twelve (checked
# numerically over G = 3..20). A fixed 0.5 z would therefore be 43% of
# the attainable range on one run and 16% on another -- a silently
# weaker standard of evidence the more clusters there are.
#
# 0.28 is anchored on the built-in example: five clusters, attainable
# max 1.79, so the default works out at 0.50 z. One of those five
# clusters clears it. That is the intended behaviour rather than a
# disappointing one -- most of these curated modules survive the panel
# at two or three measured members, and a cluster that is not clearly
# highest on any of them should not be given a confident name.
CD_AN_MARGIN_FRAC <- .env_num("TETONDAVIS_AN_MARGIN_FRAC", 0.28)

# Assays the annotation scores over. The curated modules are written in
# named molecular probes, which is what these assays carry; a
# cell-painting feature is a morphology measurement with no target name
# to match a pathway member against -- cd_feature_genes() returns
# nothing for one by design. Including them would not add members to a
# module, but it would change what every module score is computed
# against: a UCell score is a rank within the feature universe, so
# adding 600 morphology features rewrites every score and makes two
# runs of the same panel incomparable. Morphology has its own page.
CD_AN_ASSAYS <- c("rna", "protein", "phospho")
# Cells a group needs before it is annotated at all, matching the floor
# the marker and morphology pages use.
CD_AN_MIN_CELLS <- .env_int("TETONDAVIS_AN_MIN_CELLS", 20L)
# Members of a curated module the panel must carry for the module to be
# scored. Two is the floor the panel's own sets use: these are curated
# pathway sets matched by target name, where two members is already a
# real signalling arm rather than a coincidence.
CD_AN_MIN_SIZE <- .env_int("TETONDAVIS_AN_MIN_SIZE", 2L)

# --- batch tokens ---------------------------------------------------
# Measurement columns carry a batch token: ".B01" (barcoding/probe batch),
# ".P01" (protein batch) or ".CP01" (cell-painting batch).
#
# The token is NOT always terminal. Cell-painting derived features put it
# mid-name because a scale/bin index follows, e.g.
#   Texture_Contrast_Actin.CP01_3
#   RadialDistribution_MeanFrac_Actin.CP01_2of4
# so this pattern is deliberately unanchored. Anchoring it at "$" -- the
# obvious first guess -- silently misclassifies 384 of 695 columns.
C2S_BATCH_RX      <- "\\.(B|P|CP)([0-9]{1,3})(?![0-9])"
C2S_BATCH_STRIP_RX <- "\\.(B|P|CP)[0-9]{1,3}"
# Barcoding blocks may carry a library/cell-line token between the field
# name and the batch, e.g. "MostAbundantTarget.A549.B01".
C2S_LIBRARY_RX    <- "\\.([A-Za-z0-9_-]+)\\.(B|P|CP)[0-9]{1,3}(?![0-9])"

# --- per-cell target assignment block -------------------------------
# In a pooled screen each barcoding batch also emits an assignment block.
# Fields are matched on the part BEFORE the library/batch tokens.
C2S_ASSIGN_FIELDS <- c(
  target       = "MostAbundantTarget",
  target_count = "MostAbundantTargetCount",
  total_count  = "TotalCount",
  confidence   = "Confidence",
  gene         = "Gene",
  control_type = "ControlType"
)
# Value marking a cell whose guide could not be called.
C2S_UNDETERMINED <- c("Undetermined", "Unassigned", "Ambiguous", "NA", "")
# Control genes/guides. ControlType is frequently all-NA in real runs, so
# control status is inferred from the gene/guide name as well.
C2S_CONTROL_RX <- "(?i)^(NT|NTC|NON[-_]?TARGET|SAFE|SCRAMBLE)([-_]|$)|^OR[0-9]+[A-Z][0-9]*$"

# --- ambient / background -------------------------------------------
# "Unassigned" is a real column: molecules detected in the cell that
# matched no probe. It is the ambient-signal estimate, so it is excluded
# from the assays but kept as a per-cell QC covariate.
C2S_UNASSIGNED_RX <- "(?i)^unassigned($|_)|^background($|_)|^ambient($|_)"
# Control probes of a barcoding batch: Element puts four non-specific-
# binding probes (NSB_1..NSB_4) and a positive probe (GAPDH_1) in every
# RNA batch. They are not genes. Panel.json marks them with a ControlType,
# which is used when the panel is supplied; this name pattern is the
# fallback when it is not.
C2S_PROBE_CTRL_RX <- "^(NSB|GAPDH)_[0-9]+$"

# A panel or table whose message starts like this is waiting for data the
# run does not have (no guide calls, no time course), not for a button:
# the export lists it under DOES NOT APPLY TO THIS RUN, not NOT RUN.
CD_NOT_APPLICABLE_RX <- "^This run (carries|has) no "
# Nuclear-compartment measurement of the same probe, e.g. "AKT1_Nuclear".
C2S_NUCLEAR_RX    <- "_Nuclear(?=($|\\.))"
C2S_CYTO_RX       <- "_Cytoplasm(?=($|\\.))"   # derived at load (R/01e_cytoplasm.R)

# --- measurement families -------------------------------------------
# CellProfiler-style feature families. These are morphology/texture
# descriptors, not probes, so they are held apart from the assays and
# offered as covariates and as the morphology feature space.
MORPH_FAMILY_RX <- c(
  areashape          = "^AreaShape_",
  texture            = "^Texture_",
  radialdistribution = "^RadialDistribution_",
  granularity        = "^Granularity_",
  intensity          = "^Intensity_",
  location           = "^Location_"
)
MORPH_COL_RX <- paste0("(", paste(MORPH_FAMILY_RX, collapse = "|"), ")")

# Reader-facing family names. "AreaShape" is CellProfiler's spelling of
# a plain idea, and a legend is not the place to teach it.
MORPH_FAMILY_LABEL <- c(
  areashape          = "Shape",
  texture            = "Texture",
  radialdistribution = "Radial distribution",
  granularity        = "Granularity",
  intensity          = "Intensity",
  location           = "Location"
)

# Cell-painting stain channels, in the order they are plotted.
CP_CHANNELS <- c("Nucleus", "Cell-Membrane", "Actin",
                 "Mitochondria", "Endoplasmic-Reticulum", "Golgi-Apparatus")
# Short labels for axis text, where the full names do not fit.
CP_CHANNEL_SHORT <- c("Nucleus" = "Nuc", "Cell-Membrane" = "Memb",
                      "Actin" = "Actin", "Mitochondria" = "Mito",
                      "Endoplasmic-Reticulum" = "ER",
                      "Golgi-Apparatus" = "Golgi")

# --- phospho / total pairing ----------------------------------------
# Teton phospho antibodies are named phos<site>-<protein>, e.g.
#   phosS473-AKT1, phosT180-p38, phosY1068-EGFR
# Multi-site or multi-paralogue reagents concatenate with "_":
#   phosT202-ERK1_phosY204-ERK2, phosT183-JNK1_phosT183-JNK2_phosT221-JNK3
# The total-protein partner is the same protein without the phos prefix,
# but case often differs (phosS259-Raf1 vs RAF1; phosS32-cFos vs cFOS),
# so pairing is case-insensitive. Some phospho reagents have no total in
# the panel (EGFR, PKA, NFAT2 in the reference run) and stay unpaired.
PHOSPHO_RX      <- "(?i)^phos([STY])([0-9]+)-(.+)$"
PHOSPHO_ANY_RX  <- "(?i)^phos[STY][0-9]+-"
PHOSPHO_SPLIT   <- "_"

# Target-class inference, applied after the batch token is stripped.
# Order matters: first match wins.
TARGET_CLASS_RX <- c(
  ambient   = C2S_UNASSIGNED_RX,
  phospho   = PHOSPHO_ANY_RX,
  cellpaint = paste0("(?i)^(", paste(CP_CHANNELS, collapse = "|"), ")($|_)"),
  morph     = MORPH_COL_RX,
  assign    = paste0("^(", paste(C2S_ASSIGN_FIELDS, collapse = "|"), ")$"),
  protein   = ".",         # default for a .P##/.B## probe in a protein panel
  rna       = NA_character_ # assigned by batch modality, see cd_batch_modality()
)
# Which modality a batch prefix denotes.
BATCH_MODALITY <- c(B = "rna_or_protein", P = "protein", CP = "cellpaint")

# ---------------------------------------------------------------------
# Sidebar / tab registry.
#
# CD_TAB_LABELS is consumed by page_folder() in R/download_helpers.R, so
# a bulk-export folder always reads exactly like the menu entry the user
# clicked. Keep ids in sync with ui.R's tabItems() and the module
# namespaces.
# ---------------------------------------------------------------------
# In menu order (CD_TAB_MAP below groups them): Home, the core workflow,
# the advanced analyses, then the pages every app of the lab ends with.
CD_TAB_LABELS <- c(
  home       = "Home",
  data       = "Data Upload",
  qc         = "Quality Control",
  norm       = "Normalization",
  cluster    = "Clustering and UMAP",
  annot      = "Cell Annotation",
  markers    = "Markers and DE",
  views      = "Gene Plots",
  de         = "Condition Comparison",
  phospho    = "Phospho Signaling",
  images     = "Spatial Images",
  spatial    = "Spatial Statistics",
  morph      = "Morphology",
  compare    = "Batch Comparisons",
  integrative = "Integrative Analysis",
  traj       = "Trajectory and Pseudotime Analysis",
  go         = "GO Enrichment",
  gsea       = "GSEA",
  kegg       = "Pathway Analysis",
  runlog     = "Run Log",
  export     = "Bulk Downloads",
  manual     = "Manual",
  session    = "Session Info",
  about      = "About"
)
CD_TAB_ICONS <- c(
  home = "house", data = "upload", qc = "filter", norm = "sliders",
  cluster = "circle-nodes", markers = "dna", views = "chart-simple",
  de = "scale-balanced", compare = "table-list",
  phospho = "bolt", spatial = "map-location-dot", images = "image", morph = "shapes",
  annot = "tags", integrative = "diagram-project", traj = "route",
  go = "sitemap", kegg = "route", gsea = "ranking-star",
  export = "file-zipper", runlog = "terminal", manual = "book-open", session = "circle-info", about = "book"
)
# The sidebar groups, named and ordered as in the lab's other five apps
# (XeniumFlow: "Xenium Analysis", "Spatial Analysis", "Advanced Analysis"):
#   the core workflow  data to the condition comparison and phospho
#                      signalling; Cell Annotation comes straight after
#                      clustering, as in XeniumFlow: the labels it applies are
#                      a grouping beside the cluster ids, so every page after
#                      it can work on clusters or on annotated cell states
#   Spatial Analysis   the pages that use where the cells are and what they
#                      look like: images, spatial statistics, morphology
#   Advanced Analysis  the analyses that build on the core workflow's
#                      results (a contrast, the clusters, the morphology space)
CD_TAB_CORE <- c("data", "qc", "norm", "cluster", "annot", "markers", "views", "de", "phospho")
CD_CORE_LABEL <- "Cytoprofiling Analysis"
CD_TAB_SPATIAL <- c("images", "spatial", "morph")
CD_SPATIAL_LABEL <- "Spatial Analysis"
CD_TAB_ADVANCED <- c("compare", "integrative", "traj", "go", "gsea", "kegg")
CD_ADVANCED_LABEL <- "Advanced Analysis"
CD_GROUP_ICONS <- c(core = "layer-group", spatial = "map-location-dot", advanced = "flask")
# The sidebar's group of a tab ("" = top level), for page headers and the
# Run Log's "Group > Page" names.
cd_tab_group <- function(id) {
  if (id %in% CD_TAB_CORE) CD_CORE_LABEL else if (id %in% CD_TAB_SPATIAL) CD_SPATIAL_LABEL else
    if (id %in% CD_TAB_ADVANCED) CD_ADVANCED_LABEL else ""
}
# Step-by-step sidebar (davis_lock_menu() in R/davis_common.R): the step each
# page needs before it unlocks - loaded: data loaded; qc: QC filter applied;
# norm: normalization done; clustered: clusters exist. Pages not listed are
# always open (once data are loaded).
CD_TAB_NEEDS <- c(qc = "loaded", norm = "qc", cluster = "norm", annot = "clustered",
                  markers = "clustered", views = "clustered", de = "norm", phospho = "norm",
                  images = "loaded", spatial = "norm", morph = "loaded", compare = "norm",
                  integrative = "clustered", traj = "clustered", go = "clustered",
                  gsea = "clustered", kegg = "clustered")
# Tabs that need loaded data; used to grey out the menu before upload.
CD_TABS_NEED_DATA <- setdiff(names(CD_TAB_LABELS), c("home", "data", "runlog", "manual", "session", "about"))

# Tabs that only apply to some panels. The predicate is consulted at
# menu-render time against the loaded run; a tab whose predicate says
# no is left out of the sidebar rather than shown inert, because unlike
# "load data first" this is not something the user can fix from inside
# the tab -- an antibody panel with no phospho/total pair has no ratio
# to compute, and the Data tab's run summary already says so in words.
# Predicates are evaluated defensively (see cd_tab_applies): a broken
# one leaves the tab visible rather than hiding a working page.
CD_TAB_APPLIES <- list(
  phospho = function(cd) isTRUE(cd_has_phospho(cd)),
  spatial = function(cd) isTRUE(cd_has_spatial(cd)),
  images  = function(cd) isTRUE(cd_has_images(cd)),
  morph   = function(cd) isTRUE(cd_has_morph(cd))
)

# The pipeline stages, in the order a run goes through them. Every page
# marks its stage with stage_mark() when it finishes, so this list is
# what the home page's progress list, the session page's run record and
# the report's methods section all read. One list, because three copies
# of it drifted: the home page's own copy had no differential-analysis
# entry, so a run that had done a DE analysis showed no sign of it.
#
# The names are the stage ids the pages write, which are the tab ids
# except for the data page, whose stage is "load".
CD_STAGE_LABELS <- c(
  load    = "Data loaded",
  qc      = "Quality Control",
  norm    = "Normalization",
  cluster = "Clustering and UMAP",
  annot   = "Cell Annotation",
  markers = "Markers and DE",
  de      = "Condition Comparison",
  compare = "Batch Comparisons",
  phospho = "Phospho Signaling",
  spatial = "Spatial Statistics",
  morph   = "Morphology",
  integrative = "Integrative Analysis",
  traj    = "Trajectory and Pseudotime Analysis",
  go      = "GO Enrichment",
  kegg    = "Pathway Analysis",
  gsea    = "GSEA"
)

# ---------------------------------------------------------------------
# Export defaults
# ---------------------------------------------------------------------
# JPG is the default, as it is for every per-figure download in the app
# (IMG_FORMATS). The value is "jpg" so files are written as .jpg.
# The Bulk Downloads menu, in XeniumFlow's and GeomxFlow's order: one
# image format per ZIP, tables as CSV.
EXPORT_FORMATS   <- c("JPG" = "jpg", "PNG" = "png", "TIFF" = "tiff", "PDF" = "pdf",
                      "SVG" = "svg", "BMP" = "bmp", "EPS" = "eps", "PS" = "ps")
EXPORT_DEFAULT   <- "jpg"
EXPORT_DPI       <- .env_int("TETONDAVIS_DPI", 300L)
EXPORT_TABLE_FMT <- c("CSV" = "csv", "TSV" = "tsv", "XLSX" = "xlsx")

# ---------------------------------------------------------------------
# Palettes. Discrete default is Okabe-Ito, which is colour-blind safe and
# reproduces correctly in greyscale -- a journal requirement often
# discovered too late. Longer palettes fall back to a generated ramp.
# ---------------------------------------------------------------------
PAL_OKABE_ITO <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
                   "#0072B2", "#D55E00", "#CC79A7", "#000000")
PAL_TOL_MUTED <- c("#332288", "#88CCEE", "#44AA99", "#117733", "#999933",
                   "#DDCC77", "#CC6677", "#882255", "#AA4499")
PAL_DISCRETE  <- list(
  "Okabe-Ito (colour-blind safe)" = PAL_OKABE_ITO,
  "Tol muted (colour-blind safe)" = PAL_TOL_MUTED,
  "ggplot2 default"               = NULL,     # NULL = use scale default
  "Dark2"                         = c("#1B9E77", "#D95F02", "#7570B3", "#E7298A",
                                      "#66A61E", "#E6AB02", "#A6761D", "#666666"),
  "Set2"                          = c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3",
                                      "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3")
)
PAL_CONTINUOUS <- c("viridis", "magma", "inferno", "plasma", "cividis",
                    "Blues", "Reds", "RdYlBu", "Spectral")
PAL_DIVERGING  <- c("RdBu", "RdYlBu", "BrBG", "PiYG", "PuOr", "Spectral")

# Fixed semantic colours, so the same thing is the same colour everywhere.
COL_SIG_UP     <- "#C0392B"
COL_SIG_DOWN   <- "#2471A3"
COL_SIG_NONE   <- "#B0B0B0"
COL_FLAGGED    <- "#E67E22"
COL_OK         <- "#27AE60"

# Default plot theme parameters (applied by cd_theme() in R/00_utils.R).
THEME_BASE_SIZE <- .env_num("TETONDAVIS_BASE_SIZE", 12)
THEME_FONT      <- .env_chr("TETONDAVIS_FONT", "")   # "" = device default

# ---------------------------------------------------------------------
# Curated marker / pathway sets used by the module-scoring and annotation
# tabs. Deliberately small, panel-oriented and hand-checked: a targeted
# cytoprofiling panel carries tens to hundreds of targets, so the large
# MSigDB collections mostly intersect it at 0-2 genes and produce scores
# that are noise. msigdbr is still offered in the UI when installed, but
# these are the defaults because they are the sets a Teton panel can
# actually support.
# ---------------------------------------------------------------------
CURATED_SETS <- list(
  "NF-kB / inflammatory response" = c(
    "NFKB1", "NFKB2", "RELA", "RELB", "REL", "NFKBIA", "NFKBIB", "NFKBIE",
    "TNFAIP3", "TNF", "IL1A", "IL1B", "IL6", "IL8", "CXCL1", "CXCL2",
    "CXCL3", "CXCL8", "CCL2", "CCL20", "ICAM1", "VCAM1", "SOD2",
    "BIRC3", "TRAF1", "PTGS2", "SAA1", "LCN2"),
  "IL-1 receptor signalling" = c(
    "IL1R1", "IL1R2", "IL1RAP", "IL1RN", "MYD88", "IRAK1", "IRAK4",
    "TRAF6", "TAB1", "TAB2", "MAP3K7", "IKBKB", "CHUK", "IL1A", "IL1B"),
  "TGF-beta / SMAD signalling" = c(
    "TGFB1", "TGFB2", "TGFB3", "TGFBR1", "TGFBR2", "TGFBR3", "SMAD1",
    "SMAD2", "SMAD3", "SMAD4", "SMAD5", "SMAD6", "SMAD7", "SKI", "SKIL",
    "SERPINE1", "JUNB", "CDKN1A", "LTBP2", "THBS1", "ID1", "ID2", "ID3"),
  "WNT / beta-catenin" = c(
    "CTNNB1", "AXIN1", "AXIN2", "APC", "GSK3B", "TCF7", "TCF7L1",
    "TCF7L2", "LEF1", "MYC", "CCND1", "WNT5A", "WNT5B", "DKK1", "NKD1",
    "SOX9", "LGR5", "RNF43", "ZNRF3", "NOTUM"),
  "MAPK / ERK cascade" = c(
    "MAPK1", "MAPK3", "MAP2K1", "MAP2K2", "RAF1", "BRAF", "ARAF", "KRAS",
    "NRAS", "HRAS", "EGFR", "SHC1", "GRB2", "SOS1", "DUSP1", "DUSP4",
    "DUSP6", "SPRY1", "SPRY2", "SPRY4", "EGR1", "FOS", "FOSB", "JUN",
    "MYC", "ETV4", "ETV5", "PHLDA1"),
  "PI3K / AKT / mTOR" = c(
    "PIK3CA", "PIK3CB", "PIK3R1", "PTEN", "AKT1", "AKT2", "AKT3",
    "MTOR", "RPTOR", "RICTOR", "RPS6", "RPS6KB1", "EIF4EBP1", "TSC1",
    "TSC2", "GSK3B", "FOXO1", "FOXO3", "PDK1", "PDPK1"),
  "Interferon response" = c(
    "STAT1", "STAT2", "IRF1", "IRF3", "IRF7", "IRF9", "ISG15", "IFIT1",
    "IFIT2", "IFIT3", "MX1", "MX2", "OAS1", "OAS2", "OASL", "IFI6",
    "IFI27", "IFI44L", "IFITM1", "IFITM3", "BST2", "HLA-A", "HLA-B",
    "B2M", "CXCL10", "CXCL11"),
  "Hypoxia" = c(
    "HIF1A", "EPAS1", "VEGFA", "SLC2A1", "LDHA", "PGK1", "CA9", "ADM",
    "NDRG1", "BNIP3", "PDK1", "ALDOA", "ENO1", "P4HA1", "EGLN3", "ANKRD37"),
  "Cell cycle: G1/S" = c(
    "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7", "PCNA", "CCNE1",
    "CCNE2", "CDC6", "CDT1", "E2F1", "E2F2", "GINS2", "RRM1", "RRM2",
    "TYMS", "CDK2", "CDKN1A", "ORC1", "SLBP", "UHRF1"),
  "Cell cycle: G2/M" = c(
    "CCNB1", "CCNB2", "CDK1", "PLK1", "AURKA", "AURKB", "BUB1", "BUB1B",
    "CDC20", "CENPA", "CENPE", "CENPF", "TOP2A", "MKI67", "TPX2",
    "UBE2C", "KIF11", "KIF23", "NUSAP1", "TUBB4B"),
  "Apoptosis" = c(
    "CASP3", "CASP7", "CASP8", "CASP9", "BAX", "BAK1", "BID", "BAD",
    "BCL2", "BCL2L1", "MCL1", "PMAIP1", "BBC3", "TP53", "CDKN1A",
    "FAS", "FASLG", "TNFRSF10A", "TNFRSF10B", "XIAP", "DIABLO", "APAF1"),
  "Oxidative stress / NRF2" = c(
    "NFE2L2", "KEAP1", "HMOX1", "NQO1", "GCLM", "GCLC", "TXN", "TXNRD1",
    "SRXN1", "SLC7A11", "GPX1", "GPX4", "SOD1", "SOD2", "CAT", "PRDX1"),
  "Unfolded protein response" = c(
    "HSPA5", "DDIT3", "ATF4", "ATF6", "XBP1", "ERN1", "EIF2AK3", "EDEM1",
    "HERPUD1", "PDIA4", "PDIA6", "SEL1L", "DNAJB9", "HSP90B1", "CALR"),
  "EMT" = c(
    "CDH1", "CDH2", "VIM", "FN1", "SNAI1", "SNAI2", "TWIST1", "ZEB1",
    "ZEB2", "MMP2", "MMP9", "ITGB1", "SPARC", "TAGLN", "ACTA2", "COL1A1",
    "TGFB1", "SERPINE1"),
  "Proteotoxic / heat shock" = c(
    "HSPA1A", "HSPA1B", "HSPA8", "HSPB1", "HSPH1", "DNAJA1", "DNAJB1",
    "HSF1", "BAG3", "UBB", "UBC")
)

# Phospho / total antibody pairs are discovered from the panel at runtime
# by cd_phospho_pairs() using PHOSPHO_RX, defined above.

# ---------------------------------------------------------------------
# Built-in examples: listed, with their download address and checksums,
# in config/example_download.json; see R/01_example.R.
# ---------------------------------------------------------------------

# Clusters whose separation tracks sequencing depth rather than biology
# are flagged rather than annotated. A cluster is called technical when
# its median assigned-count z-score exceeds this, or when this fraction
# of its cells come from a single well.
TECH_CLUSTER_Z        <- .env_num("TETONDAVIS_TECH_Z", 1.5)
TECH_CLUSTER_WELL_FRC <- .env_num("TETONDAVIS_TECH_WELL_FRAC", 0.85)

# =====================================================================
# Package requirements
#
# Core packages must be present for the app to start. Optional ones
# power individual tabs and degrade to an "install <pkg>" placeholder,
# so a minimal install still runs. global.R installs whatever is
# missing; setup/install_R_packages.R provisions them ahead of time on
# a server that cannot install at run time.
#
# Values are the source to install from: "CRAN" or "Bioc".
# =====================================================================

CD_PKGS_CORE <- c(
  shiny = "CRAN", shinydashboard = "CRAN", shinyWidgets = "CRAN",
  shinycssloaders = "CRAN", shinyjs = "CRAN", DT = "CRAN",
  ggplot2 = "CRAN", dplyr = "CRAN", tidyr = "CRAN", data.table = "CRAN",
  jsonlite = "CRAN", yaml = "CRAN", scales = "CRAN", ggrepel = "CRAN",
  patchwork = "CRAN", viridisLite = "CRAN", RColorBrewer = "CRAN",
  matrixStats = "CRAN", Matrix = "CRAN", igraph = "CRAN", later = "CRAN",
  zip = "CRAN",
  # the built-in examples are downloaded when chosen (R/01_example.R)
  curl = "CRAN", callr = "CRAN", digest = "CRAN"
)
CD_PKGS_OPT <- c(
  arrow = "CRAN",              # Parquet reader; CSV fallback without it
  filelock = "CRAN",           # concurrency-safe visitor counter
  scattermore = "CRAN",        # rasterised scatter for large maps
  uwot = "CRAN", Rtsne = "CRAN", RANN = "CRAN", dbscan = "CRAN",
  bluster = "Bioc", limma = "Bioc", ComplexHeatmap = "Bioc",
  circlize = "CRAN", fgsea = "Bioc",
  spatstat.geom = "CRAN", spatstat.explore = "CRAN",
  plotly = "CRAN", ggbeeswarm = "CRAN", ggridges = "CRAN",
  corrplot = "CRAN", mclust = "CRAN", shinyalert = "CRAN",
  colourpicker = "CRAN", qs2 = "CRAN", markdown = "CRAN",
  msigdbr = "CRAN",            # MSigDB collections for module scoring
  DESeq2 = "Bioc",             # negative-binomial contrasts on well counts
  SeuratObject = "CRAN",       # per-cell export as a Seurat object
  hdf5r = "CRAN",              # per-cell export as an AnnData (.h5ad) file
  # GO Enrichment, GSEA and Pathway Analysis: the tests and every style of
  # their Visualization list (R/10_enrichment.R, R/davis_common.R)
  clusterProfiler = "Bioc", enrichplot = "Bioc", AnnotationDbi = "Bioc",
  org.Hs.eg.db = "Bioc", org.Mm.eg.db = "Bioc",
  # Trajectory and Pseudotime Analysis (R/13_trajectory.R); without it the
  # page uses the built-in graph pseudotime
  monocle3 = "github:cole-trapnell-lab/monocle3"
)
# Not listed on purpose: presto and UCell. R/03_markers.R implements the
# rank-sum test and the rank-based module score directly -- vectorised
# over features, tie-corrected, and checked against stats::wilcox.test in
# tests/test_markers.R -- so neither package is needed to get the same
# numbers, and neither is worth a dependency a user has to install.
