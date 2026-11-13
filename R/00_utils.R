# =====================================================================
# TetonFlow :: R/00_utils.R
#
# Small helpers, plot theme and palettes, and the schema parser that
# turns a Cells2Stats column list into a typed feature table. Everything
# downstream -- QC, normalisation, clustering, phospho, morphology --
# asks cd_classify_cols() what a column is rather than pattern-matching
# on its own, so the naming rules live in exactly one place.
# =====================================================================

# ---------------------------------------------------------------------
# Language helpers
# ---------------------------------------------------------------------
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

# Coalesce to a scalar, tolerating NULL / NA / zero-length / empty string.
`%|%` <- function(a, b) {
  if (is.null(a) || length(a) == 0L) return(b)
  a <- a[[1L]]
  if (is.na(a) || (is.character(a) && !nzchar(a))) b else a
}

not_null <- function(x) !is.null(x)
is_blank <- function(x) is.null(x) || length(x) == 0L ||
  all(is.na(x)) || (is.character(x) && all(!nzchar(x)))

# ---------------------------------------------------------------------
# Console logging. Mirrors the ScMDAVis prefix so a shared log is
# readable when both apps run behind one server.
# ---------------------------------------------------------------------
cd_msg <- function(...) {
  txt <- paste0(..., collapse = "")
  cat(sprintf("[%s] %s\n", APP_NAME, txt))
  flush.console()
  # and to the Run status tab, live, when this runs for a session
  cd_console_emit(trimws(txt), "INFO")
  invisible(TRUE)
}
cd_warn <- function(...) {
  warning(sprintf("[%s] %s", APP_NAME, paste0(..., collapse = "")),
          call. = FALSE, immediate. = TRUE)
  invisible(TRUE)
}
cd_stop <- function(...) stop(sprintf("[%s] %s", APP_NAME, paste0(..., collapse = "")),
                              call. = FALSE)

# Time a block and report it. Used by the long-running analysis stages so
# the run log carries real timings instead of "done".
cd_timed <- function(label, expr) {
  t0 <- proc.time()[["elapsed"]]
  on.exit(cd_msg(sprintf("%-42s %6.1f s", label, proc.time()[["elapsed"]] - t0)),
          add = TRUE)
  force(expr)
}

# ---------------------------------------------------------------------
# Paths. APP_DIR is set in global.R; cd_file() resolves against it so the
# folder can be copied anywhere.
# ---------------------------------------------------------------------
cd_file <- function(...) {
  base <- if (exists("APP_DIR", inherits = TRUE)) get("APP_DIR", inherits = TRUE) else "."
  file.path(base, ...)
}
cd_dir_ensure <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

# Filesystem-safe token from arbitrary text.
cd_safe_name <- function(x, max_len = 80L) {
  x <- gsub("[^A-Za-z0-9._-]+", "_", as.character(x))
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x[!nzchar(x)] <- "unnamed"
  substr(x, 1L, max_len)
}

# ---------------------------------------------------------------------
# Formatting
# ---------------------------------------------------------------------
cd_n <- function(x) formatC(as.numeric(x), format = "d", big.mark = ",")
cd_pct <- function(x, digits = 1L) sprintf(paste0("%.", digits, "f%%"), 100 * x)
cd_sig <- function(x, digits = 3L) formatC(signif(x, digits), format = "g", digits = digits)

# p-values the way a reader expects them: exact until they stop being
# meaningful, then "< 1e-16".
cd_fmt_p <- function(p, digits = 2L) {
  out <- rep(NA_character_, length(p))
  ok  <- !is.na(p)
  out[ok & p >= 1e-16] <- formatC(p[ok & p >= 1e-16], format = "g", digits = digits)
  out[ok & p <  1e-16] <- "< 1e-16"
  out
}

cd_fmt_bytes <- function(b) {
  b <- as.numeric(b)
  if (is.na(b)) return("?")
  u <- c("B", "kB", "MB", "GB", "TB"); i <- 1L
  while (b >= 1024 && i < length(u)) { b <- b / 1024; i <- i + 1L }
  sprintf(if (i == 1L) "%.0f %s" else "%.1f %s", b, u[i])
}

cd_fmt_dur <- function(sec) {
  sec <- as.numeric(sec)
  if (is.na(sec)) return(NA_character_)
  if (sec < 60) return(sprintf("%d s", as.integer(round(sec))))
  d <- floor(sec / 86400); sec <- sec - d * 86400
  h <- floor(sec / 3600);  sec <- sec - h * 3600
  m <- floor(sec / 60)
  paste(c(if (d > 0) sprintf("%d d", d),
          if (h > 0) sprintf("%d h", h),
          if (m > 0 || (d == 0 && h == 0)) sprintf("%d min", m)), collapse = " ")
}

# The idle limit written the way a person would say it. cd_fmt_dur()
# compacts 4320 minutes to "3 d", which is right for a log line and
# wrong in a sentence explaining the policy to a user -- and the policy
# was specified in hours, so state it in hours while that stays readable.
cd_idle_phrase <- function(min = IDLE_LIMIT_MIN) {
  min <- as.numeric(min)
  if (is.na(min) || min <= 0) return("no limit")
  if (min < 60) return(sprintf("%g minute%s", min, if (min == 1) "" else "s"))
  h <- min / 60
  if (h < 168 && h == round(h))             # under a week, whole hours
    return(sprintf("%d hour%s", as.integer(h), if (h == 1) "" else "s"))
  d <- h / 24
  if (d == round(d)) sprintf("%d day%s", as.integer(d), if (d == 1) "" else "s")
  else sprintf("%.1f hours", h)
}

# ---------------------------------------------------------------------
# Plot theme and palettes
# ---------------------------------------------------------------------
cd_theme <- function(base_size = THEME_BASE_SIZE, grid = TRUE, border = TRUE) {
  fam <- if (nzchar(THEME_FONT)) THEME_FONT else ""
  th <- ggplot2::theme_bw(base_size = base_size, base_family = fam) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = if (grid)
        ggplot2::element_line(linewidth = 0.25, colour = "grey90") else
        ggplot2::element_blank(),
      panel.border = if (border)
        ggplot2::element_rect(colour = "grey30", linewidth = 0.5, fill = NA) else
        ggplot2::element_blank(),
      axis.text    = ggplot2::element_text(colour = "grey20"),
      axis.title   = ggplot2::element_text(colour = "grey10"),
      strip.background = ggplot2::element_rect(fill = "grey95", colour = "grey30",
                                               linewidth = 0.4),
      strip.text   = ggplot2::element_text(colour = "grey10",
                                           margin = ggplot2::margin(3, 3, 3, 3)),
      legend.key   = ggplot2::element_blank(),
      legend.background = ggplot2::element_blank(),
      plot.title   = ggplot2::element_text(face = "bold", size = base_size * 1.1),
      plot.subtitle = ggplot2::element_text(colour = "grey35", size = base_size * 0.9),
      plot.caption = ggplot2::element_text(colour = "grey45", size = base_size * 0.75,
                                           hjust = 0),
      # Title, subtitle and caption start at the figure's left edge, not
      # the panel's. At the panel's edge their width was the figure's less
      # the y axis -- unknown until drawn -- so text wrapped to the
      # figure's width (cd_reflow) still ran off the right on a figure
      # with long y labels. Nineteen figures already set this; it is now
      # the default.
      plot.title.position = "plot",
      plot.caption.position = "plot"
    )
  th
}

# A theme for embedding/spatial panels: no grid, no axis clutter, square.
cd_theme_map <- function(base_size = THEME_BASE_SIZE) {
  cd_theme(base_size, grid = FALSE, border = TRUE) +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()
    )
}

# Discrete palette of length n. Named palettes come from PAL_DISCRETE;
# when n exceeds the palette length the palette is interpolated rather
# than recycled, because recycling makes two clusters share a colour.
cd_pal <- function(n, name = "Okabe-Ito (colour-blind safe)") {
  base <- PAL_DISCRETE[[name]]
  if (is.null(base)) base <- PAL_OKABE_ITO
  if (n <= length(base)) return(base[seq_len(n)])
  grDevices::colorRampPalette(base)(n)
}

# A legend with 85 entries is not a legend. Keep the biggest `max`
# levels, pool the remainder into one visible "other" -- visible,
# because silently dropping cells from a map would misreport where the
# cells are. Returns a factor whose level order is size-descending with
# "other" last; a factor already short enough comes back untouched, so
# this is safe to call unconditionally.
cd_lump_levels <- function(x, max = 24L, other = "other") {
  f <- if (is.factor(x)) x else factor(x)
  if (nlevels(f) <= max) return(f)
  top <- names(sort(table(f), decreasing = TRUE))[seq_len(max)]
  factor(ifelse(as.character(f) %in% top, as.character(f), other),
         levels = c(top, other))
}

# Colours for a set of levels, by NAME where the design gives the level
# a colour. Positional colours are what made one condition change colour
# between pages: a panel missing one level shifts every level after it.
# With a design in force each condition keeps its own colour wherever it
# is drawn, and the other levels (clusters, assays) take the remaining
# palette colours so none of them can be mistaken for a condition.
cd_level_colours <- function(levels, cd = NULL,
                             name = "Okabe-Ito (colour-blind safe)", clusters = FALSE) {
  levels <- as.character(levels)
  pal <- tryCatch(cd$design$palette, error = function(e) NULL)
  # With no design applied, the manifest's conditions are matched by name
  # in the same way, in the run's own order: otherwise each page coloured
  # the conditions positionally over whatever order it listed them in --
  # the plate map in experimental order, the normalisation and feature
  # views alphabetically -- and IL_0hr was orange on one page and blue on
  # the next.
  if (is.null(pal)) {
    gl <- tryCatch(levels(cd$wells$Group), error = function(e) NULL)
    if (length(gl) && any(levels %in% gl))
      pal <- stats::setNames(cd_pal(length(gl), name), gl)
  }
  # Clusters likewise, when the caller says the levels ARE clusters (a
  # replicate "1" or a well index must not take cluster 1's colour): one
  # palette for the run, so a cluster has the same colour on the
  # clustering, spatial, morphology and composition panels whichever
  # subset each draws. Fragments under the cell floor and "other" are grey.
  if (is.null(pal) && isTRUE(clusters)) {
    cp <- cd_cluster_palette(cd, name)
    if (length(cp) && length(levels) && all(levels %in% names(cp))) return(cp[levels])
  }
  if (is.null(pal) || !any(levels %in% names(pal)))
    return(stats::setNames(cd_pal(length(levels), name), levels))
  out <- stats::setNames(rep(NA_character_, length(levels)), levels)
  hit <- levels %in% names(pal)
  out[hit] <- pal[levels[hit]]
  if (any(!hit)) {
    pool <- setdiff(cd_pal(length(levels) + length(pal), name), pal)
    out[!hit] <- pool[seq_len(sum(!hit))]
  }
  out
}

# `levels` and `cd` are optional. Given both, colours are matched to the
# levels by name (see cd_level_colours); otherwise the scale is the
# positional palette it always was.
cd_scale_colour <- function(n, name = "Okabe-Ito (colour-blind safe)", ...,
                            levels = NULL, cd = NULL, clusters = FALSE) {
  if (!is.null(levels) && !is.null(cd))
    return(ggplot2::scale_colour_manual(
      values = cd_level_colours(levels, cd, name, clusters = clusters), ...))
  ggplot2::scale_colour_manual(values = cd_pal(n, name), ...)
}
cd_scale_fill <- function(n, name = "Okabe-Ito (colour-blind safe)", ...,
                          levels = NULL, cd = NULL, clusters = FALSE) {
  if (!is.null(levels) && !is.null(cd))
    return(ggplot2::scale_fill_manual(
      values = cd_level_colours(levels, cd, name, clusters = clusters), ...))
  ggplot2::scale_fill_manual(values = cd_pal(n, name), ...)
}

# Continuous scale by name, dispatching between viridis and brewer.
cd_scale_c <- function(name = "viridis", fill = FALSE, ...) {
  vir <- c("viridis", "magma", "inferno", "plasma", "cividis")
  if (name %in% vir) {
    opt <- c(viridis = "D", magma = "A", inferno = "B", plasma = "C", cividis = "E")[[name]]
    if (fill) ggplot2::scale_fill_viridis_c(option = opt, ...)
    else      ggplot2::scale_colour_viridis_c(option = opt, ...)
  } else {
    if (fill) ggplot2::scale_fill_distiller(palette = name, ...)
    else      ggplot2::scale_colour_distiller(palette = name, ...)
  }
}

# Use a rasterising point geom above this many points, so a 250k-cell
# spatial map stays a few hundred kB instead of tens of MB of vectors.
cd_geom_point <- function(n, size = 0.4, alpha = 1, raster_over = 20000L, ...) {
  if (n > raster_over && requireNamespace("scattermore", quietly = TRUE))
    scattermore::geom_scattermore(pointsize = max(1, size * 3), ...)
  else
    ggplot2::geom_point(size = size, alpha = alpha, ...)
}

# ---------------------------------------------------------------------
# Schema parser
#
# cd_classify_cols() is the single source of truth for "what is this
# column". It returns one row per input column:
#
#   col         original column name
#   batch       "B01" / "P01" / "CP01", NA when the column carries none
#   prefix      "B" / "P" / "CP"
#   library     library or cell-line token, e.g. "A549"
#   base        name with library+batch tokens removed, compartment kept
#   feature     base with the compartment suffix removed
#   compartment "cell" or "nuclear"
#   family      morphology family, NA for probes
#   channel     cell-painting stain the feature was measured on
#   class       meta | assign | ambient | phospho | protein | rna |
#               cellpaint | morph
# ---------------------------------------------------------------------
cd_classify_cols <- function(cols, controls = NULL, types = NULL) {
  # Copy the names before they enter the table. Callers pass
  # names(run$dt), and dt is a data.table: adding a column to it later
  # by reference grows that same character vector in place, which would
  # leave this table ragged -- col longer than every other column,
  # nrow() still reporting the old count -- and surface much later as a
  # length error in an unrelated feature lookup. as.character() alone
  # does not copy a character vector.
  cols <- data.table::copy(as.character(cols))
  n <- length(cols)
  out <- data.frame(
    col = cols, batch = NA_character_, prefix = NA_character_,
    library = NA_character_, base = cols, feature = cols,
    compartment = "cell", family = NA_character_, channel = NA_character_,
    class = NA_character_, stringsAsFactors = FALSE
  )

  # --- batch + library tokens ---------------------------------------
  m <- regexpr(C2S_BATCH_RX, cols, perl = TRUE)
  hit <- m > 0L
  tok <- rep(NA_character_, n)
  tok[hit] <- substring(cols[hit], m[hit] + 1L, m[hit] + attr(m, "match.length")[hit] - 1L)
  out$batch  <- tok
  out$prefix <- sub("[0-9]+$", "", tok)

  lm <- regexpr(C2S_LIBRARY_RX, cols, perl = TRUE)
  lhit <- lm > 0L
  if (any(lhit)) {
    piece <- substring(cols[lhit], lm[lhit], lm[lhit] + attr(lm, "match.length")[lhit] - 1L)
    out$library[lhit] <- sub("^\\.([A-Za-z0-9_-]+)\\..*$", "\\1", piece)
  }

  # Strip library and batch tokens. Order matters: library first, because
  # its pattern contains the batch token.
  b <- cols
  b[lhit] <- sub(C2S_LIBRARY_RX, "", b[lhit], perl = TRUE)
  b <- sub(C2S_BATCH_STRIP_RX, "", b, perl = TRUE)
  # A trailing scale/bin index is left dangling as "_3" or "_2of4".
  b <- sub("^_|_$", "", b)
  out$base <- b

  # --- compartment ---------------------------------------------------
  nuc <- grepl(C2S_NUCLEAR_RX, b, perl = TRUE) | grepl("_Nuclear$", b)
  out$compartment[nuc] <- "nuclear"
  cyt <- grepl(C2S_CYTO_RX, b, perl = TRUE) | grepl("_Cytoplasm$", b)
  out$compartment[cyt] <- "cytoplasm"
  out$feature <- sub("_(Nuclear|Cytoplasm)(?=($|_))", "", b, perl = TRUE)

  # --- morphology family + cell-painting channel ---------------------
  for (fam in names(MORPH_FAMILY_RX)) {
    idx <- grepl(MORPH_FAMILY_RX[[fam]], out$feature) & is.na(out$family)
    out$family[idx] <- fam
  }
  chan_rx <- paste0("(", paste(CP_CHANNELS, collapse = "|"), ")")
  cm <- regexpr(chan_rx, out$feature, perl = TRUE)
  ch <- cm > 0L
  out$channel[ch] <- substring(out$feature[ch], cm[ch],
                               cm[ch] + attr(cm, "match.length")[ch] - 1L)

  # --- class ---------------------------------------------------------
  cls <- rep(NA_character_, n)
  cls[cols %in% C2S_META_COLS] <- "meta"
  # assignment block: match on the field name before the library token
  af <- sub("\\..*$", "", cols)
  cls[is.na(cls) & af %in% C2S_ASSIGN_FIELDS] <- "assign"
  cls[is.na(cls) & !is.na(out$family)] <- "morph"
  cls[is.na(cls) & grepl(C2S_UNASSIGNED_RX, out$feature, perl = TRUE)] <- "ambient"
  cls[is.na(cls) & grepl(PHOSPHO_ANY_RX, out$feature, perl = TRUE)] <- "phospho"
  cls[is.na(cls) & out$feature %in% CP_CHANNELS] <- "cellpaint"

  # Remaining probes take their batch's modality, decided from what else
  # that batch contains -- the prefix alone is not enough, because a
  # ".B" batch is RNA in a plain run and protein in a phospho panel.
  todo <- is.na(cls)
  if (any(todo)) {
    for (bt in unique(out$batch[todo])) {
      sel <- todo & (if (is.na(bt)) is.na(out$batch) else
                     !is.na(out$batch) & out$batch == bt)
      in_batch <- !is.na(out$batch) & out$batch == bt
      mod <- if (any(cls[in_batch] == "phospho", na.rm = TRUE)) "protein"
             else if (any(cls[in_batch] == "cellpaint", na.rm = TRUE)) "cellpaint"
             else if (identical(out$prefix[which(in_batch)[1]], "P")) "protein"
             else "rna"
      cls[sel] <- mod
    }
  }
  cls[is.na(cls)] <- "rna"
  # The panel's own word, when it is supplied: Panel.json gives every
  # barcoding target a TargetType (Transcript or Protein). The batch rule
  # above has to guess from what else a batch holds, and a protein batch
  # with no phospho-site in it read as RNA.
  if (length(types)) {
    key <- paste0(out$feature, ".", out$batch)
    ty <- unname(types[key])
    fix <- !is.na(ty) & cls %in% c("rna", "protein")
    cls[fix & ty == "Transcript"] <- "rna"
    cls[fix & ty == "Protein"] <- "protein"
  }
  # Control probes (C2S_PROBE_CTRL_RX, or named as controls by the panel):
  # counted as RNA they gave the HeLa example 368 "genes" where its panel
  # has 338, and entered normalisation, clustering and every test.
  pc <- cls %in% c("rna", "protein") &
    (grepl(C2S_PROBE_CTRL_RX, out$feature, perl = TRUE) | out$feature %in% as.character(controls))
  cls[pc] <- "probectrl"
  out$class <- cls
  out
}

# Summarise batches: one row per batch with its modality and target count.
cd_batch_table <- function(cls) {
  cls <- cls[!is.na(cls$batch), , drop = FALSE]
  if (!nrow(cls)) return(data.frame())
  sp <- split(cls, cls$batch)
  do.call(rbind, lapply(names(sp), function(b) {
    x <- sp[[b]]
    probes <- x[x$class %in% c("rna", "protein", "phospho", "cellpaint"), , drop = FALSE]
    data.frame(
      batch    = b,
      prefix   = x$prefix[1],
      library  = x$library[!is.na(x$library)][1] %|% NA_character_,
      modality = if (any(x$class == "phospho")) "protein + phospho"
                 else if (any(x$class == "cellpaint")) "cell painting"
                 else if (any(x$class == "assign")) "barcoding / guide"
                 else if (x$prefix[1] == "P") "protein" else "RNA",
      n_cols   = nrow(x),
      n_probes = length(unique(probes$feature)),
      stringsAsFactors = FALSE
    )
  }))
}

# Probe columns that form the quantitative assay for a given class live
# in cd_assay_cols(), defined in R/02_analysis.R against a loaded run.
# An earlier cls-table version stood here and was shadowed by it at load
# time; it took a vector of classes, so cd_assay_cols(cls, c("rna",
# "protein")) recycled a length-2 comparison down the rows and returned
# a silently wrong column set. Removed rather than renamed: one spelling
# of this name, and it is the run-based one.

# Does a tab apply to the loaded run? TRUE when no predicate is
# registered, and TRUE on error: failing open costs a page that says
# "no pairs", failing closed hides a page that worked.
cd_tab_applies <- function(id, cd) {
  f <- CD_TAB_APPLIES[[id]]
  if (is.null(f)) return(TRUE)
  isTRUE(tryCatch(f(cd), error = function(e) TRUE))
}

# ---------------------------------------------------------------------
# Matched phospho / total pairs.
#
# Returns a data.frame with one row per phospho reagent:
#   phospho_col, total_col, protein, site, compartment, paired, match
# Composite reagents (phosT202-ERK1_phosY204-ERK2) are matched on the set
# of proteins they report, so they pair with the matching composite total
# (ERK1_ERK2) rather than being dropped.
#
# `match` records how the total was found:
#   exact    same protein set          -- a clean phospho/total ratio
#   partial  protein sets overlap only -- usable, but the denominator
#            covers fewer proteins than the phospho reagent reports
#   none     the panel carries no total for this protein, which is
#            normal: several vendor panels ship phospho-only antibodies
#            (EGFR-Y1068, HSP27-S78, NFAT2-S237, PDPK1-S393, PKA-T197 in
#            the 25-plex used by the built-in example)
# ---------------------------------------------------------------------
# Accept any of the three things a caller is likely to be holding: the
# classification table itself, a loaded run (which carries one), or a
# bare vector of column names. Anything else is refused immediately --
# handed a run's data table by mistake, the old fall-through deparsed
# 30,000 rows into a string and regexed over it, which looks like a
# hang rather than a mistake.
.as_cls <- function(x) {
  if (is.data.frame(x) && all(c("col", "class") %in% names(x))) return(x)
  if (is.list(x) && !is.data.frame(x)) {
    if (is.data.frame(x$cls) && all(c("col", "class") %in% names(x$cls)))
      return(x$cls)
    if (!is.null(x$dt)) return(cd_classify_cols(names(x$dt)))
  }
  if (!is.character(x))
    stop("cannot work out targets from an object of class ",
         paste(class(x), collapse = "/"),
         " -- pass a loaded run, its $cls table, or a character vector ",
         "of column names.", call. = FALSE)
  cd_classify_cols(x)
}

cd_phospho_pairs <- function(cls) {
  cls <- .as_cls(cls)
  ph <- cls[cls$class == "phospho", , drop = FALSE]
  if (!nrow(ph)) return(data.frame())

  # Set of protein names a reagent reports, order-insensitive, lowercase.
  prot_key <- function(feat) {
    parts <- strsplit(feat, PHOSPHO_SPLIT, fixed = TRUE)
    vapply(parts, function(p) {
      p <- sub(PHOSPHO_RX, "\\3", p, perl = TRUE)
      paste(sort(tolower(p)), collapse = "|")
    }, character(1))
  }
  site_of <- function(feat) {
    parts <- strsplit(feat, PHOSPHO_SPLIT, fixed = TRUE)
    vapply(parts, function(p) {
      keep <- grepl(PHOSPHO_ANY_RX, p, perl = TRUE)
      paste(sub(PHOSPHO_RX, "\\1\\2", p[keep], perl = TRUE), collapse = "/")
    }, character(1))
  }

  # Totals are proteins. RNA was accepted here too, and on a panel with
  # both, phosY1068-EGFR (no total EGFR protein) was paired with the EGFR
  # transcript: a phospho-protein over an mRNA count is not a ratio of
  # anything.
  tot <- cls[cls$class == "protein", , drop = FALSE]
  tot_key <- if (nrow(tot))
    vapply(strsplit(tot$feature, PHOSPHO_SPLIT, fixed = TRUE),
           function(p) paste(sort(tolower(p)), collapse = "|"), character(1)) else character(0)

  res <- data.frame(
    phospho_col = ph$col,
    protein_key = prot_key(ph$feature),
    site        = site_of(ph$feature),
    compartment = ph$compartment,
    batch       = ph$batch,
    stringsAsFactors = FALSE
  )
  res$total_col <- NA_character_
  res$match     <- "none"
  for (i in seq_len(nrow(res))) {
    same_arm <- tot$compartment == res$compartment[i]
    # 1. same protein set, same batch -- the normal case
    j <- which(tot_key == res$protein_key[i] & same_arm &
               tot$batch == res$batch[i])
    if (!length(j))                       # 2. same protein set, any batch
      j <- which(tot_key == res$protein_key[i] & same_arm)
    if (length(j)) {
      res$total_col[i] <- tot$col[j[1]]; res$match[i] <- "exact"; next
    }
    # 3. Partial: a dual reagent whose protein set overlaps a total but is
    # not equal to it (phosS100-JunD_phosS73-cJun against JunD, where the
    # panel carries no total cJun). The ratio is still informative, but it
    # normalises a two-protein signal by one protein, so it is labelled
    # rather than presented as a clean pair.
    want <- strsplit(res$protein_key[i], "|", fixed = TRUE)[[1]]
    ov   <- vapply(strsplit(tot_key, "|", fixed = TRUE),
                   function(k) length(intersect(k, want)), integer(1))
    j <- which(ov > 0 & same_arm)
    if (length(j)) {
      j <- j[order(-ov[j])][1]
      res$total_col[i] <- tot$col[j]; res$match[i] <- "partial"
    }
  }
  res$protein <- gsub("\\|", "/", res$protein_key)
  res$paired  <- !is.na(res$total_col)
  res[order(match(res$match, c("exact", "partial", "none")),
            res$protein, res$compartment),
      c("protein", "site", "compartment", "phospho_col", "total_col",
        "paired", "match", "batch")]
}

# ---------------------------------------------------------------------
# Spatial helpers
# ---------------------------------------------------------------------
# cd_global_coords() lives in R/06_spatial.R. A second definition here,
# with a different signature, was shadowed by it and never ran.

# Split a tile id "L2R01C01S1" into its parts.
cd_tile_parse <- function(tile) {
  tile <- as.character(tile)
  m <- regmatches(tile, regexec("^L([0-9]+)R([0-9]+)C([0-9]+)S([0-9]+)$", tile))
  ok <- lengths(m) == 5L
  out <- data.frame(lane = NA_integer_, row = NA_integer_,
                    col = NA_integer_, site = NA_integer_)[rep(1, length(tile)), ]
  if (any(ok)) {
    mm <- do.call(rbind, m[ok])
    out[ok, ] <- data.frame(lane = as.integer(mm[, 2]), row = as.integer(mm[, 3]),
                            col = as.integer(mm[, 4]), site = as.integer(mm[, 5]))
  }
  rownames(out) <- NULL
  out
}

# ---------------------------------------------------------------------
# Sampling
# ---------------------------------------------------------------------
# Proportional subsample, stratified by a grouping column so no well or
# condition is lost. Returns row indices. Used for plotting only; the
# statistics always run on the full filtered set.
cd_subsample <- function(groups, n_max, seed = 1L) {
  n <- length(groups)
  if (is.na(n_max) || n <= n_max) return(seq_len(n))
  set.seed(seed)
  idx <- split(seq_len(n), groups)
  # Proportional allocation with a floor, so tiny groups stay visible.
  # Arithmetic in double: n_max * group size overflows 32-bit integer at
  # realistic run sizes (60000L * 38158L), which silently yields NA.
  sz     <- as.numeric(lengths(idx))
  target <- pmax(round(as.numeric(n_max) * sz / n), pmin(sz, 200))
  # Rescale if the floors pushed the total over the cap.
  if (sum(target) > n_max) target <- pmax(1, floor(target * n_max / sum(target)))
  target <- pmin(target, sz)
  sort(unlist(Map(function(ii, k) if (length(ii) <= k) ii else sample(ii, k),
                  idx, target), use.names = FALSE))
}

# ---------------------------------------------------------------------
# Control / perturbation helpers
# ---------------------------------------------------------------------
cd_is_control <- function(x) {
  x <- as.character(x)
  !is.na(x) & grepl(C2S_CONTROL_RX, x, perl = TRUE)
}
cd_is_undetermined <- function(x) {
  is.na(x) | as.character(x) %in% C2S_UNDETERMINED
}

# ---------------------------------------------------------------------
# Shiny helpers
# ---------------------------------------------------------------------
cd_notify <- function(msg, type = c("message", "warning", "error", "default"),
                      duration = 6, session = shiny::getDefaultReactiveDomain()) {
  type <- match.arg(type)
  if (is.null(session)) return(invisible(FALSE))
  # What the user is told goes into the console too; an error shown to
  # the user marks the action as failed in the Run status table.
  cd_console_emit(msg, switch(type, error = "FAIL", warning = "WARN", "NOTE"))
  shiny::showNotification(msg, type = type, duration = duration, session = session)
}

# A standard "nothing to show yet, and here is why" panel. Returned in
# place of a plot so a tab is never blank without an explanation.
cd_placeholder <- function(msg, title = NULL) {
  p <- ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0.15, label = msg, size = 4.1,
                      colour = "grey25", hjust = 0.5, vjust = 1, lineheight = 1.25) +
    ggplot2::xlim(-1, 1) + ggplot2::ylim(-1, 0.35) +
    ggplot2::theme_void()
  if (!is.null(title))
    p <- p + ggplot2::annotate("text", x = 0, y = 0.3, label = title, size = 5,
                               fontface = "bold", colour = "grey15")
  attr(p, "cd_placeholder") <- TRUE
  # What the panel is waiting for, in words: EXPORT_LOG.txt quotes it on
  # the item's NOT RUN line, so the log says what to press, not only that
  # the figure is missing.
  attr(p, "cd_message") <- gsub("\\s+", " ", paste(msg, collapse = " "))
  p
}

# Wrap long text for a placeholder panel.
# ---------------------------------------------------------------------
# Flatten list columns for a text export.
#
# A results table may legitimately carry a list column -- the members a
# set contributed, the leading edge of an enrichment -- and DT renders
# it fine on screen. write.csv() cannot: it stops with "unimplemented
# type 'list' in 'EncodeElement'", which is how one marker table came to
# be the single item in an export's FAILED bucket.
#
# Collapsing with "; " keeps the information in a form a spreadsheet and
# a human can both read. Nothing else is touched, so an ordinary table
# is byte-identical to what it was before.
# ---------------------------------------------------------------------
cd_flatten_list_cols <- function(d, sep = "; ") {
  if (is.null(d) || !NROW(d)) return(d)
  d <- as.data.frame(d, stringsAsFactors = FALSE)
  for (j in seq_along(d)) {
    if (is.list(d[[j]]) && !is.data.frame(d[[j]]))
      d[[j]] <- vapply(d[[j]], function(v) {
        # An element that is not atomic cannot be written as a cell.
        # Name its type rather than erroring: a table whose column
        # holds objects is a registration bug, and the CSV should say
        # so where the reader can see it.
        if (is.null(v)) return("")
        if (is.atomic(v)) return(paste(as.character(v), collapse = sep))
        sprintf("<%s>", paste(class(v), collapse = "/"))
      }, character(1))
  }
  d
}


cd_wrap <- function(x, width = 72L) paste(strwrap(x, width = width), collapse = "\n")

# ---------------------------------------------------------------------
# Clusters for display.
# ---------------------------------------------------------------------
#' The run's clusters that hold at least CLUSTER_MIN_CELLS cells, in order.
cd_cluster_levels <- function(cd) {
  cl <- tryCatch(cd$emb$clusters, error = function(e) NULL)
  if (is.null(cl)) return(character(0))
  sz <- table(as.character(cl))
  sort_clusters(names(sz)[sz >= CLUSTER_MIN_CELLS])
}
#' Every cluster id of the run -> its colour: the clusters over the floor
#' from the palette in order, every fragment and "other" grey.
cd_cluster_palette <- function(cd, name = "Okabe-Ito (colour-blind safe)") {
  cl <- tryCatch(cd$emb$clusters, error = function(e) NULL)
  if (is.null(cl)) return(character(0))
  kl <- cd_cluster_levels(cd)
  all_ids <- unique(c(levels(cl), unique(as.character(cl))))
  out <- stats::setNames(rep("grey72", length(all_ids) + 1L), c(all_ids, "other"))
  if (length(kl)) out[kl] <- cd_pal(length(kl), name)
  out
}
#' A cluster vector as drawn: fragments under the floor pooled as "other",
#' levels the run's clusters in order (not the drawn subset's, so a field
#' missing one cluster does not shift the rest), unused levels dropped.
cd_cluster_display <- function(v, cd) {
  kl <- cd_cluster_levels(cd)
  v <- as.character(v)
  v[!is.na(v) & !v %in% kl] <- "other"
  droplevels(factor(v, levels = c(kl, "other")))
}

# ---------------------------------------------------------------------
# Violins that leave out one-cell groups.
#
# A group with one cell in a panel (one cluster in one condition, say)
# has no distribution. ggplot's violin stat warns on every render when it
# meets one -- and warns again, differently, if told to keep it (drop =
# FALSE) -- so on the full example, whose neighbour graph leaves 72
# one-cell clusters, one documentation run raised 45 warnings from four
# pages. This stat removes such groups before the densities are computed,
# per panel; the box or point layer drawn with every violin still marks
# them. Where no group is too small its output is the stock violin's,
# exactly (tests/test_views.R). Every violin in the app is drawn with
# cd_geom_violin().
# ---------------------------------------------------------------------
StatCdYdensity <- ggplot2::ggproto("StatCdYdensity", ggplot2::StatYdensity,
  setup_data = function(self, data, params) {
    data <- ggplot2::ggproto_parent(ggplot2::StatYdensity, self)$setup_data(data, params)
    key <- paste(data$PANEL, data$group, sep = "\r")
    n <- table(key)
    data[key %in% names(n)[n >= 2L], , drop = FALSE]
  },
  # A layer left with no rows has nothing to compute (the parent fails on
  # an empty table).
  compute_layer = function(self, data, params, layout) {
    if (!nrow(data)) return(data[0, , drop = FALSE])
    ggplot2::ggproto_parent(ggplot2::StatYdensity, self)$compute_layer(data, params, layout)
  })

cd_geom_violin <- function(...) ggplot2::geom_violin(..., stat = StatCdYdensity)

# ---------------------------------------------------------------------
# The value of a server-drawn input -- or, until the browser has reported
# it, the default its picker shows.
#
# A picker made by renderUI exists in the browser only once its tab is
# first shown, and reports its value a moment after that. A run button
# clicked in that moment found the input NULL and refused ("no assay is
# selected") with every box ticked on screen -- found by driving the app
# in headless Firefox, where Run clustering failed one second after the
# Clustering tab opened. Shiny records which inputs the browser has sent:
# one it has not sent yet takes `default`, which must be what its picker
# selects; one it has sent empty is the user's own choice and is returned
# as it is, so unticking every box is still refused.
# ---------------------------------------------------------------------
cd_picked <- function(input, id, default) {
  v <- input[[id]]
  if (!is.null(v)) return(v)
  if (id %in% shiny::isolate(names(input))) return(v)
  default
}

# ---------------------------------------------------------------------
# Re-flow a figure's text to the width it is drawn at.
#
# Captions, subtitles and titles are wrapped when a figure is built, to a
# character count chosen for a full-width panel; drawn in a half-width
# box on a laptop, or downloaded narrow, the same lines run off the right
# edge. Here they are re-wrapped to the real width: `width_pt` is the
# drawing width in points (a Shiny plot is drawn at 72 dpi, so pixels
# are points; a download is its width in inches x 72). Text is only
# re-wrapped when its longest line would not fit, so a figure that fits
# keeps its own line breaks. A blank line is kept as a paragraph break.
#
# CD_EM_PER_CHAR is the average character width of the app's plot device
# (ragg, DejaVu Sans): 0.49 em on typical sentences, up to 0.55 em on a
# line heavy in capitals and wide letters (measured on the clustering
# sweep's caption); 0.58 leaves room for both.
# ---------------------------------------------------------------------
CD_EM_PER_CHAR <- 0.58

.cd_el_size <- function(p, el, default) {
  e <- tryCatch(p$theme[[el]], error = function(e) NULL)
  s <- if (is.null(e)) NULL else e$size
  if (is.null(s)) return(default)
  if (inherits(s, "rel")) return(as.numeric(s) * THEME_BASE_SIZE)
  as.numeric(s)
}

.cd_rewrap <- function(txt, chars) {
  if (!is.character(txt) || length(txt) != 1L || is.na(txt) || chars < 20L) return(txt)
  lines <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  if (!length(lines) || max(nchar(lines)) <= chars) return(txt)
  paras <- strsplit(txt, "\n[ \t]*\n")[[1]]
  paste(vapply(paras, function(z)
    paste(strwrap(gsub("\\s*\n\\s*", " ", z), width = chars), collapse = "\n"),
    character(1)), collapse = "\n\n")
}

cd_reflow <- function(p, width_pt = NULL) {
  if (!inherits(p, "ggplot") || inherits(p, "patchwork")) return(p)
  if (is.null(width_pt) || length(width_pt) != 1L || !is.finite(width_pt) || width_pt < 150)
    return(p)
  if (isTRUE(attr(p, "cd_placeholder"))) return(p)
  b <- THEME_BASE_SIZE
  fit <- function(size, frac = 1, bold = FALSE)
    as.integer(floor((width_pt * frac - 22) / (CD_EM_PER_CHAR * (if (bold) 1.1 else 1) * size)))
  L <- p$labels
  if (!is.null(L$caption))
    p$labels$caption <- .cd_rewrap(L$caption, fit(.cd_el_size(p, "plot.caption", b * 0.75)))
  if (!is.null(L$subtitle))
    p$labels$subtitle <- .cd_rewrap(L$subtitle, fit(.cd_el_size(p, "plot.subtitle", b * 0.9)))
  if (!is.null(L$title))
    p$labels$title <- .cd_rewrap(L$title, fit(.cd_el_size(p, "plot.title", b * 1.1), bold = TRUE))
  # An x-axis title spans the panel, not the figure: the y labels and the
  # legend take the rest, so it gets about two thirds of the width.
  if (!is.null(L$x))
    p$labels$x <- .cd_rewrap(L$x, fit(.cd_el_size(p, "axis.title.x", b), frac = 0.66))
  p
}

# Guard a reactive so a failure shows as an explanation instead of a red
# Shiny error block.
cd_try_plot <- function(expr, what = "this panel") {
  tryCatch(force(expr), error = function(e)
    cd_placeholder(cd_wrap(paste0(what, " could not be drawn.\n\n",
                                  conditionMessage(e)))))
}
