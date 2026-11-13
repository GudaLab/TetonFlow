# =====================================================================
# TetonFlow :: R/00_describe.R
#
# A column name in plain words.
#
# "Granularity_8_Actin.CP01" is precise and unreadable on a figure; the
# reader needs to know it is a morphology measure, which kind, of which
# stain, in which part of the cell. cd_feature_describe() takes column
# names (and the run's column classification, when there is one) and
# returns, per column:
#
#   Type         Morphology | Protein | Phospho | Stain intensity | RNA |
#                Unassigned reads | Guide assignment | Cell attribute
#   Family       for morphology: Shape, Intensity, Texture, Granularity,
#                Radial distribution, Location
#   Stain        the Cell Painting stain, when there is one
#   Compartment  whole cell | nucleus | cytoplasm
#   What         the measure itself, in words ("granularity at scale 8")
#   Words        "Morphology - Granularity at scale 8 - Actin stain"
#   Tag          a short type tag for strip labels: [Morph], [Protein]...
#
# Every name the loader can classify gets a description; a name that
# matches no pattern is described as itself, never dropped.
# =====================================================================

CD_TYPE_OF_CLASS <- c(morph = "Morphology", protein = "Protein", phospho = "Phospho",
                      cellpaint = "Stain intensity", rna = "RNA",
                      ambient = "Unassigned reads", assign = "Guide assignment",
                      probectrl = "Control probe", meta = "Cell attribute")
CD_TYPE_TAG <- c(Morphology = "Morph", Protein = "Protein", Phospho = "Phospho",
                 `Stain intensity` = "Stain", RNA = "RNA", `Unassigned reads` = "Unassigned",
                 `Guide assignment` = "Guide", `Control probe` = "Control", `Cell attribute` = "Cell")
CD_COMPARTMENT_WORDS <- c(cell = "whole cell", nuclear = "nucleus", cytoplasm = "cytoplasm")

# CamelCase measure names into words: "MaxFeretDiameter" -> "max Feret diameter".
.cd_camel_words <- function(x) {
  x <- gsub("([a-z0-9])([A-Z])", "\\1 \\2", x)
  x <- gsub("([A-Z]+)([A-Z][a-z])", "\\1 \\2", x)
  x <- gsub("_", " ", x, fixed = TRUE)
  w <- strsplit(x, " ", fixed = TRUE)
  vapply(w, function(v) {
    keep <- grepl("^[A-Z]{2,}$|^Feret$|^Zernike$|^Haralick$", v)  # acronyms and names
    v[!keep] <- tolower(v[!keep])
    paste(v, collapse = " ")
  }, character(1))
}

CD_TEXTURE_DIR <- c(`00` = "horizontal", `01` = "diagonal", `02` = "vertical", `03` = "anti-diagonal")

# Haralick texture measures, in words.
CD_TEXTURE_WORDS <- c(
  AngularSecondMoment = "uniformity (angular second moment)", Contrast = "contrast",
  Correlation = "correlation", Variance = "variance",
  InverseDifferenceMoment = "homogeneity (inverse difference moment)",
  SumAverage = "sum average", SumVariance = "sum variance", SumEntropy = "sum entropy",
  Entropy = "entropy", DifferenceVariance = "difference variance",
  DifferenceEntropy = "difference entropy", InfoMeas1 = "information measure 1",
  InfoMeas2 = "information measure 2")

# CellProfiler intensity measures, in words.
CD_INTENSITY_WORDS <- c(
  IntegratedIntensity = "total intensity", MeanIntensity = "mean intensity",
  StdIntensity = "intensity SD", MinIntensity = "minimum intensity",
  MaxIntensity = "maximum intensity", MedianIntensity = "median intensity",
  MADIntensity = "intensity MAD", LowerQuartileIntensity = "lower-quartile intensity",
  UpperQuartileIntensity = "upper-quartile intensity",
  IntegratedIntensityEdge = "total intensity at the cell edge",
  MeanIntensityEdge = "mean intensity at the cell edge",
  StdIntensityEdge = "intensity SD at the cell edge",
  MinIntensityEdge = "minimum intensity at the cell edge",
  MaxIntensityEdge = "maximum intensity at the cell edge",
  MassDisplacement = "offset of the intensity centre from the cell centre")

# Per-cell attributes the loader carries beside the measurements.
CD_META_WORDS <- c(
  AreaUm = "cell area (um2)", Area = "cell area (pixels)",
  NuclearAreaUm = "nuclear area (um2)", NuclearArea = "nuclear area (pixels)",
  X = "x position in the field (pixels)", Y = "y position in the field (pixels)",
  Xum = "x position in the field (um)", Yum = "y position in the field (um)",
  Tile = "imaging field", Well = "well", Cell = "cell id",
  WellLabel = "manifest label of the well")

# Phospho reagent names: "phosS473-AKT1" -> "AKT1 pS473";
# "phosT183-JNK1_phosT183-JNK2" -> "JNK1 pT183 / JNK2 pT183".
.cd_phospho_words <- function(f) {
  parts <- strsplit(f, "_", fixed = TRUE)
  vapply(parts, function(p) {
    paste(vapply(p, function(z) {
      m <- regmatches(z, regexec("^phos([STY])([0-9]+)-(.+)$", z))[[1]]
      if (length(m) == 4L) sprintf("%s p%s%s", m[4], m[2], m[3]) else z
    }, character(1)), collapse = " / ")
  }, character(1))
}

# One morphology name, given its family and stain from the classification.
.cd_morph_words <- function(col, family, stain) {
  b <- sub("\\.(CP|B)[0-9]{2}", "", col)               # drop the batch suffix
  if (!is.na(stain)) b <- sub(paste0("_", stain), "", b, fixed = TRUE)
  switch(family %||% "",
    areashape = {
      m <- sub("^AreaShape_", "", b)
      z <- regmatches(m, regexec("^Zernike_([0-9]+)_([0-9]+)$", m))[[1]]
      if (length(z) == 3L) sprintf("Zernike shape moment (%s, %s)", z[2], z[3])
      else .cd_camel_words(m)
    },
    granularity = {
      s <- sub("^Granularity_([0-9]+).*$", "\\1", b)
      sprintf("granularity at scale %s", s)
    },
    intensity = {
      m <- sub("^Intensity_", "", b)
      unname(CD_INTENSITY_WORDS[m]) %|% .cd_camel_words(sub("Intensity", " intensity", m, fixed = TRUE))
    },
    texture = {
      z <- regmatches(b, regexec("^Texture_([A-Za-z0-9]+)_([0-9]+)_([0-9]{2})_([0-9]+)$", b))[[1]]
      if (length(z) == 5L)
        sprintf("texture: %s (scale %s, %s)", unname(CD_TEXTURE_WORDS[z[2]]) %|% .cd_camel_words(z[2]),
                z[3], unname(CD_TEXTURE_DIR[z[4]]) %|% paste("direction", z[4]))
      else paste("texture:", .cd_camel_words(sub("^Texture_", "", b)))
    },
    radialdistribution = {
      z <- regmatches(b, regexec("^RadialDistribution_([A-Za-z]+)_([0-9]+)of([0-9]+)$", b))[[1]]
      tmpl <- c(FracAtD = "share of signal in ring %s of %s",
                MeanFrac = "mean fractional intensity in ring %s of %s",
                RadialCV = "variation around ring %s of %s")
      if (length(z) == 4L)
        sprintf("radial distribution: %s (centre to edge)",
                sprintf(if (z[2] %in% names(tmpl)) tmpl[[z[2]]] else
                          paste(.cd_camel_words(z[2]), "in ring %s of %s"), z[3], z[4]))
      else paste("radial distribution:", .cd_camel_words(sub("^RadialDistribution_", "", b)))
    },
    location = {
      z <- regmatches(b, regexec("^Location_([A-Za-z]+)_([XYZ])$", b))[[1]]
      what <- c(MaxIntensity = "brightest pixel", CenterMassIntensity = "intensity-weighted centre",
                Center = "centre")
      if (length(z) == 3L) sprintf("location: %s, %s", what[z[2]] %||% .cd_camel_words(z[2]), z[3])
      else paste("location:", .cd_camel_words(sub("^Location_", "", b)))
    },
    .cd_camel_words(b))
}

#' Plain-words description of columns. `cd` supplies the classification;
#' without it the names are classified on the spot.
cd_feature_describe <- function(cols, cd = NULL) {
  cols <- as.character(cols)
  if (!length(cols)) return(data.frame(Column = character(0), Type = character(0),
                                       Family = character(0), Stain = character(0),
                                       Compartment = character(0), What = character(0),
                                       Words = character(0), Tag = character(0)))
  # Normalised "assay:target" names (markers, autocorrelation) carry the
  # assay in front of the column.
  base <- sub("^[a-z]+:", "", cols)
  cls <- if (!is.null(cd$cls)) cd$cls else cd_classify_cols(unique(base))
  i <- match(base, cls$col)
  miss <- is.na(i)
  if (any(miss)) {
    extra <- cd_classify_cols(unique(base[miss]))
    cls <- rbind(cls[, intersect(names(cls), names(extra)), drop = FALSE],
                 extra[, intersect(names(cls), names(extra)), drop = FALSE])
    i <- match(base, cls$col)
  }
  cl <- cls[i, , drop = FALSE]
  type <- unname(CD_TYPE_OF_CLASS[cl$class])
  type[is.na(type)] <- "Cell attribute"
  fam <- ifelse(!is.na(cl$family) & cl$family %in% names(MORPH_FAMILY_LABEL),
                MORPH_FAMILY_LABEL[cl$family], NA_character_)
  stain <- cl$channel
  # Stain totals carry the stain as their target: "Nucleus.CP01".
  is_cp <- !is.na(cl$class) & cl$class == "cellpaint"
  stain[is_cp & is.na(stain)] <- cl$feature[is_cp & is.na(stain)]
  comp <- unname(CD_COMPARTMENT_WORDS[cl$compartment %||% "cell"])
  comp[is.na(comp)] <- "whole cell"
  what <- vapply(seq_along(base), function(j) {
    k <- cl$class[j]
    if (identical(k, "morph")) .cd_morph_words(base[j], cl$family[j], cl$channel[j])
    else if (identical(k, "phospho")) .cd_phospho_words(cl$feature[j])
    else if (identical(k, "protein") || identical(k, "rna"))
      gsub("_", "/", cl$feature[j], fixed = TRUE)
    else if (identical(k, "cellpaint")) "total stain signal"
    else if (identical(k, "ambient")) "reads not assigned to any target"
    else if (identical(k, "probectrl"))
      if (grepl("^NSB", cl$feature[j])) sprintf("non-specific-binding control probe %s", sub("^NSB_", "", cl$feature[j]))
      else sprintf("positive control probe (%s)", sub("_[0-9]+$", "", cl$feature[j]))
    else if (identical(k, "assign")) .cd_camel_words(sub("\\..*$", "", base[j]))
    else unname(CD_META_WORDS[base[j]]) %|% base[j]
  }, character(1))
  words <- vapply(seq_along(base), function(j) {
    parts <- switch(type[j],
      Morphology = c("Morphology", paste0(toupper(substr(what[j], 1, 1)), substring(what[j], 2)),
                     if (!is.na(stain[j])) paste(stain[j], "stain")),
      Protein = c("Protein", what[j], comp[j]),
      RNA = c("RNA", what[j], comp[j]),
      Phospho = c("Phospho", what[j], comp[j]),
      `Stain intensity` = c("Stain intensity", paste(stain[j], "stain"), paste(what[j], "in the", comp[j])),
      `Unassigned reads` = c("Unassigned reads", what[j], comp[j]),
      `Control probe` = c("Control probe", what[j], comp[j]),
      c(type[j], what[j]))
    paste(parts[nzchar(parts)], collapse = " - ")
  }, character(1))
  data.frame(Column = cols, Type = type, Family = fam, Stain = stain,
             Compartment = comp, What = what, Words = words,
             Tag = unname(CD_TYPE_TAG[type]), stringsAsFactors = FALSE)
}

CD_STAIN_SHORT <- c(Nucleus = "Nucleus", `Cell-Membrane` = "Membrane", Actin = "Actin",
                    Mitochondria = "Mito", `Endoplasmic-Reticulum` = "ER",
                    `Golgi-Apparatus` = "Golgi")

#' A compact one-line label: "Nucleus: lower-quartile intensity [Morph]",
#' "AKT1 pS473, nucleus [Phospho]". A texture keeps its measure and scale
#' and drops its direction and the textbook name in brackets -- the full
#' description is cd_feature_describe()'s. `tag`: where the type tag goes
#' ("end" lines tags up at a y axis; "start" leads a strip; "none").
cd_feature_short <- function(cols, cd = NULL, tag = c("end", "start", "none")) {
  tag <- match.arg(tag)
  d <- cd_feature_describe(cols, cd)
  w <- d$What
  w <- sub("^texture: (.*) \\(scale ([0-9]+), [a-z-]+\\)$", "texture \\1, scale \\2", w)
  w <- sub("^(texture [a-z]+) \\([^)]*\\)", "\\1", w)
  w <- sub("^radial distribution: ", "radial ", w)
  w <- sub(" \\(centre to edge\\)$", "", w)
  w <- sub("mean fractional intensity", "mean fraction", w, fixed = TRUE)
  w <- sub("^offset of the intensity centre from the cell centre$", "intensity offset from centre", w)
  w <- sub("^share of signal", "signal share", w)
  st <- ifelse(is.na(d$Stain), NA_character_,
               ifelse(d$Stain %in% names(CD_STAIN_SHORT), CD_STAIN_SHORT[d$Stain], d$Stain))
  body <- ifelse(d$Type == "Morphology",
                 ifelse(is.na(st), w, paste0(st, ": ", w)),
          ifelse(d$Type == "Stain intensity",
                 paste0(st, " stain total, ", d$Compartment),
                 paste0(w, ", ", d$Compartment)))
  body <- paste0(toupper(substr(body, 1, 1)), substring(body, 2))
  switch(tag, end = paste0(body, " [", d$Tag, "]"),
         start = paste0("[", d$Tag, "] ", body), none = body)
}

#' What a set of features is made of, in one phrase: "6 features: 4
#' morphology (Intensity 2, Texture 2; Actin and Nucleus stains), 2
#' protein".
cd_feature_mix <- function(cols, cd = NULL) {
  d <- cd_feature_describe(cols, cd)
  if (!nrow(d)) return("no features")
  and_list <- function(x) if (length(x) <= 1L) x else
    paste(paste(utils::head(x, -1L), collapse = ", "), "and", utils::tail(x, 1L))
  parts <- vapply(unique(d$Type), function(t) {
    s <- d[d$Type == t, , drop = FALSE]
    extra <- if (t == "Morphology") {
      f <- table(factor(s$Family, levels = unique(s$Family)))
      st <- unique(stats::na.omit(s$Stain))
      paste0(" (", paste(names(f), f, collapse = ", "),
             if (length(st)) paste0("; ", and_list(st), if (length(st) > 1L) " stains" else " stain") else "",
             ")")
    } else if (t %in% c("Protein", "Phospho", "RNA", "Stain intensity")) {
      paste0(" (", and_list(unique(s$Compartment)), ")")
    } else ""
    sprintf("%d %s%s", nrow(s), tolower(t), extra)
  }, character(1))
  # One type: "6 morphology features (...)"; several: "8 features: 6
  # morphology (...); 2 protein (...)".
  parts <- unname(parts)
  if (length(parts) == 1L)
    return(sub("^([0-9]+) ([a-z ]+?)( \\(|$)",
               paste0("\\1 \\2 feature", if (nrow(d) == 1L) "" else "s", "\\3"), parts))
  sprintf("%d features: %s", nrow(d), paste(parts, collapse = "; "))
}

#' Strip labels: the compact label with its type tag first, wrapped to
#' `width` characters counting the tag.
cd_feature_strip <- function(cols, cd = NULL, width = 28L) {
  vapply(cd_feature_short(cols, cd, tag = "start"), function(s)
    paste(strwrap(s, width = width), collapse = "\n"), character(1), USE.NAMES = FALSE)
}
