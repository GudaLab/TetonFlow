# =====================================================================
# TetonFlow :: R/03_markers.R
#
# Which targets mark a group of cells, whether a signalling module is
# over-represented among them, and a per-cell score for a module.
#
# Three things about a cytoprofiling panel drive every choice here, and
# they are the reasons this file does not simply wrap a single-cell
# RNA toolkit:
#
#   1. The panel is small and targeted -- tens of probes chosen for one
#      pathway map, not twenty thousand transcripts. A rank-based
#      competitive test over such a panel is meaningful; an
#      over-representation test against a whole-transcriptome
#      background is not, because the background does not exist. So
#      the primary set statistic is competitive (set members' effect
#      sizes against the rest of the panel) and the Fisher count test
#      is reported beside it as the coarser secondary.
#
#   2. Values are stain intensities, not counts. A log fold-change of a
#      background-subtracted intensity is not interpretable, and after
#      CLR or Pearson residuals it is not even positive. The effect
#      size is therefore AUC -- the probability that a cell drawn from
#      the group exceeds a cell drawn from the rest -- which is
#      scale-free and unchanged by any monotone normalisation.
#
#   3. Cells in a well are not independent. A per-cell test over 10^5
#      cells returns p = 0 for almost everything, which is why marker
#      tables from such tools are ranked on effect size and their
#      p-values quietly ignored. Both tests are offered here: the
#      conventional per-cell rank-sum, and a well-paired signed-rank
#      that treats the well as the replicate. The second is the honest
#      one when a claim is about the condition rather than about these
#      particular cells, and the module says so on the panel.
# =====================================================================


# ---------------------------------------------------------------------
# Built-in signalling modules.
#
# Defined by target name, never by column name, so a set keeps working
# whichever assay a probe lands in and whether or not the run carries
# the nuclear compartment. Matching is tolerant (see .cd_tkey), so
# "pS473-AKT1", "phosS473-AKT1" and "p-AKT1 S473" all find the same
# probe.
#
# The groupings are the canonical cascade memberships for these
# proteins -- the panel is a signalling panel and these are the arms it
# was built to read. Sets are deliberately small and non-exhaustive: a
# set exists here only if the panel carries enough of its members for
# the competitive test to mean anything.
# ---------------------------------------------------------------------
CD_SIGNATURES <- list(
  mapk_erk = list(
    label = "MAPK / ERK cascade",
    note  = "Receptor-to-nucleus growth signalling arm.",
    targets = c("phosY1068-EGFR", "RAF1", "phosS259-Raf1", "MEK1",
                "phosS298-MEK1", "ERK1_ERK2",
                "phosT202-ERK1_phosY204-ERK2")),
  pi3k_akt = list(
    label = "PI3K / AKT / mTOR",
    note  = "Survival and growth arm downstream of PDPK1.",
    targets = c("AKT1", "phosS473-AKT1", "phosS393-PDPK1")),
  stress_sapk = list(
    label = "Stress-activated (p38 / JNK)",
    note  = "TAK1-p38-JNK stress arm, with the HSP27 readout.",
    targets = c("TAK1", "phosS439-TAK1", "p38", "phosT180-p38",
                "JNK1_JNK2_JNK3",
                "phosT183-JNK1_phosT183-JNK2_phosT221-JNK3",
                "phosS78-HSP27")),
  dna_damage = list(
    label = "DNA damage response",
    note  = "ATM-Chk1-p53 axis.",
    targets = c("ATM", "phosS1981-ATM", "Chk1", "phosS317-Chk1",
                "p53", "phosS46-p53")),
  cell_cycle_g1s = list(
    label = "Cell cycle G1/S",
    note  = "CDK4/CDK2-Rb restriction point and its p27 brake.",
    targets = c("CDK4", "CDK2", "phosY15-CDK2", "Rb", "phosS807-Rb",
                "p27", "phosS10-p27")),
  mitotic = list(
    label = "Mitotic",
    note  = "CDK1 and Plk1; high in cells in or near division.",
    targets = c("CDK1", "Plk1", "phosT210-Plk1")),
  ap1_immediate = list(
    label = "AP-1 / immediate early",
    note  = "Fos-Jun-Myc transcriptional response.",
    targets = c("cFOS", "phosS32-cFos", "JunD",
                "phosS100-JunD_phosS73-cJun", "cMyc", "phosS62-cMyc")),
  creb_pka = list(
    label = "PKA / CREB",
    note  = "Cyclic-AMP arm.",
    targets = c("phosT197-PKA", "CREB", "phosS133-CREB")),
  tgfb_smad = list(
    label = "TGF-beta / SMAD",
    note  = "Smad2 and its activating phosphorylation.",
    targets = c("Smad2", "phosS467-Smad2")),
  proteostasis = list(
    label = "Chaperone / proteostasis",
    note  = "Heat-shock chaperones.",
    targets = c("HSP60", "HSP70", "phosS78-HSP27")),
  survival = list(
    label = "Apoptotic balance",
    note  = "Bcl2 against the p53 arm.",
    targets = c("Bcl2", "p53", "phosS46-p53")),
  calcium_nfat = list(
    label = "Calcium / NFAT",
    note  = "NFAT2 activation site.",
    targets = c("phosS237-NFAT2", "CREB", "phosS133-CREB")),
  organelle = list(
    label = "Organelle mass (Cell Painting)",
    note  = "Mitochondrial, ER and Golgi stain mass together.",
    targets = c("Mitochondria", "Endoplasmic-Reticulum",
                "Golgi-Apparatus")),
  cytoskeleton = list(
    label = "Cytoskeleton and membrane",
    note  = "Actin and membrane stain against nuclear stain.",
    targets = c("Actin", "Cell-Membrane", "Nucleus"))
)


# ---------------------------------------------------------------------
# Tolerant target key.
#
# A user typing a set by hand will write pAKT1, p-AKT1, phosAKT1 or
# AKT1_p; a panel written by an instrument writes phosS473-AKT1. The
# key strips the phospho prefix spelling and all punctuation and case,
# so those meet. It deliberately keeps the site (S473) -- a set that
# names a site means that site.
# ---------------------------------------------------------------------
.cd_tkey <- function(x) {
  x <- tolower(as.character(x))
  x <- gsub("^(phospho|phos|p)[-_ ]?(?=[sty][0-9])", "p", x, perl = TRUE)
  x <- gsub("[^a-z0-9]", "", x)
  x
}

#' Map wanted target names onto feature columns.
#'
#' @param features character, feature ids as produced by
#'   cd_feature_matrix ("assay:target") or bare target names.
#' @param wanted character, target names from a signature set.
#' @return the matching subset of `features`, in panel order.
# ---------------------------------------------------------------------
# Antibody name -> HGNC symbol.
#
# A cytoprofiling panel is named after its antibodies, not its genes:
# "p53", "MEK1", "Rb", "Chk1", "HSP70". Reference collections -- MSigDB,
# Reactome, the curated pathway sets in R/00_config.R -- are named after
# genes: TP53, MAP2K1, RB1, CHEK1, HSPA1A. Without this table an MSigDB
# set intersects the panel at near zero and the scores that come out are
# noise that looks like data.
#
# Only names that differ from the symbol are listed; anything absent is
# taken as already being a symbol (AKT1, ATM, CDK1, EGFR, PLK1, SMAD2).
# Keys are normalised by .cd_tkey, so case and punctuation do not matter.
# ---------------------------------------------------------------------
CD_TARGET_GENES <- c(
  creb = "CREB1",  mek1 = "MAP2K1", p38  = "MAPK14",
  jnk1 = "MAPK8",  jnk2 = "MAPK9",  jnk3 = "MAPK10",
  cmyc = "MYC",    p53  = "TP53",   tak1 = "MAP3K7",
  erk1 = "MAPK3",  erk2 = "MAPK1",  cfos = "FOS",
  cjun = "JUN",    p27  = "CDKN1B", chk1 = "CHEK1",
  rb   = "RB1",    hsp60 = "HSPD1", hsp70 = "HSPA1A",
  hsp27 = "HSPB1", pka  = "PRKACA", nfat2 = "NFATC1",
  p65  = "RELA",   ikba = "NFKBIA", gsk3b = "GSK3B",
  bcatenin = "CTNNB1", p21 = "CDKN1A", mtor = "MTOR",
  s6 = "RPS6",     s6k = "RPS6KB1", foxo3a = "FOXO3",
  parp = "PARP1",  h2ax = "H2AX",   histoneh3 = "H3-3A")

# Gene symbol(s) behind one target name. A phospho form belongs to its
# own gene ("phosS473-AKT1" is AKT1), and a probe that cannot resolve one
# protein carries every protein it sees ("ERK1_ERK2" is MAPK3 and MAPK1).
.cd_gene_of <- function(x) {
  y <- sub("^(phospho|phos|p)[-_ ]?[STY][0-9]+[-_ ]?", "", x,
           ignore.case = TRUE)
  a <- unname(CD_TARGET_GENES[.cd_tkey(y)])
  ifelse(is.na(a), toupper(y), a)
}

# One character vector of gene symbols per feature, aligned with
# `features`. Morphology channels are stains, not proteins -- Actin is
# phalloidin over every actin isoform, "Nucleus" is a dye -- so they
# carry no symbol and never join a gene-symbol set.
cd_feature_genes <- function(cd, features) {
  if (!length(features)) return(list())
  lab <- cd_feature_labels(cd, features)
  asy <- sub(":.*$", "", features)
  lapply(seq_along(features), function(i) {
    if (identical(asy[i], "cellpaint")) return(character(0))
    unique(.cd_gene_of(strsplit(lab[i], "_", fixed = TRUE)[[1]]))
  })
}

# Display/lookup name for each feature id. A feature id is
# "assay:rawcolumn", and the raw column is the instrument's own name --
# "AKT1.B05", "phosS473-AKT1.B05", "Actin_Nuclear.CP02". The target name
# lives in the run's column classification, so that is what we ask; the
# suffix-strip is only a fallback for features whose column is unknown.
# Where two features carry the same target name -- one protein read in
# two compartments -- the raw column comes back instead: it is unique by
# construction, and an ambiguous label is worse than a long one.
#' Feature ids of the named assays, in "assay:target" form.
#'
#' The id carries its assay because the same target is measured by more
#' than one assay in a cytoprofiling panel (total and phospho, say), and
#' a bare target name would silently pool them.
cd_assay_features <- function(cd, assays = NULL) {
  if (!cd_has_norm(cd)) return(character(0))
  a <- assays %||% names(cd$norm$assays)
  a <- intersect(a, names(cd$norm$assays))
  unlist(lapply(a, function(x)
    paste0(x, ":", cd$norm$assays[[x]]$targets)), use.names = FALSE)
}

cd_feature_labels <- function(cd, features) {
  raw <- sub("^[^:]*:", "", features)
  lab <- raw
  if (!is.null(cd) && !is.null(cd$cls)) {
    hit <- cd_target_name(cd$cls)[raw]
    lab <- ifelse(is.na(hit), raw, unname(hit))
  }
  dup <- lab %in% unique(lab[duplicated(lab)])
  ifelse(dup, raw, lab)
}

# Features whose target name matches any of `wanted`. `labels` is the
# target name per feature (see cd_feature_labels); without it the assay
# prefix is stripped, which is right only when feature ids were built
# from bare target names. `genes` (see cd_feature_genes) adds a second
# route: a set named in gene symbols matches through it, so one set list
# can be written in either vocabulary.
cd_match_features <- function(features, wanted, labels = NULL,
                              genes = NULL) {
  if (!length(features) || !length(wanted)) return(character(0))
  tgt <- if (is.null(labels)) sub("^[^:]*:", "", features) else labels
  # labels and genes are per-feature and must stay that way: the two
  # hit vectors below are combined element-by-element, so a length
  # mismatch would recycle and quietly match the wrong features rather
  # than fail. Say which one drifted instead.
  if (length(tgt) != length(features) ||
      (!is.null(genes) && length(genes) != length(features)))
    stop(sprintf(paste("cd_match_features: %d feature(s) but %d label(s)",
                       "and %d gene entr(ies) -- these must be",
                       "per-feature and computed from the same vector"),
                 length(features), length(tgt), length(genes %||% tgt)))
  hit <- .cd_tkey(tgt) %in% .cd_tkey(wanted)
  if (!is.null(genes)) {
    w <- unique(toupper(wanted))
    hit <- hit | vapply(genes, function(g) any(g %in% w), logical(1))
  }
  features[hit]
}

#' Built-in signature sets restricted to what a run actually carries.
#'
#' A set is dropped rather than reported short: a "MAPK cascade" score
#' computed from one of seven members is not a cascade score, and
#' silently letting it through is how a module score becomes a single
#' probe wearing a pathway's name.
#'
#' @param features feature ids available for scoring.
#' @param min_size smallest usable set.
#' @param sets named list of list(label, targets, note); defaults to
#'   the built-in catalogue.
#' @return named list of list(label, note, features, targets, dropped).
cd_signature_list <- function(features, min_size = 2L,
                              sets = CD_SIGNATURES, labels = NULL,
                              genes = NULL) {
  lab <- if (is.null(labels)) sub("^[^:]*:", "", features) else labels
  out <- lapply(sets, function(s) {
    f <- cd_match_features(features, s$targets, labels = lab, genes = genes)
    if (length(f) < min_size) return(NULL)
    # Which members the panel does not carry, asked one member at a time
    # so that a gene-symbol hit counts as carried. Reported, not hidden:
    # a 200-gene hallmark set scored on four targets is a different
    # quantity from the same set scored on all 200.
    got <- vapply(s$targets, function(tt) length(cd_match_features(
      features, tt, labels = lab, genes = genes)) > 0L, logical(1))
    list(label = s$label %||% "", note = s$note %||% "",
         features = f, targets = s$targets, dropped = s$targets[!got])
  })
  out[!vapply(out, is.null, logical(1))]
}

# ---------------------------------------------------------------------
# MSigDB collections, intersected against the panel.
#
# Requires msigdbr (and msigdbdf, which carries the data). Sets come back
# in the same shape as CD_SIGNATURES so every consumer is unchanged. The
# result is cached per collection because the lookup costs seconds and
# the panel does not change between calls.
# ---------------------------------------------------------------------
# Members a gene-symbol collection must actually measure before it is
# worth scoring. Two of 200 is a coin flip dressed as a pathway.
CD_SET_MIN_EXTERNAL <- 3L

# The curated pathway sets from R/00_config.R in set shape.
cd_curated_sets <- function(sets = CURATED_SETS) {
  out <- lapply(names(sets), function(nm) list(
    label = nm, note = "curated pathway set", targets = toupper(sets[[nm]])))
  names(out) <- names(sets)
  out
}

# Set sources offered in the UI. MSigDB needs msigdbr and its data
# package; where they are absent the option is not shown at all rather
# than shown and failing.
cd_set_sources <- function() {
  ch <- c("Panel signalling map" = "builtin",
          "Curated pathways" = "curated")
  if (isTRUE(CD_HAS[["msigdbr"]]) && isTRUE(CD_HAS[["msigdbdf"]]))
    ch <- c(ch, "MSigDB hallmark" = "hallmark",
                "MSigDB Reactome" = "reactome")
  c(ch, "Type or paste my own" = "text", "Upload a .gmt file" = "gmt")
}

.cd_msig_cache <- new.env(parent = emptyenv())

cd_msigdb_sets <- function(collection = "H", subcollection = NULL,
                           species = "Homo sapiens") {
  if (!isTRUE(CD_HAS[["msigdbr"]]))
    cd_stop("msigdbr is not installed, so MSigDB collections are not available.")
  key <- paste(species, collection, subcollection %||% "", sep = "|")
  if (!is.null(.cd_msig_cache[[key]])) return(.cd_msig_cache[[key]])
  d <- tryCatch(
    msigdbr::msigdbr(species = species, collection = collection,
                     subcollection = subcollection),
    error = function(e) cd_stop(paste(
      "MSigDB lookup failed:", conditionMessage(e),
      "-- the msigdbdf data package may be missing.")))
  d <- d[!is.na(d$gene_symbol) & nzchar(d$gene_symbol), ]
  sp <- split(toupper(d$gene_symbol), d$gs_name)
  out <- lapply(names(sp), function(nm) list(
    label = .cd_msig_label(nm), note = nm, targets = unique(sp[[nm]])))
  names(out) <- names(sp)
  .cd_msig_cache[[key]] <- out
  out
}

# "HALLMARK_P53_PATHWAY" -> "P53 pathway"; the raw id is kept as the note.
.cd_msig_label <- function(x) {
  y <- sub("^(HALLMARK|REACTOME|KEGG[A-Z_]*|GOBP|WP|BIOCARTA|PID)_", "", x)
  y <- gsub("_", " ", y)
  paste0(substring(y, 1, 1), tolower(substring(y, 2)))
}

#' Parse user-supplied sets from GMT or plain text.
#'
#' Accepts a GMT file (name, description, then members, tab separated)
#' or free text with one set per line as "Name: a, b, c". Both are
#' common enough that guessing between them is friendlier than asking.
#'
#' @return named list of list(label, targets) -- unmatched to any run.
cd_parse_sets <- function(x, is_path = FALSE) {
  lines <- if (isTRUE(is_path)) readLines(x, warn = FALSE) else
    strsplit(as.character(x), "\r?\n")[[1]]
  lines <- trimws(lines)
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  if (!length(lines)) return(list())
  out <- lapply(lines, function(ln) {
    if (grepl("\t", ln)) {
      p <- strsplit(ln, "\t", fixed = TRUE)[[1]]
      if (length(p) < 3L) return(NULL)
      list(label = p[1], note = p[2],
           targets = trimws(p[-(1:2)]))
    } else {
      p <- strsplit(ln, ":", fixed = TRUE)[[1]]
      if (length(p) < 2L) return(NULL)
      list(label = trimws(p[1]), note = "user set",
           targets = trimws(strsplit(paste(p[-1], collapse = ":"),
                                     "[,;|]")[[1]]))
    }
  })
  out <- out[!vapply(out, is.null, logical(1))]
  out <- lapply(out, function(s) {
    s$targets <- s$targets[nzchar(s$targets)]; s
  })
  out <- out[vapply(out, function(s) length(s$targets) > 0L, logical(1))]
  if (length(out))
    names(out) <- cd_safe_name(vapply(out, `[[`, character(1), "label"))
  out
}


# ---------------------------------------------------------------------
# Grouping variables a marker test can use.
#
# Taken from the embedding frame so the choices always match what the
# clustering tab has drawn, and filtered on cardinality: a grouping
# with one level has nothing to compare, and one with a level per cell
# (a coordinate, a count) is not a grouping at all.
# ---------------------------------------------------------------------
# "Cell state (annotated)" is the label the Cell state annotation page
# applies (the cellstate column), offered once labels have been applied:
# every page that groups cells can then work on the cluster ids or on the
# annotated names.
CD_MARKER_GROUPS <- c("Cluster" = "Cluster", "Cell state (annotated)" = "cellstate",
                      "Condition" = "Group",
                      "Well" = "Well", "Guide / target" = "Guide",
                      "Replicate" = "Replicate")

#' A grouping's name as the menus show it ("cellstate" -> "Cell state
#' (annotated)").
cd_group_label <- function(key) {
  k <- as.character(key %||% "")[1]
  lab <- names(CD_MARKER_GROUPS)[match(k, CD_MARKER_GROUPS)]
  if (length(lab) && !is.na(lab)) lab else k
}

#' The value a re-drawn grouping menu keeps: the user's choice while the
#' run still offers it, otherwise `default`.
cd_keep_choice <- function(current, choices, default = "Cluster") {
  if (!is.null(current) && length(current) && current[1] %in% choices) current[1]
  else if (default %in% choices) default else unname(choices[1])
}

cd_marker_group_choices <- function(cd, max_levels = 60L) {
  d <- cd_emb_df(cd, max_cells = 20000L)
  if (is.null(d)) return(CD_MARKER_GROUPS[1])
  keep <- vapply(CD_MARKER_GROUPS, function(v) {
    if (!v %in% names(d)) return(FALSE)
    u <- unique(d[[v]][!is.na(d[[v]])])
    length(u) > 1L && length(u) <= max_levels
  }, logical(1))
  if (!any(keep)) CD_MARKER_GROUPS[1] else CD_MARKER_GROUPS[keep]
}

#' The grouping vector for the embedded cells.
.cd_group_vec <- function(cd, group = "Cluster") {
  e <- cd$emb
  if (identical(group, "Cluster")) return(e$clusters)
  # The annotated cell states (Cell state annotation > Apply labels to the
  # run), listed in the order of the groups they were given to.
  if (identical(group, "cellstate")) {
    if (!"cellstate" %in% names(cd$dt)) return(NULL)
    v <- as.character(cd$dt$cellstate[e$cells])
    if (all(is.na(v))) return(NULL)
    u <- unique(v[!is.na(v)])
    m <- unique(unname(as.character(cd$annot$map %||% character(0))))
    return(factor(v, levels = c(intersect(m, u), sort(setdiff(u, m)))))
  }
  w  <- as.data.frame(cd$wells)
  wi <- match(as.character(cd$dt$Well[e$cells]), w$Well)
  v <- switch(group,
    Well      = as.character(cd$dt$Well[e$cells]),
    Group     = as.character(w$Group[wi]),
    Condition = as.character(w$WellLabel[wi]),
    Replicate = as.character(w$Replicate[wi]),
    Guide     = { g <- cd_guide_col(cd)
                  if (is.null(g)) NULL else
                    cd_guide_label(cd$dt[[g]][e$cells]) },
    NULL)
  if (is.null(v)) return(NULL)
  factor(v, levels = sort(unique(v[!is.na(v)])))
}


# ---------------------------------------------------------------------
# Per-feature tie correction for the rank-sum variance.
#
# Without it the variance is overstated wherever a probe reads zero in
# many cells -- which in this data is most probes -- and every p-value
# drifts conservative by an amount nobody can see.
# ---------------------------------------------------------------------
.cd_tiesum <- function(r) {
  t <- rle(sort(r))$lengths
  sum(t^3 - t)
}

#' One-vs-rest marker test across a grouping.
#'
#' @param cd the analysis object, clustered.
#' @param group name of the grouping variable (see CD_MARKER_GROUPS).
#' @param assays assays to draw features from; default all normalised.
#' @param mode "cell" for the per-cell rank-sum, "well" for the
#'   well-paired signed-rank.
#' @param min_cells smallest group to test.
#' @param min_well_cells cells a well must carry on each side of the
#'   contrast to contribute a pair in well mode.
#' @return data.table, one row per group x feature, with an "attr"
#'   record of what was run. Descriptive columns (AUC, Delta, PctHi)
#'   are always per cell; only the p-value follows `mode`.
# The rank-sum core, on a plain cells x features matrix. Both the
# marker page and the morphology page ask the same question -- "is this
# feature higher in this group than in the rest of the cells" -- so the
# ranking, the tie correction and the AUC live here once instead of
# twice. It takes a matrix rather than a cd object precisely so the
# morphology page can use it: those features never enter a count-based
# normalisation, so they can never come from cd_feature_matrix().
#
# Returns one row per group x feature carrying the effect size (AUC)
# and the raw p. FDR is deliberately left to the caller, because the
# family of tests being corrected over differs between them.
.cd_ranksum <- function(X, g, min_cells = 20L, progress = NULL) {
  N <- nrow(X); F <- ncol(X)
  ok <- !is.na(g)
  sz <- table(g[ok])
  use <- names(sz)[sz >= min_cells]
  if (!length(use))
    cd_stop("no group reaches ", min_cells, " cells")
  if (length(use) < length(sz))
    cd_note(progress, sprintf("%d group(s) below %d cells skipped",
                              length(sz) - length(use), min_cells))

  cd_note(progress, sprintf("ranking %d feature(s) over %s cell(s)",
                            F, cd_n(N)))
  R <- matrixStats::colRanks(X, ties.method = "average",
                             preserveShape = TRUE)
  dimnames(R) <- dimnames(X)
  tie <- vapply(seq_len(F), function(j) .cd_tiesum(R[, j]), numeric(1))
  med <- matrixStats::colMedians(X, na.rm = TRUE)
  above <- sweep(X, 2L, med, ">")

  res <- vector("list", length(use))
  for (i in seq_along(use)) {
    gi <- which(ok & g == use[i])
    n1 <- length(gi); n0 <- N - n1
    cd_note(progress, sprintf("group %s (%s cells)", use[i], cd_n(n1)))

    r1 <- colSums(R[gi, , drop = FALSE])
    U  <- r1 - n1 * (n1 + 1) / 2
    auc <- U / (n1 * n0)
    sd_u <- sqrt(n1 * n0 / 12 * ((N + 1) - tie / (N * (N - 1))))
    z <- ifelse(sd_u > 0, (U - n1 * n0 / 2) / sd_u, 0)
    p_cell <- 2 * stats::pnorm(-abs(z))

    m1 <- colMeans(X[gi, , drop = FALSE])
    m0 <- (colSums(X) - colSums(X[gi, , drop = FALSE])) / n0
    a1 <- colMeans(above[gi, , drop = FALSE])
    a0 <- (colSums(above) - colSums(above[gi, , drop = FALSE])) / n0

    res[[i]] <- data.table::data.table(
      Group = use[i], Feature = colnames(X),
      AUC = auc, Delta = m1 - m0, Mean = m1, MeanRest = m0,
      PctAbove = a1, PctAboveRest = a0,
      Cells = n1, CellsRest = n0, p = p_cell)
  }
  out <- data.table::rbindlist(res)
  attr(out, "groups") <- use
  out
}

cd_marker_test <- function(cd, group = "Cluster", assays = NULL,
                           mode = c("cell", "well"), min_cells = 20L,
                           min_well_cells = 10L, progress = NULL) {
  mode <- match.arg(mode)
  stopifnot(cd_has_emb(cd))
  g <- .cd_group_vec(cd, group)
  if (is.null(g)) cd_stop("grouping '", group, "' is not available")

  cd_note(progress, "assembling the feature matrix")
  # scale = FALSE: the test is on the normalised values, not on z
  # scores. AUC is invariant to the scaling, but Delta and PctHi are
  # not, and a delta in z units is not a quantity anyone can report.
  # cd_feature_matrix has already dropped constant columns, so a
  # rank-sum here never sees a feature with no spread.
  X <- cd_feature_matrix(cd, assays, rows = cd$emb$rows, scale = FALSE)
  if (!ncol(X)) cd_stop("no usable feature in the selected assay(s)")
  N <- nrow(X); F <- ncol(X)

  ok <- !is.na(g)
  out <- .cd_ranksum(X, g, min_cells = min_cells, progress = progress)
  use <- attr(out, "groups")

  # --- the well-paired alternative ----------------------------------
  if (identical(mode, "well")) {
    cd_note(progress, "pairing each contrast within wells")
    well <- as.character(cd$dt$Well[cd$emb$cells])
    pw <- .cd_well_pairs(X, well, g, ok, use, min_well_cells)
    out <- merge(out, pw, by = c("Group", "Feature"), all.x = TRUE,
                 sort = FALSE)
    out[, p := p_well]
    out[, c("p_well") := NULL]
  } else {
    out[, Wells := NA_integer_]
    out[, DeltaWell := NA_real_]
  }

  out[, padj := stats::p.adjust(p, method = "BH"), by = Group]
  data.table::setorder(out, Group, -AUC)
  attr(out, "run") <- list(group = group, mode = mode, features = F,
                           cells = N, groups = use,
                           assays = assays %||% names(cd$norm$assays),
                           min_cells = min_cells,
                           min_well_cells = min_well_cells)
  out
}

# Per-well means inside and outside each group, then a paired
# signed-rank over the wells. Paired, because the comparison that
# matters is "this group against the rest of the same well" -- an
# unpaired test over well means would put the well effect back in.
.cd_well_pairs <- function(X, well, g, ok, use, min_cells) {
  wl <- split(seq_along(well), well)
  res <- vector("list", length(use))
  for (i in seq_along(use)) {
    cd_cancel_point()                      # Cancel running analysis: between groups
    ins <- outs <- vector("list", length(wl))
    nin <- nout <- integer(length(wl))
    for (j in seq_along(wl)) {
      idx <- wl[[j]]
      a <- idx[ok[idx] & g[idx] == use[i]]
      b <- idx[ok[idx] & g[idx] != use[i]]
      nin[j] <- length(a); nout[j] <- length(b)
      if (length(a) >= min_cells && length(b) >= min_cells) {
        ins[[j]]  <- colMeans(X[a, , drop = FALSE])
        outs[[j]] <- colMeans(X[b, , drop = FALSE])
      }
    }
    keep <- !vapply(ins, is.null, logical(1))
    if (sum(keep) < 3L) {
      res[[i]] <- data.table::data.table(
        Group = use[i], Feature = colnames(X),
        Wells = sum(keep), DeltaWell = NA_real_, p_well = NA_real_)
      next
    }
    A <- do.call(rbind, ins[keep]); B <- do.call(rbind, outs[keep])
    D <- A - B
    # exact = FALSE throughout: well means tie rarely but the exact
    # branch would switch method mid-table, and a p-value column whose
    # method depends on the row is not comparable down the column.
    pv <- vapply(seq_len(ncol(D)), function(k)
      tryCatch(stats::wilcox.test(D[, k], exact = FALSE,
                                  correct = TRUE)$p.value,
               error = function(e) NA_real_), numeric(1))
    res[[i]] <- data.table::data.table(
      Group = use[i], Feature = colnames(D),
      Wells = nrow(D), DeltaWell = colMeans(D), p_well = pv)
  }
  data.table::rbindlist(res)
}

#' Top markers per group.
cd_marker_top <- function(mk, n = 5L, max_padj = 0.05, up_only = TRUE) {
  if (is.null(mk) || !nrow(mk)) return(mk)
  d <- data.table::as.data.table(mk)
  if (up_only) d <- d[AUC > 0.5]
  d <- d[is.na(padj) | padj <= max_padj]
  if (!nrow(d)) return(d)
  data.table::setorder(d, Group, -AUC)
  # Index-then-subset rather than head(.SD, n): the table carries a
  # column per group size, and any j-expression naming a count risks
  # resolving it to a column instead of the argument.
  keep_n <- as.integer(n)
  d[d[, .I[seq_len(min(keep_n, .N))], by = Group]$V1]
}


# ---------------------------------------------------------------------
# Set-level statistics.
#
# Primary: a competitive rank test of the set's AUCs against the AUCs
# of the rest of the panel, in the spirit of limma's geneSetTest. It
# asks the question a small panel can answer -- "is this arm shifted
# relative to the other arms measured here" -- and needs no background
# beyond the panel.
#
# Secondary: Fisher's exact test on the count of significant up
# markers. Reported because it is what readers expect to see, and
# because when the two disagree the set is usually one strong probe.
# ---------------------------------------------------------------------
cd_set_enrich <- function(mk, sets, max_padj = 0.05, min_size = 2L) {
  if (is.null(mk) || !nrow(mk) || !length(sets)) return(NULL)
  d <- data.table::as.data.table(mk)
  gs <- unique(d$Group)
  out <- vector("list", 0L)
  for (gg in gs) {
    sub <- d[Group == gg]
    sig_up <- sub$Feature[!is.na(sub$padj) & sub$padj <= max_padj &
                            sub$AUC > 0.5]
    for (nm in names(sets)) {
      f <- intersect(sets[[nm]]$features, sub$Feature)
      if (length(f) < min_size) next
      inset <- sub$Feature %in% f
      a <- sub$AUC[inset]; b <- sub$AUC[!inset]
      pw <- if (length(b) >= 2L)
        tryCatch(stats::wilcox.test(a, b, exact = FALSE,
                                    correct = TRUE)$p.value,
                 error = function(e) NA_real_) else NA_real_
      k  <- sum(f %in% sig_up)
      ft <- tryCatch(stats::fisher.test(matrix(c(
              k, length(f) - k,
              length(sig_up) - k,
              nrow(sub) - length(f) - length(sig_up) + k), 2, 2),
              alternative = "greater")$p.value,
            error = function(e) NA_real_)
      out[[length(out) + 1L]] <- data.table::data.table(
        Group = gg, Set = nm, Label = sets[[nm]]$label %||% nm,
        Size = length(f), MeanAUC = mean(a),
        MedianAUC = stats::median(a), RestAUC = mean(b),
        nSig = k, p = pw, pFisher = ft)
    }
  }
  if (!length(out)) return(NULL)
  res <- data.table::rbindlist(out)
  res[, padj := stats::p.adjust(p, method = "BH"), by = Group]
  res[, padjFisher := stats::p.adjust(pFisher, method = "BH"), by = Group]
  data.table::setorder(res, Group, -MeanAUC)
  res
}


# ---------------------------------------------------------------------
# Per-cell module scores.
#
# "ucell": the rank-based statistic of Andreatta & Carmona (2021) --
# per cell, rank the panel, and read the set's mean rank against the
# best it could have been. It needs no scaling, so it is comparable
# between cells that a size factor treated differently, and it cannot
# be carried by one bright probe the way a mean of z scores can.
#
# "zscore": the control-corrected mean of z scores used by Seurat's
# AddModuleScore, kept because it is what most readers have seen. The
# control set is drawn from the same intensity bins as the set, which
# is what stops the score from tracking overall brightness.
# ---------------------------------------------------------------------
cd_module_score <- function(cd, sets, method = c("ucell", "zscore"),
                            assays = NULL, maxrank = NULL, nbin = 20L,
                            nctrl = 5L, seed = 1234L, progress = NULL) {
  method <- match.arg(method)
  stopifnot(cd_has_emb(cd))
  if (!length(sets)) return(NULL)
  X <- cd_feature_matrix(cd, assays, rows = cd$emb$rows, scale = FALSE)
  F <- ncol(X)

  sets <- lapply(sets, function(s) {
    s$features <- intersect(s$features, colnames(X)); s })
  sets <- sets[vapply(sets, function(s) length(s$features) >= 2L,
                      logical(1))]
  if (!length(sets)) return(NULL)

  if (identical(method, "ucell")) {
    rmax <- as.integer(maxrank %||% F)
    rmax <- max(min(rmax, F), 3L)
    cd_note(progress, sprintf("ranking %d feature(s) per cell", F))
    # -X so rank 1 is the brightest probe in that cell.
    # rowRanks already returns the input shape and takes no
    # preserveShape argument -- passing one lands in ... unnoticed.
    R <- matrixStats::rowRanks(-X, ties.method = "average")
    dimnames(R) <- dimnames(X)
    if (rmax < F) R[R > rmax] <- rmax + 1L
    S <- vapply(sets, function(s) {
      n <- length(s$features)
      if (n >= rmax) return(rep(NA_real_, nrow(R)))
      u <- rowSums(R[, s$features, drop = FALSE])
      1 - (u - n * (n + 1) / 2) / (n * (rmax - n))
    }, numeric(nrow(R)))
  } else {
    set.seed(seed)
    Z <- scale(X)
    mu <- colMeans(X)
    bin <- cut(rank(mu, ties.method = "first"),
               breaks = min(nbin, F), labels = FALSE)
    S <- vapply(sets, function(s) {
      idx <- match(s$features, colnames(X))
      ctrl <- unlist(lapply(idx, function(k) {
        pool <- setdiff(which(bin == bin[k]), idx)
        if (!length(pool)) pool <- setdiff(seq_len(F), idx)
        sample(pool, min(nctrl, length(pool)))
      }))
      rowMeans(Z[, idx, drop = FALSE]) -
        rowMeans(Z[, unique(ctrl), drop = FALSE])
    }, numeric(nrow(X)))
  }
  S <- as.matrix(S)
  colnames(S) <- names(sets)
  attr(S, "method") <- method
  attr(S, "labels") <- vapply(sets, function(s) s$label %||% "",
                              character(1))
  attr(S, "sizes") <- vapply(sets, function(s) length(s$features),
                             integer(1))
  attr(S, "features") <- F
  # The feature universe the ranks were taken within. A module score is
  # a position inside this set, not a property of the module alone, so
  # two matrices are comparable only if this agrees. Consumers that
  # cache scores check it before reusing them.
  attr(S, "universe") <- colnames(X)
  S
}

#' Per-group summary of module scores, with a well-level spread.
#'
#' The by-well standard deviation is here because a score that differs
#' between groups by less than it differs between wells of the same
#' group is a plate effect, and that comparison should be one glance
#' rather than a separate analysis.
cd_score_summary <- function(cd, S, group = "Cluster", min_cells = 20L) {
  if (is.null(S)) return(NULL)
  g0 <- .cd_group_vec(cd, group)
  ok <- !is.na(g0)
  # The same floor the marker test applies. A mean over six cells is not
  # a group mean, and at a fine resolution most groups are that small --
  # left in, they fill the table and the overview with noise and squeeze
  # the groups that carry the run into a few columns.
  sz <- table(g0[ok])
  keep <- names(sz)[sz >= min_cells]
  if (!length(keep))
    cd_stop("no group reaches ", min_cells, " cells")
  ok <- ok & as.character(g0) %in% keep
  g <- droplevels(factor(g0[ok]))
  well <- as.character(cd$dt$Well[cd$emb$cells])[ok]
  out <- lapply(colnames(S), function(nm) {
    v <- S[ok, nm]
    wm <- tapply(v, list(g, well), mean)
    data.table::data.table(
      Set = nm,
      Label = unname((attr(S, "labels") %||% stats::setNames(nm, nm))[nm]),
      Size = unname((attr(S, "sizes") %||% stats::setNames(NA, nm))[nm]),
      Group = rownames(wm),
      Mean = as.numeric(tapply(v, g, mean)),
      Median = as.numeric(tapply(v, g, stats::median)),
      SDCells = as.numeric(tapply(v, g, stats::sd)),
      SDWells = apply(wm, 1L, stats::sd, na.rm = TRUE),
      Cells = as.integer(table(g)))
  })
  res <- data.table::rbindlist(out)
  data.table::setorder(res, Set, -Mean)
  data.table::setattr(res, "skipped", length(sz) - length(keep))
  data.table::setattr(res, "min_cells", as.integer(min_cells))
  data.table::setattr(res, "group", group)   # read by a design change
  res
}

cd_has_markers <- function(cd)
  !is.null(cd) && !is.null(cd$markers) && nrow(cd$markers) > 0L
