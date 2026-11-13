# =====================================================================
# TetonFlow :: R/07_morph.R
#
# The morphology feature space: CellProfiler descriptors of the image --
# AreaShape, Texture, Intensity, Granularity, RadialDistribution,
# Location -- 563 columns in the reference run. They are held apart
# from the probe assays deliberately: they are not counts, so no
# count-based normalisation applies to them, and cd_feature_matrix(),
# which reads cd$norm, can never return them. This file is the only
# route from cd$dt to a morphology matrix.
#
# Three properties of this feature space, measured on the reference
# run, decide every default below.
#
#  1. Scale. Feature SDs span four orders of magnitude (3e-4 to 3e6):
#     a Haralick entropy and a convex area in pixels are not the same
#     kind of number. Anything distance-based must standardise first,
#     and cd_morph_matrix() does it robustly (median / MAD), because
#     several of these features are heavy-tailed -- granularity spikes
#     on debris, ConvexArea on a clump -- and a mean/SD z-score lets
#     those few cells define their own principal component.
#
#  2. Imbalance. Texture is 312 of the 563 columns and its members
#     correlate at mean |r| = 0.46, so an unweighted PCA over "all
#     morphology" is largely a texture PCA. The engine does not quietly
#     reweight to hide that: cd_morph_redundancy() measures the
#     composition and cd_morph_loadings() attributes each component to
#     families, so a page can say which family is driving a component
#     instead of calling it "morphology". Narrowing the family set is
#     the honest remedy and it is the user's to make.
#
#  3. Location is not shape. Location_* is the intensity-weighted
#     centroid *coordinate* of a stain -- where the cell sits in its
#     field, not what it looks like. Including it would make part of
#     the embedding a map of the field, so it sits outside the default
#     family set (CD_MO_FAMILIES) and is opt-in only.
# =====================================================================


# --- column selection ------------------------------------------------

# Morphology columns, optionally narrowed to families and channels.
#
# A channel filter applies only to columns that carry a channel:
# AreaShape features are measured on the segmentation mask rather than
# on a stain, so narrowing to "Actin" must not silently delete the
# shape features.
cd_morph_cols <- function(cd, families = NULL, channels = NULL) {
  if (is.null(cd) || is.null(cd$cls) || is.null(cd$dt)) return(character(0))
  cls <- cd$cls
  keep <- !is.na(cls$class) & cls$class == "morph"
  if (length(families))
    keep <- keep & !is.na(cls$family) & cls$family %in% families
  if (length(channels))
    keep <- keep & (is.na(cls$channel) | cls$channel %in% channels)
  intersect(cls$col[keep], names(cd$dt))
}

cd_has_morph <- function(cd) length(cd_morph_cols(cd)) > 0L

# Families and channels actually present, in the order the config
# lists them -- so a selector never offers an empty choice, and never
# offers them in hash order.
cd_morph_families <- function(cd) {
  if (is.null(cd) || is.null(cd$cls)) return(character(0))
  f <- cd$cls$family[!is.na(cd$cls$class) & cd$cls$class == "morph"]
  intersect(names(MORPH_FAMILY_RX), unique(f[!is.na(f)]))
}

cd_morph_channels <- function(cd) {
  if (is.null(cd) || is.null(cd$cls)) return(character(0))
  ch <- cd$cls$channel[!is.na(cd$cls$class) & cd$cls$class == "morph"]
  intersect(CP_CHANNELS, unique(ch[!is.na(ch)]))
}

# Reader-facing family name, vectorised, falling back to the key.
# Note %|% is scalar (it takes a[[1]]), so it cannot be used for this.
cd_fam_label <- function(x) {
  lab <- MORPH_FAMILY_LABEL[as.character(x)]
  ifelse(is.na(lab), as.character(x), unname(lab))
}

# Short, readable label for a morphology column.
cd_morph_label <- function(cd, cols) {
  i <- match(cols, cd$cls$col)
  lab <- cd$cls$feature[i]
  ifelse(is.na(lab), cols, lab)
}


# --- the cell basis --------------------------------------------------

# Which cells a morphology analysis runs on.
#
# Defaults to the embedding's cells when there is one, because every
# grouped statistic on this page needs a label and .cd_group_vec() is
# aligned to exactly those cells. Returns the positions as well as the
# rows, so a label vector aligned to the basis can be subset the same
# way -- the alternative, re-deriving labels per call, is how the label
# and the cell drift apart.
#
# The cap exists because a dense 563-column matrix over a million cells
# is several GB. It is a stratified subsample by well (so a small well
# survives) with a fixed seed, which is also why two engine calls on
# the same cd see exactly the same cells: the test and the heatmap
# would otherwise disagree about which cells they describe.
cd_morph_basis <- function(cd, rows = NULL, max_cells = CD_MO_MAX_CELLS) {
  base <- if (!is.null(rows)) as.integer(rows)
          else if (cd_has_emb(cd)) as.integer(cd$emb$cells)
          else cd_cell_index(cd)
  if (!length(base))
    return(list(rows = integer(0), sel = integer(0), capped = FALSE,
                n_all = 0L))
  sel <- .cd_strat(as.character(cd$dt$Well[base]), max_cells)
  list(rows = base[sel], sel = sel,
       capped = length(sel) < length(base), n_all = length(base))
}


# --- the matrix ------------------------------------------------------

# cells x features.
#
# scale = TRUE gives the robust z form every distance-based panel uses
# (median centre, MAD scale, clipped). MAD falls back to SD wherever
# the MAD is zero: integer features like EulerNumber are constant over
# most cells, and a zero scale would produce Inf rather than a warning.
#
# scale = FALSE returns native units -- pixels, intensity units --
# which is what a reported difference has to be in. The rank-sum test
# uses that form; AUC is invariant to the choice, but a delta in MAD
# units is not a quantity anyone can put in a figure caption.
#
# A non-finite measurement is set to the feature's median in both
# forms. That is the neutral value for a distance and for a rank, it
# keeps the cell basis identical between panels, and the count is
# reported in attr(, "n_missing") rather than hidden.
cd_morph_matrix <- function(cd, rows = NULL, families = CD_MO_FAMILIES,
                            channels = NULL, scale = TRUE,
                            clip = CD_MO_CLIP,
                            max_cells = CD_MO_MAX_CELLS) {
  cc <- cd_morph_cols(cd, families, channels)
  if (!length(cc)) cd_stop("no morphology feature matches that selection")
  b <- cd_morph_basis(cd, rows, max_cells)
  if (!length(b$rows)) cd_stop("no cell is available for morphology")

  X <- as.matrix(cd$dt[b$rows, cc, with = FALSE])
  storage.mode(X) <- "double"
  colnames(X) <- cc

  sd_all <- matrixStats::colSds(X, na.rm = TRUE)
  const  <- !is.finite(sd_all) | sd_all <= 0
  if (all(const)) cd_stop("every selected morphology feature is constant")
  X <- X[, !const, drop = FALSE]

  n_na <- sum(!is.finite(X))
  med  <- matrixStats::colMedians(X, na.rm = TRUE)
  if (n_na) {
    bad <- which(!is.finite(X), arr.ind = TRUE)
    X[bad] <- med[bad[, "col"]]
  }

  n_clip <- 0L
  if (isTRUE(scale)) {
    scl <- matrixStats::colMads(X, na.rm = TRUE)
    flat <- !is.finite(scl) | scl <= 0
    if (any(flat))
      scl[flat] <- matrixStats::colSds(X[, flat, drop = FALSE], na.rm = TRUE)
    X <- sweep(X, 2L, med, "-")
    X <- sweep(X, 2L, scl, "/")
    X[!is.finite(X)] <- 0
    if (is.finite(clip) && clip > 0) {
      n_clip <- sum(abs(X) > clip)
      X[X >  clip] <-  clip
      X[X < -clip] <- -clip
    }
  }

  attr(X, "rows")      <- b$rows
  attr(X, "sel")       <- b$sel
  attr(X, "capped")    <- b$capped
  attr(X, "n_basis")   <- b$n_all
  attr(X, "dropped")   <- sum(const)
  attr(X, "n_missing") <- n_na
  attr(X, "n_clipped") <- n_clip
  attr(X, "scaled")    <- isTRUE(scale)
  attr(X, "families")  <- if (length(families)) families
                          else cd_morph_families(cd)
  X
}

# One feature's native values over the basis, with a grouping -- the
# violin panel's input, and cheap enough to need no run button.
cd_morph_feature <- function(cd, column, group = "Cluster",
                             max_cells = CD_MO_MAX_CELLS) {
  if (!length(column) || !column %in% names(cd$dt))
    cd_stop("'", column, "' is not a column in this run")
  b <- cd_morph_basis(cd, NULL, max_cells)
  if (!length(b$rows)) return(NULL)
  g <- if (cd_has_emb(cd)) .cd_group_vec(cd, group) else NULL
  d <- data.table::data.table(
    Value = as.numeric(cd$dt[[column]][b$rows]),
    Group = if (is.null(g)) factor("all cells") else g[b$sel])
  d <- d[is.finite(Value) & !is.na(Group)]
  attr(d, "column") <- column
  attr(d, "label")  <- cd_morph_label(cd, column)
  attr(d, "group")  <- if (is.null(g)) "all cells" else group
  attr(d, "capped") <- b$capped
  d[]
}


# --- principal components --------------------------------------------

# PCA on the standardised morphology matrix: the independent basis the
# schema promises, i.e. an embedding that owes nothing to the probe
# counts and can therefore be compared against them.
#
# center = FALSE is deliberate. cd_morph_matrix() has already centred
# each feature on its median, which is the centre this page reports;
# letting prcomp re-centre on the mean would move the origin away from
# the one the panels and the heatmap describe.
cd_morph_pca <- function(cd, rows = NULL, families = CD_MO_FAMILIES,
                         channels = NULL, npcs = CD_MO_NPCS,
                         max_cells = CD_MO_MAX_CELLS, progress = NULL) {
  cd_note(progress, "standardising the morphology features")
  X <- cd_morph_matrix(cd, rows, families, channels, scale = TRUE,
                       max_cells = max_cells)
  npcs <- max(2L, min(as.integer(npcs), ncol(X) - 1L, nrow(X) - 1L))
  cd_note(progress, sprintf("PCA over %d feature(s) and %s cell(s)",
                            ncol(X), cd_n(nrow(X))))

  tot <- sum(matrixStats::colVars(X))
  pc  <- stats::prcomp(X, center = FALSE, scale. = FALSE, rank. = npcs)
  k   <- min(npcs, ncol(pc$x))
  v   <- (pc$sdev^2 / tot)[seq_len(k)]

  list(scores = pc$x[, seq_len(k), drop = FALSE],
       loadings = pc$rotation[, seq_len(k), drop = FALSE],
       sdev = pc$sdev[seq_len(k)], var = v, npcs = k,
       features = colnames(X), total_var = tot,
       cls = cd$cls[match(colnames(X), cd$cls$col), , drop = FALSE],
       rows = attr(X, "rows"), sel = attr(X, "sel"),
       capped = attr(X, "capped"), n_basis = attr(X, "n_basis"),
       dropped = attr(X, "dropped"), n_missing = attr(X, "n_missing"),
       n_clipped = attr(X, "n_clipped"),
       families = attr(X, "families"))
}

# UMAP of the morphology components.
#
# On the PCA scores rather than the raw features, as the clustering
# embedding does: the leading components carry the structure and the
# trailing ones mostly noise. Seeded, with uwot's single-threaded
# optimisation (its default), so the same run draws the same picture.
CD_MO_UMAP_K <- .env_int("TETONDAVIS_MO_UMAP_K", 15L)

cd_morph_umap <- function(pca, n_neighbors = CD_MO_UMAP_K, min_dist = 0.3,
                          seed = 1L) {
  S <- pca$scores
  if (is.null(S) || nrow(S) < 10L) cd_stop("a UMAP needs at least ten cells")
  k <- max(2L, min(as.integer(n_neighbors), nrow(S) - 1L))
  set.seed(seed)
  xy <- uwot::umap(S, n_neighbors = k, min_dist = min_dist, metric = "euclidean",
                   n_threads = cd_n_workers(), verbose = FALSE)
  colnames(xy) <- c("UMAP1", "UMAP2")
  attr(xy, "params") <- list(n_neighbors = k, min_dist = min_dist,
                             npcs = ncol(S), seed = as.integer(seed))
  xy
}

# What each component is made of: the share of a component's squared
# loadings contributed by each family. This is the honest reading of an
# unweighted PCA over a space that is 55% texture -- if PC1 draws 80%
# of its loading from texture, the page says texture, not "morphology".
cd_morph_loadings <- function(pca, npcs = NULL) {
  L <- pca$loadings
  k <- if (is.null(npcs)) ncol(L) else min(ncol(L), as.integer(npcs))
  fam <- pca$cls$family
  fam[is.na(fam)] <- "other"
  out <- data.table::rbindlist(lapply(seq_len(k), function(j) {
    s <- tapply(L[, j]^2, fam, sum)
    data.table::data.table(PC = j, Family = names(s),
                           Share = as.numeric(s) / sum(s),
                           Variance = pca$var[j])
  }))
  out[order(PC, -Share)][]
}

# The top-loading features of one component, with their family, for the
# reader who wants to know what "PC2" means in words.
cd_morph_pc_features <- function(pca, pc = 1L, n = 10L) {
  j <- max(1L, min(as.integer(pc), ncol(pca$loadings)))
  w <- pca$loadings[, j]
  i <- order(abs(w), decreasing = TRUE)[seq_len(min(n, length(w)))]
  data.table::data.table(
    PC = j, Feature = pca$features[i],
    Label = ifelse(is.na(pca$cls$feature[i]), pca$features[i],
                   pca$cls$feature[i]),
    Family = pca$cls$family[i], Channel = pca$cls$channel[i],
    Loading = as.numeric(w[i]))[]
}


# --- does morphology agree with the molecular labels? ----------------

# Two standard statistics on one subsample, because they answer
# different halves of the same question.
#
# adonis2() (PERMANOVA) tests whether the group centroids differ at all
# in morphology space and reports R2 -- the share of morphological
# variance the labels explain. silhouette() asks whether an individual
# cell actually sits nearer its own label's cells than another label's.
# Both are reported because the usual outcome is a significant
# PERMANOVA with a silhouette near zero: the groups differ on average
# while overlapping almost completely cell by cell. A reader shown only
# the p value would call that separation; it is not.
#
# Capped at CD_MO_SEP_MAX cells, stratified by label, because both
# routines need the full n x n distance matrix. The cap is disclosed in
# the return value and in the caption -- it is not a silent decision.
cd_morph_separation <- function(pca, labels, npcs = 10L,
                                max_cells = CD_MO_SEP_MAX,
                                nperm = CD_MO_NPERM,
                                min_cells = CD_MO_MIN_CELLS,
                                seed = 1L, progress = NULL) {
  if (length(labels) != nrow(pca$scores))
    cd_stop("the label vector does not match the cells the PCA ran on")
  g  <- factor(as.character(labels))
  ok <- !is.na(g)
  sz <- table(droplevels(g[ok]))
  use <- names(sz)[sz >= min_cells]
  if (length(use) < 2L)
    cd_stop("fewer than two groups reach ", min_cells,
            " cells, so there is nothing to separate")

  idx <- which(ok & g %in% use)
  n_eligible <- length(idx)
  set.seed(seed)
  if (n_eligible > max_cells) {
    sp   <- split(idx, droplevels(factor(as.character(g[idx]))))
    take <- pmax(2L, round(max_cells * lengths(sp) / n_eligible))
    idx  <- sort(unlist(Map(function(i, k)
             if (length(i) <= k) i else sample(i, k), sp, take),
             use.names = FALSE))
  }
  k  <- min(as.integer(npcs), ncol(pca$scores))
  S  <- pca$scores[idx, seq_len(k), drop = FALSE]
  gg <- droplevels(factor(as.character(g[idx]), levels = use))

  cd_note(progress, sprintf("distances over %s cell(s) in %d PC(s)",
                            cd_n(length(idx)), k))
  D <- stats::dist(S)

  cd_note(progress, sprintf("PERMANOVA, %d permutations", nperm))
  ad <- vegan::adonis2(D ~ gg, data = data.frame(gg = gg),
                       permutations = nperm, by = NULL)
  pick <- function(rx) {
    j <- grep(rx, colnames(ad))
    if (length(j)) as.numeric(ad[[j[1]]][1]) else NA_real_
  }

  cd_note(progress, "silhouette widths")
  sil <- cluster::silhouette(as.integer(gg), D)
  per <- tapply(sil[, "sil_width"], gg, mean)
  nn  <- as.integer(table(gg)[names(per)])

  list(R2 = pick("^R2$"), F = pick("^F$"), P = pick("^Pr"),
       silhouette = as.numeric(mean(sil[, "sil_width"])),
       per_group = data.table::data.table(
         Group = names(per), Cells = nn,
         Silhouette = as.numeric(per))[order(-Silhouette)],
       npcs = k, var_used = sum(pca$var[seq_len(k)]),
       cells = length(idx), eligible = n_eligible,
       capped = length(idx) < n_eligible,
       groups = use, nperm = nperm,
       dropped_groups = setdiff(names(sz), use))
}


# --- which features separate the groups ------------------------------

# Rank-sum per feature per group, through the same .cd_ranksum() the
# marker page uses, on native-unit values so Delta is reportable.
#
# FDR is corrected within a group, matching the marker page: the family
# of tests a reader scans is "the features of this group".
cd_morph_test <- function(cd, group = "Cluster", families = CD_MO_FAMILIES,
                          channels = NULL, min_cells = CD_MO_MIN_CELLS,
                          max_cells = CD_MO_MAX_CELLS, progress = NULL) {
  stopifnot(cd_has_emb(cd))
  g_all <- .cd_group_vec(cd, group)
  if (is.null(g_all)) cd_stop("grouping '", group, "' is not available")

  X <- cd_morph_matrix(cd, rows = NULL, families = families,
                       channels = channels, scale = FALSE,
                       max_cells = max_cells)
  if (length(g_all) != attr(X, "n_basis"))
    cd_stop("the grouping is not aligned to the cells morphology ran on")
  g <- g_all[attr(X, "sel")]

  out <- .cd_ranksum(X, g, min_cells = min_cells, progress = progress)
  out[, padj := stats::p.adjust(p, method = "BH"), by = Group]

  i <- match(out$Feature, cd$cls$col)
  out[, Label   := ifelse(is.na(cd$cls$feature[i]), Feature,
                          cd$cls$feature[i])]
  out[, Family  := cd$cls$family[i]]
  out[, Channel := cd$cls$channel[i]]
  data.table::setcolorder(out, c("Group", "Label", "Family", "Channel",
                                 "AUC", "Delta", "Mean", "MeanRest"))
  data.table::setorder(out, Group, -AUC)
  attr(out, "run") <- list(
    group = group, groups = attr(out, "groups"),
    features = ncol(X), cells = nrow(X), min_cells = min_cells,
    families = attr(X, "families"), channels = channels,
    capped = attr(X, "capped"), n_basis = attr(X, "n_basis"))
  out
}

# Median standardised value per group for the features that separate
# best -- the heatmap's input. Built from the same seeded basis as
# cd_morph_test(), so the two panels describe the same cells.
cd_morph_profile <- function(cd, mt, top_n = CD_MO_TOP,
                             max_cells = CD_MO_MAX_CELLS) {
  run <- attr(mt, "run")
  if (is.null(run)) cd_stop("that table did not come from cd_morph_test()")
  g_all <- .cd_group_vec(cd, run$group)
  Z <- cd_morph_matrix(cd, rows = NULL, families = run$families,
                       channels = run$channels, scale = TRUE,
                       max_cells = max_cells)
  if (length(g_all) != attr(Z, "n_basis"))
    cd_stop("the grouping is not aligned to the cells morphology ran on")
  g <- g_all[attr(Z, "sel")]

  top <- mt[, .SD[order(-abs(AUC - 0.5))][seq_len(min(top_n, .N))],
            by = Group]
  feats <- intersect(unique(top$Feature), colnames(Z))
  if (!length(feats)) cd_stop("no feature survived the selection")

  lv <- intersect(as.character(run$groups), as.character(unique(g)))
  out <- data.table::rbindlist(lapply(lv, function(l) {
    i <- which(!is.na(g) & as.character(g) == l)
    data.table::data.table(
      Group = l, Feature = feats,
      MedianZ = matrixStats::colMedians(Z[i, feats, drop = FALSE]),
      Cells = length(i))
  }))
  j <- match(out$Feature, cd$cls$col)
  out[, Label  := ifelse(is.na(cd$cls$feature[j]), Feature,
                         cd$cls$feature[j])]
  out[, Family := cd$cls$family[j]]
  attr(out, "features") <- feats
  attr(out, "top_n") <- top_n
  attr(out, "group") <- run$group
  out[]
}


# --- how redundant is the feature space ------------------------------

# Per family: how much of the space it is, and how correlated it is
# with itself. This is the panel that justifies reading a morphology
# PCA carefully -- in the reference run texture is 312 of 563 columns
# at mean |r| 0.46, so "all features" is not a neutral choice, and a
# reader should be told before the components are interpreted.
#
# Correlations are computed on an even thin of each family's columns
# (max_per_family) and a capped sample of cells: a 312 x 312 matrix
# over every cell measures nothing the thin does not.
cd_morph_redundancy <- function(cd, families = NULL, channels = NULL,
                                max_per_family = 60L, max_cells = 4000L) {
  Z <- cd_morph_matrix(cd, NULL, families, channels, scale = TRUE,
                       max_cells = max_cells)
  fam <- cd$cls$family[match(colnames(Z), cd$cls$col)]
  fam[is.na(fam)] <- "other"
  tot <- ncol(Z)
  sp <- split(colnames(Z), fam)
  out <- data.table::rbindlist(lapply(names(sp), function(f) {
    cc  <- sp[[f]]
    use <- cc[.cd_thin(length(cc), max_per_family)]
    r <- if (length(use) >= 3L) {
      cm <- suppressWarnings(stats::cor(Z[, use, drop = FALSE]))
      mean(abs(cm[upper.tri(cm)]), na.rm = TRUE)
    } else NA_real_
    data.table::data.table(Family = f, Columns = length(cc),
                           Share = length(cc) / tot,
                           Sampled = length(use), MeanAbsR = r)
  }))
  data.table::setorder(out, -Columns)
  attr(out, "features") <- tot
  attr(out, "cells") <- nrow(Z)
  out[]
}

# One inventory row per morphology column: what it is, how complete it
# is, and whether it carries any spread at all. The Constant flag is
# the useful one -- a feature with no spread is dropped by every other
# function here, and a user who wonders where their 563rd column went
# should be able to see why.
# What each morphology family measures, in a sentence a reader can use.
CD_MO_FAMILY_WHAT <- c(
  areashape          = "size and shape of the cell outline: area, perimeter, eccentricity, solidity, Zernike moments",
  intensity          = "brightness of each stain inside the cell: mean, median, integrated, edge, quartiles",
  texture            = "pattern of each stain's pixels (Haralick features at several scales)",
  granularity        = "size spectrum of bright spots per stain: how much signal sits in objects of each size",
  radialdistribution = "where each stain sits between the cell's centre and its edge",
  location           = "position of the cell and of its stain-weighted centres in the field")

#' One row per morphology family and stain: how many features, measured
#' in which compartment, what the family measures, and a few examples.
#' From the column classification alone, so it costs nothing to compute.
cd_morph_family_summary <- function(cd) {
  if (is.null(cd) || is.null(cd$cls)) return(NULL)
  cl <- cd$cls[!is.na(cd$cls$class) & cd$cls$class == "morph", , drop = FALSE]
  cl <- cl[cl$col %in% names(cd$dt), , drop = FALSE]
  if (!nrow(cl)) return(NULL)
  d <- data.table::data.table(Family = cl$family, Stain = cl$channel,
                              Compartment = cl$compartment, Feature = cl$feature)
  d[is.na(Stain), Stain := "(no stain)"]
  d[is.na(Family), Family := "other"]
  out <- d[, .(Features = .N,
               Compartment = paste(sort(unique(Compartment)), collapse = ", "),
               Examples = paste(utils::head(unique(Feature), 3), collapse = "; ")),
           by = .(Family, Stain)]
  out[, FamilyLabel := ifelse(Family %in% names(MORPH_FAMILY_LABEL),
                              MORPH_FAMILY_LABEL[Family], Family)]
  out[, Measures := ifelse(Family %in% names(CD_MO_FAMILY_WHAT), CD_MO_FAMILY_WHAT[Family], "")]
  fam_ord <- c(names(MORPH_FAMILY_RX), "other")
  out <- out[order(match(Family, fam_ord), match(Stain, c(CP_CHANNELS, "(no stain)")))]
  out[]
}

#' The same, as a family x stain map of feature counts.
cd_morph_family_plot <- function(cd) {
  s <- cd_morph_family_summary(cd)
  if (is.null(s) || !nrow(s))
    return(cd_placeholder("This run carries no morphology features.", "Morphology measurements"))
  st_lev <- intersect(c(CP_CHANNELS, "(no stain)"), unique(s$Stain))
  fl <- unique(s$FamilyLabel)
  s[, Stain := factor(Stain, levels = st_lev)]
  s[, FamilyLabel := factor(FamilyLabel, levels = rev(fl))]
  tot <- s[, .(N = sum(Features)), by = FamilyLabel]
  comp <- paste(sort(unique(unlist(strsplit(s$Compartment, ", ")))), collapse = " and ")
  ggplot2::ggplot(s, ggplot2::aes(Stain, FamilyLabel, fill = Features)) +
    ggplot2::geom_tile(colour = "white", linewidth = 1) +
    ggplot2::geom_text(ggplot2::aes(label = Features,
                                    colour = I(ifelse(Features > max(Features) * 0.55, "white", "grey15"))),
                       size = 3.6) +
    cd_scale_c("viridis", fill = TRUE, guide = "none") +
    ggplot2::scale_y_discrete(labels = function(x) sprintf("%s (%d)", x, tot$N[match(x, tot$FamilyLabel)])) +
    ggplot2::labs(x = NULL, y = NULL,
                  title = sprintf("%d morphology features: %d families x %d stains",
                                  sum(s$Features), length(fl), sum(st_lev != "(no stain)")),
                  caption = cd_wrap(sprintf(paste(
                    "Number of features per family and stain; the total per family is in",
                    "brackets. All are measured on the %s -- the segmentation gives one",
                    "outline per cell, so there is no nuclear or cytoplasmic morphology to",
                    "add. Shape and location features have no stain. Compartments (whole",
                    "cell, nucleus, cytoplasm) apply to the protein, phospho and stain",
                    "totals, on the Differential analysis and Phospho pages."),
                    if (identical(comp, "cell")) "whole cell" else comp), 100)) +
    cd_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
                   panel.grid = ggplot2::element_blank(),
                   plot.title.position = "plot", plot.caption.position = "plot")
}

cd_morph_inventory <- function(cd, rows = NULL,
                               max_cells = CD_MO_MAX_CELLS) {
  cc <- cd_morph_cols(cd)
  if (!length(cc)) return(NULL)
  b <- cd_morph_basis(cd, rows, max_cells)
  if (!length(b$rows)) return(NULL)
  X <- as.matrix(cd$dt[b$rows, cc, with = FALSE])
  storage.mode(X) <- "double"
  i <- match(cc, cd$cls$col)
  fin <- matrixStats::colSums2(is.finite(X))
  sdv <- matrixStats::colSds(X, na.rm = TRUE)
  out <- data.table::data.table(
    Label = ifelse(is.na(cd$cls$feature[i]), cc, cd$cls$feature[i]),
    Column = cc, Family = cd$cls$family[i], Channel = cd$cls$channel[i],
    Batch = cd$cls$batch[i], Cells = fin,
    Missing = 1 - fin / length(b$rows),
    Median = matrixStats::colMedians(X, na.rm = TRUE),
    MAD = matrixStats::colMads(X, na.rm = TRUE), SD = sdv,
    Constant = !is.finite(sdv) | sdv <= 0)
  data.table::setorder(out, Family, Channel, Label)
  attr(out, "cells") <- length(b$rows)
  attr(out, "capped") <- b$capped
  out[]
}


# --- one sentence for the page and the log ---------------------------

cd_morph_phrase <- function(pca, sep = NULL) {
  if (is.null(pca)) return("No morphology features are available.")
  ld <- cd_morph_loadings(pca, npcs = 1L)
  top <- ld[which.max(Share)]
  s <- sprintf(
    paste("%d morphology feature(s) over %s cell(s); PC1 takes %.1f%% of",
          "the variance and draws %.0f%% of its loading from %s."),
    length(pca$features), cd_n(nrow(pca$scores)), 100 * pca$var[1],
    100 * top$Share, tolower(cd_fam_label(top$Family)))
  if (!is.null(sep) && is.finite(sep$R2))
    s <- paste0(s, sprintf(
      paste(" Labels explain %.1f%% of morphological variance",
            "(PERMANOVA p = %s, %d permutations); mean silhouette %.2f,",
            "so the groups %s cell by cell."),
      100 * sep$R2, format.pval(sep$P, digits = 2, eps = 1 / (sep$nperm + 1)),
      sep$nperm, sep$silhouette,
      if (sep$silhouette < 0.1) "overlap almost completely"
      else if (sep$silhouette < 0.25) "overlap substantially"
      else "are largely distinct"))
  s
}
