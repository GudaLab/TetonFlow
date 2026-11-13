# =====================================================================
# TetonFlow :: R/11_integrative.R
#
# Cross-modal and cross-condition analyses: the four questions that
# cannot be answered from inside any single tab.
#
#   1. cd_cluster_residuals  -- is a condition over-represented in a
#      cluster by more than counting noise?
#   2. cd_variance_decomp    -- for each modality, how much of a
#      feature's variance belongs to the clustering, to the condition,
#      and to the well?
#   3. cd_modal_concordance  -- do morphology and the signalling panel
#      see the same cells as similar?
#   4. cd_cross_modal_corr   -- which morphology feature tracks which
#      signalling target, and does the pairing survive a test?
#   5. cd_composition_slope  -- how does a state's share move across
#      the conditions, against the well-to-well spread?
#
# Why these belong together rather than on the pages that own their
# inputs. Each one takes two things the app computes separately and asks
# whether they agree. A disagreement is the finding: a cluster that is
# really a well, a morphology space that sees nothing the panel sees, a
# composition shift inside the plate noise. None of the single-modality
# pages can produce that answer, because each has only one of the two
# halves.
#
# The decomposition in (2) is the one to read first on any new run. A
# panel target whose variance belongs to the well is a staining
# artefact no downstream test can rescue, and the per-modality split
# says which assay the problem is in rather than that there is one.
# =====================================================================


# ---------------------------------------------------------------------
# 1. Cluster x condition composition, with the counting noise removed
#
# A cluster holding 30% of the 48 h cells and 10% of the 0.5 h cells
# has either found something or has drawn a bigger sample of one
# condition. The standardised (Pearson) residual answers that: it is the
# departure from independence in units of its own standard error, so a
# value beyond about 2 is a departure a reader can rely on.
#
# The chi-square statistic over the whole table is reported too, with
# the smallest expected count beside it, because the approximation
# behind that p value fails on sparse tables and the page has to say so
# rather than print a number that looks the same either way.
# ---------------------------------------------------------------------
# data.table's merge() and as.data.table(as.table()) return tables with
# no spare column slots, so the first := a page applies to one emits a
# shallow-copy warning. Re-allocating here keeps that noise out of the
# app's log, where it would sit beside real warnings.
.cd_realloc <- function(x) {
  # setalloccol in current data.table, alloc.col in older versions.
  f <- NULL
  for (nm in c("setalloccol", "alloc.col"))
    if (is.null(f))
      f <- tryCatch(get(nm, envir = asNamespace("data.table")),
                    error = function(e) NULL)
  if (is.function(f)) f(x)
  x
}


cd_cluster_residuals <- function(cd, group = "Cluster",
                                 split = "Condition",
                                 min_cells = CLUSTER_MIN_CELLS) {
  if (!cd_has_emb(cd)) cd_stop("cluster the run first")
  g <- .cd_group_vec(cd, group)
  s <- .cd_group_vec(cd, split)
  if (is.null(g)) cd_stop(sprintf("the grouping %s is unavailable", group))
  if (is.null(s)) cd_stop(sprintf("the grouping %s is unavailable", split))
  if (identical(group, split))
    cd_stop("the two groupings are the same, so there is nothing to compare")

  d <- data.table::data.table(G = as.character(g), S = as.character(s))
  d <- d[!is.na(G) & !is.na(S)]
  if (!nrow(d)) cd_stop("no cell carries both groupings")

  # The cell floor, applied to the rows. A group of three cells
  # contributes a residual with an enormous standard error and a tiny
  # expected count, which is exactly the cell that draws the eye in a
  # heatmap. The clustering's singleton tail is all of this.
  sz <- d[, .(N = .N), by = G]
  small <- sz[N < min_cells]
  d <- d[!G %in% small$G]
  if (!nrow(d)) cd_stop("no group reaches the cell floor")
  if (data.table::uniqueN(d$G) < 2L || data.table::uniqueN(d$S) < 2L)
    cd_stop("a residual needs two groups and two levels to compare")

  tab <- table(d$G, d$S)
  n   <- sum(tab)
  rs  <- rowSums(tab); cs <- colSums(tab)
  exp <- outer(rs, cs) / n
  # Pearson standardised residual: the raw residual divided by its own
  # standard error, which is what makes 2 mean the same thing in a cell
  # of 20 and a cell of 2,000.
  se  <- sqrt(exp * outer(1 - rs / n, 1 - cs / n))
  res <- (tab - exp) / se

  ct <- suppressWarnings(stats::chisq.test(tab))
  out <- data.table::as.data.table(as.table(res))
  data.table::setnames(out, c("Group", "Level", "Residual"))
  obs <- data.table::as.data.table(as.table(tab))
  data.table::setnames(obs, c("Group", "Level", "Cells"))
  ex <- data.table::as.data.table(as.table(exp))
  data.table::setnames(ex, c("Group", "Level", "Expected"))
  out <- merge(merge(out, obs, by = c("Group", "Level")), ex,
               by = c("Group", "Level"))
  # The raw departure, kept beside the standardised one. These are not
  # interchangeable and the difference matters for reading the panel:
  # Observed - Expected sums to zero across a row by construction,
  # while a standardised residual does not, because each cell is divided
  # by its own standard error. A reader who expects the colours in a row
  # to balance is reading the raw residual; the panel draws the
  # standardised one, which is the one that is comparable between a
  # cluster of 20 cells and a cluster of 2,000.
  out[, Excess := Cells - Expected]
  out[, Pct := 100 * Cells / rs[as.character(Group)]]
  out[, Group := factor(as.character(Group),
                        levels = sort_clusters(rownames(tab)))]
  data.table::setorder(out, Group, Level)
  data.table::setattr(out, "chisq", unname(ct$statistic))
  data.table::setattr(out, "df", unname(ct$parameter))
  data.table::setattr(out, "p", unname(ct$p.value))
  data.table::setattr(out, "min_expected", min(exp))
  data.table::setattr(out, "n_cells", n)
  data.table::setattr(out, "dropped", nrow(small))
  data.table::setattr(out, "dropped_cells", sum(small$N))
  data.table::setattr(out, "group", group)
  data.table::setattr(out, "split", split)
  .cd_realloc(out)[]
}


# ---------------------------------------------------------------------
# 2. Where a feature's variance lives
#
# eta squared: the share of a feature's total sum of squares that lies
# between the levels of a grouping. It is the one number that compares
# a biological grouping against a technical one on the same scale, and
# it needs no model to be fitted.
#
# Three things it is not. It is not a test -- a large eta squared on two
# wells means little. It is not additive across groupings, because
# condition and well are nested, so a well effect also appears in the
# condition column. And it is not a measure of interest: a target whose
# variance is 60% cluster is structured, not necessarily important.
#
# The nesting is the reason the well column is reported beside the
# condition column rather than subtracted from it. If a target reads
# 0.4 on condition and 0.38 on well, the condition's apparent effect is
# carried by a handful of wells and the honest reading is the well.
# ---------------------------------------------------------------------
cd_variance_decomp <- function(cd, assays = NULL,
                               groupings = c("Cluster", "Condition", "Well"),
                               morph = TRUE,
                               max_cells = CD_MO_MAX_CELLS,
                               max_features = 400L,
                               progress = NULL) {
  if (!cd_has_emb(cd)) cd_stop("cluster the run first")
  if (!cd_has_norm(cd)) cd_stop("normalize the run first")
  cells <- cd$emb$cells
  rows  <- cd$emb$rows

  gv <- lapply(groupings, function(g) .cd_group_vec(cd, g))
  names(gv) <- groupings
  keep_g <- vapply(gv, function(v)
    !is.null(v) && data.table::uniqueN(as.character(v[!is.na(v)])) > 1L,
    logical(1))
  if (!any(keep_g))
    cd_stop("none of the groupings has more than one level")
  gv <- gv[keep_g]

  # One cell subset for every block, so the shares are comparable
  # across modalities rather than each being measured on its own
  # convenience sample.
  i <- .cd_thin(length(cells), max_cells)

  blocks <- list()
  av <- if (is.null(assays)) names(cd$norm$assays) else
    intersect(assays, names(cd$norm$assays))
  for (a in av) {
    cols <- cd_assay_cols(cd, a)
    if (!length(cols)) next
    blocks[[a]] <- list(cols = cols, label = cd_assay_label(a))
  }
  if (isTRUE(morph) && cd_has_morph(cd)) {
    # Default families only: a coordinate's variance by well is where
    # the fields fell, not a property of the cells (CD_MO_FAMILIES).
    mc <- cd_morph_cols(cd, CD_MO_FAMILIES)
    if (length(mc)) blocks[["morphology"]] <-
      list(cols = mc, label = "Morphology")
  }
  if (!length(blocks)) cd_stop("no assay block is available")

  out <- vector("list", length(blocks))
  for (bi in seq_along(blocks)) {
    b <- blocks[[bi]]; nm <- names(blocks)[bi]
    cols <- b$cols
    if (length(cols) > max_features)
      cols <- cols[seq_len(max_features)]
    cd_note(progress, sprintf("%s: %d feature(s)", nm, length(cols)))
    # The normalised values for an assay, the morphology features raw
    # from the per-cell table: a morphology feature is not normalised by
    # library size, and standardising either side would change nothing
    # here since eta squared is scale free.
    #
    # Unscaled on purpose. cd_feature_matrix() standardises and clips by
    # default, which is right for a PCA and wrong for a variance share:
    # clipping moves the outliers that the total sum of squares is
    # partly made of.
    X <- if (identical(nm, "morphology"))
      cd_assay_matrix(cd, NULL, cells = cells[i], cols = cols) else
      cd_feature_matrix(cd, nm, rows = rows[i], scale = FALSE)
    if (is.null(X) || !ncol(X)) next
    if (!identical(nm, "morphology")) {
      # cd_feature_matrix drops constant columns and prefixes the assay,
      # so the surviving names come back from the matrix rather than
      # from the list this loop started with.
      cols <- colnames(X)
      if (length(cols) > max_features) {
        cols <- cols[seq_len(max_features)]
        X <- X[, cols, drop = FALSE]
      }
    } else colnames(X) <- cols

    tot <- matrixStats::colSums2((X - rep(matrixStats::colMeans2(X),
                                          each = nrow(X)))^2)
    ok <- is.finite(tot) & tot > 0
    if (!any(ok)) next

    rowsb <- lapply(names(gv), function(gn) {
      f <- factor(as.character(gv[[gn]][i]))
      use <- !is.na(f)
      if (sum(use) < 2L) return(NULL)
      Xu <- X[use, ok, drop = FALSE]
      fu <- droplevels(f[use])
      if (nlevels(fu) < 2L) return(NULL)
      # Between-group sum of squares, computed as sum over levels of
      # n_l * (mean_l - mean)^2 rather than by expanding a fitted
      # vector: on 400 features times 12,000 cells the expansion is the
      # whole cost of this function.
      cnt <- as.numeric(table(fu))
      mu  <- matrixStats::colMeans2(Xu)
      ml  <- rowsum(Xu, fu, reorder = TRUE) / cnt
      bss <- matrixStats::colSums2(cnt * (ml - rep(mu, each = nrow(ml)))^2)
      data.table::data.table(
        Block = b$label, Feature = colnames(Xu), Grouping = gn,
        EtaSq = pmin(1, pmax(0, bss / tot[ok])),
        Levels = nlevels(fu), Cells = sum(use))
    })
    out[[bi]] <- data.table::rbindlist(rowsb, use.names = TRUE)
  }
  res <- data.table::rbindlist(out, use.names = TRUE)
  if (!nrow(res)) cd_stop("no feature carries any variance")
  # Two naming conventions meet here: an assay feature arrives as
  # "assay:target" from cd_feature_matrix, a morphology feature as its
  # raw column name. Labelled by block rather than by one rule that
  # would be wrong for one of them.
  res[, Label := character(.N)]
  res[Block == "Morphology",
      Label := cd_morph_label(cd, as.character(Feature))]
  res[Block != "Morphology",
      Label := cd_short_label(cd_feature_labels(cd, as.character(Feature)))]
  data.table::setattr(res, "n_cells", length(i))
  data.table::setattr(res, "capped", length(i) < length(cells))
  res[]
}


# ---------------------------------------------------------------------
# 3. Do the two spaces see the same cells as similar?
#
# The signalling panel and the morphology features are measured on the
# same cells, so their clusterings can be compared directly. The
# adjusted Rand index is the agreement between two partitions corrected
# for the agreement two random partitions would show -- 1 is identical,
# 0 is what chance gives, and negative is systematic disagreement.
#
# What a low value means is the useful part, and it is not "one of them
# is wrong". Morphology and signalling can genuinely carve the same
# population differently: a cell can be spread and flat while its MAPK
# panel reads like its round neighbours. A low index says the two
# modalities are carrying different information, which is the argument
# for keeping both, not for dropping one.
#
# The morphology side is clustered here rather than taken from the
# morphology tab, because that tab's clustering is for its own display
# and may be at a different resolution. k defaults to the number of
# expression clusters, so the comparison is between partitions of the
# same granularity -- the index is sensitive to that, and comparing a
# 5-cluster partition against a 40-cluster one measures the granularity
# gap rather than the agreement.
# ---------------------------------------------------------------------
cd_modal_concordance <- function(cd, group = "Cluster", k = NULL,
                                 min_cells = CLUSTER_MIN_CELLS,
                                 families = CD_MO_FAMILIES,
                                 npcs = CD_MO_NPCS,
                                 max_cells = CD_MO_MAX_CELLS,
                                 seed = 1L, progress = NULL) {
  if (!cd_has_emb(cd)) cd_stop("cluster the run first")
  if (!cd_has_morph(cd)) cd_stop("this run carries no morphology features")
  g <- .cd_group_vec(cd, group)
  if (is.null(g)) cd_stop(sprintf("the grouping %s is unavailable", group))

  cd_note(progress, "morphology PCA")
  pca <- cd_morph_pca(cd, rows = cd$emb$cells, families = families,
                      npcs = npcs, max_cells = max_cells,
                      progress = progress)
  # Align on the per-cell table's row index: the two sides thin
  # independently, and matching by position would silently pair one
  # cell's morphology with another cell's cluster.
  j <- match(pca$rows, cd$emb$cells)
  ok <- !is.na(j)
  if (sum(ok) < 20L) cd_stop("too few cells carry both modalities")
  S <- pca$scores[ok, , drop = FALSE]
  gl <- as.character(g[j[ok]])
  keep <- !is.na(gl)
  S <- S[keep, , drop = FALSE]; gl <- gl[keep]

  # Hold the expression side to the cell floor BEFORE comparing.
  #
  # This is the correctness step, not a legibility one. The morphology
  # side is clustered into as many groups as the expression side has
  # above the floor, and the index is sensitive to granularity -- so
  # leaving the tail in compares an 85-level partition against a
  # 5-level one and measures the granularity gap, which is exactly what
  # this function claims not to do. On the full example the tail moved
  # the index from 0.015 to -0.003 and gave the panel 85 rows against 5
  # columns. A one-cell group also lands wholly inside one morphology
  # cluster by construction, which reads as perfect agreement.
  sz <- table(gl)
  small <- names(sz)[sz < min_cells]
  n_small <- length(small); cells_small <- sum(sz[small])
  if (n_small) {
    hold <- !gl %in% small
    if (sum(hold) < 20L)
      cd_stop(sprintf(paste("only %d cell(s) sit in a %s holding at least",
                            "%d cells; lower the floor or cluster more",
                            "coarsely"), sum(hold), tolower(group),
                      min_cells))
    S <- S[hold, , drop = FALSE]; gl <- gl[hold]
    keep[keep] <- hold
  }

  kk <- if (!is.null(k)) as.integer(k) else data.table::uniqueN(gl)
  kk <- max(2L, min(kk, nrow(S) - 1L, 50L))
  cd_note(progress, sprintf("clustering the morphology space into %d", kk))
  set.seed(seed)
  km <- stats::kmeans(S, centers = kk, nstart = 5L, iter.max = 50L)
  ml <- paste0("M", km$cluster)

  tab <- table(Expression = gl, Morphology = ml)
  conf <- data.table::as.data.table(as.table(tab))
  data.table::setnames(conf, c("Expression", "Morphology", "Cells"))
  conf[, Share := 100 * Cells / sum(Cells), by = Expression]
  conf[, Expression := factor(as.character(Expression),
                              levels = sort_clusters(rownames(tab)))]

  list(confusion = conf[],
       ari = .cd_ari(gl, ml),
       k = kk, n = length(gl),
       expression = gl, morphology = ml,
       cells = cd$emb$cells[j[ok]][keep],
       scores = S,
       var = sum(pca$var), group = group,
       dropped = n_small, dropped_cells = as.integer(cells_small),
       floor = min_cells,
       capped = isTRUE(pca$capped))
}


# Adjusted Rand index. Written out rather than taken from a clustering
# package: it is four lines of combinatorics and it keeps the app's
# dependency list honest.
.cd_ari <- function(a, b) {
  t <- table(a, b)
  n <- sum(t)
  if (n < 2L) return(NA_real_)
  ch2 <- function(x) x * (x - 1) / 2
  sij <- sum(ch2(as.numeric(t)))
  sa  <- sum(ch2(as.numeric(rowSums(t))))
  sb  <- sum(ch2(as.numeric(colSums(t))))
  tot <- ch2(as.numeric(n))
  expct <- sa * sb / tot
  mx <- (sa + sb) / 2
  if (isTRUE(all.equal(mx, expct))) return(NA_real_)
  (sij - expct) / (mx - expct)
}


# ---------------------------------------------------------------------
# 4. Which morphology feature tracks which signalling target
#
# Spearman at the cell level across the two blocks, every pair, with
# Benjamini-Hochberg over the whole rectangle.
#
# The honest caveat travels with the number: n here is cells, not
# wells, so a correlation can be significant at a magnitude no one
# should act on. Both are reported -- rho decides whether a pairing is
# worth anything, the adjusted p only decides whether it is distinguish-
# able from zero. A plate effect shared by both blocks also inflates
# this, which is why the cross-modal pairs worth following are the ones
# that survive the variance decomposition above.
# ---------------------------------------------------------------------
cd_cross_modal_corr <- function(cd, assays = NULL,
                                families = CD_MO_FAMILIES,
                                max_cells = CD_MO_MAX_CELLS,
                                max_targets = 60L, max_morph = 60L,
                                progress = NULL) {
  if (!cd_has_norm(cd)) cd_stop("normalize the run first")
  if (!cd_has_morph(cd)) cd_stop("this run carries no morphology features")
  av <- if (is.null(assays)) setdiff(names(cd$norm$assays), "cellpaint") else
    intersect(assays, names(cd$norm$assays))
  av <- setdiff(av, "cellpaint")
  if (!length(av))
    cd_stop("no signalling assay is normalized to correlate against")

  cells <- cd_cell_index(cd)
  i <- .cd_thin(length(cells), max_cells)
  use <- cells[i]

  # Carry the assay with the column name, because a target name alone
  # does not say which assay it came from and the same antibody appears
  # as both a total and a phospho measurement.
  tmap <- unlist(lapply(av, function(a)
    stats::setNames(rep(a, length(cd_assay_cols(cd, a))),
                    cd_assay_cols(cd, a))), use.names = TRUE)
  tcols <- names(tmap)
  mcols <- cd_morph_cols(cd, families)
  if (length(tcols) > max_targets) tcols <- tcols[seq_len(max_targets)]
  if (length(mcols) > max_morph) mcols <- mcols[seq_len(max_morph)]
  cd_note(progress, sprintf("%d target(s) against %d morphology feature(s)",
                            length(tcols), length(mcols)))

  A <- cd_assay_matrix(cd, NULL, cells = use, cols = tcols)
  B <- cd_assay_matrix(cd, NULL, cells = use, cols = mcols)
  # Spearman as Pearson on ranks: one ranking per column, then one
  # matrix product, instead of a loop over several thousand pairs.
  rk <- function(M) {
    R <- apply(M, 2L, function(v) rank(v, ties.method = "average"))
    sweep(R, 2L, colMeans(R), "-")
  }
  Ra <- rk(A); Rb <- rk(B)
  sa <- sqrt(colSums(Ra^2)); sb <- sqrt(colSums(Rb^2))
  keep_a <- sa > 0; keep_b <- sb > 0
  if (!any(keep_a) || !any(keep_b))
    cd_stop("every feature on one side is constant over these cells")
  Ra <- Ra[, keep_a, drop = FALSE]; Rb <- Rb[, keep_b, drop = FALSE]
  rho <- crossprod(Ra, Rb) / outer(sa[keep_a], sb[keep_b])

  # Collapse the morphology side to representatives.
  #
  # ConvexArea, EquivalentDiameter, Perimeter, MaxFeretDiameter,
  # MedianRadius, MeanRadius, MajorAxisLength, MinFeretDiameter,
  # MaximumRadius and MinorAxisLength are ten names for how big the
  # cell is, and they correlate with each other above 0.95. Drawn
  # unfiltered they take ten of a panel's rows to make one point, and
  # every one of them "correlates with signalling" because cell size
  # does. One representative per correlated set, chosen as the one with
  # the strongest cross-modal link, with a count of what it stands for.
  rb_cor <- suppressWarnings(stats::cor(Rb))
  rb_cor[!is.finite(rb_cor)] <- 0
  strength <- apply(abs(rho), 2L, max)
  ord <- order(strength, decreasing = TRUE)
  reps <- character(0); stands_for <- integer(0)
  rep_of <- stats::setNames(rep(NA_character_, ncol(Rb)), colnames(Rb))
  for (cj in colnames(Rb)[ord]) {
    hit <- reps[abs(rb_cor[cj, reps, drop = TRUE]) >= 0.9]
    if (length(hit)) {
      rep_of[cj] <- hit[1]
      stands_for[hit[1]] <- stands_for[hit[1]] + 1L
    } else {
      reps <- c(reps, cj); stands_for[cj] <- 1L; rep_of[cj] <- cj
    }
  }

  n <- nrow(A)
  out <- data.table::as.data.table(as.table(rho))
  data.table::setnames(out, c("Target", "Feature", "Rho"))
  # t approximation to the Spearman null, which is what cor.test uses
  # above n = 1290 and is indistinguishable from the exact test here.
  tstat <- out$Rho * sqrt((n - 2) / pmax(1e-12, 1 - out$Rho^2))
  out[, P := 2 * stats::pt(-abs(tstat), df = n - 2)]
  out[, FDR := stats::p.adjust(P, method = "BH")]
  out[, TargetLabel := cd_short_label(cd_feature_labels(cd, Target))]
  out[, FeatureLabel := cd_morph_label(cd, as.character(Feature))]
  out[, Assay := cd_assay_label(unname(tmap[as.character(Target)]))]
  # setorder() takes column names, not expressions, so the magnitude is
  # a column -- which the page wants anyway, to rank by strength
  # independently of direction.
  out[, AbsRho := abs(Rho)]
  out[, Representative := as.character(Feature) ==
        unname(rep_of[as.character(Feature)])]
  out[, StandsFor := unname(stands_for[as.character(Feature)])]
  out[is.na(StandsFor), StandsFor := 1L]
  data.table::setorderv(out, "AbsRho", -1L)
  # The exact cells the correlation ran on, so a test (or a reader with
  # the run in hand) can reproduce one pair against cor() directly
  # rather than trusting the matrix product.
  data.table::setattr(out, "cells", use)
  data.table::setattr(out, "n_morph", ncol(Rb))
  data.table::setattr(out, "n_reps", length(reps))
  data.table::setattr(out, "collapse_r", 0.9)
  data.table::setattr(out, "n_cells", n)
  data.table::setattr(out, "alpha", FDR_ALPHA)
  .cd_realloc(out)[]
}


# ---------------------------------------------------------------------
# 5. A state's share across the conditions, against the plate noise
#
# One line per group, a point per condition, and the spread between the
# wells of that condition as the error bar. The slope is the claim; the
# bar is what the claim has to beat.
#
# Fractions are computed per well and then averaged over the wells of a
# condition, not pooled over its cells. Pooling weights a condition's
# busiest well most heavily, which is how a single dense well becomes a
# treatment effect.
# ---------------------------------------------------------------------
cd_composition_slope <- function(cd, group = "Cluster",
                                 split = "Condition",
                                 min_cells = CLUSTER_MIN_CELLS,
                                 min_well = 20L) {
  if (!cd_has_emb(cd)) cd_stop("cluster the run first")
  g <- .cd_group_vec(cd, group)
  s <- .cd_group_vec(cd, split)
  if (is.null(g) || is.null(s))
    cd_stop("one of the groupings is unavailable")
  w <- as.character(cd$dt$Well[cd$emb$cells])

  d <- data.table::data.table(G = as.character(g), S = as.character(s),
                              W = w)
  d <- d[!is.na(G) & !is.na(S) & !is.na(W)]
  if (!nrow(d)) cd_stop("no cell carries the grouping and the well")

  sz <- d[, .(N = .N), by = G]
  small <- sz[N < min_cells]
  d <- d[!G %in% small$G]
  if (!nrow(d)) cd_stop("no group reaches the cell floor")

  wn <- d[, .(Cells = .N), by = .(W, S)]
  thin <- wn[Cells < min_well]
  d <- d[!W %in% thin$W]
  if (!nrow(d)) cd_stop("no well holds enough cells to carry a fraction")

  per_well <- d[, .(Cells = .N), by = .(G, S, W)]
  tot_well <- d[, .(Total = .N), by = .(W, S)]
  per_well <- merge(per_well, tot_well, by = c("W", "S"))
  # A group absent from a well is a zero, not a missing row: dropping it
  # would average over only the wells where the group was seen and turn
  # an absence into a high mean.
  full <- data.table::CJ(G = unique(per_well$G), W = unique(per_well$W),
                         unique = TRUE)
  full <- merge(full, unique(tot_well[, .(W, S, Total)]), by = "W")
  per_well <- merge(full, per_well[, .(G, W, Cells)],
                    by = c("G", "W"), all.x = TRUE)
  per_well[is.na(Cells), Cells := 0L]
  per_well[, Pct := 100 * Cells / Total]

  out <- per_well[, .(Pct = mean(Pct), SD = stats::sd(Pct),
                      Wells = .N, Cells = sum(Cells)),
                  by = .(Group = G, Level = S)]
  out[is.na(SD), SD := 0]
  out[, Group := factor(as.character(Group),
                        levels = sort_clusters(unique(as.character(Group))))]
  data.table::setorder(out, Group, Level)
  data.table::setattr(out, "dropped", nrow(small))
  data.table::setattr(out, "dropped_cells", sum(small$N))
  data.table::setattr(out, "thin_wells", nrow(thin))
  data.table::setattr(out, "min_well", min_well)
  data.table::setattr(out, "group", group)
  data.table::setattr(out, "split", split)
  out[]
}
