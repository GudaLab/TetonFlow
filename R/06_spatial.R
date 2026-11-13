# =====================================================================
# Spatial analysis.
#
# The one fact that shapes this whole file: the coordinates in a
# cells2stats table are LOCAL TO A TILE, not to a well. Measured on the
# example run -- every one of the 12 tiles in well A1 spans the same
# 0..2607 x 0..1739 um box, so two cells with the same (Xum, Yum) in
# different tiles are different places on the flowcell, not neighbours.
#
# Two consequences, and they are not negotiable:
#
#   1. Every neighbour, density and point-pattern statistic is computed
#      WITHIN one tile and pooled afterwards. A neighbour graph built on
#      raw well coordinates would join cells that are millimetres apart
#      and report it as contact.
#   2. Stitching (cd_global_coords) is for DISPLAY ONLY. The tile name
#      carries a lane/row/column index, so tiles can be laid out in the
#      right arrangement, but the pitch is estimated from the observed
#      extent -- the true stage step, overlap and gap are not in the
#      table. Cells on opposite sides of a seam are drawn near each
#      other and are never counted as neighbours.
#
# Point-pattern statistics come from spatstat (Kest, density.ppp) rather
# than hand-rolled, so the edge corrections are the field-standard ones.
# =====================================================================

# ---- 1. What geometry does this run carry? --------------------------

# Coordinate columns, micron first (SPATIAL_*_CANDIDATES is in
# preference order because pixel columns change meaning with objective
# and binning, so a distance in pixels is not comparable across runs).
cd_spatial_cols <- function(cd) {
  if (is.null(cd) || is.null(cd$dt)) return(NULL)
  nm <- names(cd$dt)
  x <- intersect(SPATIAL_X_CANDIDATES, nm)
  y <- intersect(SPATIAL_Y_CANDIDATES, nm)
  if (!length(x) || !length(y)) return(NULL)
  x <- x[[1]]; y <- y[[1]]
  um <- grepl("um$|_um$", x, ignore.case = TRUE)
  tile <- intersect(c("Tile", "Field", "FOV", "Site", "Image"), nm)
  list(x = x, y = y, unit = if (um) "um" else "px",
       tile = if (length(tile)) tile[[1]] else NA_character_)
}

cd_has_spatial <- function(cd) {
  cc <- cd_spatial_cols(cd)
  if (is.null(cc)) return(FALSE)
  i <- cd_cell_index(cd)
  if (length(i) < 20L) return(FALSE)
  x <- as.numeric(cd$dt[[cc$x]][i]); y <- as.numeric(cd$dt[[cc$y]][i])
  ok <- is.finite(x) & is.finite(y)
  # A column of zeros or a single value is a placeholder, not a position
  sum(ok) >= 20L && stats::sd(x[ok]) > 0 && stats::sd(y[ok]) > 0
}

# Tile names on this platform read L<lane>R<row>C<col>S<section>, which
# is a physical address on the flowcell. Anything that does not parse is
# still a valid frame for the per-tile statistics -- it just cannot be
# placed on the stitched map, so `parsed` is FALSE and the map falls
# back to laying those tiles out in a strip.
cd_tile_grid <- function(tiles) {
  t <- as.character(tiles)
  u <- unique(t[!is.na(t)])
  m <- regmatches(u, regexec("^L(\\d+)R(\\d+)C(\\d+)(?:S(\\d+))?$", u))
  ok <- vapply(m, length, 1L) >= 4L
  g <- data.frame(Tile = u, Lane = NA_integer_, Row = NA_integer_,
                  Col = NA_integer_, Section = NA_integer_,
                  parsed = ok, stringsAsFactors = FALSE)
  if (any(ok)) {
    p <- lapply(m[ok], function(z) as.integer(z[-1]))
    g$Lane[ok] <- vapply(p, function(z) z[[1]], 1L)
    g$Row[ok]  <- vapply(p, function(z) z[[2]], 1L)
    g$Col[ok]  <- vapply(p, function(z) z[[3]], 1L)
    g$Section[ok] <- vapply(p, function(z)
      if (length(z) >= 4L && !is.na(z[[4]])) z[[4]] else 1L, 1L)
  }
  g
}

# ---- 2. The per-cell spatial frame ---------------------------------

# One row per filtered cell with position, frame and everything a panel
# colours by. Cluster is NA for cells the embedding did not include:
# clustering may be subsampled, and pretending an unlabelled cell has a
# label would invent the very thing the enrichment test measures.
cd_spatial_df <- function(cd, max_cells = Inf, labelled_only = FALSE) {
  cc <- cd_spatial_cols(cd)
  if (is.null(cc)) cd_stop("this run carries no cell coordinates")
  i <- cd_cell_index(cd)
  if (!length(i)) cd_stop("no cell passes the current filters")

  cl <- rep(NA_character_, nrow(cd$dt))
  if (cd_has_emb(cd)) cl[cd$emb$cells] <- as.character(cd$emb$clusters)

  w  <- as.data.frame(cd$wells)
  wi <- match(as.character(cd$dt$Well[i]), w$Well)
  d <- data.frame(
    Row = i,
    Cell = as.character(cd$dt$Cell[i]),
    Well = as.character(cd$dt$Well[i]),
    Tile = if (is.na(cc$tile)) "all" else as.character(cd$dt[[cc$tile]][i]),
    X = as.numeric(cd$dt[[cc$x]][i]),
    Y = as.numeric(cd$dt[[cc$y]][i]),
    Cluster = cl[i],
    Group = as.character(w$Group[wi]),
    Condition = as.character(w$WellLabel[wi]),
    Area = if ("AreaUm" %in% names(cd$dt))
      as.numeric(cd$dt$AreaUm[i]) else NA_real_,
    stringsAsFactors = FALSE)
  d <- d[is.finite(d$X) & is.finite(d$Y), , drop = FALSE]
  if (labelled_only) d <- d[!is.na(d$Cluster), , drop = FALSE]
  if (!nrow(d)) cd_stop("no cell has usable coordinates")

  # Thin for display only, and never inside a tile-level statistic:
  # thinning changes every distance. The panels that thin say so.
  if (is.finite(max_cells) && nrow(d) > max_cells)
    d <- d[.cd_thin(nrow(d), max_cells), , drop = FALSE]

  g <- cd_tile_grid(d$Tile)
  j <- match(d$Tile, g$Tile)
  d$Lane <- g$Lane[j]; d$TileRow <- g$Row[j]; d$TileCol <- g$Col[j]
  attr(d, "cols") <- cc
  attr(d, "parsed") <- all(g$parsed)
  d
}

# Tile pitch, estimated from the data. The stage step is not in the
# table, so the observed extent is the best available proxy; a small
# margin keeps drawn tiles from touching, which would read as one
# continuous field and invite exactly the cross-seam adjacency this
# file refuses to compute.
cd_spatial_pitch <- function(d, margin = 0.04) {
  # The smallest box containing every cell in ANY tile. Coordinates run
  # from the field origin, and the field is the same size in every tile
  # (the stage moves, the camera does not change), so the union bound is
  # the best available estimate of the field and -- unlike a per-tile
  # range or a quantile over tiles -- it leaves no cell outside the
  # window. A point outside the window is not a small problem: spatstat
  # drops it, so it would vanish from its own density estimate.
  w <- max(d$X, na.rm = TRUE); h <- max(d$Y, na.rm = TRUE)
  if (!is.finite(w) || w <= 0) w <- 1
  if (!is.finite(h) || h <= 0) h <- 1
  c(w = w * (1 + margin), h = h * (1 + margin))
}

# Display coordinates: offset each cell by its tile's address. Lanes are
# laid side by side with a gap, because a lane boundary is a physical
# break in the flowcell and drawing them flush would imply continuity.
cd_global_coords <- function(d, pitch = NULL) {
  if (is.null(pitch)) pitch <- cd_spatial_pitch(d)
  ok <- !is.na(d$TileRow) & !is.na(d$TileCol)
  if (!any(ok)) {
    # No parseable address: lay tiles out in a strip in name order so
    # the map still draws, and mark it so the caption can say so.
    k <- match(d$Tile, sort(unique(d$Tile)))
    d$gX <- d$X + (k - 1L) * pitch[["w"]]
    d$gY <- d$Y
    attr(d, "stitched") <- FALSE
    return(d)
  }
  lane <- d$Lane; lane[is.na(lane)] <- 1L
  lmin <- min(d$TileCol[ok], na.rm = TRUE)
  ncol_lane <- max(d$TileCol[ok], na.rm = TRUE) - lmin + 1L
  lanes <- sort(unique(lane))
  lane_i <- match(lane, lanes) - 1L
  d$gX <- d$X + (d$TileCol - lmin) * pitch[["w"]] +
    lane_i * (ncol_lane + 0.5) * pitch[["w"]]
  # Row 1 at the top: image rows count downward, and flipping here
  # keeps the drawn map in the same orientation as the microscope.
  rmax <- max(d$TileRow[ok], na.rm = TRUE)
  d$gY <- d$Y + (rmax - d$TileRow) * pitch[["h"]]
  attr(d, "stitched") <- TRUE
  attr(d, "pitch") <- pitch
  d
}

# ---- 3. Local density ----------------------------------------------

# Edge-corrected local intensity at each cell, from spatstat's
# density.ppp(at = "points"): a cell near a tile border has part of its
# kernel outside the observed window, and without the correction it
# would be reported as sparse for a reason that has nothing to do with
# biology. Computed per tile (the window is the tile) and returned in
# cells/mm2 because cells/um2 is unreadable.
cd_spatial_density <- function(d, sigma = CD_SP_SIGMA, min_cells = 8L) {
  if (!requireNamespace("spatstat.geom", quietly = TRUE) ||
      !requireNamespace("spatstat.explore", quietly = TRUE))
    cd_stop("local density needs the spatstat.geom and spatstat.explore packages")
  d$Density <- NA_real_
  pitch <- cd_spatial_pitch(d, margin = 0)
  for (t in unique(d$Tile)) {
    j <- which(d$Tile == t)
    if (length(j) < min_cells) next
    win <- spatstat.geom::owin(c(0, pitch[["w"]]), c(0, pitch[["h"]]))
    p <- try(spatstat.geom::ppp(d$X[j], d$Y[j], window = win,
                                checkargs = FALSE), silent = TRUE)
    if (inherits(p, "try-error")) next
    # drop points outside the estimated window rather than stretching
    # the window to fit them: a stretched window inflates the area and
    # deflates every density in the tile
    v <- try(spatstat.explore::density.ppp(p, sigma = sigma, at = "points",
                                           edge = TRUE, positive = TRUE),
             silent = TRUE)
    if (inherits(v, "try-error")) next
    ins <- spatstat.geom::inside.owin(d$X[j], d$Y[j], win)
    d$Density[j[ins]] <- as.numeric(v) * 1e6   # per um2 -> per mm2
  }
  attr(d, "sigma") <- sigma
  attr(d, "density_n") <- sum(!is.na(d$Density))
  d
}

# ---- 4. Neighbourhood enrichment -----------------------------------

# Which cluster pairs sit next to each other more often than chance?
#
# The null is RANDOM LABELLING within a tile: the positions stay exactly
# where they are and only the cluster labels are shuffled. That is the
# right null here for two reasons -- cells are not uniformly scattered
# (they sit where the monolayer put them, so a CSR null would call every
# cluster aggregated), and it is unaffected by the clustering having
# been subsampled, because the observed and permuted patterns are the
# same thinned point set. What thinning does change is reach: with
# fewer labelled cells the k-th neighbour is further away, so the
# labelled fraction and the observed neighbour distance are reported.
#
# Neighbour lists are computed once and reused for every permutation --
# shuffling labels cannot move a point, so recomputing kNN per
# permutation would burn time to get the same answer.
cd_nbhd_enrichment <- function(d, k = CD_SP_K, nperm = CD_SP_NPERM,
                               seed = 1L, min_cells = CD_SP_MIN_CLUSTER) {
  if (!requireNamespace("RANN", quietly = TRUE))
    cd_stop("neighbourhood enrichment needs the RANN package")
  d <- d[!is.na(d$Cluster), , drop = FALSE]
  if (!nrow(d)) cd_stop("no cell carries a cluster label -- run the clustering first")

  tb <- table(d$Cluster)
  keep <- names(tb)[tb >= min_cells]
  dropped <- setdiff(names(tb), keep)
  if (length(keep) < 2L)
    cd_stop(sprintf("fewer than two clusters reach %d labelled cells", min_cells))
  d <- d[d$Cluster %in% keep, , drop = FALSE]
  lv <- sort_clusters(keep)
  d$ci <- match(d$Cluster, lv)
  K <- length(lv)

  nbr <- list(); nn_dist <- numeric(0); used_tiles <- 0L; kept_cells <- 0L
  for (t in unique(d$Tile)) {
    j <- which(d$Tile == t)
    if (length(j) < k + 1L) next          # cannot ask for k neighbours
    q <- RANN::nn2(cbind(d$X[j], d$Y[j]), k = k + 1L)
    idx <- q$nn.idx[, -1, drop = FALSE]   # column 1 is the cell itself
    nbr[[length(nbr) + 1L]] <- list(ci = d$ci[j], idx = idx)
    nn_dist <- c(nn_dist, q$nn.dists[, 2])
    used_tiles <- used_tiles + 1L; kept_cells <- kept_cells + length(j)
  }
  if (!used_tiles)
    cd_stop(sprintf("no tile holds more than %d labelled cells", k))

  count <- function(nb) {
    m <- matrix(0, K, K)
    for (z in nb) {
      a <- z$ci[row(z$idx)]          # focal cell's cluster
      b <- z$ci[z$idx]               # neighbour's cluster
      m <- m + matrix(tabulate((b - 1L) * K + a, K * K), K, K)
    }
    m + t(m)                         # undirected: count each contact once per end
  }
  obs <- count(nbr)

  set.seed(seed)
  perm <- array(0, c(K, K, nperm))
  for (p in seq_len(nperm)) {
    cd_cancel_point()                      # Cancel running analysis: between permutations
    nb <- lapply(nbr, function(z) list(ci = sample(z$ci), idx = z$idx))
    perm[, , p] <- count(nb)
  }
  mu <- apply(perm, 1:2, mean)
  sdv <- apply(perm, 1:2, stats::sd)
  z <- (obs - mu) / ifelse(sdv > 0, sdv, NA_real_)

  # Two-sided empirical p with the observed value included, so a pair
  # that no permutation reached reports 1/(nperm+1) and not zero: the
  # data cannot support a smaller number than the permutation count.
  pv <- matrix(NA_real_, K, K)
  for (a in seq_len(K)) for (b in seq_len(K)) {
    nul <- perm[a, b, ]
    dev <- abs(nul - mu[a, b])
    pv[a, b] <- (1 + sum(dev >= abs(obs[a, b] - mu[a, b]))) / (nperm + 1)
  }
  dimnames(obs) <- dimnames(z) <- dimnames(pv) <- list(lv, lv)

  ut <- upper.tri(z, diag = TRUE)
  tab <- data.frame(
    ClusterA = rep(lv, times = K)[as.vector(ut)],
    ClusterB = rep(lv, each = K)[as.vector(ut)],
    Contacts = obs[ut], Expected = round(mu[ut], 2),
    Z = round(z[ut], 3), P = pv[ut], stringsAsFactors = FALSE)
  tab$FDR <- stats::p.adjust(tab$P, "BH")
  tab <- tab[order(-abs(tab$Z)), , drop = FALSE]

  list(table = tab, z = z, obs = obs, expected = mu, p = pv,
       levels = lv,
       meta = list(k = k, nperm = nperm, tiles = used_tiles,
                   cells = kept_cells, clusters = K,
                   dropped = length(dropped), min_cells = min_cells,
                   nn_median = stats::median(nn_dist, na.rm = TRUE),
                   labelled = kept_cells))
}

# ---- 5. Ripley's L, pooled over tiles ------------------------------

# Are the cells themselves clustered, or scattered? Kest per tile with
# the Ripley isotropic edge correction, pooled with spatstat's own
# ratio pooling (ratio = TRUE keeps numerator and denominator so the
# pool is a proper ratio estimator rather than an average of ratios).
# L(r) - r is reported because it is flat at zero under CSR, so the
# eye reads departure directly.
#
# CSR is the right reference for ALL cells: the question is whether
# positions depart from uniform. It is NOT the right reference for one
# cluster's cells, which is why there is no per-cluster curve here --
# a cluster is a thinned subset of an already non-uniform pattern, and
# the honest per-cluster question (do these cells sit together more
# than labelling at random would put them) is what the neighbourhood
# enrichment above answers.
cd_ripley_pooled <- function(d, rmax = NULL, nr = 40L, min_cells = 20L) {
  if (!requireNamespace("spatstat.geom", quietly = TRUE) ||
      !requireNamespace("spatstat.explore", quietly = TRUE))
    cd_stop("Ripley's L needs the spatstat.geom and spatstat.explore packages")
  # An fv object names its recommended value column in attr(, "valu")
  # -- "iso" for a single Kest, something else once pooled -- so read
  # the name rather than assuming it, or the curve comes back empty.
  fv_y <- function(fv) {
    nm <- attr(fv, "valu")
    v <- if (!is.null(nm) && nm %in% names(fv)) fv[[nm]] else NULL
    if (is.null(v)) v <- fv[["iso"]]
    if (is.null(v)) {
      cn <- setdiff(names(fv), c("r", "theo"))
      if (length(cn)) v <- fv[[cn[[1]]]]
    }
    as.numeric(v)
  }
  pitch <- cd_spatial_pitch(d, margin = 0)
  # Default rmax at a quarter of the shorter tile side: the Ripley
  # correction degrades as r approaches the window size, and a curve
  # drawn out to half the window is mostly correction artefact.
  if (is.null(rmax)) rmax <- min(pitch) / 4
  r <- seq(0, rmax, length.out = nr)

  fvs <- list(); per <- list()
  for (t in unique(d$Tile)) {
    j <- which(d$Tile == t)
    if (length(j) < min_cells) next
    win <- spatstat.geom::owin(c(0, pitch[["w"]]), c(0, pitch[["h"]]))
    p <- try(spatstat.geom::ppp(d$X[j], d$Y[j], window = win,
                                checkargs = FALSE), silent = TRUE)
    if (inherits(p, "try-error")) next
    kk <- try(spatstat.explore::Kest(p, r = r, correction = "Ripley",
                                     ratio = TRUE), silent = TRUE)
    if (inherits(kk, "try-error") || length(fv_y(kk)) != length(r)) next
    fvs[[length(fvs) + 1L]] <- kk
    per[[length(per) + 1L]] <- sqrt(pmax(fv_y(kk), 0) / pi) - r
  }
  if (length(fvs) < 2L) cd_stop("too few tiles hold enough cells for a pooled estimate")

  pooled <- try(do.call(spatstat.explore::pool, fvs), silent = TRUE)
  if (!inherits(pooled, "try-error") && length(fv_y(pooled)) != length(r))
    pooled <- try(stop("pooled curve is not on the requested grid"),
                  silent = TRUE)
  if (inherits(pooled, "try-error")) {
    # Ratio pooling refused (it can, if a tile's denominator is
    # degenerate): fall back to the mean of the per-tile curves and
    # say so in meta, rather than dropping the panel.
    Lr <- rowMeans(do.call(cbind, per), na.rm = TRUE); how <- "mean of tiles"
  } else {
    Lr <- sqrt(pmax(fv_y(pooled), 0) / pi) - r; how <- "ratio pool"
  }
  M <- do.call(cbind, per)
  se <- apply(M, 1, function(v) stats::sd(v, na.rm = TRUE)) / sqrt(ncol(M))

  list(curve = data.frame(r = r, L = Lr, SE = se),
       meta = list(tiles = ncol(M), rmax = rmax, pooling = how,
                   cells = sum(d$Tile %in% unique(d$Tile)),
                   min_cells = min_cells,
                   unit = attr(d, "cols")$unit %||% "um"))
}

# ---- 6. Tile inventory and the one-line summary ---------------------

# Per-tile record: where it sits, how many cells, how many carry a
# label. The labelled fraction is the number to look at before reading
# the enrichment panel.
cd_spatial_tiles <- function(d) {
  s <- split(seq_len(nrow(d)), d$Tile)
  out <- do.call(rbind, lapply(names(s), function(t) {
    j <- s[[t]]
    data.frame(Tile = t, Well = d$Well[j][1], Group = d$Group[j][1],
               Lane = d$Lane[j][1], Row = d$TileRow[j][1],
               Col = d$TileCol[j][1], Cells = length(j),
               Labelled = sum(!is.na(d$Cluster[j])),
               Density = if ("Density" %in% names(d))
                 round(mean(d$Density[j], na.rm = TRUE), 1) else NA_real_,
               stringsAsFactors = FALSE)
  }))
  out$LabelledFrac <- round(out$Labelled / out$Cells, 3)
  out[order(out$Lane, out$Row, out$Col), , drop = FALSE]
}

cd_spatial_phrase <- function(cd) {
  if (!cd_has_spatial(cd)) return("No cell coordinates in this run.")
  d <- cd_spatial_df(cd)
  g <- cd_tile_grid(d$Tile)
  cc <- attr(d, "cols")
  sprintf(paste("%s cells with %s coordinates in %d tile%s across %d well%s;",
                "coordinates are tile-local%s."),
          cd_n(nrow(d)), if (identical(cc$unit, "um")) "micron" else "pixel",
          nrow(g), if (nrow(g) == 1L) "" else "s",
          length(unique(d$Well)), if (length(unique(d$Well)) == 1L) "" else "s",
          if (all(g$parsed)) ", tile addresses parse so the flowcell can be laid out"
          else ", some tile names do not parse to a flowcell address")
}
