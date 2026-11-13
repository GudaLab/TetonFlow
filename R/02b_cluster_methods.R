# =====================================================================
# TetonFlow :: R/02b_cluster_methods.R
#
# The clustering methods the Clustering page offers, all run on the same
# input -- the cells' principal components and the shared-nearest-
# neighbour graph built from them (cd_run_embedding) -- so a method can
# be swapped without changing anything else, and every partition's
# modularity is measured on that one graph, which makes them comparable.
#
#   Leiden (default)  community detection on the graph, swept over
#                     resolutions (igraph::cluster_leiden)
#   Louvain           the same objective with the older optimiser,
#                     swept over resolutions (igraph::cluster_louvain)
#   Fast greedy       agglomerative modularity on the graph; one
#                     partition, the one of highest modularity
#   k-means           on the components, swept over the number of
#                     clusters; fitted on at most CD_CLUSTER_FIT_MAX
#                     cells, every cell assigned to its nearest centre
#   Ward              hierarchical clustering of the components on a
#                     subsample of CD_CLUSTER_WARD_MAX cells, cut at
#                     each number of clusters; every other cell takes
#                     the cluster of its nearest subsampled cell
#   Gaussian mixture  mclust, full covariance ("VVV"), on the first
#                     CD_CLUSTER_GMM_DIMS components of a subsample of
#                     CD_CLUSTER_GMM_MAX cells, for each number of
#                     components; every cell assigned to its most
#                     probable component. The default choice is the
#                     number the BIC prefers.
#
# Left out, measured on the A549 example's graph (31,110 cells,
# 759,233 edges): Walktrap took 230 s and its best cut had 776 clusters,
# and its cost grows with the square of the cell count; Infomap took
# 216 s and returned 1,218 clusters; label propagation reached a
# modularity of 0.27 against Leiden's 0.54, has no parameter to adjust,
# and changes from run to run.
# =====================================================================

CD_CLUSTER_METHODS <- c(
  "Leiden (default)"                        = "leiden",
  "Louvain"                                 = "louvain",
  "Fast greedy (modularity, agglomerative)" = "fastgreedy",
  "k-means on the components"               = "kmeans",
  "Hierarchical, Ward linkage"              = "ward",
  "Gaussian mixture (mclust)"               = "gmm")
CD_CLUSTER_K          <- 2:15       # numbers of clusters tried by the k methods
CD_CLUSTER_K_DEFAULT  <- 8L
CD_CLUSTER_GMM_G      <- 2:12
CD_CLUSTER_FIT_MAX    <- .env_int("TETONDAVIS_CLUSTER_FIT_MAX", 50000L)
CD_CLUSTER_WARD_MAX   <- .env_int("TETONDAVIS_CLUSTER_WARD_MAX", 5000L)
CD_CLUSTER_GMM_MAX    <- .env_int("TETONDAVIS_CLUSTER_GMM_MAX", 5000L)
CD_CLUSTER_GMM_DIMS   <- 10L

cd_cluster_method <- function(method) {
  method <- tolower(as.character(method %||% "leiden"))[1]
  if (!method %in% CD_CLUSTER_METHODS)
    cd_stop(sprintf("unknown clustering method '%s'; one of %s", method,
                    paste(CD_CLUSTER_METHODS, collapse = ", ")))
  if (identical(method, "gmm") && !requireNamespace("mclust", quietly = TRUE))
    cd_stop("the Gaussian mixture needs the mclust package, which is not installed")
  method
}

cd_cluster_label <- function(method)
  sub(" \\(default\\)$", "", names(CD_CLUSTER_METHODS)[match(method, CD_CLUSTER_METHODS)])

#' What a method's sweep varies, and over which values.
cd_cluster_params <- function(method, values = NULL, chosen = NULL) {
  switch(method,
    leiden = , louvain = list(
      name = "resolution", label = sprintf("%s resolution", cd_cluster_label(method)),
      values = sort(unique(c(values %||% CD_DEFAULT_RESOLUTIONS, chosen %||% CD_DEFAULT_RESOLUTION))),
      chosen = chosen %||% CD_DEFAULT_RESOLUTION),
    fastgreedy = list(name = "none", label = "Fast greedy (one partition)",
                      values = 1, chosen = 1),
    kmeans = , ward = list(
      name = "clusters", label = "Number of clusters (k)",
      values = sort(unique(as.integer(c(values %||% CD_CLUSTER_K, chosen %||% CD_CLUSTER_K_DEFAULT)))),
      chosen = as.integer(chosen %||% CD_CLUSTER_K_DEFAULT)),
    gmm = list(name = "components", label = "Number of mixture components (G)",
               values = sort(unique(as.integer(c(values %||% CD_CLUSTER_GMM_G, chosen)))),
               chosen = if (is.null(chosen)) NULL else as.integer(chosen)))
}

#' The value a method uses when none is chosen; NULL where the method
#' chooses for itself (the mixture, by BIC) or has nothing to choose.
cd_cluster_default <- function(method)
  switch(method, leiden = , louvain = CD_DEFAULT_RESOLUTION,
         kmeans = , ward = CD_CLUSTER_K_DEFAULT, NULL)

# ---------------------------------------------------------------------
# The parameter menu on the clustering page.
#
# One menu, before and after a run: before, it is what Run clustering
# uses; after, choosing a value the run swept moves to that partition at
# once. A value carries its method ("leiden:0.5", "kmeans:8", "gmm:bic"):
# a bare 2 left in the menu from a Leiden run would otherwise be read as
# k = 2 by a k-means run started before the menu had redrawn.
# ---------------------------------------------------------------------
.cd_fmt_param <- function(v, name)
  if (name %in% c("clusters", "components")) as.character(as.integer(v)) else
    ifelse(abs(v - round(v)) < 1e-9, sprintf("%.1f", v), format(v, trim = TRUE))

#' list(label, choices, selected) for a method, or NULL when it has no
#' parameter. `emb`, a finished run by the same method, supplies the
#' values it swept and the one in use.
cd_cluster_menu <- function(method, emb = NULL) {
  p <- cd_cluster_params(method)
  if (identical(p$name, "none")) return(NULL)
  ran <- !is.null(emb) && identical(emb$method %||% "leiden", method) && NROW(emb$sweep) > 0L
  vals <- if (ran) sort(as.numeric(emb$sweep$resolution)) else p$values
  def <- cd_cluster_default(method)
  lab <- .cd_fmt_param(vals, p$name)
  if (!is.null(def)) lab[abs(vals - def) < 1e-9] <- paste(lab[abs(vals - def) < 1e-9], "(default)")
  best <- NULL
  if (identical(method, "gmm") && ran && !is.null(emb$bic) && any(is.finite(emb$bic)))
    best <- as.numeric(names(emb$bic)[which.max(emb$bic)])
  if (!is.null(best)) lab[abs(vals - best) < 1e-9] <- paste(lab[abs(vals - best) < 1e-9], "(best by BIC)")
  ch <- stats::setNames(paste0(method, ":", vals), lab)
  if (identical(method, "gmm") && !ran) ch <- c(`Best by BIC (default)` = "gmm:bic", ch)
  sel <- if (ran) paste0(method, ":", as.numeric(emb$resolution))
         else if (!is.null(def)) paste0(method, ":", def) else "gmm:bic"
  if (!sel %in% ch) sel <- ch[[1]]
  list(label = p$label, choices = ch, selected = sel)
}

#' A menu value split into its method and number (NA for "bic").
cd_cluster_parse <- function(value) {
  v <- as.character(value %||% "")[1]
  if (is.na(v) || !grepl(":", v, fixed = TRUE)) return(list(method = NA_character_, value = NA_real_))
  list(method = sub(":.*$", "", v), value = suppressWarnings(as.numeric(sub("^[^:]*:", "", v))))
}

#' The value a run by `method` should use, given the menu: the menu's
#' value when it is this method's and one the method offers; the method's
#' default otherwise (NULL for the mixture: the BIC chooses).
cd_cluster_choice <- function(method, value) {
  p <- cd_cluster_params(method)
  if (identical(p$name, "none")) return(NULL)
  m <- cd_cluster_parse(value)
  if (identical(m$method, method) && is.finite(m$value) && any(abs(p$values - m$value) < 1e-9))
    return(if (p$name %in% c("clusters", "components")) as.integer(m$value) else m$value)
  cd_cluster_default(method)
}

# mclust builds calls to its own functions and evaluates them in the
# caller's frame, so they are found only when mclust is attached. The
# app does not attach packages; evaluating in an environment whose parent
# is mclust's namespace gives those calls somewhere to find them.
.cd_mc <- function(expr, ...)
  eval(substitute(expr), list2env(list(...), parent = asNamespace("mclust")))

#' One membership vector per parameter value, named by the value.
.cd_cluster_partitions <- function(method, g, w, pcs, values, seed = 1234L,
                                   progress = NULL) {
  n <- nrow(pcs); out <- list()
  sub_of <- function(m) { set.seed(seed); if (n > m) sort(sample.int(n, m)) else seq_len(n) }
  if (method %in% c("leiden", "louvain")) {
    for (r in values) {
      cd_cancel_point()                    # Cancel running analysis: between values
      set.seed(seed)
      cl <- if (identical(method, "leiden"))
        igraph::cluster_leiden(g, objective_function = "modularity", weights = w,
                               resolution = r, n_iterations = 2L)
      else igraph::cluster_louvain(g, weights = w, resolution = r)
      out[[as.character(r)]] <- as.integer(igraph::membership(cl))
    }
  } else if (identical(method, "fastgreedy")) {
    out[["1"]] <- as.integer(igraph::membership(igraph::cluster_fast_greedy(g, weights = w)))
  } else if (identical(method, "kmeans")) {
    fit <- sub_of(CD_CLUSTER_FIT_MAX)
    for (kk in values) {
      cd_cancel_point()
      cd_note(progress, sprintf("k-means, k = %d", kk))
      set.seed(seed)
      km <- stats::kmeans(pcs[fit, , drop = FALSE], centers = kk, nstart = 10L,
                          iter.max = 100L)
      out[[as.character(kk)]] <- if (length(fit) == n) as.integer(km$cluster) else
        as.integer(RANN::nn2(km$centers, pcs, k = 1L)$nn.idx[, 1])
    }
  } else if (identical(method, "ward")) {
    sub <- sub_of(CD_CLUSTER_WARD_MAX)
    cd_note(progress, sprintf("Ward linkage on %s cells", cd_n(length(sub))))
    h <- stats::hclust(stats::dist(pcs[sub, , drop = FALSE]), method = "ward.D2")
    nn1 <- if (length(sub) == n) seq_len(n) else
      RANN::nn2(pcs[sub, , drop = FALSE], pcs, k = 1L)$nn.idx[, 1]
    for (kk in values) out[[as.character(kk)]] <- as.integer(stats::cutree(h, kk))[nn1]
  } else if (identical(method, "gmm")) {
    sub <- sub_of(CD_CLUSTER_GMM_MAX)
    d <- seq_len(min(ncol(pcs), CD_CLUSTER_GMM_DIMS))
    Xs <- pcs[sub, d, drop = FALSE]; Xa <- pcs[, d, drop = FALSE]
    cd_note(progress, sprintf("Gaussian mixtures with %d to %d components on %s cells",
                              min(values), max(values), cd_n(length(sub))))
    set.seed(seed)
    bic <- .cd_mc(mclustBIC(Xs, G = G, modelNames = "VVV", verbose = FALSE), Xs = Xs, G = values)
    bv <- stats::setNames(as.numeric(bic[, "VVV"]), rownames(bic))
    for (G in values) {
      if (!is.finite(bv[as.character(G)])) next   # that fit failed (singular)
      mod <- tryCatch(.cd_mc(mclustModel(Xs, bic, G = G, modelNames = "VVV"),
                             Xs = Xs, bic = bic, G = G), error = function(e) NULL)
      if (is.null(mod) || is.null(mod$parameters)) next
      z <- .cd_mc(estep(data = Xa, modelName = "VVV", parameters = p)$z,
                  Xa = Xa, p = mod$parameters)
      out[[as.character(G)]] <- max.col(z, ties.method = "first")
    }
    attr(out, "bic") <- bv
  }
  if (!length(out)) cd_stop(sprintf("%s produced no partition", cd_cluster_label(method)))
  out
}

#' The sweep table: one row per parameter value.
.cd_cluster_sweep <- function(memb, g, w, bic = NULL) {
  do.call(rbind, lapply(names(memb), function(v) {
    m <- memb[[v]]; sz <- table(m)
    data.frame(resolution = as.numeric(v), clusters = length(sz),
               resolved = sum(sz >= CLUSTER_MIN_CELLS),
               modularity = igraph::modularity(g, m, weights = w),
               singletons = sum(sz == 1L),
               frag_cells = sum(sz[sz < CLUSTER_MIN_CELLS]),
               bic = if (is.null(bic)) NA_real_ else unname(bic[v]))
  }))
}

#' What the run's sweep varies, for labels.
cd_emb_param_label <- function(e) {
  if (is.null(e)) return("Resolution")
  e$param_label %||% "Leiden resolution"
}
#' One phrase for the run's partition: "Leiden, resolution 0.6".
cd_emb_method_phrase <- function(e) {
  if (is.null(e)) return("")
  m <- e$method %||% "leiden"
  switch(e$param_name %||% "resolution",
    resolution = sprintf("%s, resolution %s", cd_cluster_label(m), format(e$resolution)),
    clusters   = sprintf("%s, k = %s", cd_cluster_label(m), format(e$resolution)),
    components = sprintf("%s, G = %s components", cd_cluster_label(m), format(e$resolution)),
    cd_cluster_label(m))
}
