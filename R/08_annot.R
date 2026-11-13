# =====================================================================
# TetonFlow :: R/08_annot.R
#
# Cell state annotation.
#
# What this page does NOT do: assign cell types against a reference
# atlas. There is no atlas for a targeted protein/phospho cytoprofiling
# panel, and pretending otherwise is the single easiest way to put a
# confident biological name on an arbitrary cluster. What it does
# instead is narrower and defensible: score each cell against curated
# signalling modules, aggregate per cluster, and name each cluster after
# the module it scores highest on -- while reporting how far ahead that
# module actually is, and how much of it the panel measures.
#
# Three numbers therefore travel with every label and appear in the
# table, the caption and the export:
#
#   Z       the cluster's mean score for the winning module, standardised
#           across clusters. Standardising ACROSS clusters (not across
#           modules) is what makes "cluster 3 is the NF-kB one" a
#           statement about clusters; standardising the other way would
#           only say which module happens to have the widest scale.
#   Margin  Z minus the runner-up module's Z. A cluster whose top two
#           modules sit 0.1 apart has not been characterised, and the
#           call is reported as ambiguous rather than resolved by
#           rounding.
#   Size    how many members of the module the panel carries. A label
#           resting on 3 of 28 members is a different claim from one
#           resting on 25, and the table says which it is.
#
# Labels are provisional by construction, so nothing here overwrites
# the cluster ids: cd$annot holds the mapping, and the per-cell columns
# it materialises are additions.
# =====================================================================


# ---------------------------------------------------------------------
# Score matrix
# ---------------------------------------------------------------------

#' Module scores for annotation, reusing the markers page's if usable.
#'
#' The markers page already scores modules, and re-scoring the same
#' sets over the same cells would cost tens of seconds to reproduce a
#' matrix that is already in the object. It is reused only when it
#' covers the sets asked for -- a matrix built from MSigDB hallmark
#' cannot answer a question about the curated sets.
#'
#' @param cd run object.
#' @param sets named list in cd_signature_list() shape.
#' @param method scoring method passed to cd_module_score().
#' @param reuse allow reuse of cd$scores.
#' @return cells x modules matrix, or NULL when nothing is scorable.
cd_annot_scores <- function(cd, sets = NULL, method = "ucell",
                            reuse = TRUE, progress = NULL) {
  if (!cd_has_emb(cd)) return(NULL)
  if (is.null(sets)) sets <- cd_annot_sets(cd)
  if (!length(sets)) return(NULL)

  # Reuse the markers page's matrix only if it answers the same
  # question: same sets, same cells, and ranked over the same feature
  # universe. That page lets the user pick assays, so its scores can
  # have been ranked over morphology features too -- reusing those
  # here would report a number this page would never compute.
  A <- cd_annot_assays(cd)
  uni <- colnames(cd_feature_matrix(cd, A, rows = cd$emb$rows,
                                    scale = FALSE))
  S <- if (isTRUE(reuse)) cd$scores else NULL
  if (!is.null(S) && all(names(sets) %in% colnames(S)) &&
      nrow(S) == length(cd$emb$rows) &&
      setequal(attr(S, "universe") %||% character(0), uni))
    return(S[, names(sets), drop = FALSE])

  cd_module_score(cd, sets, method = method, assays = A,
                  progress = progress)
}

#' The curated sets a run can actually support.
#'
#' Sets are dropped, not reported short, below CD_AN_MIN_SIZE members --
#' the same rule cd_signature_list() applies on the markers page, for
#' the same reason: a module score over one measured member is that
#' member wearing a pathway's name.
cd_annot_sets <- function(cd, min_size = CD_AN_MIN_SIZE,
                          assays = CD_AN_ASSAYS) {
  if (is.null(cd) || is.null(cd$norm)) return(list())
  f <- cd_assay_features(cd, assays = cd_annot_assays(cd, assays))
  if (!length(f)) return(list())
  cd_signature_list(f, min_size = min_size,
                    sets = cd_curated_sets(),
                    labels = cd_feature_labels(cd, f),
                    genes  = cd_feature_genes(cd, f))
}


#' Which of the requested assays this run actually carries.
#'
#' Every call that touches the score universe goes through this, so the
#' sets, the scores and the null can never be built over three
#' different feature universes -- which is exactly the kind of
#' divergence that makes a score reproducible only by accident.
cd_annot_assays <- function(cd, assays = CD_AN_ASSAYS) {
  if (is.null(cd) || is.null(cd$norm)) return(character(0))
  have <- names(cd$norm$assays)
  out <- intersect(assays, have)
  if (!length(out)) out <- have
  out
}


# ---------------------------------------------------------------------
# What the z scale can reach
# ---------------------------------------------------------------------

#' The largest z a single group can attain, given the group count.
#'
#' Standardising across G groups bounds the result at (G-1)/sqrt(G) --
#' one group high, the rest equal. Reported next to every margin
#' because the same absolute margin is a different standard of evidence
#' at different G, and a reader comparing two runs needs the ceiling to
#' compare them at all.
cd_annot_zmax <- function(n_groups) {
  G <- as.integer(n_groups)
  if (!length(G) || is.na(G) || G < 2L) return(NA_real_)
  (G - 1) / sqrt(G)
}

#' The default margin for a run with this many groups.
#'
#' A fraction of the attainable ceiling (CD_AN_MARGIN_FRAC), floored so
#' that a two- or three-group run does not end up with a margin small
#' enough to call anything.
cd_annot_margin <- function(n_groups, frac = CD_AN_MARGIN_FRAC) {
  zm <- cd_annot_zmax(n_groups)
  if (!is.finite(zm)) return(0.5)
  max(0.15, round(frac * zm, 2))
}


# ---------------------------------------------------------------------
# Cluster x module matrix
# ---------------------------------------------------------------------

#' Per-group mean score, standardised across groups.
#'
#' @param cd run object.
#' @param S score matrix from cd_annot_scores().
#' @param group grouping passed to .cd_group_vec().
#' @param min_cells groups below this are dropped, as everywhere else.
#' @return list(m = raw group means, z = across-group z, cells = sizes,
#'   sizes = matched module sizes, scaled = whether z is meaningful).
cd_annot_matrix <- function(cd, S, group = "Cluster",
                            min_cells = CD_AN_MIN_CELLS) {
  if (is.null(S)) return(NULL)
  g <- .cd_group_vec(cd, group)
  if (is.null(g)) return(NULL)
  keep <- !is.na(g)
  if (!any(keep)) return(NULL)

  sz <- table(droplevels(g[keep]))
  big <- names(sz)[sz >= min_cells]
  if (!length(big)) return(NULL)
  keep <- keep & as.character(g) %in% big

  gg <- factor(as.character(g[keep]), levels = big)
  m <- t(vapply(split(seq_len(sum(keep)), gg), function(i)
    colMeans(S[keep, , drop = FALSE][i, , drop = FALSE]),
    numeric(ncol(S))))
  if (ncol(S) == 1L) m <- matrix(m, ncol = 1L, dimnames = list(big, colnames(S)))

  # z across groups, one module at a time. With two groups a z score is
  # +-0.707 by construction and says nothing, so it is not computed --
  # the page falls back to the raw means and the caption says so.
  scaled <- nrow(m) >= 3L
  z <- if (scaled) {
    zz <- apply(m, 2L, function(v) {
      s <- stats::sd(v)
      if (!is.finite(s) || s == 0) rep(0, length(v)) else (v - mean(v)) / s
    })
    matrix(zz, nrow = nrow(m), dimnames = dimnames(m))
  } else m

  list(m = m, z = z, cells = as.integer(sz[big]),
       sizes = attr(S, "sizes") %||% rep(NA_integer_, ncol(S)),
       scaled = scaled, group = group,
       min_cells = as.integer(min_cells))
}


# ---------------------------------------------------------------------
# Assignment
# ---------------------------------------------------------------------

#' Name each group after its highest-scoring module.
#'
#' @param margin smallest Z gap to the runner-up that counts as a call.
#' @return data.table(Group, Cells, Label, Module, Z, Margin, Runner,
#'   Size, Members, Call) ordered by group, with the inputs as attrs.
cd_annot_assign <- function(cd, S, group = "Cluster",
                            min_cells = CD_AN_MIN_CELLS,
                            margin = NULL) {
  M <- cd_annot_matrix(cd, S, group = group, min_cells = min_cells)
  if (is.null(M)) return(NULL)
  z <- M$z
  nm <- colnames(z)
  # Scaled to the group count unless the caller names an absolute.
  if (is.null(margin)) margin <- cd_annot_margin(nrow(z))

  ord <- t(apply(z, 1L, function(v) order(v, decreasing = TRUE)))
  top <- nm[ord[, 1L]]
  run <- if (ncol(z) >= 2L) nm[ord[, 2L]] else rep(NA_character_, nrow(z))
  ztop <- vapply(seq_len(nrow(z)), function(i) z[i, ord[i, 1L]], numeric(1))
  zrun <- if (ncol(z) >= 2L)
    vapply(seq_len(nrow(z)), function(i) z[i, ord[i, 2L]], numeric(1)) else
      rep(NA_real_, nrow(z))
  gap <- ztop - zrun

  # A module can win a cluster while being below that cluster's own
  # average across modules -- i.e. the cluster is not high on anything.
  # That is not an annotation either, so it is called out separately.
  above <- ztop > 0

  call <- ifelse(!above, "not distinctive",
                 ifelse(is.na(gap) | gap >= margin, "assigned", "ambiguous"))

  res <- data.table::data.table(
    Group   = rownames(z),
    Cells   = M$cells,
    Label   = ifelse(call == "assigned", top, rownames(z)),
    Module  = top,
    Z       = round(ztop, 3),
    Margin  = round(gap, 3),
    Runner  = run,
    Size    = as.integer(M$sizes[match(top, nm)]),
    Call    = call)
  data.table::setattr(res, "matrix", M)
  data.table::setattr(res, "margin", margin)
  data.table::setattr(res, "zmax", cd_annot_zmax(nrow(z)))
  data.table::setattr(res, "scaled", M$scaled)
  data.table::setattr(res, "group", group)
  data.table::setattr(res, "modules", nm)
  res
}


# ---------------------------------------------------------------------
# Cell cycle phase
# ---------------------------------------------------------------------

#' A size-matched random-set baseline, scored the same way.
#'
#' Needed because the two scoring methods do not share a zero. The z
#' method already subtracts an expression-matched control, so its scores
#' are centred; a UCell score is 1 - (rank sum - min)/(n(rmax - n)),
#' which is bounded in [0, 1] and strictly positive, so it has no
#' natural zero at all. Comparing a UCell score against zero therefore
#' calls every cell cycling -- measured on the built-in example, 11772
#' of 11772 before this was added.
#'
#' The baseline is built the way the z method builds its own: random
#' sets of the same size as the real module, drawn from the same feature
#' universe and excluding the module's own members, scored by the same
#' method and averaged per cell. Subtracting it makes zero mean "no
#' better than a random module of this size" under either method.
#'
#' Size matching is not optional for UCell: n appears twice in its
#' formula, so a null of the wrong size is a different quantity.
#'
#' @return cells x sets matrix of baselines, or NULL when the panel is
#'   too small to draw a null from.
.cd_annot_null <- function(cd, sets, method = "ucell", nctrl = 20L,
                           seed = 1234L) {
  f <- cd_assay_features(cd, assays = cd_annot_assays(cd))
  if (length(f) < 4L || !length(sets)) return(NULL)
  set.seed(seed)
  spec <- list()
  for (nm in names(sets)) {
    k <- length(sets[[nm]]$features)
    pool <- setdiff(f, sets[[nm]]$features)
    if (length(pool) < k) return(NULL)
    for (i in seq_len(nctrl))
      spec[[sprintf("%s..null%d", nm, i)]] <-
        list(label = "", features = sample(pool, k))
  }
  N <- cd_module_score(cd, spec, method = method,
                       assays = cd_annot_assays(cd))
  if (is.null(N)) return(NULL)
  grp <- sub("\\.\\.null[0-9]+$", "", colnames(N))
  out <- vapply(names(sets), function(nm) {
    j <- which(grp == nm)
    if (!length(j)) rep(NA_real_, nrow(N)) else rowMeans(N[, j, drop = FALSE])
  }, numeric(nrow(N)))
  matrix(out, nrow = nrow(N), dimnames = list(NULL, names(sets)))
}

#' Per-cell cycle phase from the G1/S and G2/M module scores.
#'
#' The usual two-score rule: a cell is called for whichever phase module
#' it scores highest on, provided that score clears a size-matched
#' random baseline (see .cd_annot_null -- the two scoring methods do not
#' share a zero, so the baseline is computed rather than assumed).
#' Cells that clear neither are "non-cycling", which for a
#' fixed-timepoint image panel is the honest label: it covers G0, G1 and
#' anything the two modules cannot see.
#'
#' @param sets the sets S was scored from; needed to size-match the
#'   baseline. Without them the phase is not called at all, rather than
#'   called against a zero that does not exist.
#' @return factor over the embedded cells, or NULL when the panel does
#'   not carry both phase modules at usable size.
cd_annot_phase <- function(cd, S, sets = NULL, thresh = 0, nctrl = 20L) {
  if (is.null(S)) return(NULL)
  g1 <- grep("^Cell cycle: G1/S$", colnames(S))
  g2 <- grep("^Cell cycle: G2/M$", colnames(S))
  if (!length(g1) || !length(g2)) return(NULL)
  nm <- colnames(S)[c(g1[1L], g2[1L])]

  a <- S[, g1[1L]]; b <- S[, g2[1L]]
  meth <- attr(S, "method") %||% "ucell"
  base <- NULL
  if (!identical(meth, "zscore")) {
    if (is.null(sets)) sets <- cd_annot_sets(cd)
    ph_sets <- sets[intersect(nm, names(sets))]
    if (length(ph_sets) != 2L) return(NULL)
    base <- .cd_annot_null(cd, ph_sets, method = meth, nctrl = nctrl)
    if (is.null(base) || anyNA(base)) return(NULL)
    a <- a - base[, nm[1L]]; b <- b - base[, nm[2L]]
  }

  ph <- ifelse(a <= thresh & b <= thresh, "Non-cycling",
               ifelse(a >= b, "G1/S", "G2/M"))
  out <- factor(ph, levels = c("G1/S", "G2/M", "Non-cycling"))
  attr(out, "sizes") <- (attr(S, "sizes") %||% c(NA, NA))[c(g1[1L], g2[1L])]
  attr(out, "thresh") <- thresh
  attr(out, "baselined") <- !is.null(base)
  attr(out, "scores") <- cbind(`G1/S` = a, `G2/M` = b)
  out
}


# ---------------------------------------------------------------------
# Write-back
# ---------------------------------------------------------------------

#' Store an annotation on the run and materialise its per-cell columns.
#'
#' Cluster ids are never overwritten: the mapping lives in cd$annot and
#' the per-cell columns are additions, so a label the user disagrees
#' with can be changed or dropped without re-running anything upstream.
#' Cells outside the embedding get NA rather than a guess -- they were
#' never scored, and filling them would make the column claim a
#' coverage it does not have.
#'
#' @param map named character vector, group level -> label.
#' @param phase optional factor from cd_annot_phase().
#' Each embedded cell's label under a group -> label map: its group's
#' label, or the group's own id where the map has none (a group under the
#' cell floor). The rule Apply uses, so the composition shown for a
#' proposal is the one applying it gives.
cd_annot_cell_labels <- function(cd, map, group = "Cluster") {
  g <- .cd_group_vec(cd, group)
  if (is.null(g)) cd_stop("That grouping is not available on this run.")
  lab <- unname(map[as.character(g)])
  lab[is.na(lab)] <- as.character(g)[is.na(lab)]
  lab
}

cd_annot_apply <- function(cd, map, asg = NULL, phase = NULL,
                           group = "Cluster") {
  stopifnot(cd_has_emb(cd))
  lab <- cd_annot_cell_labels(cd, map, group)
  cells <- cd$emb$cells

  v <- rep(NA_character_, nrow(cd$dt))
  v[cells] <- lab
  data.table::set(cd$dt, j = "cellstate", value = v)

  if (!is.null(phase)) {
    p <- rep(NA_character_, nrow(cd$dt))
    p[cells] <- as.character(phase)
    data.table::set(cd$dt, j = "phase", value = p)
  }

  cd$annot <- list(
    group = group, map = map, table = asg,
    phase = if (is.null(phase)) NULL else table(phase),
    n_assigned = sum(!is.na(v)),
    n_labels = length(unique(lab)),
    at = Sys.time())

  # The run object is a list, so this returns the annotated run and the
  # caller assigns it -- exactly as cd_normalise() and cd_run_embedding()
  # do. (The per-cell column above lands by data.table reference either
  # way, which is precisely why the metadata must not be allowed to
  # diverge from it.)
  stage_mark(cd, "annot", detail = sprintf(
    "%d label(s) over %s cell(s)%s", cd$annot$n_labels,
    cd_n(cd$annot$n_assigned),
    if (is.null(phase)) "" else "; cell cycle phase called"))
}

#' Forget an annotation and its per-cell columns.
#'
#' Called when re-embedding or moving the resolution changes the
#' clusters underneath: a label that names cluster 3 is meaningless once
#' cluster 3 is a different set of cells, and a stale cellstate column
#' would keep being offered in every grouping menu as though it were
#' current.
cd_annot_forget <- function(cd) {
  cd$annot <- NULL
  for (j in c("cellstate", "phase"))
    if (!is.null(cd$dt) && j %in% names(cd$dt))
      data.table::set(cd$dt, j = j, value = NULL)
  cd
}

cd_has_annot <- function(cd)
  !is.null(cd) && !is.null(cd$annot) && length(cd$annot$map) > 0L


# ---------------------------------------------------------------------
# Composition and summary
# ---------------------------------------------------------------------

#' How the labels distribute over another grouping.
#'
#' Per-well percentages, because a label that appears in one well of a
#' condition and not its replicate is a plate effect and should be
#' visible as one.
cd_annot_composition <- function(cd, by = "Group", labels = NULL) {
  # `labels`: one per embedded cell (a proposal, cd_annot_cell_labels);
  # NULL reads the applied cellstate column.
  if (!cd_has_emb(cd)) return(NULL)
  if (is.null(labels) && !cd_has_annot(cd)) return(NULL)
  cells <- cd$emb$cells
  lab <- if (is.null(labels)) cd$dt$cellstate[cells] else as.character(labels)
  if (length(lab) != length(cells)) cd_stop("one label per embedded cell is needed")
  g <- .cd_group_vec(cd, by)
  w <- as.character(cd$dt$Well[cells])
  if (is.null(g)) return(NULL)
  ok <- !is.na(lab) & !is.na(g)
  if (!any(ok)) return(NULL)

  d <- data.table::data.table(Label = lab[ok], Group = as.character(g[ok]),
                              Well = w[ok])
  per <- d[, .(Cells = .N), by = .(Group, Well, Label)]
  per[, Pct := 100 * Cells / sum(Cells), by = .(Group, Well)]
  out <- per[, .(Wells = data.table::uniqueN(Well), Cells = sum(Cells),
                 Pct = mean(Pct), PctSD = stats::sd(Pct)),
             by = .(Group, Label)]
  data.table::setorder(out, Group, -Pct)
  out[]
}

#' One-paragraph account of the annotation, for the caption and report.
cd_annot_phrase <- function(cd, asg) {
  if (is.null(asg) || !nrow(asg)) return("")
  n_ok <- sum(asg$Call == "assigned")
  n_amb <- sum(asg$Call == "ambiguous")
  n_flat <- sum(asg$Call == "not distinctive")
  zm <- attr(asg, "zmax") %||% cd_annot_zmax(nrow(asg))
  mg <- attr(asg, "margin") %||% cd_annot_margin(nrow(asg))
  s <- sprintf(paste("Of %d group(s) scored, %d took a module by at least",
                     "%.2f z; %d were within that margin of the runner-up",
                     "and %d scored below their own average across modules."),
               nrow(asg), n_ok, mg, n_amb, n_flat)
  if (is.finite(zm))
    s <- paste(s, sprintf(paste("With %d groups the most any one of them",
                                "can reach is %.2f z, so that margin is",
                                "%.0f%% of the attainable range."),
                          nrow(asg), zm, 100 * mg / zm))
  if (!isTRUE(attr(asg, "scaled")))
    s <- paste(s, paste("With fewer than three groups the scores are",
                        "reported as raw means, not z, so the margins are",
                        "on the score's own scale."))
  if (n_ok) {
    top <- asg[Call == "assigned"][which.max(Z)]
    s <- paste(s, sprintf(
      paste("The clearest is group %s at %.2f z on %s, a module the panel",
            "carries %d member(s) of."),
      top$Group, top$Z, top$Module, top$Size))
  }
  paste(s, paste("Labels name the highest-scoring module, not a cell type:",
                 "this panel has no reference atlas behind it."))
}
