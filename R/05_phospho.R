# =====================================================================
# TetonFlow :: R/05_phospho.R
#
# Phospho signalling: matched phospho / total antibody pairs into a
# ratio assay, then the same well-level contrast the rest of the app
# uses.
#
# Why the ratio is built at the WELL and not at the cell
# -----------------------------------------------------
# The obvious move is a per-cell log2(phospho / total) and a test over
# cells. On a real run that is not a measurement. In the reference
# panel the per-cell counts for a single antibody probe run at a median
# of 1-2 with 15-40% outright zeros, so a per-cell ratio is undefined
# for a large share of cells and quantised for the rest: log2(2/1) = 1
# and log2(3/1) = 1.58 are neighbouring values of a two-count probe,
# not a one-and-a-half-fold activation. Any pseudocount large enough to
# survive the zeros dominates the numbers it is protecting.
#
# So the ratio is a ratio of SUMS over the cells of a well:
#
#   log2( (sum phospho + 1) / (sum total + 1) )
#
# which lands in the thousands, where the pseudocount is irrelevant and
# only guards a dead well. The well stays the replicate, exactly as on
# the differential page, and the per-cell distribution is offered only
# as an aggregate over a cluster's cells -- never as a per-cell test.
#
# What a ratio buys, and when it stops buying it
# ----------------------------------------------
# Both members of a pair are normally stained in the same batch, so the
# ratio cancels that well's staining and detection efficiency -- the
# dominant well-to-well nuisance in this assay, and the reason a ratio
# beats testing the phospho channel alone. A pair that had to reach
# across batches to find its total does NOT cancel it, and is flagged
# cross-batch wherever it appears rather than being dropped.
# =====================================================================

# --- pair inventory ---------------------------------------------------
# cd_phospho_pairs() (R/00_utils.R) does the name matching. This adds
# the two facts the page has to disclose: whether the ratio cancels
# batch efficiency, and whether the total is a clean partner.
cd_phospho_usable <- function(cd, compartment = "cell",
                              match = c("exact", "partial")) {
  pp <- cd_phospho_pairs(cd)
  if (!nrow(pp)) return(pp)
  pp <- pp[pp$compartment %in% compartment & pp$match %in% match, , drop = FALSE]
  if (!nrow(pp)) return(pp)
  # Both columns must survive to the loaded table: a pair whose total
  # was dropped by a filter is not a pair.
  have <- names(cd$dt)
  pp <- pp[pp$phospho_col %in% have & pp$total_col %in% have, , drop = FALSE]
  if (!nrow(pp)) return(pp)
  bt <- cd$cls$batch[match(pp$total_col, cd$cls$col)]
  pp$total_batch <- bt
  pp$cross_batch <- !is.na(bt) & !is.na(pp$batch) & bt != pp$batch
  pp$Label <- ifelse(nzchar(pp$site), paste0(pp$protein, " ", pp$site),
                     pp$protein)
  rownames(pp) <- NULL
  pp
}

cd_has_phospho <- function(cd, min_pairs = 1L) {
  if (is.null(cd) || is.null(cd$dt) || is.null(cd$cls)) return(FALSE)
  nrow(cd_phospho_usable(cd, c("cell", "nuclear"))) >= min_pairs
}

# --- the ratio assay --------------------------------------------------
# Returns a pseudobulk-shaped object so cd_de_limma() can test it
# unchanged: one row per pair, one column per usable well.
#
# mode = "activity"      log2 phospho / total, within one compartment.
# mode = "translocation" log2 nuclear phospho / whole-cell phospho, for
#                        the same site. Not an activation readout -- it
#                        is where the phosphorylated protein sits, which
#                        for a transcription factor is the interesting
#                        half of the signal.
cd_phospho_pb <- function(cd, compartment = "cell",
                          mode = c("activity", "translocation"),
                          min_cells = CD_DE_MIN_WELL,
                          match = c("exact", "partial"), pairs = NULL) {
  mode <- match.arg(mode)
  if (is.null(cd) || is.null(cd$dt)) cd_stop("no run is loaded")
  if (identical(mode, "translocation")) {
    pc <- pairs %||% cd_phospho_usable(cd, "cell", match)
    pn <- cd_phospho_usable(cd, "nuclear", match)
    if (!nrow(pc) || !nrow(pn))
      cd_stop("translocation needs the same site in both compartments")
    k <- intersect(paste(pc$protein, pc$site), paste(pn$protein, pn$site))
    if (!length(k)) cd_stop("no site is measured in both compartments")
    pc <- pc[match(k, paste(pc$protein, pc$site)), , drop = FALSE]
    pn <- pn[match(k, paste(pn$protein, pn$site)), , drop = FALSE]
    num <- pn$phospho_col; den <- pc$phospho_col; pp <- pc
  } else {
    pp <- pairs %||% cd_phospho_usable(cd, compartment, match)
    if (!nrow(pp)) cd_stop("no matched phospho/total pair in this panel")
    num <- pp$phospho_col; den <- pp$total_col
  }

  des <- cd_well_design(cd, min_cells)
  use <- des$Well[des$Usable]
  if (!length(use)) cd_stop("no well reaches ", min_cells, " cells")
  keep <- which((cd$keep %||% rep(TRUE, nrow(cd$dt))) &
                  as.character(cd$dt$Well) %in% as.character(use))
  if (!length(keep)) cd_stop("no cell survives the filters in a usable well")
  wf <- factor(as.character(cd$dt$Well)[keep],
               levels = sort_clusters(as.character(use)))

  wsum <- function(col) as.numeric(tapply(cd$dt[[col]][keep], wf, sum,
                                          na.rm = TRUE))
  NUM <- vapply(num, wsum, numeric(nlevels(wf)))
  DEN <- vapply(den, wsum, numeric(nlevels(wf)))
  NUM[!is.finite(NUM)] <- 0; DEN[!is.finite(DEN)] <- 0
  # +1 on both sides: at well sums this is a rounding error, and it is
  # the only thing standing between a well with no signal and -Inf.
  mat <- t(log2((NUM + 1) / (DEN + 1)))
  NUM <- t(NUM); DEN <- t(DEN)
  dn <- list(pp$phospho_col, levels(wf))
  dimnames(mat) <- dn; dimnames(NUM) <- dn; dimnames(DEN) <- dn

  list(mat = mat, cells = as.integer(table(wf)),
       targets = pp$phospho_col, labels = pp$Label,
       type = "ratio", logged = TRUE,
       assay = if (identical(mode, "translocation")) "phospho_nuc_frac"
               else "phospho_ratio",
       compartment = compartment, mode = mode, pairs = pp,
       num = num, den = den,
       # Sums kept so a panel can show the two channels behind a ratio
       # rather than only the ratio.
       num_sum = NUM, den_sum = DEN)
}

# --- the contrast -----------------------------------------------------
cd_phospho_contrast <- function(cd, group, ref, alt, compartment = "cell",
                                mode = c("activity", "translocation"),
                                min_cells = CD_DE_MIN_WELL,
                                match = c("exact", "partial"),
                                floor = 0.25, progress = NULL) {
  mode <- match.arg(mode)
  if (identical(ref, alt)) cd_stop("pick two different groups")
  pb <- cd_phospho_pb(cd, compartment, mode, min_cells, match)
  des <- cd_well_design(cd, min_cells)
  if (!is.null(progress)) progress("testing phospho ratios")
  # The same moderated-t engine the protein page uses. Reused rather
  # than reimplemented: 19 pairs is too few rows to estimate each
  # variance on its own, which is precisely what eBayes borrowing is
  # for, and a second implementation would be a second thing to trust.
  out <- cd_de_limma(pb, des, group, ref, alt, progress = progress)
  pp <- pb$pairs
  i <- match(out$Feature, pp$phospho_col)
  data.table::set(out, j = "Protein",     value = pp$protein[i])
  data.table::set(out, j = "Site",        value = pp$site[i])
  data.table::set(out, j = "Match",       value = pp$match[i])
  data.table::set(out, j = "CrossBatch",  value = pp$cross_batch[i])
  data.table::set(out, j = "Total",       value = pp$total_col[i])
  data.table::set(out, j = "PassesFloor",
                  value = abs(out$log2FC) >= floor)
  # Group means of the ratio itself, so the table says what the ratio
  # IS and not only how much it moved.
  d <- des[des$Usable & !is.na(des[[group]]), , drop = FALSE]
  gm <- function(lv) {
    w <- intersect(as.character(d$Well[as.character(d[[group]]) == lv]),
                   colnames(pb$mat))
    if (!length(w)) rep(NA_real_, nrow(pb$mat))
    else rowMeans(pb$mat[, w, drop = FALSE], na.rm = TRUE)
  }
  j <- match(out$Feature, rownames(pb$mat))
  data.table::set(out, j = "RatioRef", value = gm(ref)[j])
  data.table::set(out, j = "RatioAlt", value = gm(alt)[j])
  data.table::setorder(out, P, na.last = TRUE)
  data.table::setattr(out, "engine", attr(out, "engine"))
  data.table::setattr(out, "fit", switch(
    mode,
    activity = "log2 well-summed phospho / total",
    translocation = "log2 well-summed nuclear / whole-cell phospho"))
  data.table::setattr(out, "mode", mode)
  data.table::setattr(out, "floor", floor)
  data.table::setattr(out, "pb", pb)
  data.table::setattr(out, "cross_batch", sum(pp$cross_batch, na.rm = TRUE))
  data.table::setattr(out, "partial", sum(pp$match == "partial"))
  data.table::setattr(out, "wells", ncol(pb$mat))
  out
}

# --- per-cluster activity --------------------------------------------
# The ratio again, but aggregated over the cells of one cluster within
# one well: which subpopulation carries a shift the whole-well ratio
# reports. Clusters below the floor are dropped, for the reason given
# in cd_de_composition().
cd_phospho_by_cluster <- function(cd, group = NULL, compartment = "cell",
                                  mode = c("activity", "translocation"),
                                  min_cells = CD_DE_MIN_WELL,
                                  min_cluster = CLUSTER_MIN_CELLS,
                                  match = c("exact", "partial"),
                                  features = NULL) {
  mode <- match.arg(mode)
  if (!cd_has_emb(cd)) cd_stop("per-cluster activity needs clusters")
  pb <- cd_phospho_pb(cd, compartment, mode, min_cells, match)
  num <- pb$num; den <- pb$den
  if (!is.null(features)) {
    i <- which(pb$targets %in% features)
    if (!length(i)) cd_stop("none of those pairs is in the panel")
    num <- num[i]; den <- den[i]; lab <- pb$labels[i]
  } else lab <- pb$labels

  cells <- cd$emb$cells
  ok <- as.character(cd$dt$Well[cells]) %in% colnames(pb$mat)
  cl <- as.character(cd$emb$clusters)[ok]
  wl <- as.character(cd$dt$Well[cells])[ok]
  row <- cells[ok]
  n <- table(cl)
  big <- names(n)[n >= min_cluster]
  small <- length(n) - length(big)
  inb <- cl %in% big
  if (!any(inb))
    return(structure(data.table::data.table(
      Feature = character(0), Label = character(0), Cluster = character(0),
      Well = character(0), Group = character(0), Cells = integer(0),
      LogRatio = numeric(0)), small = small, min_cluster = min_cluster))
  key <- interaction(cl[inb], wl[inb], drop = TRUE, sep = "\r")
  agg <- function(col) as.numeric(tapply(cd$dt[[col]][row[inb]], key, sum,
                                         na.rm = TRUE))
  kk <- levels(key)
  parts <- do.call(rbind, strsplit(kk, "\r", fixed = TRUE))
  g <- if (!is.null(group)) {
    des <- cd_well_design(cd, min_cells)
    as.character(des[[group]])[match(parts[, 2L], as.character(des$Well))]
  } else NA_character_
  ncell <- as.integer(table(key))
  out <- data.table::rbindlist(lapply(seq_along(num), function(j) {
    a <- agg(num[j]); b <- agg(den[j])
    a[!is.finite(a)] <- 0; b[!is.finite(b)] <- 0
    data.table::data.table(
      Feature = num[j], Label = lab[j],
      Cluster = parts[, 1L], Well = parts[, 2L], Group = g,
      Cells = ncell, NumSum = a, DenSum = b,
      LogRatio = log2((a + 1) / (b + 1)))
  }))
  data.table::setattr(out, "small", small)
  data.table::setattr(out, "min_cluster", min_cluster)
  data.table::setattr(out, "mode", mode)
  out
}

# --- one phrase for the header ---------------------------------------
cd_phospho_phrase <- function(x) {
  if (inherits(x, "data.table") && !is.null(attr(x, "mode"))) {
    n <- sum(!is.na(x$FDR) & x$FDR <= 0.05)
    return(sprintf("%d of %d pair%s move at FDR <= 0.05", n, nrow(x),
                   if (nrow(x) == 1) "" else "s"))
  }
  pp <- cd_phospho_usable(x, c("cell", "nuclear"))
  if (!nrow(pp)) return("no matched pair in this panel")
  sprintf("%d pair%s across %d protein%s",
          nrow(pp), if (nrow(pp) == 1) "" else "s",
          length(unique(pp$protein)),
          if (length(unique(pp$protein)) == 1) "" else "s")
}
