# =====================================================================
# TetonFlow :: R/01e_cytoplasm.R
#
# A cytoplasm compartment, derived per cell as whole cell minus nucleus.
#
# Cells2Stats measures every protein, phospho and stain target twice: in
# the whole cell ("AKT1.B05") and in the nucleus ("AKT1_Nuclear.B05").
# Both are sums over the segmented region -- decoded counts for the
# probes, integrated intensity for the stains -- so the part of the cell
# outside the nucleus is their difference, and it is computed once, at
# load, into "AKT1_Cytoplasm.B05" with compartment "cytoplasm". Every
# page that takes a compartment can then offer it without knowing how it
# was made.
#
# A pair is used only when it behaves as a sum: the nucleus no larger
# than the whole cell in at least CD_CYTO_SUM_MIN of cells. A pair of
# MEAN intensities fails that (a nuclear stain is brighter on average in
# the nucleus than over the cell), and a difference of means is not a
# cytoplasmic value, so such a pair is skipped and named. A cell whose
# nuclear value exceeds its whole-cell value (a segmentation edge case)
# gets 0, and the number of such cells is recorded per column.
#
# Morphology is not included: its features are shapes, textures and
# per-region means, for which a difference means nothing.
# =====================================================================

CD_CYTO_CLASSES <- c("rna", "protein", "phospho", "cellpaint")
CD_CYTO_SUM_MIN <- 0.99

cd_add_cytoplasm <- function(run) {
  dt <- run$dt; cls <- run$cls
  if (is.null(dt) || is.null(cls) || !nrow(cls)) return(run)
  nuc <- cls[cls$compartment == "nuclear" & !is.na(cls$class) &
               cls$class %in% CD_CYTO_CLASSES, , drop = FALSE]
  made <- list(); skipped <- list(); new_rows <- list()
  for (i in seq_len(nrow(nuc))) {
    ncol_ <- nuc$col[i]
    ccol <- sub(C2S_NUCLEAR_RX, "", ncol_, perl = TRUE)
    ycol <- sub(C2S_NUCLEAR_RX, "_Cytoplasm", ncol_, perl = TRUE)
    if (identical(ccol, ncol_) || !ccol %in% names(dt) || !ncol_ %in% names(dt)) {
      skipped[[length(skipped) + 1L]] <- data.frame(
        Nuclear = ncol_, Cell = ccol, Reason = "no whole-cell column of the same name",
        stringsAsFactors = FALSE)
      next
    }
    if (ycol %in% names(dt)) next          # measured, not derived: kept as it is
    cv <- dt[[ccol]]; nv <- dt[[ncol_]]
    ok <- is.finite(cv) & is.finite(nv)
    share <- if (any(ok)) mean(nv[ok] <= cv[ok]) else NA_real_
    if (!is.finite(share) || share < CD_CYTO_SUM_MIN) {
      skipped[[length(skipped) + 1L]] <- data.frame(
        Nuclear = ncol_, Cell = ccol,
        Reason = sprintf(paste("the nucleus exceeds the whole cell in %.1f%% of cells,",
                               "so these are not sums and their difference is not a",
                               "cytoplasmic value"), 100 * (1 - share)),
        stringsAsFactors = FALSE)
      next
    }
    v <- cv - nv
    neg <- ok & v < 0
    if (any(neg)) v[neg] <- if (is.integer(v)) 0L else 0
    data.table::set(dt, j = ycol, value = v)
    r <- nuc[i, , drop = FALSE]
    r$col <- ycol
    r$base <- sub("_Nuclear(?=($|_))", "_Cytoplasm", r$base, perl = TRUE)
    r$compartment <- "cytoplasm"
    new_rows[[length(new_rows) + 1L]] <- r
    made[[length(made) + 1L]] <- data.frame(
      Column = ycol, Cell = ccol, Nuclear = ncol_, Class = nuc$class[i],
      Feature = nuc$feature[i], Clipped = sum(neg), Cells = sum(ok),
      stringsAsFactors = FALSE)
  }
  if (length(new_rows)) {
    add <- do.call(rbind, new_rows)
    cls <- rbind(cls, add[, names(cls), drop = FALSE])
    rownames(cls) <- NULL
  }
  run$dt <- dt
  run$cls <- cls
  run$cyto <- list(
    made = if (length(made)) do.call(rbind, made) else NULL,
    skipped = if (length(skipped)) do.call(rbind, skipped) else NULL)
  run
}

#' Is there a cytoplasm compartment for this assay?
cd_has_cytoplasm <- function(cd, assay = NULL) {
  if (is.null(cd) || is.null(cd$cls)) return(FALSE)
  k <- cd$cls$compartment == "cytoplasm"
  if (!is.null(assay)) k <- k & cd$cls$class %in% assay
  any(k)
}

#' The compartments a page can offer, as radio-button choices.
cd_compartment_choices <- function(cd = NULL, assay = NULL) {
  ch <- c("Whole cell" = "cell", "Nuclear" = "nuclear")
  if (is.null(cd) || cd_has_cytoplasm(cd, assay))
    ch <- c(ch, "Cytoplasm (whole cell minus nucleus)" = "cytoplasm")
  ch
}

#' One sentence on how the cytoplasm values were made, for captions and
#' the run record.
cd_cyto_phrase <- function(cd) {
  m <- cd$cyto$made
  if (is.null(m) || !nrow(m)) return("No cytoplasm values were derived for this run.")
  clip <- sum(m$Clipped)
  sprintf(paste("Cytoplasm = whole cell minus nucleus, per cell, for %d targets;",
                "%s cell value(s) where the nucleus exceeded the whole cell were set",
                "to 0 (%.3f%% of values)."),
          nrow(m), cd_n(clip), 100 * clip / max(1, sum(m$Cells)))
}
