# =====================================================================
# TetonFlow :: R/06c_images.R
#
# Cell images: each imaged field's stain image and segmentation masks,
# with the analysis drawn on the cells themselves.
#
# A run carries images when its bundle holds images/images.json -- the
# built-in example does, and setup/make_example_data.py documents the
# layout so a user's own bundle can follow it. Per imaging field the JSON
# names one 8-bit image per stain, a 16-bit cell mask whose pixels hold
# each cell's label, and a nuclear mask; it gives the pixel size and how
# the cell table's ids and pixel coordinates map onto the image.
#
# Three rules:
#   1. A colour on the image is on that cell. Cells are coloured through
#      their own mask pixels, found by id, never by a dot dropped at a
#      centroid -- so what the picture shows is the segmentation the
#      numbers came from.
#   2. Display ranges are shared by every field (fixed when the bundle
#      was built) and the brightness control scales every stain alike,
#      so two wells side by side compare honestly; captions state the
#      ranges.
#   3. Images are decoded lazily, held as bytes, and cached a few fields
#      at a time -- a field is six 5-megapixel stains.
# =====================================================================

CD_IMG_CACHE_FIELDS <- .env_int("TETONDAVIS_IMG_CACHE", 3L)
CD_IMG_MAX_PX <- .env_int("TETONDAVIS_IMG_MAX_PX", 1600L)   # longest side drawn
CD_IMG_NA_COLOUR <- "#9A9A9A"         # cells not in the analysis
# White: the discrete palettes include a yellow (Okabe-Ito's fourth
# colour), so a yellow nuclear outline reads as "cluster 4".
CD_IMG_NUC_COLOUR <- "#FFFFFF"
CD_IMG_LABEL_MAX <- 200L              # per-cell labels only when this few are in view
.cd_img_cache <- new.env(parent = emptyenv())

# ---------------------------------------------------------------------
# 1. Reading the bundle's image index
# ---------------------------------------------------------------------

#' Parse images/images.json and check every file it names exists.
#' A missing file is an error naming the file: a viewer that silently
#' skips a stain would show a different picture from the one described.
cd_read_images_meta <- function(path) {
  if (is.null(path) || !length(path) || is.na(path) || !file.exists(path)) return(NULL)
  m <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  dir <- dirname(path)
  ch <- m$channels
  if (!length(ch)) cd_stop("images.json lists no stains")
  chan <- data.frame(
    Stain = vapply(ch, function(x) as.character(x$stain), ""),
    Batch = vapply(ch, function(x) as.character(x$batch %||% ""), ""),
    Column = vapply(ch, function(x) as.character(x$column %||% ""), ""),
    Min = vapply(ch, function(x) as.numeric(x$display_min %||% NA), 0),
    Max = vapply(ch, function(x) as.numeric(x$display_max %||% NA), 0),
    Colour = vapply(ch, function(x) as.character(x$colour %||% "#FFFFFF"), ""),
    Default = vapply(ch, function(x) isTRUE(x$default), TRUE),
    stringsAsFactors = FALSE)
  if (!any(chan$Default)) chan$Default[seq_len(min(3L, nrow(chan)))] <- TRUE
  fl <- m$fields
  if (!length(fl)) cd_stop("images.json lists no imaging fields")
  files <- list()
  for (f in fl) {
    st <- unlist(f$images)
    miss <- setdiff(chan$Stain, names(st))
    if (length(miss)) cd_stop(sprintf("field %s has no image for %s", f$tile,
                                      paste(miss, collapse = ", ")))
    paths <- c(file.path(dir, st[chan$Stain]), file.path(dir, f$cell_mask))
    gone <- paths[!file.exists(paths)]
    if (length(gone)) cd_stop("image file(s) listed in images.json are missing: ",
                              paste(basename(gone), collapse = ", "))
    files[[f$tile]] <- list(
      stains = stats::setNames(file.path(dir, st[chan$Stain]), chan$Stain),
      cell_mask = file.path(dir, f$cell_mask),
      nucleus_mask = if (!is.null(f$nucleus_mask) &&
                         file.exists(file.path(dir, f$nucleus_mask)))
        file.path(dir, f$nucleus_mask) else NA_character_)
  }
  fields <- data.frame(
    Well = vapply(fl, function(x) as.character(x$well), ""),
    Tile = vapply(fl, function(x) as.character(x$tile), ""),
    FieldIndex = vapply(fl, function(x) as.integer(x$field_index %||% NA), 0L),
    Cells = vapply(fl, function(x) as.integer(x$cells %||% NA), 0L),
    stringsAsFactors = FALSE)
  list(dir = dir, meta = m, channels = chan, fields = fields, files = files,
       width = as.integer(m$width), height = as.integer(m$height),
       px_um = as.numeric(m$pixel_size_um),
       binning = as.numeric(m$binning %||% 1),
       # "Cell = 65536 * field_index + label" when the table's ids carry
       # the field; otherwise the label IS the Cell id.
       id_encoded = grepl("65536", m$cell_id %||% ""))
}

#' Keep only fields whose cells are in the table, and record the reason
#' for any that are dropped.
cd_images_attach <- function(run, path) {
  im <- tryCatch(cd_read_images_meta(path), error = function(e) e)
  if (inherits(im, "error")) {
    run$images <- NULL
    run$img_note <- paste("Images were not loaded:", conditionMessage(im))
    return(run)
  }
  if (is.null(im)) return(run)
  if (!all(c("Tile", "X", "Y") %in% names(run$dt))) {
    run$img_note <- paste("Images were not loaded: the cell table has no Tile, X and Y",
                             "columns to place the cells on them.")
    return(run)
  }
  have <- unique(as.character(run$dt$Tile))
  gone <- setdiff(im$fields$Tile, have)
  im$fields <- im$fields[im$fields$Tile %in% have, , drop = FALSE]
  im$files <- im$files[im$fields$Tile]
  if (!nrow(im$fields)) {
    run$img_note <- "Images were not loaded: none of their fields is in the cell table."
    return(run)
  }
  run$images <- im
  run$img_note <- if (length(gone)) sprintf(
    "%d imaged field(s) have no cells in the table and are not offered: %s.",
    length(gone), paste(gone, collapse = ", ")) else NULL
  run
}

# [[ ]] rather than $: a run list without an `images` element would
# otherwise partial-match a longer name beginning with "images" and
# hand back the wrong thing.
cd_has_images <- function(cd) {
  im <- if (is.list(cd)) cd[["images"]] else NULL
  is.list(im) && NROW(im$fields) > 0L
}

#' The imaged fields, with what the viewer's chooser shows.
cd_image_fields <- function(cd) {
  if (!cd_has_images(cd)) return(data.frame())
  f <- cd$images$fields
  w <- as.data.frame(cd$wells)
  f$Condition <- as.character(w$WellLabel[match(f$Well, w$Well)])
  n <- table(as.character(cd$dt$Tile))
  f$Cells <- as.integer(n[f$Tile])
  keep <- cd$keep %||% rep(TRUE, nrow(cd$dt))
  nk <- table(as.character(cd$dt$Tile[keep]))
  f$Kept <- as.integer(nk[f$Tile]); f$Kept[is.na(f$Kept)] <- 0L
  f$Label <- sprintf("%s  %s  (%s, %s cells)", f$Well, f$Tile, f$Condition, cd_n(f$Cells))
  f[order(sub("[0-9]+$", "", f$Well), suppressWarnings(as.integer(sub("^[A-Za-z]+", "", f$Well))),
          f$Tile), , drop = FALSE]
}

# ---------------------------------------------------------------------
# 2. Pixels
# ---------------------------------------------------------------------

# Decoded field: stains as raw-byte matrices (1 byte a pixel), the cell
# mask as integer labels, the nuclear mask as logical.
.cd_img_get <- function(cd, tile) {
  key <- paste(cd$images$dir, tile, sep = "::")
  hit <- .cd_img_cache[[key]]
  if (!is.null(hit)) {
    hit$used <- Sys.time(); assign(key, hit, envir = .cd_img_cache)
    return(hit)
  }
  f <- cd$images$files[[tile]]
  if (is.null(f)) cd_stop("no images for field ", tile)
  as_bytes <- function(p) {
    x <- if (grepl("\\.png$", p, ignore.case = TRUE)) png::readPNG(p) else jpeg::readJPEG(p)
    if (length(dim(x)) == 3L) x <- x[, , 1L]
    b <- as.raw(round(x * 255)); dim(b) <- dim(x); b
  }
  ch <- lapply(f$stains, as_bytes)
  lab <- .cd_read_labels(f$cell_mask)
  nuc <- if (!is.na(f$nucleus_mask)) {
    z <- png::readPNG(f$nucleus_mask); if (length(dim(z)) == 3L) z <- z[, , 1L]; z > 0.5
  } else NULL
  obj <- list(ch = ch, lab = lab, nuc = nuc, used = Sys.time())
  keys <- grep("::coverage$", ls(.cd_img_cache), value = TRUE, invert = TRUE)
  if (length(keys) >= CD_IMG_CACHE_FIELDS) {
    age <- vapply(keys, function(k) as.numeric(.cd_img_cache[[k]]$used), 0)
    rm(list = keys[order(age)][seq_len(length(keys) - CD_IMG_CACHE_FIELDS + 1L)],
       envir = .cd_img_cache)
  }
  assign(key, obj, envir = .cd_img_cache)
  obj
}

# A label mask as integers. The bit depth is read from the file: readPNG
# scales to [0, 1] by the file's own maximum, so assuming 16 bits would
# multiply every label of an 8-bit mask by 257 and match no cell.
.cd_read_labels <- function(path) {
  x <- png::readPNG(path, info = TRUE)
  bd <- attr(x, "info")$bit.depth %||% 16L
  if (length(dim(x)) == 3L) x <- x[, , 1L]
  matrix(as.integer(round(x * (2^bd - 1))), nrow(x), ncol(x))
}

#' The mask label of each table row (NA for rows not on an imaged field).
cd_image_label_of <- function(cd, rows) {
  cell <- as.numeric(cd$dt$Cell[rows])
  if (isTRUE(cd$images$id_encoded)) as.integer(cell %% 65536) else as.integer(cell)
}

#' Additive colour composite of the chosen stains, rows x cols x 3 in [0, 1].
cd_image_composite <- function(cd, tile, stains, gain = 1, rows = NULL, cols = NULL) {
  im <- .cd_img_get(cd, tile)
  ch <- cd$images$channels
  stains <- intersect(stains, ch$Stain)
  rows <- rows %||% seq_len(nrow(im$lab)); cols <- cols %||% seq_len(ncol(im$lab))
  out <- array(0, c(length(rows), length(cols), 3L))
  for (s in stains) {
    v <- as.integer(im$ch[[s]][rows, cols, drop = FALSE]) / 255 * gain
    v <- matrix(pmin(1, v), length(rows), length(cols))
    rgb <- grDevices::col2rgb(ch$Colour[ch$Stain == s])[, 1] / 255
    for (k in 1:3) out[, , k] <- out[, , k] + v * rgb[k]
  }
  out[out > 1] <- 1
  out
}

#' Pixels on a mask's boundary: a labelled pixel with a 4-neighbour of
#' another label. For a logical mask, the edge of the TRUE region.
cd_mask_outline <- function(lab) {
  if (is.logical(lab)) lab <- lab * 1L
  h <- nrow(lab); w <- ncol(lab)
  b <- matrix(FALSE, h, w)
  if (h > 1L) {
    d <- lab[-1L, , drop = FALSE] != lab[-h, , drop = FALSE]
    b[-1L, ] <- b[-1L, ] | d; b[-h, ] <- b[-h, ] | d
  }
  if (w > 1L) {
    d <- lab[, -1L, drop = FALSE] != lab[, -w, drop = FALSE]
    b[, -1L] <- b[, -1L] | d; b[, -w] <- b[, -w] | d
  }
  b & lab > 0
}

# ---------------------------------------------------------------------
# 3. What a cell is coloured by
# ---------------------------------------------------------------------

#' Colour-by choices for a run, as label -> key.
cd_image_colour_choices <- function(cd) {
  ch <- c("Nothing (white outlines)" = "none")
  if (cd_has_emb(cd)) ch <- c(ch, "Cluster" = "Cluster")
  ch <- c(ch, "Condition" = "Condition")
  if (!is.null(cd_guide_col(cd))) ch <- c(ch, "CRISPR target gene" = "Gene")
  if (isTRUE(.cd_has_states(cd))) ch <- c(ch, "Cell state (annotated)" = "cellstate")
  if (!is.null(cd$keep)) ch <- c(ch, "Kept or removed by QC" = "QC")
  c(ch, "A measured feature" = "Feature")
}

#' One value per table row for a colouring, NA where it does not apply.
cd_image_cell_values <- function(cd, by, feature = NULL) {
  n <- nrow(cd$dt)
  w <- as.data.frame(cd$wells)
  switch(by,
    none = NULL,
    Cluster = { v <- rep(NA_character_, n)
                if (cd_has_emb(cd)) v[cd$emb$cells] <- as.character(cd$emb$clusters); v },
    Condition = as.character(w$WellLabel[match(as.character(cd$dt$Well), w$Well)]),
    Well = as.character(cd$dt$Well),
    Gene = { g <- cd_guide_col(cd); if (is.null(g)) NULL else cd_guide_label(cd$dt[[g]]) },
    cellstate = if ("cellstate" %in% names(cd$dt)) as.character(cd$dt$cellstate) else NULL,
    QC = ifelse(cd$keep %||% rep(TRUE, n), "kept", "removed by QC"),
    Feature = { if (is.null(feature) || !nzchar(feature)) NULL else
                  as.numeric(cd_feature_values(cd, seq_len(n), feature)[, 1L]) },
    NULL)
}

#' The overlay drawn over the stains, as an RGBA array the size of `lab`.
#'
#' `col_of[label + 1]` is each cell's colour (NA: not drawn). Outlines
#' are the cell's own mask boundary; "fill" adds a translucent interior.
#' Uncoloured outlines (nothing to colour by) are drawn fainter, so the
#' stains stay the subject.
.cd_image_overlay <- function(lab, col_of, mode = "outline", coloured = TRUE, nuc = NULL) {
  need <- max(lab, 0L) + 1L
  if (length(col_of) < need) col_of <- c(col_of, rep(NA_character_, need - length(col_of)))
  ol <- cd_mask_outline(lab)
  colmat <- matrix(col_of[lab + 1L], nrow(lab))
  rgba <- array(0, c(nrow(lab), ncol(lab), 4L))
  paint <- function(mask, alpha) {
    hexes <- colmat[mask]
    ok <- !is.na(hexes)
    if (!any(ok)) return(invisible())
    # each distinct colour converted once, not once per pixel
    u <- unique(hexes[ok]); rgbu <- grDevices::col2rgb(u) / 255
    j <- match(hexes[ok], u)
    idx <- which(mask)[ok]
    for (k in 1:3) { pl <- rgba[, , k]; pl[idx] <- rgbu[k, j]; rgba[, , k] <<- pl }
    pa <- rgba[, , 4]; pa[idx] <- alpha; rgba[, , 4] <<- pa
  }
  if (identical(mode, "fill") && isTRUE(coloured)) paint(lab > 0 & !ol, 0.42)
  paint(ol, if (isTRUE(coloured)) 0.95 else 0.55)
  if (!is.null(nuc)) {
    nol <- cd_mask_outline(nuc)
    rgb <- grDevices::col2rgb(CD_IMG_NUC_COLOUR)[, 1] / 255
    for (k in 1:3) { pl <- rgba[, , k]; pl[nol] <- rgb[k]; rgba[, , k] <- pl }
    pa <- rgba[, , 4]; pa[nol] <- 0.7; rgba[, , 4] <- pa
  }
  rgba
}

# ---------------------------------------------------------------------
# 4. One field, with the cells coloured
# ---------------------------------------------------------------------

#' @param region c(x0, x1, y0, y1) in um, image orientation (y down);
#'   NULL for the whole field.
cd_image_plot <- function(cd, tile, stains = NULL, gain = 1, colour_by = "none",
                          feature = NULL, mode = c("outline", "fill"),
                          nucleus = FALSE, region = NULL, labels = TRUE,
                          max_px = CD_IMG_MAX_PX, title = NULL) {
  mode <- match.arg(mode)
  if (!cd_has_images(cd)) return(cd_placeholder("This run carries no images."))
  im <- cd$images
  if (!tile %in% im$fields$Tile) return(cd_placeholder(sprintf("Field %s has no images.", tile)))
  ch <- im$channels
  stains <- intersect(stains %||% ch$Stain[ch$Default], ch$Stain)
  px <- im$px_um; H <- im$height; W <- im$width
  Hum <- H * px; Wum <- W * px
  # the crop, in 1-based pixel indices
  if (is.null(region)) { r0 <- 1L; r1 <- H; c0 <- 1L; c1 <- W } else {
    c0 <- max(1L, floor(region[1] / px) + 1L); c1 <- min(W, ceiling(region[2] / px))
    r0 <- max(1L, floor(region[3] / px) + 1L); r1 <- min(H, ceiling(region[4] / px))
    if (c1 - c0 < 8L || r1 - r0 < 8L) { r0 <- 1L; r1 <- H; c0 <- 1L; c1 <- W }
  }
  step <- max(1L, as.integer(ceiling(max(r1 - r0 + 1L, c1 - c0 + 1L) / max_px)))
  rows <- seq(r0, r1, by = step); cols <- seq(c0, c1, by = step)
  comp <- cd_image_composite(cd, tile, stains, gain, rows, cols)
  dec <- .cd_img_get(cd, tile)
  lab <- dec$lab[rows, cols, drop = FALSE]

  # which table rows are in this field, and their labels
  tr <- which(as.character(cd$dt$Tile) == tile)
  tl <- cd_image_label_of(cd, tr)
  vals <- cd_image_cell_values(cd, colour_by, feature)
  maxl <- max(c(lab, tl, 0L), na.rm = TRUE)
  col_of <- rep(NA_character_, maxl + 1L)         # index = label + 1
  legend_df <- NULL; cont <- NULL
  # Counted on the crop at full resolution: at whole-field zoom the drawn
  # mask is sampled every few pixels and a small cell can fall between
  # the samples, but it is still in view.
  in_view <- tl %in% unique(as.vector(dec$lab[r0:r1, c0:c1]))
  if (is.null(vals)) {
    col_of[tl + 1L] <- "#FFFFFF"
  } else if (is.numeric(vals)) {
    v <- vals[tr]
    # One scale for every field, like the stains: limits from all imaged
    # cells, not this field's, so the same colour is the same value in
    # every well. Percentiles rather than the range, so one extreme cell
    # does not flatten the rest.
    va <- vals[as.character(cd$dt$Tile) %in% im$fields$Tile]
    lim <- stats::quantile(va, c(0.01, 0.99), na.rm = TRUE, names = FALSE)
    if (!all(is.finite(lim)) || lim[1] >= lim[2]) lim <- range(va, na.rm = TRUE)
    if (all(is.finite(lim)) && lim[1] < lim[2]) {
      f <- scales::col_numeric(grDevices::hcl.colors(64, "viridis"), domain = lim,
                               na.color = CD_IMG_NA_COLOUR)
      col_of[tl + 1L] <- f(pmin(pmax(v, lim[1]), lim[2]))
      cont <- list(lim = lim)
      legend_df <- data.frame(x = 0, y = 0, v = lim)
    } else col_of[tl + 1L] <- CD_IMG_NA_COLOUR
  } else {
    v <- vals[tr]
    # Colours are assigned over every level in the RUN, then the legend
    # lists the levels in view. Assigned over the levels in view, they
    # were positional within the view: a cluster absent from one region
    # shifted every later cluster's colour, so cluster 3 was blue in one
    # zoom and green in the whole field. The clustering page colours by
    # the full level set, so the image now matches it.
    all_lev <- if (identical(colour_by, "Cluster") && cd_has_emb(cd) && is.factor(cd$emb$clusters))
      levels(cd$emb$clusters) else sort_clusters(unique(stats::na.omit(vals)))
    pal <- cd_level_colours(all_lev, cd)
    lev <- all_lev[all_lev %in% v[in_view]]
    col_of[tl + 1L] <- ifelse(is.na(v), CD_IMG_NA_COLOUR, unname(pal[v]))
    if (length(lev)) legend_df <- data.frame(x = 0, y = 0, g = factor(lev, levels = lev))
  }

  rgba <- .cd_image_overlay(lab, col_of, mode = mode, coloured = !is.null(vals),
                            nuc = if (isTRUE(nucleus) && !is.null(dec$nuc))
                              dec$nuc[rows, cols, drop = FALSE])

  x0 <- (c0 - 1) * px; x1 <- c1 * px; y0 <- (r0 - 1) * px; y1 <- r1 * px
  p <- ggplot2::ggplot() +
    ggplot2::annotation_raster(grDevices::as.raster(comp), xmin = x0, xmax = x1,
                               ymin = Hum - y1, ymax = Hum - y0, interpolate = FALSE) +
    ggplot2::annotation_raster(grDevices::as.raster(rgba), xmin = x0, xmax = x1,
                               ymin = Hum - y1, ymax = Hum - y0, interpolate = FALSE)
  if (!is.null(legend_df) && is.null(cont)) {
    p <- p + ggplot2::geom_point(data = legend_df, ggplot2::aes(x, y, colour = g),
                                 alpha = 0, size = 0.1) +
      ggplot2::scale_colour_manual(values = pal[levels(legend_df$g)],
                                   name = names(cd_image_colour_choices(cd))[
                                     cd_image_colour_choices(cd) == colour_by],
                                   guide = ggplot2::guide_legend(override.aes = list(
                                     alpha = 1, size = 3.5, shape = 15)))
  } else if (!is.null(cont)) {
    p <- p + ggplot2::geom_point(data = legend_df, ggplot2::aes(x, y, colour = v),
                                 alpha = 0, size = 0.1) +
      ggplot2::scale_colour_gradientn(colours = grDevices::hcl.colors(64, "viridis"),
                                      limits = cont$lim,
                                      name = cd_wrap(.cd_image_feature_label(cd, feature), 16))
  }
  # Labels go on the cells themselves. A label at a group's median
  # position would mark a place, and the groups here do not have one --
  # clusters are mixed through the field -- so each cell carries its own
  # group at its own centroid, and only when few enough are in view to
  # read. A grouping with one level in view (a field is one well, so one
  # condition) is not labelled at all: the legend says it.
  lab_note <- ""
  if (isTRUE(labels) && !is.null(vals) && !is.numeric(vals)) {
    xu <- as.numeric(cd$dt$Xum[tr]); yu <- as.numeric(cd$dt$Yum[tr])
    sel <- in_view & !is.na(vals[tr]) & xu >= x0 & xu <= x1 & yu >= y0 & yu <= y1
    nlev <- length(unique(vals[tr][sel]))
    if (sum(sel) > CD_IMG_LABEL_MAX) {
      lab_note <- sprintf("; drag a box around fewer than %d cells to label each one", CD_IMG_LABEL_MAX)
    } else if (any(sel) && nlev > 1L) {
      d <- data.frame(x = xu[sel], y = Hum - yu[sel], label = vals[tr][sel])
      p <- p +
        ggplot2::geom_point(data = d, ggplot2::aes(x, y), inherit.aes = FALSE,
                            colour = "black", alpha = 0.5, size = 3.4, stroke = 0) +
        ggplot2::geom_text(data = d, ggplot2::aes(x, y, label = label), inherit.aes = FALSE,
                           colour = "white", size = 2.3, fontface = "bold")
      lab_note <- "; each cell's label sits on its own centroid"
    }
  }
  well <- im$fields$Well[match(tile, im$fields$Tile)]
  cond <- as.character(as.data.frame(cd$wells)$WellLabel[match(well, cd$wells$Well)])
  keep <- cd$keep %||% rep(TRUE, nrow(cd$dt))
  n_in <- sum(in_view); n_na <- if (is.null(vals)) 0L else sum(in_view & is.na(vals[tr]))
  sw <- ch[match(stains, ch$Stain), ]
  # The image is drawn with y flipped (row 1 at the top), so ticks chosen
  # in plotted space land at odd microns (501, 551, ...). Choose them in
  # microns and place them through the flip.
  yb <- pretty(c(y0, y1), n = 5L); yb <- yb[yb >= y0 & yb <= y1]
  p + ggplot2::coord_fixed(xlim = c(x0, x1), ylim = c(Hum - y1, Hum - y0), expand = FALSE) +
    ggplot2::scale_x_continuous(name = "x (um)") +
    ggplot2::scale_y_continuous(name = "y (um)", breaks = Hum - yb, labels = format(yb, trim = TRUE)) +
    ggplot2::labs(
      title = title %||% sprintf("Well %s (%s), field %s", well, cond, tile),
      subtitle = sprintf("%s cell(s) in view%s", cd_n(n_in),
                         if (step > 1L) sprintf("; drawn at 1/%d resolution, zoom in for full detail", step) else ""),
      caption = cd_wrap(paste0(
        "Stains: ", paste(sprintf("%s (%s, %s-%s counts)", sw$Stain, .cd_colour_name(sw$Colour),
                                  format(round(sw$Min)), format(round(sw$Max))), collapse = "; "),
        ". Each stain is shown linearly over that display range, the same in every field",
        if (!isTRUE(all.equal(gain, 1))) sprintf(", brightness x%.1f", gain) else "",
        sprintf(". %.2f um per pixel (the instrument's %.2f um, binned %gx%g).",
                px, px / im$binning, im$binning, im$binning),
        " Outlines are each cell's own segmentation mask",
        if (is.null(vals)) "" else if (!is.null(cont))
          sprintf(paste0(", %s by %s on one scale for every field: %s to %s, the 1st to 99th",
                         " percentile over all imaged cells, with values beyond taking the end colours"),
                  if (mode == "fill") "filled and outlined" else "outlined",
                  .cd_image_feature_label(cd, feature), format(signif(cont$lim[1], 3)),
                  format(signif(cont$lim[2], 3)))
        else sprintf(", %s %s", if (mode == "fill") "filled and outlined by" else "coloured by",
                     tolower(names(cd_image_colour_choices(cd))[
                       cd_image_colour_choices(cd) == colour_by])),
        if (n_na > 0L) sprintf("; %s cell(s) in grey have no value (removed by QC or not in the analysis)",
                              cd_n(n_na)) else "",
        if (isTRUE(nucleus)) "; thin white outlines inside the cells: nuclear mask" else "",
        lab_note, ". A nucleus with no outline is a cell the instrument did not segment;",
        " it has no row in the table."), 120)) +
    cd_theme() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   plot.title.position = "plot", plot.caption.position = "plot")
}

.cd_colour_name <- function(hex) {
  nm <- c("#3F6FFF" = "blue", "#2ECC40" = "green", "#FF4136" = "red", "#FFDC00" = "yellow",
          "#F012BE" = "magenta", "#39CCCC" = "cyan", "#FFFFFF" = "white")
  out <- unname(nm[toupper(hex)]); out[is.na(out)] <- hex[is.na(out)]; out
}

.cd_image_feature_label <- function(cd, feature) {
  if (is.null(feature)) return("")
  f <- tryCatch(cd_spatial_features(cd), error = function(e) NULL)
  j <- if (is.null(f)) NA else match(feature, f$Feature)
  if (is.na(j)) feature else sprintf("%s (%s)", f$Label[j], f$Assay[j])
}

#' The table row of the cell under a point (um, image orientation), or NA.
cd_image_cell_at <- function(cd, tile, x_um, y_um) {
  if (!cd_has_images(cd)) return(NA_integer_)
  px <- cd$images$px_um
  dec <- .cd_img_get(cd, tile)
  r <- floor(y_um / px) + 1L; c <- floor(x_um / px) + 1L
  if (r < 1L || c < 1L || r > nrow(dec$lab) || c > ncol(dec$lab)) return(NA_integer_)
  l <- dec$lab[r, c]
  if (!l) return(NA_integer_)
  tr <- which(as.character(cd$dt$Tile) == tile)
  tr[match(l, cd_image_label_of(cd, tr))]
}

# ---------------------------------------------------------------------
# 4b. Segmentation coverage: what the instrument did not segment
# ---------------------------------------------------------------------

# Otsu's threshold on 8-bit values: the split that maximises the
# between-class variance. Foreground is v > threshold.
.cd_otsu <- function(v) {
  h <- tabulate(as.integer(v) + 1L, nbins = 256L); p <- h / sum(h)
  w <- cumsum(p); mu <- cumsum(p * (0:255)); mt <- mu[256L]
  sb <- (mt * w - mu)^2 / (w * (1 - w)); sb[!is.finite(sb)] <- 0
  which.max(sb) - 1L
}

#' Per field: how much of the image the segmented cells cover, and how
#' much of the nuclear stain lies outside every segmented cell.
#'
#' The second number is the one the table cannot give. A cell the
#' instrument failed to segment has no row, so nothing downstream knows
#' it existed; its nucleus is still in the nuclear stain. Foreground is
#' the stain above Otsu's threshold for that field. The nuclear MASK
#' cannot be used for this: it is drawn only inside segmented cells.
cd_image_seg_coverage <- function(cd) {
  if (!cd_has_images(cd)) return(NULL)
  key <- paste(cd$images$dir, "coverage", sep = "::")
  if (!is.null(.cd_img_cache[[key]])) return(.cd_img_cache[[key]])
  ch <- cd$images$channels
  nst <- ch$Stain[grepl("nucle|dapi|hoechst", ch$Stain, ignore.case = TRUE)][1]
  out <- do.call(rbind, lapply(cd$images$fields$Tile, function(tl) {
    f <- cd$images$files[[tl]]
    inside <- .cd_read_labels(f$cell_mask) > 0
    pnuc <- NA_real_
    if (!is.na(nst)) {
      p <- f$stains[[nst]]
      x <- if (grepl("\\.png$", p, ignore.case = TRUE)) png::readPNG(p) else jpeg::readJPEG(p)
      if (length(dim(x)) == 3L) x <- x[, , 1L]
      v <- round(x * 255); pos <- v > .cd_otsu(v)
      pnuc <- if (any(pos)) 100 * sum(pos & !inside) / sum(pos) else NA_real_
    }
    data.frame(Tile = tl, PctAreaInCells = 100 * mean(inside), PctNucleusOutside = pnuc,
               stringsAsFactors = FALSE)
  }))
  attr(out, "stain") <- nst
  assign(key, out, envir = .cd_img_cache)
  out
}

# ---------------------------------------------------------------------
# 5. The gallery: what cells in each group look like
# ---------------------------------------------------------------------

#' A montage of cells per group, each centred in its own window with its
#' own outline in white.
#'
#' "typical" takes the cells nearest each group's median in the
#' embedding's components -- the most representative cells, not the most
#' striking. "random" is a seeded sample.
cd_cell_gallery <- function(cd, group = "Cluster", n = 6L, stains = NULL, gain = 1,
                            size_um = 60, choose = c("typical", "random"), seed = 1L,
                            max_groups = 12L, min_cells = 10L) {
  choose <- match.arg(choose)
  if (!cd_has_images(cd)) return(cd_placeholder("This run carries no images."))
  im <- cd$images; px <- im$px_um; ch <- im$channels
  stains <- intersect(stains %||% ch$Stain[ch$Default], ch$Stain)
  vals <- cd_image_cell_values(cd, group)
  if (is.null(vals) || is.numeric(vals))
    return(cd_placeholder(sprintf("There is no grouping called %s in this run.", group)))
  hs <- max(8L, as.integer(round(size_um / px / 2)))
  tiles <- im$fields$Tile
  keep <- cd$keep %||% rep(TRUE, nrow(cd$dt))
  cand <- which(as.character(cd$dt$Tile) %in% tiles & keep & !is.na(vals))
  cx <- as.numeric(cd$dt$X[cand]) / im$binning; cy <- as.numeric(cd$dt$Y[cand]) / im$binning
  inside <- cx - hs >= 0 & cx + hs < im$width - 1 & cy - hs >= 0 & cy + hs < im$height - 1
  cand <- cand[inside]
  g <- vals[cand]
  sz <- table(g)
  # Every cell of each group in the run, for the row labels: what the
  # group IS, beside the few cells drawn from it.
  n_all <- table(as.character(vals[!is.na(vals)]))
  lev <- sort_clusters(names(sz)[sz >= min_cells])
  if (identical(group, "Condition"))
    lev <- c(intersect(levels(cd$wells$Group), lev), setdiff(lev, levels(cd$wells$Group)))
  if (!length(lev)) return(cd_placeholder("No group has enough cells on the images."))
  thin <- setdiff(sort_clusters(unique(as.character(vals[!is.na(vals)]))), lev)
  dropped <- length(lev) - min(length(lev), max_groups)
  lev <- utils::head(lev, max_groups)
  pcs <- if (identical(choose, "typical") && cd_has_emb(cd)) {
    k <- min(10L, ncol(cd$emb$pcs)); m <- match(cand, cd$emb$cells)
    if (all(is.na(m))) NULL else { P <- matrix(NA_real_, length(cand), k)
      P[!is.na(m), ] <- cd$emb$pcs[m[!is.na(m)], seq_len(k)]; P }
  } else NULL
  pick <- list()
  set.seed(seed)
  for (l in lev) {
    i <- which(g == l)
    if (!is.null(pcs) && any(stats::complete.cases(pcs[i, , drop = FALSE]))) {
      i <- i[stats::complete.cases(pcs[i, , drop = FALSE])]
      med <- apply(pcs[i, , drop = FALSE], 2L, stats::median)
      d <- sqrt(rowSums(sweep(pcs[i, , drop = FALSE], 2L, med)^2))
      i <- i[order(d)][seq_len(min(n, length(i)))]
    } else i <- if (length(i) > n) sample(i, n) else i
    pick[[l]] <- cand[i]
  }
  Tw <- 2L * hs + 1L; gap <- 3L
  nr <- length(lev); nc <- max(lengths(pick))
  mont <- array(1, c(nr * Tw + (nr + 1L) * gap, nc * Tw + (nc + 1L) * gap, 3L))
  rows_all <- unlist(pick)
  ord <- order(as.character(cd$dt$Tile[rows_all]))      # one field decoded at a time
  slot <- data.frame(cellrow = rows_all, r = rep(seq_along(pick), lengths(pick)),
                     c = unlist(lapply(lengths(pick), seq_len)))[ord, ]
  for (k in seq_len(nrow(slot))) {
    rr <- slot$cellrow[k]; tile <- as.character(cd$dt$Tile[rr])
    ccx <- as.integer(round(as.numeric(cd$dt$X[rr]) / im$binning)) + 1L
    ccy <- as.integer(round(as.numeric(cd$dt$Y[rr]) / im$binning)) + 1L
    rws <- (ccy - hs):(ccy + hs); cls <- (ccx - hs):(ccx + hs)
    comp <- cd_image_composite(cd, tile, stains, gain, rws, cls)
    lab <- .cd_img_get(cd, tile)$lab[rws, cls]
    own <- cd_mask_outline(lab == cd_image_label_of(cd, rr))
    for (b in 1:3) { pl <- comp[, , b]; pl[own] <- 1; comp[, , b] <- pl }
    y0 <- gap + (slot$r[k] - 1L) * (Tw + gap); x0 <- gap + (slot$c[k] - 1L) * (Tw + gap)
    mont[y0 + seq_len(Tw), x0 + seq_len(Tw), ] <- comp
  }
  Hm <- dim(mont)[1]; Wm <- dim(mont)[2]
  centres <- Hm - (gap + (seq_len(nr) - 1L) * (Tw + gap) + Tw / 2)
  sw <- ch[match(stains, ch$Stain), ]
  ttl <- names(cd_image_colour_choices(cd))[cd_image_colour_choices(cd) == group]
  p <- ggplot2::ggplot() +
    ggplot2::annotation_raster(grDevices::as.raster(mont), xmin = 0, xmax = Wm,
                               ymin = 0, ymax = Hm, interpolate = FALSE) +
    ggplot2::geom_blank(data = data.frame(x = c(0, Wm), y = c(0, Hm)), ggplot2::aes(x, y)) +
    ggplot2::coord_fixed(expand = FALSE) +
    ggplot2::scale_x_continuous(breaks = NULL, name = NULL) +
    ggplot2::scale_y_continuous(breaks = centres, name = NULL,
                                labels = sprintf("%s\n%s cells", lev, cd_n(as.integer(n_all[lev])))) +
    ggplot2::labs(
      title = sprintf("What the cells in each %s look like", tolower(ttl %||% group)),
      caption = cd_wrap(paste0(
        sprintf("Each window is %d um across, centred on one cell, whose own outline is drawn in white. ",
                as.integer(round(Tw * px))),
        if (identical(choose, "typical") && !is.null(pcs))
          sprintf(paste("The %d cell(s) per row are those nearest their group's median in the",
                        "embedding's first components -- the most typical, not the most striking."), n)
        else sprintf("The %d cell(s) per row are a random draw (seed %d).", n, seed),
        " Only cells kept by QC whose window lies inside their field are eligible. Stains: ",
        paste(sprintf("%s (%s)", sw$Stain, .cd_colour_name(sw$Colour)), collapse = ", "),
        ", on the display ranges shared by every field",
        if (dropped > 0L) sprintf("; %d further group(s) not shown", dropped) else "",
        if (length(thin)) sprintf("; not shown for having fewer than %d eligible cells: %s",
                                  min_cells, paste(thin, collapse = ", ")) else "", "."), 110)) +
    cd_theme() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(size = 9, face = "bold"),
                   plot.title.position = "plot", plot.caption.position = "plot")
  # The table rows shown, per group, so a reader (or a test) can ask
  # which cells these are.
  attr(p, "cells") <- pick
  attr(p, "counts") <- stats::setNames(as.integer(n_all[lev]), lev)
  p
}
