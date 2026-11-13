# =====================================================================
# TetonFlow :: R/09c_percell.R
#
# Per-cell data, for analysis outside the app.
#
# The bulk export carries what the app concluded: figures, statistics,
# per-group summaries. This carries what it concluded FROM -- one row
# per cell, in formats other tools read as they are:
#
#   cells.csv             one row per cell: id, well, condition, group,
#                         replicate, run, imaging field, x/y (um),
#                         areas, whether QC kept it, the guide's target
#                         gene, cluster, embedding, cell state, phase
#   matrices/<assay>/     the measured values in the 10x layout:
#                         matrix.mtx (Matrix Market, features x cells),
#                         features.tsv (id, name, type), barcodes.tsv --
#                         read by Seurat::Read10X, scanpy.read_10x_mtx
#                         and Matrix::readMM unchanged
#   morphology.parquet    every morphology measurement per cell
#   morphology_space.csv  the Morphology page's components and UMAP,
#                         when that page has run
#   seurat.rds            one assay per modality (counts and the app's
#                         normalised values), the cell table as
#                         metadata, PCA and the embedding, clusters as
#                         identities (needs SeuratObject)
#   anndata.h5ad          the same as AnnData, written straight to the
#                         AnnData on-disk format with hdf5r, so no
#                         Python is needed to write it (needs hdf5r)
#   meta.csv              the run and the parameters behind the cells
#   manifest.csv          every file: rows, columns, which cells
#
# Which cells. The flat files hold the cells QC kept (default) or every
# segmented cell with the QC verdict as a column. The two objects hold
# the cells the analysis ran on -- the embedded cells when there is an
# embedding -- because their normalised values, components and clusters
# exist only for those cells. manifest.csv states the count per file.
#
# It is a separate download, not part of the bulk zip: a full run is
# millions of values, and the bulk zip is meant to stay small enough to
# send to someone.
# =====================================================================

CD_PC_FORMATS <- c("Matrices, cell table and morphology" = "flat",
                   "Seurat object (.rds)" = "seurat",
                   "AnnData (.h5ad)" = "h5ad")

# ---------------------------------------------------------------------
# 1. Which cells
# ---------------------------------------------------------------------

#' Table rows for the flat files: the QC-kept cells, or every cell.
.cd_pc_flat_cells <- function(cd, which = c("kept", "all")) {
  which <- match.arg(which)
  if (identical(which, "all")) seq_len(nrow(cd$dt)) else cd_cell_index(cd)
}

#' The cells the objects hold, and where each sits in the normalised
#' matrices and the embedding (NULL where that does not exist).
.cd_pc_obj_cells <- function(cd) {
  if (cd_has_emb(cd)) {
    e <- cd$emb
    return(list(cells = e$cells, norm_rows = e$rows, emb_rows = seq_along(e$cells)))
  }
  if (cd_has_norm(cd))
    return(list(cells = cd$norm$cells, norm_rows = seq_along(cd$norm$cells), emb_rows = NULL))
  list(cells = cd_cell_index(cd), norm_rows = NULL, emb_rows = NULL)
}

# ---------------------------------------------------------------------
# 2. The cell table, features, metadata
# ---------------------------------------------------------------------

#' One row per cell: what the run says about it and what the app made of it.
cd_percell_table <- function(cd, cells) {
  dt <- cd$dt
  w <- as.data.frame(cd$wells)
  wl <- as.character(dt$Well[cells]); wi <- match(wl, w$Well)
  out <- data.frame(Cell = as.character(dt$Cell[cells]), Well = wl,
                    Condition = as.character(w$WellLabel[wi]), stringsAsFactors = FALSE)
  if ("Group" %in% names(w)) out$Group <- as.character(w$Group[wi])
  if ("Replicate" %in% names(w)) out$Replicate <- w$Replicate[wi]
  if ("TimeH" %in% names(w) && any(is.finite(w$TimeH))) out$TimeH <- w$TimeH[wi]
  for (k in intersect(cd$design$covariates %||% character(0), names(w)))
    out[[k]] <- w[[k]][wi]
  out$Run <- cd$name %||% "run"
  if ("Tile" %in% names(dt)) out$Field <- as.character(dt$Tile[cells])
  if (all(c("Xum", "Yum") %in% names(dt))) {
    out$X_um <- as.numeric(dt$Xum[cells]); out$Y_um <- as.numeric(dt$Yum[cells])
  }
  if ("AreaUm" %in% names(dt)) out$Area_um2 <- as.numeric(dt$AreaUm[cells])
  if ("NuclearAreaUm" %in% names(dt)) out$NuclearArea_um2 <- as.numeric(dt$NuclearAreaUm[cells])
  out$KeptByQC <- if (is.null(cd$keep)) rep(TRUE, length(cells)) else as.logical(cd$keep[cells])
  gcol <- cd_guide_col(cd)
  if (!is.null(gcol)) out$GuideTarget <- cd_guide_label(dt[[gcol]][cells])
  if (cd_has_emb(cd)) {
    e <- cd$emb; j <- match(cells, e$cells)
    out$Cluster <- as.character(e$clusters)[j]
    em <- toupper(e$embed %||% "umap")
    out[[paste0(em, "_1")]] <- unname(e$xy[j, 1])
    out[[paste0(em, "_2")]] <- unname(e$xy[j, 2])
  }
  if ("cellstate" %in% names(dt)) out$CellState <- as.character(dt$cellstate[cells])
  if ("phase" %in% names(dt)) out$Phase <- as.character(dt$phase[cells])
  out
}

#' The measured features of one assay: id (the table's column), name
#' (its display label), type (the assay), compartment, batch.
.cd_pc_features <- function(cd, a, cols) {
  cl <- cd$cls[match(cols, cd$cls$col), , drop = FALSE]
  data.frame(id = cols,
             name = cd_short_label(cd_feature_labels(cd, paste0(a, ":", cols))),
             type = cd_assay_label(a), assay = a,
             compartment = cl$compartment %||% rep("cell", length(cols)),
             batch = cl$batch, stringsAsFactors = FALSE)
}

#' The run and the parameters the exported cells came out of.
cd_percell_meta <- function(cd, n_flat, n_obj, which) {
  kv <- list(
    app = APP_NAME, app_version = APP_VERSION,
    exported = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    run = cd$name %||% "", source = cd$source %||% "",
    cells_in_table = nrow(cd$dt),
    cells_kept_by_qc = length(cd_cell_index(cd)),
    flat_files_hold = if (is.na(n_flat)) NULL else
      sprintf("%d cells (%s)", n_flat, if (identical(which, "all")) "every segmented cell"
              else "the cells QC kept"),
    objects_hold = sprintf("%d cells (%s)", n_obj,
                           if (cd_has_emb(cd)) "the embedded cells"
                           else if (cd_has_norm(cd)) "the normalized cells"
                           else "the cells QC kept"),
    well_labels = cd_design_phrase(cd))
  if (cd_has_norm(cd))
    kv$normalisation <- paste(vapply(cd$norm$assays, function(r)
      sprintf("%s: %s", r$assay, r$method), ""), collapse = "; ")
  if (cd_has_emb(cd)) {
    e <- cd$emb
    kv$embedding <- sprintf(
      "%s on %d components of %s; k = %d; clustering: %s; harmony over %s: %s; seed %s",
      toupper(e$embed %||% "umap"), as.integer(e$npcs %||% NA),
      paste(e$assays, collapse = " + "), as.integer(e$k %||% NA),
      cd_emb_method_phrase(e), e$batch_var %||% "-", if (isTRUE(e$harmony)) "yes" else "no",
      format(e$seed %||% NA))
    kv$clusters <- nlevels(e$clusters)
  }
  kv <- Filter(Negate(is.null), kv)
  data.frame(Key = names(kv), Value = vapply(kv, function(v) paste(format(v), collapse = " "), ""),
             stringsAsFactors = FALSE)
}

# ---------------------------------------------------------------------
# 3. Writers
# ---------------------------------------------------------------------

#' Measured values (cells x features) as a 10x-style folder.
cd_write_10x <- function(dir, m, barcodes, features) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  M <- Matrix::Matrix(t(m), sparse = TRUE)
  Matrix::writeMM(M, file.path(dir, "matrix.mtx"))
  utils::write.table(features[, c("id", "name", "type")], file.path(dir, "features.tsv"),
                     sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  writeLines(barcodes, file.path(dir, "barcodes.tsv"))
  invisible(dir)
}

# -- AnnData, written to its on-disk specification with hdf5r ---------
#
# hdf5r stores an R matrix with its dimensions reversed (R is column-
# major, HDF5 row-major), so a cells x features matrix is written as its
# transpose to arrive as cells x features for row-major readers. Every
# string is variable-length UTF-8 and every attribute AnnData reads as a
# single value is written with a scalar dataspace: a length-one array
# attribute reads back in Python as an array, and the format check fails.

.h5_u8 <- function() {
  t <- hdf5r::H5T_STRING$new(size = Inf)
  invisible(t$set_cset(hdf5r::h5const$H5T_CSET_UTF8))
  t
}
.h5_attr <- function(obj, name, value, array = FALSE) {
  if (is.character(value) && length(value) == 1L && !isTRUE(array))
    obj$create_attr(name, robj = value, dtype = .h5_u8(),
                    space = hdf5r::H5S$new(type = "scalar"))
  else if (is.character(value))
    obj$create_attr(name, robj = value, dtype = .h5_u8())
  else
    obj$create_attr(name, robj = value, space = hdf5r::H5S$new(type = "scalar"))
  invisible(obj)
}
.h5_enc <- function(obj, type, version) {
  .h5_attr(obj, "encoding-type", type); .h5_attr(obj, "encoding-version", version)
}
.h5_group <- function(parent, name, type = "dict", version = "0.1.0") {
  g <- parent$create_group(name); .h5_enc(g, type, version); g
}
.h5_array <- function(parent, name, x) {
  if (is.matrix(x)) {
    storage.mode(x) <- "double"
    d <- parent$create_dataset(name, robj = t(x), chunk_dims = "auto", gzip_level = 4L)
  } else {
    if (is.integer(x) && anyNA(x)) x <- as.double(x)
    d <- parent$create_dataset(name, robj = x)
  }
  .h5_enc(d, "array", "0.2.0"); d$close(); invisible(NULL)
}
.h5_strings <- function(parent, name, x) {
  d <- parent$create_dataset(name, robj = as.character(x), dtype = .h5_u8())
  .h5_enc(d, "string-array", "0.2.0"); d$close(); invisible(NULL)
}
.h5_categorical <- function(parent, name, x) {
  lev <- if (is.factor(x)) levels(x) else sort_clusters(unique(stats::na.omit(as.character(x))))
  g <- .h5_group(parent, name, "categorical", "0.2.0")
  .h5_attr(g, "ordered", 0L)
  codes <- match(as.character(x), lev) - 1L; codes[is.na(codes)] <- -1L
  .h5_array(g, "codes", as.integer(codes))
  .h5_strings(g, "categories", if (length(lev)) lev else character(0))
  g$close(); invisible(NULL)
}
# A data frame: numbers stay numbers; text and logicals become
# categoricals (a categorical carries missing values, a string array
# cannot, and a logical has no portable HDF5 type).
.h5_dataframe <- function(parent, name, df, index) {
  g <- .h5_group(parent, name, "dataframe", "0.2.0")
  .h5_attr(g, "_index", "_index")
  # Always an array, even for one column: a scalar would be iterated
  # character by character by the reader.
  .h5_attr(g, "column-order", names(df), array = TRUE)
  .h5_strings(g, "_index", index)
  for (k in names(df)) {
    v <- df[[k]]
    # a column with no value at all is written as numbers (all NaN): a
    # categorical needs at least one category
    if (!is.numeric(v) && all(is.na(v))) v <- rep(NA_real_, length(v))
    if (is.numeric(v)) .h5_array(g, k, v)
    else .h5_categorical(g, k, if (is.logical(v)) ifelse(v, "True", "False") else v)
  }
  g$close(); invisible(NULL)
}

#' Write an AnnData (.h5ad) file.
#'
#' X, every layer and every obsm entry are cells x something; obs has one
#' row per cell and var one per feature; `uns` is a named list of single
#' strings.
cd_write_h5ad <- function(path, X, obs, var, obs_names, var_names,
                          layers = list(), obsm = list(), uns = list()) {
  stopifnot(nrow(X) == nrow(obs), ncol(X) == nrow(var),
            length(obs_names) == nrow(X), length(var_names) == ncol(X),
            !anyDuplicated(obs_names), !anyDuplicated(var_names))
  if (file.exists(path)) unlink(path)
  f <- hdf5r::H5File$new(path, mode = "w")
  on.exit(try(f$close_all(), silent = TRUE), add = TRUE)
  .h5_enc(f, "anndata", "0.1.0")
  .h5_array(f, "X", X)
  .h5_dataframe(f, "obs", obs, obs_names)
  .h5_dataframe(f, "var", var, var_names)
  g <- .h5_group(f, "layers"); for (k in names(layers)) .h5_array(g, k, layers[[k]]); g$close()
  g <- .h5_group(f, "obsm"); for (k in names(obsm)) .h5_array(g, k, obsm[[k]]); g$close()
  for (k in c("varm", "obsp", "varp")) .h5_group(f, k)$close()
  g <- .h5_group(f, "uns")
  for (k in names(uns)) {
    # contiguous: hdf5r chunks a new dataset by default, and a scalar
    # dataspace cannot be chunked
    d <- g$create_dataset(k, robj = as.character(uns[[k]])[1], dtype = .h5_u8(),
                          space = hdf5r::H5S$new(type = "scalar"), chunk_dims = NULL)
    .h5_enc(d, "string", "0.2.0"); d$close()
  }
  g$close()
  invisible(path)
}

# ---------------------------------------------------------------------
# 4. The objects
# ---------------------------------------------------------------------

#' Everything both objects need, assembled once: per assay the measured
#' and normalised values (cells x features) for the object cells, the
#' feature table, the cell table, and the reductions.
.cd_pc_object_parts <- function(cd) {
  oc <- .cd_pc_obj_cells(cd)
  A <- cd_assays(cd)$assay
  parts <- lapply(stats::setNames(A, A), function(a) {
    cols <- cd_assay_cols(cd, a)
    raw <- cd_assay_matrix(cd, a, cells = oc$cells, cols = cols)
    nm <- NULL
    N <- if (!is.null(oc$norm_rows)) cd$norm$assays[[a]] else NULL
    if (!is.null(N)) {
      nm <- matrix(NA_real_, nrow(raw), ncol(raw), dimnames = dimnames(raw))
      j <- match(N$targets, cols)
      nm[, j[!is.na(j)]] <- as.matrix(N$mat[oc$norm_rows, !is.na(j), drop = FALSE])
    }
    list(raw = raw, norm = nm, features = .cd_pc_features(cd, a, cols))
  })
  red <- list()
  if (!is.null(oc$emb_rows)) {
    e <- cd$emb
    red$pca <- unname(as.matrix(e$pcs[oc$emb_rows, , drop = FALSE]))
    red[[tolower(e$embed %||% "umap")]] <- unname(as.matrix(e$xy[oc$emb_rows, , drop = FALSE]))
  }
  list(oc = oc, assays = parts, cells = cd_percell_table(cd, oc$cells),
       barcodes = as.character(cd$dt$Cell[oc$cells]), red = red)
}

#' A Seurat object: an assay per modality, metadata, reductions, idents.
#'
#' Seurat does not allow "_" in feature names and would rewrite them
#' with a warning; they are rewritten here instead (to "-"), and the
#' original column names are kept in obj@misc$teton_davis$features.
cd_write_seurat <- function(path, cd, parts = NULL) {
  if (!requireNamespace("SeuratObject", quietly = TRUE))
    cd_stop("the Seurat object needs the SeuratObject package")
  parts <- parts %||% .cd_pc_object_parts(cd)
  bc <- parts$barcodes
  feat_all <- list()
  mk <- function(m) {                         # cells x features -> features x cells, sparse
    M <- Matrix::Matrix(t(m), sparse = TRUE); colnames(M) <- bc; M
  }
  obj <- NULL
  for (a in names(parts$assays)) {
    p <- parts$assays[[a]]
    sn <- make.unique(gsub("_", "-", p$features$id))
    feat_all[[a]] <- data.frame(p$features, seurat_name = sn, stringsAsFactors = FALSE)
    C <- mk(p$raw); rownames(C) <- sn
    if (is.null(obj)) {
      md <- parts$cells; rownames(md) <- bc
      obj <- SeuratObject::CreateSeuratObject(counts = C, assay = a, meta.data = md,
                                              min.cells = 0, min.features = 0)
    } else {
      obj[[a]] <- SeuratObject::CreateAssay5Object(counts = C)
    }
    if (!is.null(p$norm)) {
      D <- mk(p$norm); rownames(D) <- sn
      D[is.na(D)] <- 0
      SeuratObject::LayerData(obj, assay = a, layer = "data") <- D
    }
  }
  first <- names(parts$assays)[1]
  if (!is.null(parts$red$pca)) {
    P <- parts$red$pca; rownames(P) <- bc; colnames(P) <- paste0("PC_", seq_len(ncol(P)))
    obj[["pca"]] <- SeuratObject::CreateDimReducObject(embeddings = P, key = "PC_", assay = first)
  }
  for (r in setdiff(names(parts$red), "pca")) {
    E <- parts$red[[r]]; rownames(E) <- bc
    key <- paste0(toupper(r), "_"); colnames(E) <- paste0(key, 1:2)
    obj[[r]] <- SeuratObject::CreateDimReducObject(embeddings = E, key = key, assay = first)
  }
  if ("Cluster" %in% names(parts$cells))
    SeuratObject::Idents(obj) <- factor(parts$cells$Cluster,
                                        levels = sort_clusters(unique(stats::na.omit(parts$cells$Cluster))))
  obj@misc$teton_davis <- list(features = do.call(rbind, feat_all),
                               meta = cd_percell_meta(cd, NA, length(bc), "kept"))
  saveRDS(obj, path)
  invisible(path)
}

#' The AnnData file: X holds the app's normalised values (the scverse
#' convention) and layers["counts"] the measured values; where an assay
#' was not normalised, X falls back to the measured values for it and
#' var$normalised says which.
cd_write_percell_h5ad <- function(path, cd, parts = NULL) {
  if (!requireNamespace("hdf5r", quietly = TRUE))
    cd_stop("the AnnData file needs the hdf5r package")
  parts <- parts %||% .cd_pc_object_parts(cd)
  raw <- do.call(cbind, lapply(parts$assays, `[[`, "raw"))
  nrm <- do.call(cbind, lapply(parts$assays, function(p) p$norm %||% p$raw))
  normed <- unlist(lapply(parts$assays, function(p) rep(!is.null(p$norm), ncol(p$raw))))
  var <- do.call(rbind, lapply(parts$assays, `[[`, "features"))
  var$normalised <- normed
  obs <- parts$cells
  obsm <- list()
  if (!is.null(parts$red$pca)) obsm$X_pca <- parts$red$pca
  for (r in setdiff(names(parts$red), "pca")) obsm[[paste0("X_", r)]] <- parts$red[[r]]
  if (all(c("X_um", "Y_um") %in% names(obs))) obsm$spatial <- cbind(obs$X_um, obs$Y_um)
  mt <- cd_percell_meta(cd, NA, length(parts$barcodes), "kept")
  uns <- stats::setNames(as.list(mt$Value), mt$Key)
  cd_write_h5ad(path, X = nrm, obs = obs[, setdiff(names(obs), "Cell"), drop = FALSE],
                var = var[, setdiff(names(var), "id"), drop = FALSE],
                obs_names = parts$barcodes, var_names = var$id,
                layers = list(counts = raw), obsm = obsm, uns = uns)
}

# ---------------------------------------------------------------------
# 5. The whole bundle
# ---------------------------------------------------------------------

#' Write the per-cell bundle into `dir`. Returns the manifest; a format
#' whose package is missing is listed with the reason rather than
#' silently left out.
cd_percell_export <- function(cd, dir, cells = c("kept", "all"),
                              formats = unname(CD_PC_FORMATS), registry = NULL,
                              progress = NULL) {
  cells <- match.arg(cells)
  if (is.null(cd) || is.null(cd$dt)) cd_stop("load a run first")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  step <- function(f, what) if (is.function(progress)) progress(f, what)
  man <- list()
  add <- function(file, rows, cols, holds, note = "")
    man[[length(man) + 1L]] <<- data.frame(File = file, Rows = rows, Columns = cols,
                                           Cells = holds, Note = note, stringsAsFactors = FALSE)
  flat <- .cd_pc_flat_cells(cd, cells)
  holds_flat <- if (identical(cells, "all")) "every segmented cell" else "cells QC kept"
  oc <- .cd_pc_obj_cells(cd)
  holds_obj <- if (cd_has_emb(cd)) "embedded cells" else if (cd_has_norm(cd))
    "normalized cells" else "cells QC kept"

  if ("flat" %in% formats) {
    step(0.05, "the cell table")
    ct <- cd_percell_table(cd, flat)
    data.table::fwrite(ct, file.path(dir, "cells.csv"))
    add("cells.csv", nrow(ct), ncol(ct), holds_flat)
    A <- cd_assays(cd)$assay
    for (k in seq_along(A)) {
      a <- A[k]; cols <- cd_assay_cols(cd, a)
      ft <- .cd_pc_features(cd, a, cols)
      for (cp in unique(ft$compartment)) {
        sel <- ft$compartment == cp
        sub <- if (length(unique(ft$compartment)) > 1L) paste0(a, "_", cp) else a
        step(0.08 + 0.3 * k / length(A), sprintf("the %s matrix", cd_assay_label(a)))
        m <- cd_assay_matrix(cd, a, cells = flat, cols = cols[sel])
        cd_write_10x(file.path(dir, "matrices", sub), m, as.character(cd$dt$Cell[flat]), ft[sel, ])
        add(file.path("matrices", sub, "matrix.mtx"), sum(sel), length(flat), holds_flat,
            "features x cells; features.tsv and barcodes.tsv alongside")
      }
    }
    mc <- cd_morph_cols(cd)
    if (length(mc)) {
      step(0.42, "the morphology table")
      mo <- cbind(data.table::data.table(Cell = as.character(cd$dt$Cell[flat])),
                  cd$dt[flat, mc, with = FALSE])
      arrow::write_parquet(mo, file.path(dir, "morphology.parquet"))
      add("morphology.parquet", nrow(mo), ncol(mo), holds_flat)
    }
    ms <- if (!is.null(registry)) tryCatch(isolate(registry$tables[["morph_space_coordinates"]]),
                                           error = function(e) NULL)
    ms <- if (is.function(ms)) tryCatch(ms(), error = function(e) NULL) else NULL
    if (is.data.frame(ms) && nrow(ms)) {
      data.table::fwrite(ms, file.path(dir, "morphology_space.csv"))
      add("morphology_space.csv", nrow(ms), ncol(ms), "cells in the morphology space",
          "from the Morphology page; its cell cap applies")
    }
  }

  parts <- NULL
  if (any(c("seurat", "h5ad") %in% formats)) {
    step(0.5, "assembling the objects")
    parts <- .cd_pc_object_parts(cd)
  }
  nf <- if (is.null(parts)) 0L else sum(vapply(parts$assays, function(p) ncol(p$raw), 0L))
  if ("seurat" %in% formats) {
    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
      add("seurat.rds", NA, NA, holds_obj, "not written: the SeuratObject package is not installed")
    } else {
      step(0.6, "the Seurat object")
      cd_write_seurat(file.path(dir, "seurat.rds"), cd, parts)
      add("seurat.rds", length(parts$barcodes), nf, holds_obj,
          sprintf("assays: %s", paste(names(parts$assays), collapse = ", ")))
    }
  }
  if ("h5ad" %in% formats) {
    if (!requireNamespace("hdf5r", quietly = TRUE)) {
      add("anndata.h5ad", NA, NA, holds_obj, "not written: the hdf5r package is not installed")
    } else {
      step(0.8, "the AnnData file")
      cd_write_percell_h5ad(file.path(dir, "anndata.h5ad"), cd, parts)
      add("anndata.h5ad", length(parts$barcodes), nf, holds_obj,
          "X: normalized values; layers['counts']: measured values")
    }
  }
  mt <- cd_percell_meta(cd, length(flat), length(oc$cells), cells)
  data.table::fwrite(mt, file.path(dir, "meta.csv"))
  add("meta.csv", nrow(mt), 2L, "", "the run and the parameters behind the cells")
  man <- do.call(rbind, man)
  data.table::fwrite(man, file.path(dir, "manifest.csv"))
  step(1, "done")
  invisible(man)
}

#' The bundle as one zip.
cd_percell_zip <- function(cd, file, ...) {
  td <- file.path(tempdir(), paste0("percell_", format(Sys.time(), "%H%M%OS3")))
  unlink(td, recursive = TRUE); dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  man <- cd_percell_export(cd, td, ...)
  if (file.exists(file)) unlink(file)
  zip::zip(file, files = list.files(td, recursive = TRUE), root = td)
  invisible(man)
}
