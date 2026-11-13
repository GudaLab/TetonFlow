# =====================================================================
# TetonFlow :: R/04d_batch.R
#
# Batch comparisons: a list of contrasts, run as one batch, exported as
# one folder per contrast plus a folder of summaries across all of them.
#
# A contrast is two levels of one well-level factor: group1 is compared
# against group2, so a positive log2 fold change means higher in group1.
# The list comes from three places -- built on the page, uploaded as a
# contrasts.csv (contrast, group1, group2), or carried inside the run's
# own folder or zip -- and every route goes through the same reader and
# the same check, so a contrast that cannot run is named with its reason
# rather than dropped from the batch.
#
# Every analysis is the engine the single-contrast pages use
# (R/04_de.R, R/04b_contrasts.R, R/05_phospho.R), called once per
# contrast; nothing here re-implements a test. A failure in one analysis
# of one contrast is recorded against that contrast and the batch goes
# on.
# =====================================================================

CD_BATCH_ANALYSES <- c(
  "Differential analysis"      = "de",
  "Phospho activity"           = "phospho",
  "Cluster composition"        = "composition",
  "DE within each cluster"     = "by_cluster",
  "Cell-state shares"          = "states",
  "Module scores"              = "modules",
  "Morphology"                 = "morphology")

CD_BATCH_SUB_ALL <- "00_all_comparisons"

# Column aliases for a contrast table.
CD_CONTRAST_ALIASES <- list(
  contrast = c("contrast", "name", "comparison", "label", "id"),
  group1   = c("group1", "group_1", "g1", "test", "treatment", "case", "alt",
               "numerator", "condition1", "condition_1"),
  group2   = c("group2", "group_2", "g2", "reference", "ref", "baseline",
               "control", "denominator", "condition2", "condition_2"),
  factor   = c("factor", "variable", "column", "design_column", "by"))

# A name that is safe as a file or folder name on every platform.
.cd_file_safe <- function(x) {
  x <- gsub("[^A-Za-z0-9._+-]+", "_", as.character(x))
  x <- gsub("_+", "_", x); x <- gsub("^[_.]+|[_.]+$", "", x)
  ifelse(nzchar(x), x, "contrast")
}

#' Normalise a contrast table: recognise the columns in any common
#' spelling, name unnamed contrasts "<group1>_vs_<group2>", and refuse a
#' row that compares a group with itself.
cd_contrasts_normalise <- function(df) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  key <- tolower(gsub("[^a-z0-9]+", "_", tolower(trimws(names(df)))))
  pick <- function(al) { i <- which(key %in% al); if (length(i)) i[1] else NA_integer_ }
  i1 <- pick(CD_CONTRAST_ALIASES$group1); i2 <- pick(CD_CONTRAST_ALIASES$group2)
  if (is.na(i1) || is.na(i2))
    cd_stop("a contrast table needs a group1 and a group2 column ",
            "(the group tested, and the group it is compared against)")
  g1 <- trimws(as.character(df[[i1]])); g2 <- trimws(as.character(df[[i2]]))
  ic <- pick(CD_CONTRAST_ALIASES$contrast); ifac <- pick(CD_CONTRAST_ALIASES$factor)
  nm <- if (is.na(ic)) rep(NA_character_, nrow(df)) else trimws(as.character(df[[ic]]))
  nm[is.na(nm) | !nzchar(nm)] <- paste0(g1, "_vs_", g2)[is.na(nm) | !nzchar(nm)]
  bad <- which(is.na(g1) | is.na(g2) | !nzchar(g1) | !nzchar(g2))
  if (length(bad)) cd_stop("contrast row(s) ", paste(bad, collapse = ", "),
                           " leave a group empty")
  same <- which(g1 == g2)
  if (length(same)) cd_stop("contrast ", paste(nm[same], collapse = ", "),
                            " compares a group with itself")
  out <- data.frame(Contrast = nm, Group1 = g1, Group2 = g2,
                    Factor = if (is.na(ifac)) NA_character_ else trimws(as.character(df[[ifac]])),
                    stringsAsFactors = FALSE)
  # Exact repeats are dropped; two rows that share a name but not their
  # groups are a mistake the reader should hear about.
  out <- out[!duplicated(out[, c("Group1", "Group2", "Factor")]), , drop = FALSE]
  dn <- unique(out$Contrast[duplicated(out$Contrast)])
  if (length(dn)) cd_stop("contrast name(s) used twice for different groups: ",
                          paste(dn, collapse = ", "))
  extra <- setdiff(seq_along(df), c(i1, i2, ic, ifac))
  if (length(extra)) attr(out, "extra") <- names(df)[extra]
  rownames(out) <- NULL
  out
}

cd_read_contrasts <- function(path) {
  ext <- tolower(tools::file_ext(path))
  df <- if (ext %in% c("xlsx", "xls")) {
    if (!requireNamespace("openxlsx", quietly = TRUE))
      cd_stop("reading an Excel contrast table needs the openxlsx package; save it as CSV")
    openxlsx::read.xlsx(path)
  } else data.table::fread(path, data.table = FALSE, colClasses = "character")
  cd_contrasts_normalise(df)
}

#' Every level of a factor against one reference level.
cd_contrasts_vs_ref <- function(cd, factor = "Group", ref = NULL) {
  lv <- cd_de_levels(cd, factor)
  if (length(lv) < 2L) cd_stop("the factor ", factor, " has fewer than two usable levels")
  ref <- ref %||% lv[1L]
  if (!ref %in% lv) cd_stop(ref, " is not a usable level of ", factor)
  alt <- setdiff(lv, ref)
  data.frame(Contrast = paste0(alt, "_vs_", ref), Group1 = alt, Group2 = ref,
             Factor = factor, stringsAsFactors = FALSE)
}

#' Which contrasts can run on this run, and why the others cannot.
cd_contrasts_check <- function(cd, contrasts, factor = "Group",
                               min_cells = CD_DE_MIN_WELL, min_wells = 2L) {
  ct <- as.data.frame(contrasts, stringsAsFactors = FALSE)
  if (!nrow(ct)) return(cbind(ct, WellsGroup1 = integer(0), WellsGroup2 = integer(0),
                              Runnable = logical(0), Reason = character(0)))
  ct$Factor[is.na(ct$Factor) | !nzchar(ct$Factor)] <- factor
  des <- as.data.frame(cd_well_design(cd, min_cells))
  ct$WellsGroup1 <- NA_integer_; ct$WellsGroup2 <- NA_integer_
  ct$Runnable <- FALSE; ct$Reason <- ""
  for (i in seq_len(nrow(ct))) {
    f <- ct$Factor[i]
    if (!f %in% names(des)) { ct$Reason[i] <- sprintf("the run has no well column '%s'", f); next }
    v <- as.character(des[[f]])
    n_all <- c(sum(v == ct$Group1[i], na.rm = TRUE), sum(v == ct$Group2[i], na.rm = TRUE))
    n_ok <- c(sum(des$Usable & v == ct$Group1[i], na.rm = TRUE),
              sum(des$Usable & v == ct$Group2[i], na.rm = TRUE))
    ct$WellsGroup1[i] <- n_ok[1]; ct$WellsGroup2[i] <- n_ok[2]
    miss <- c(ct$Group1[i], ct$Group2[i])[n_all == 0L]
    if (length(miss)) {
      ct$Reason[i] <- sprintf("%s %s not a level of %s in this run",
                              paste(miss, collapse = " and "),
                              if (length(miss) == 1L) "is" else "are", f)
      next
    }
    thin <- c(ct$Group1[i], ct$Group2[i])[n_ok < min_wells]
    if (length(thin)) {
      ct$Reason[i] <- sprintf("%s %s fewer than %d well(s) with %s+ cells",
                              paste(thin, collapse = " and "),
                              if (length(thin) == 1L) "has" else "have",
                              min_wells, cd_n(min_cells))
      next
    }
    ct$Runnable[i] <- TRUE
  }
  ct$Folder <- sprintf("%02d_%s", seq_len(nrow(ct)), .cd_file_safe(ct$Contrast))
  ct
}

# Does the run carry cell-state labels from the annotation page?
.cd_has_states <- function(cd)
  "cellstate" %in% names(cd$dt) && any(!is.na(cd$dt$cellstate))

#' Run every contrast in the list.
#'
#' @return list(contrasts = the checked list, results = one entry per
#'   contrast, all = the across-contrast tables, meta).
cd_batch_run <- function(cd, contrasts, factor = "Group", assays = NULL,
                         analyses = unname(CD_BATCH_ANALYSES),
                         alpha = FDR_ALPHA, compartment = "cell",
                         progress = NULL) {
  if (is.null(cd) || is.null(cd$dt)) cd_stop("no run is loaded")
  ct <- cd_contrasts_check(cd, contrasts, factor)
  if (!any(ct$Runnable)) cd_stop("no contrast in the list can run on this run: ",
                                 paste(sprintf("%s (%s)", ct$Contrast, ct$Reason),
                                       collapse = "; "))
  av <- cd_assays(cd)$assay
  assays <- intersect(assays %||% av, av)
  emb <- cd_has_emb(cd)
  # Module scores once, for every contrast: the markers page's when it
  # scored any, else the built-in modules.
  S <- if ("modules" %in% analyses && emb)
    tryCatch(cd$scores %||% cd_default_module_scores(cd), error = function(e) NULL)
  tick <- function(frac, what) if (!is.null(progress)) progress(frac, what)
  runnable <- which(ct$Runnable)
  res <- list()
  for (k in seq_along(runnable)) {
    i <- runnable[k]; row <- ct[i, ]
    alt <- row$Group1; ref <- row$Group2; f <- row$Factor
    out <- list(contrast = row, errors = list(), skipped = list())
    base <- (k - 1) / length(runnable); share <- 1 / length(runnable)
    step <- function(name, frac, expr) {
      tick(base + frac * share, sprintf("%s: %s", row$Contrast, name))
      tryCatch(expr, error = function(e) {
        out$errors[[name]] <<- conditionMessage(e); NULL })
    }
    skip <- function(name, why) out$skipped[[name]] <<- why
    if ("de" %in% analyses)
      out$de <- step("differential analysis", 0.05,
                     cd_de_run(cd, f, ref, alt, assays = assays, compartment = compartment,
                               composition = FALSE))
    if ("phospho" %in% analyses) {
      if (isTRUE(cd_has_phospho(cd)))
        out$phospho <- step("phospho activity", 0.25,
                            cd_phospho_contrast(cd, f, ref, alt, compartment = compartment))
      else skip("phospho activity", "the panel has no phospho/total pair")
    }
    if ("composition" %in% analyses) {
      if (emb) out$composition <- step("cluster composition", 0.35,
                                       cd_de_composition(cd, cd_well_design(cd), f, ref, alt))
      else skip("cluster composition", "the run is not clustered")
    }
    if ("by_cluster" %in% analyses) {
      if (emb) out$by_cluster <- step("DE within each cluster", 0.45,
                                      cd_de_by_cluster(cd, f, ref, alt, assays = assays,
                                                       compartment = compartment))
      else skip("DE within each cluster", "the run is not clustered")
    }
    if ("states" %in% analyses) {
      if (.cd_has_states(cd)) out$states <- step("cell-state shares", 0.7,
                                                 cd_de_states(cd, f, ref, alt))
      else skip("cell-state shares", "no cell-state labels; run the annotation page first")
    }
    if ("modules" %in% analyses) {
      if (!is.null(S)) out$modules <- step("module scores", 0.78,
                                           cd_de_modules(cd, f, ref, alt, S = S))
      else skip("module scores", if (!emb) "the run is not clustered" else
                  "no module has two or more measured members")
    }
    if ("morphology" %in% analyses) {
      if (isTRUE(cd_has_morph(cd))) out$morphology <- step("morphology", 0.85,
                                                           cd_de_morphology(cd, f, ref, alt))
      else skip("morphology", "the run carries no morphology features")
    }
    if (!is.null(out$de)) {
      out$features_by_well <- step("per-well values", 0.95,
                                   cd_features_by_well(out$de, n = 25L, alpha = alpha))
      out$summary <- cd_de_summary(out$de, alpha)
    }
    out$confounding <- cd_contrast_confounding(cd, f, ref, alt)
    res[[row$Contrast]] <- out
  }
  tick(0.97, "summaries across contrasts")
  all <- .cd_batch_all(cd, ct, res, assays, S, alpha)
  list(contrasts = ct, results = res, all = all,
       meta = list(factor = factor, analyses = analyses, assays = assays,
                   alpha = alpha, compartment = compartment, at = Sys.time(),
                   labels_key = cd_labels_key(cd),
                   n_run = length(res), n_listed = nrow(ct)))
}

# The tables that read across every contrast.
.cd_batch_all <- function(cd, ct, res, assays, S, alpha) {
  sig <- function(t) if (is.null(t) || !nrow(t)) NA_integer_ else
    sum(!is.na(t$FDR) & t$FDR < alpha)
  conf <- function(r) isTRUE(r$confounding$confounded)
  de_sum <- data.table::rbindlist(lapply(res, function(r) {
    if (is.null(r$summary)) return(NULL)
    s <- data.table::copy(r$summary)
    # The list's own contrast name, so every table in 00_all_comparisons
    # joins on one key (cd_de_summary writes "alt vs ref").
    s[, `:=`(Contrast = r$contrast$Contrast, Confounded = conf(r))]
    s
  }), fill = TRUE)
  comp_sum <- data.table::rbindlist(lapply(res, function(r) {
    cm <- r$composition
    if (is.null(cm)) return(NULL)
    o <- order(cm$P, na.last = TRUE)
    data.table::data.table(Contrast = r$contrast$Contrast, Tested = nrow(cm),
                           Significant = sig(cm),
                           TopCluster = if (nrow(cm)) as.character(cm$Cluster[o[1]]) else NA,
                           TopLog2OR = if (nrow(cm)) cm$log2FC[o[1]] else NA_real_,
                           TopFDR = if (nrow(cm)) cm$FDR[o[1]] else NA_real_,
                           Untested = attr(cm, "small") %||% 0L,
                           Confounded = conf(r))
  }), fill = TRUE)
  bc_sum <- data.table::rbindlist(lapply(res, function(r) {
    bc <- r$by_cluster
    if (is.null(bc)) return(NULL)
    tested <- if (nrow(bc)) bc[, {
      o <- order(P, na.last = TRUE)
      .(Tested = .N, Significant = sum(!is.na(FDR) & FDR < alpha),
        TopFeature = Label[o[1]], TopAssay = Assay[o[1]], TopLog2FC = log2FC[o[1]],
        TopFDR = FDR[o[1]], Status = "tested", Reason = "")
    }, by = Cluster] else NULL
    sk <- attr(bc, "skipped")
    untested <- if (is.data.frame(sk) && nrow(sk))
      data.table::data.table(Cluster = sk$Cluster, Tested = 0L, Significant = NA_integer_,
                             TopFeature = NA_character_, TopAssay = NA_character_,
                             TopLog2FC = NA_real_, TopFDR = NA_real_, Status = "not tested",
                             Reason = sk$Reason)[!Cluster %in% tested$Cluster]
    d <- data.table::rbindlist(list(tested, untested), fill = TRUE)
    if (!nrow(d)) return(NULL)
    d[, `:=`(Contrast = r$contrast$Contrast, Confounded = conf(r))]
    data.table::setcolorder(d, c("Contrast", "Cluster"))
    d
  }), fill = TRUE)
  extras <- data.table::rbindlist(lapply(names(res), function(nm) {
    r <- res[[nm]]
    tb <- r$de$table
    o <- if (!is.null(tb) && nrow(tb)) order(tb$FDR, -abs(tb$log2FC), na.last = TRUE) else integer(0)
    up <- if (length(o)) tb[o, ][tb$log2FC[o] > 0 & !is.na(tb$FDR[o]) & tb$FDR[o] < alpha, ] else NULL
    dn <- if (length(o)) tb[o, ][tb$log2FC[o] < 0 & !is.na(tb$FDR[o]) & tb$FDR[o] < alpha, ] else NULL
    data.table::data.table(
      Contrast = nm, Folder = r$contrast$Folder,
      DE = sig(tb), Phospho = sig(r$phospho), Composition = sig(r$composition),
      WithinClusters = sig(r$by_cluster), States = sig(r$states),
      Modules = sig(r$modules), Morphology = sig(r$morphology),
      TopUp = if (NROW(up)) paste(utils::head(up$Label, 5), collapse = ", ") else "",
      TopDown = if (NROW(dn)) paste(utils::head(dn$Label, 5), collapse = ", ") else "",
      Confounded = conf(r),
      Failed = paste(sprintf("%s (%s)", names(r$errors), unlist(r$errors)), collapse = "; "),
      Skipped = paste(sprintf("%s (%s)", names(r$skipped), unlist(r$skipped)), collapse = "; "))
  }), fill = TRUE)
  pb <- list()
  for (a in assays) {
    p <- tryCatch(cd_pseudobulk(cd, a, "cell"), error = function(e) NULL)
    if (is.null(p)) next
    d <- data.table::data.table(Feature = rownames(p$mat), Label = p$labels,
                                Scale = if (identical(p$type, "counts")) "count sum"
                                        else if (isTRUE(p$logged)) "mean of log2(x+1)"
                                        else "mean",
                                p$mat)
    data.table::setattr(d, "cells", p$cells)
    pb[[a]] <- d
  }
  pca <- tryCatch(cd_pseudobulk_pca(cd, assays), error = function(e) NULL)
  list(de_summary = de_sum, composition_summary = comp_sum,
       by_cluster_summary = bc_sum, extras_summary = extras, pseudobulk = pb,
       pca = pca,
       module_scores_by_well = if (!is.null(S))
         tryCatch(cd_module_scores_by_well(cd, S), error = function(e) NULL),
       cluster_props_by_well = if (cd_has_emb(cd))
         tryCatch(cd_cluster_props_by_well(cd), error = function(e) NULL))
}

#' One row per contrast, for the page and the export.
cd_batch_overview <- function(b) {
  ct <- b$contrasts
  rows <- lapply(seq_len(nrow(ct)), function(i) {
    r <- b$results[[ct$Contrast[i]]]
    ex <- if (!is.null(b$all$extras_summary) && nrow(b$all$extras_summary))
      b$all$extras_summary[Contrast == ct$Contrast[i]] else NULL
    data.frame(
      Contrast = ct$Contrast[i], Factor = ct$Factor[i],
      Group1 = ct$Group1[i], Group2 = ct$Group2[i],
      Wells = sprintf("%s vs %s", ct$WellsGroup1[i], ct$WellsGroup2[i]),
      Status = if (!ct$Runnable[i]) "not run" else if (length(r$errors)) "partly run" else "run",
      DE = if (NROW(ex)) ex$DE else NA, Composition = if (NROW(ex)) ex$Composition else NA,
      WithinClusters = if (NROW(ex)) ex$WithinClusters else NA,
      States = if (NROW(ex)) ex$States else NA, Modules = if (NROW(ex)) ex$Modules else NA,
      Morphology = if (NROW(ex)) ex$Morphology else NA,
      Confounded = if (!is.null(r)) isTRUE(r$confounding$confounded) else NA,
      Note = if (!ct$Runnable[i]) ct$Reason[i] else
        paste(c(if (length(r$errors)) paste("failed:", paste(names(r$errors), collapse = ", ")),
                if (isTRUE(r$confounding$confounded)) r$confounding$detail), collapse = "; "),
      Folder = ct$Folder[i], stringsAsFactors = FALSE, check.names = FALSE)
  })
  do.call(rbind, rows)
}

# ---------------------------------------------------------------------
# Export registration
# ---------------------------------------------------------------------
# Items are written straight into the registry slots, as
# register_view_variants does: a batch of five contrasts is some eighty
# files, and a box on the page for each would make the page unusable.
# The names registered are returned so the page can take them out again
# before the next batch -- an export must never mix two batches.
cd_batch_unregister <- function(registry, names) {
  if (!length(names)) return(invisible(0L))
  shiny::isolate({
    for (slot in c("plots", "plot_pages", "plot_subs", "tables", "table_pages", "table_subs")) {
      cur <- registry[[slot]]
      if (length(cur)) registry[[slot]] <- cur[setdiff(names(cur), names)]
    }
  })
  invisible(length(names))
}

cd_batch_register <- function(registry, b, cd = NULL, page = "compare",
                              alpha = FDR_ALPHA, labels = TRUE) {
  reg_names <- character(0)
  # A name another page already holds is never taken over: the registry
  # is one namespace per session, and a batch table called, say,
  # "de_summary" would silently replace that page's own item in the
  # export. Every page registers its boxes when the session starts, so
  # anything a batch could collide with is already here to check.
  taken <- shiny::isolate(unique(c(
    names(Filter(function(p) !identical(p, page), registry$plot_pages)),
    names(Filter(function(p) !identical(p, page), registry$table_pages)))))
  own <- function(nm) if (nm %in% taken) paste0(nm, "_batch") else nm
  add_table <- function(nm, sub, fun) {
    nm <- own(nm)
    shiny::isolate({
      registry$tables[[nm]] <- fun
      registry$table_pages[[nm]] <- page
      registry$table_subs[[nm]] <- sub
    })
    reg_names <<- c(reg_names, nm)
  }
  add_plot <- function(nm, sub, fun) {
    nm <- own(nm)
    # force() is load-bearing. Without it `fun` stays an unevaluated
    # promise until the export calls the figure, and evaluating it then
    # runs plot_of(...) in this function's frame, where the loop has
    # long since moved on: every contrast's exported volcano was drawn
    # from the LAST contrast in the list. Tables never had the problem,
    # because assigning `fun` into the registry evaluates it.
    force(fun)
    shiny::isolate({
      registry$plots[[nm]] <- function() cd_try_plot(fun(), nm)
      registry$plot_pages[[nm]] <- page
      registry$plot_subs[[nm]] <- sub
    })
    reg_names <<- c(reg_names, nm)
  }
  # Every value is captured NOW. A closure written inside the loop below
  # would look its variables up when the export finally calls it -- by
  # which time the loop has moved on, and every contrast's volcano would
  # be drawn from the last contrast's result. tab_of and plot_of
  # evaluate their arguments at registration and keep them.
  tab_of <- function(x) { force(x); function() x }
  plot_of <- function(f, ...) { args <- list(...); force(f); function() do.call(f, args) }
  A <- CD_BATCH_SUB_ALL
  al <- b$all
  add_table("contrasts", A, tab_of(b$contrasts))
  add_table("comparisons_overview", A, tab_of(cd_batch_overview(b)))
  if (NROW(al$de_summary)) add_table("de_summary", A, tab_of(al$de_summary))
  if (NROW(al$composition_summary))
    add_table("composition_summary", A, tab_of(al$composition_summary))
  if (NROW(al$by_cluster_summary))
    add_table("de_by_cluster_summary", A, tab_of(al$by_cluster_summary))
  if (NROW(al$extras_summary))
    add_table("comparison_extras_summary", A, tab_of(al$extras_summary))
  for (a in names(al$pseudobulk))
    add_table(paste0("pseudobulk_", a), A, tab_of(al$pseudobulk[[a]]))
  if (!is.null(al$pca)) {
    add_table("pseudobulk_pca_scores", A, tab_of(al$pca$scores))
    add_plot("pseudobulk_pca", A, plot_of(cd_well_pca_plot, al$pca, cd, labels = labels))
  }
  if (NROW(al$module_scores_by_well))
    add_table("module_scores_by_well", A, tab_of(al$module_scores_by_well))
  if (NROW(al$cluster_props_by_well))
    add_table("joint_cluster_proportions_by_well", A, tab_of(al$cluster_props_by_well))
  if (NROW(al$de_summary)) {
    add_plot("de_overview", A, plot_of(cd_de_overview_plot, al$de_summary, alpha,
                                       labels = labels))
  }

  # File-safe names for the contrasts, made distinct: "late/early" and
  # "late early" are different contrasts that both sanitise to
  # "late_early", and the registry is keyed by item name, so the second
  # would replace the first's every file.
  safe <- stats::setNames(make.unique(.cd_file_safe(names(b$results)), sep = "_"),
                          names(b$results))
  for (nm in names(b$results)) {
    r <- b$results[[nm]]
    sub <- r$contrast$Folder
    C <- safe[[nm]]
    ref <- r$contrast$Group2; alt <- r$contrast$Group1
    if (!is.null(r$de)) {
      de <- r$de
      for (a in unique(de$table$Assay))
        add_table(sprintf("de_%s_%s", C, a), sub, tab_of(de$table[de$table$Assay == a, ]))
      add_plot(paste0("volcano_", C), sub,
               plot_of(cd_de_volcano_plot, de, alpha = alpha, labels = labels))
      add_plot(paste0("ma_", C), sub,
               plot_of(cd_de_ma_plot, de, alpha = alpha, labels = labels))
      add_plot(paste0("heatmap_top_targets_", C), sub,
               plot_of(cd_de_well_heatmap, de, topn = 20L))
    }
    if (!is.null(r$features_by_well) && nrow(r$features_by_well))
      add_table(paste0("top_targets_by_well_", C), sub, tab_of(r$features_by_well))
    if (!is.null(r$de) && !is.null(cd) && isTRUE(cd_has_spatial(cd)) && cd_has_norm(cd))
      add_plot(paste0("spatial_top_targets_", C), sub,
               plot_of(cd_contrast_spatial_plot, cd, r$de, n = 4L))
    if (!is.null(r$phospho)) add_table(paste0("phospho_activity_", C), sub, tab_of(r$phospho))
    if (!is.null(r$composition)) {
      cm <- r$composition
      add_table(paste0("composition_", C), sub, tab_of(cm))
      add_plot(paste0("composition_", C), sub, plot_of(cd_shares_plot, cm, ref, alt, alpha))
    }
    if (!is.null(r$by_cluster)) {
      bc <- r$by_cluster
      add_table(paste0("de_by_cluster_", C), sub, tab_of(bc))
      sk <- attr(bc, "skipped")
      if (is.data.frame(sk) && nrow(sk))
        add_table(paste0("de_by_cluster_not_tested_", C), sub, tab_of(sk))
      add_plot(paste0("de_by_cluster_", C), sub,
               plot_of(cd_de_by_cluster_plot, bc, alpha, labels = labels))
    }
    if (!is.null(r$states)) {
      stt <- r$states
      add_table(paste0("states_", C), sub, tab_of(stt))
      add_plot(paste0("states_", C), sub, plot_of(cd_shares_plot, stt, ref, alt, alpha))
    }
    if (!is.null(r$modules)) {
      mo <- r$modules
      add_table(paste0("modules_", C), sub, tab_of(mo))
      add_plot(paste0("modules_", C), sub,
               plot_of(cd_contrast_effect_plot, mo, ref, alt, alpha, what = "module",
                       labels = labels))
    }
    if (!is.null(r$morphology)) {
      mm <- r$morphology
      add_table(paste0("morphology_", C), sub, tab_of(mm))
      add_plot(paste0("morphology_", C), sub,
               plot_of(cd_contrast_effect_plot, mm, ref, alt, alpha,
                       what = "morphology feature", labels = labels))
    }
  }
  # A figure and its table share a name (composition_<C>.png beside
  # composition_<C>.csv), so the list is made unique for the caller.
  invisible(unique(reg_names))
}
