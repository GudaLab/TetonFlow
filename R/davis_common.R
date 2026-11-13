# =============================================================================
# davis_common.R  (shared by the six SpatioProfiler apps: VisiumFlow, GeomxFlow,
# MerscopeFlow, TetonFlow, XeniumFlow, CosmxFlow)
#
# One copy of this file lives in every app so that a figure drawn with the same
# R package looks the same in every app:
#   davis_theme(), davis_palette()          ggplot2 theme and discrete colours
#   DAVIS_ORA_STYLES, DAVIS_GSEA_STYLES      the Visualization dropdown of the
#   davis_enrich_styles()                    GO, Pathway Analysis and GSEA pages
#   davis_enrich_term_plot()                 dot / bar / lollipop from a term table
#   davis_enrich_native_plot()               every other style, from a
#                                            clusterProfiler enrichResult/gseaResult
#   davis_volcano()                          differential-expression volcano
#   davis_drop_hidden_copies(),              memory of a finished analysis given
#   davis_release_memory()                   back (end of this file)
#   davis_held_memory()                      memory held by the kept results
# Keep the copies identical: edit one, then copy it to the other apps.
# =============================================================================

DAVIS_COMMON_VERSION <- "1.2.0"

`%davis_or%` <- function(x, y) if (is.null(x) || !length(x)) y else x

# ---------------------------------------------------------------------------
# Theme and colours
# ---------------------------------------------------------------------------
davis_theme <- function(base_size = 12, base_family = "", ...) {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0),
      plot.title.position = "plot",
      panel.border = ggplot2::element_rect(fill = NA, colour = "#9aa5ad", linewidth = 0.4),
      strip.background = ggplot2::element_rect(fill = "#eef2f5", colour = NA),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "right",
      ...
    )
}

# Okabe-Ito (colour-blind safe) for up to 8 groups, then an evenly spaced ramp.
DAVIS_OKABE_ITO <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
                     "#0072B2", "#D55E00", "#CC79A7", "#999999")
davis_palette <- function(n) {
  n <- max(1L, as.integer(n))
  if (n <= length(DAVIS_OKABE_ITO)) return(DAVIS_OKABE_ITO[seq_len(n)])
  grDevices::hcl.colors(n, "Dynamic")
}

davis_notice_plot <- function(title, detail = NULL) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0.1, label = title, size = 5, fontface = "bold") +
    ggplot2::annotate("text", x = 0, y = -0.1, label = detail %davis_or% "", size = 3.8,
                      colour = "#555555") +
    ggplot2::xlim(-1, 1) + ggplot2::ylim(-1, 1) + ggplot2::theme_void()
}

davis_wrap <- function(x, width = 45L) {
  vapply(as.character(x), function(s) paste(strwrap(s, width = width), collapse = "\n"), character(1),
         USE.NAMES = FALSE)
}

# ---------------------------------------------------------------------------
# GO / Pathway Analysis / GSEA visualizations
# ---------------------------------------------------------------------------
DAVIS_ORA_STYLES <- c(
  "Dot / bubble" = "dot", "Bar" = "bar", "Lollipop" = "lollipop",
  "Enrichment map network" = "emap", "Gene-concept network" = "cnet",
  "Circular gene-concept network" = "cnet_circular", "Gene x term heatmap" = "heat",
  "UpSet plot of shared genes" = "upset", "Tree plot of term clusters" = "tree",
  "GO hierarchy (GO only)" = "goplot", "Term-gene expression boxplot" = "box")
DAVIS_GSEA_STYLES <- c(
  "Dot / bubble" = "dot", "Bar (NES)" = "bar", "Lollipop" = "lollipop",
  "Enrichment map network" = "emap", "Gene-concept network" = "cnet",
  "Circular gene-concept network" = "cnet_circular", "Gene x term heatmap" = "heat",
  "UpSet plot of shared genes" = "upset", "Tree plot of term clusters" = "tree",
  "Leading-edge expression boxplot" = "box", "GSEA ridge plot" = "ridge",
  "Running enrichment score" = "running", "GSEA table" = "gsea_table")

# kind: "go", "pathway" (KEGG, Reactome, ...) or "gsea"; box = FALSE drops the
# expression boxplot where the app has no per-cell or per-ROI expression.
davis_enrich_styles <- function(kind = c("go", "pathway", "gsea"), box = TRUE) {
  kind <- match.arg(kind)
  s <- if (kind == "gsea") DAVIS_GSEA_STYLES else DAVIS_ORA_STYLES
  if (kind != "go") s <- s[s != "goplot"]
  if (!isTRUE(box)) s <- s[s != "box"]
  s
}

# Styles drawn from the clusterProfiler result object itself.
DAVIS_NATIVE_STYLES <- c("emap", "cnet", "cnet_circular", "heat", "upset", "tree",
                         "goplot", "ridge", "running", "gsea_table")

davis_enrich_is_gsea <- function(x) inherits(x, "gseaResult")

davis_enrich_df <- function(x) {
  d <- tryCatch(as.data.frame(x), error = function(e) data.frame())
  if (!nrow(d)) return(d)
  p <- if ("p.adjust" %in% names(d)) d$p.adjust else d$pvalue
  d[order(p, na.last = TRUE), , drop = FALSE]
}

davis_enrich_genes <- function(row_or_df, gsea = FALSE) {
  field <- if (gsea) "core_enrichment" else "geneID"
  if (!field %in% names(row_or_df)) return(list())
  stats::setNames(strsplit(as.character(row_or_df[[field]]), "/", fixed = TRUE),
                  as.character(row_or_df$Description))
}

# dot, bar and lollipop from a term table with Description and p.adjust (or
# pvalue) and Count / GeneRatio (ORA) or NES (GSEA); an `identity` column gives
# one facet per cluster or comparison.
davis_enrich_term_plot <- function(tab, style = c("dot", "bar", "lollipop"), gsea = NULL,
                                   n = 15L, title = NULL, wrap = 45L) {
  style <- match.arg(style)
  tab <- as.data.frame(tab)
  if (!nrow(tab)) return(davis_notice_plot("No enriched terms", "No term passed the selected cutoffs."))
  if (is.null(gsea)) gsea <- "NES" %in% names(tab)
  if (!"identity" %in% names(tab)) tab$identity <- "All"
  p <- if ("p.adjust" %in% names(tab)) suppressWarnings(as.numeric(tab$p.adjust)) else
    if ("pvalue" %in% names(tab)) suppressWarnings(as.numeric(tab$pvalue)) else rep(1, nrow(tab))
  p[!is.finite(p)] <- 1
  tab$.p <- p
  tab <- do.call(rbind, lapply(split(tab, as.character(tab$identity)), function(z)
    utils::head(z[order(z$.p), , drop = FALSE], n)))
  tab$.sig <- -log10(pmax(tab$.p, .Machine$double.xmin))
  if (isTRUE(gsea) && "NES" %in% names(tab)) {
    tab$.effect <- suppressWarnings(as.numeric(tab$NES)); xlab <- "Normalized enrichment score (NES)"
  } else if ("Count" %in% names(tab)) {
    tab$.effect <- suppressWarnings(as.numeric(tab$Count)); xlab <- "Gene count"
  } else {
    tab$.effect <- vapply(strsplit(as.character(tab$GeneRatio %davis_or% NA), "/", fixed = TRUE),
      function(v) if (length(v) == 2L) as.numeric(v[1]) / as.numeric(v[2]) else NA_real_, numeric(1))
    xlab <- "Gene ratio"
  }
  tab$.size <- if ("setSize" %in% names(tab)) suppressWarnings(as.numeric(tab$setSize)) else
    if ("Count" %in% names(tab)) suppressWarnings(as.numeric(tab$Count)) else 1
  tab$.term <- davis_wrap(tab$Description, wrap)
  tab$.term <- factor(tab$.term, levels = rev(unique(tab$.term)))
  base <- ggplot2::ggplot(tab, ggplot2::aes(y = .term)) +
    ggplot2::labs(y = NULL, title = title) + davis_theme(12)
  if (length(unique(tab$identity)) > 1L)
    base <- base + ggplot2::facet_wrap(~identity, scales = "free_y")
  colour <- ggplot2::scale_colour_gradient(low = "#2c7fb8", high = "#d7301f", name = "-log10 FDR")
  if (style == "dot") {
    base + ggplot2::geom_point(ggplot2::aes(x = .effect, size = .size, colour = .sig)) + colour +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.12)) +
      ggplot2::labs(x = xlab, size = if (isTRUE(gsea)) "Set size" else "Gene count")
  } else if (style == "bar") {
    base + ggplot2::geom_col(ggplot2::aes(x = .effect, fill = .sig)) +
      ggplot2::scale_fill_gradient(low = "#2c7fb8", high = "#d7301f", name = "-log10 FDR") +
      ggplot2::labs(x = xlab)
  } else {
    base + ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .effect, yend = .term), colour = "#9aa5ad") +
      ggplot2::geom_point(ggplot2::aes(x = .effect, colour = .sig), size = 3) + colour +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.08))) +
      ggplot2::labs(x = xlab)
  }
}

# Every style that needs the clusterProfiler object (enrichResult for GO /
# pathway over-representation, gseaResult for GSEA). fold_change: named
# numeric vector (gene symbol -> log2 fold change) used to colour genes.
davis_enrich_native_plot <- function(native, style, n = 10L, fold_change = NULL,
                                     term = NULL, title = NULL) {
  if (!style %in% DAVIS_NATIVE_STYLES) stop("Unsupported enrichment plot style '", style, "'.")
  if (!requireNamespace("enrichplot", quietly = TRUE))
    return(davis_notice_plot("Install the enrichplot package", "This visualization needs enrichplot (Bioconductor)."))
  d <- davis_enrich_df(native)
  if (!nrow(d)) return(davis_notice_plot("No enriched terms", "No term passed the selected cutoffs."))
  gsea <- davis_enrich_is_gsea(native)
  n <- max(1L, min(as.integer(n), nrow(d)))
  if (style %in% c("ridge", "running", "gsea_table") && !gsea)
    return(davis_notice_plot("GSEA only", "This visualization is available on the GSEA page."))
  if (!is.null(fold_change)) {
    fold_change <- fold_change[is.finite(fold_change)]
    if (!length(fold_change)) fold_change <- NULL
  }
  safe <- function(expr, what) tryCatch(suppressMessages(suppressWarnings(expr)), error = function(e)
    davis_notice_plot(paste(what, "could not be drawn"), conditionMessage(e)))
  add_title <- function(p) if (!is.null(title) && inherits(p, "ggplot")) p + ggplot2::labs(title = title) else p
  out <- switch(style,
    emap = if (n < 2L) davis_notice_plot("Enrichment map", "At least two enriched terms are needed.") else
      safe(suppressMessages(enrichplot::emapplot(enrichplot::pairwise_termsim(native, showCategory = n), showCategory = n) +
             ggplot2::expand_limits(x = c(-1, 1), y = c(-1, 1)) +
             # room for the term labels at the edges of the network
             ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.3)) +
             ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.08)) +
             ggplot2::coord_cartesian(clip = "off")), "The enrichment map"),
    cnet = safe(enrichplot::cnetplot(native, showCategory = min(n, 8L), foldChange = fold_change),
                "The gene-concept network"),
    cnet_circular = safe(tryCatch(
      enrichplot::cnetplot(native, showCategory = min(n, 8L), foldChange = fold_change, layout = "circle"),
      error = function(e) enrichplot::cnetplot(native, showCategory = min(n, 8L), foldChange = fold_change,
                                               circular = TRUE, colorEdge = TRUE)),
      "The circular gene-concept network"),
    heat = safe(enrichplot::heatplot(native, showCategory = min(n, 15L), foldChange = fold_change) +
                  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = 7)),
                "The gene x term heatmap"),
    upset = davis_upset_plot(d, gsea = gsea, n = min(n, 8L)),
    tree = if (n < 3L) davis_notice_plot("Tree plot", "At least three enriched terms are needed.") else
      tryCatch(suppressMessages(suppressWarnings(
        enrichplot::treeplot(enrichplot::pairwise_termsim(native, showCategory = n), showCategory = n))),
        error = function(e) davis_term_similarity_plot(d, gsea = gsea, n = n)),
    goplot = if (!any(grepl("^GO:", d$ID))) davis_notice_plot("GO hierarchy", "Available for Gene Ontology results only.") else
      safe(enrichplot::goplot(native, showCategory = min(n, 10L)), "The GO hierarchy"),
    ridge = safe(enrichplot::ridgeplot(native, showCategory = n), "The ridge plot"),
    running = {
      ids <- if (!is.null(term) && length(term) && nzchar(term) && term %in% c(d$ID, d$Description))
        d$ID[match(term, if (term %in% d$ID) d$ID else d$Description)] else utils::head(d$ID, 3L)
      safe(enrichplot::gseaplot2(native, geneSetID = ids,
             title = if (length(ids) == 1L) d$Description[match(ids, d$ID)] else ""), "The running enrichment score")
    },
    gsea_table = davis_gsea_table_plot(native, d, n = min(n, 15L)))
  add_title(out)
}

# UpSet-style plot: how many genes each combination of the top terms shares.
davis_upset_plot <- function(d, gsea = FALSE, n = 8L) {
  sets <- davis_enrich_genes(utils::head(d, n), gsea)
  sets <- sets[lengths(sets) > 0L]
  if (length(sets) < 2L) return(davis_notice_plot("UpSet plot", "At least two enriched terms with genes are needed."))
  names(sets) <- make.unique(davis_wrap(names(sets), 40L))
  genes <- unique(unlist(sets))
  member <- vapply(sets, function(s) genes %in% s, logical(length(genes)))
  if (is.null(dim(member))) member <- matrix(member, nrow = 1L, dimnames = list(NULL, names(sets)))
  key <- apply(member, 1L, function(r) paste(which(r), collapse = "-"))
  counts <- sort(table(key), decreasing = TRUE)
  counts <- utils::head(counts, 20L)
  combos <- names(counts)
  bars <- data.frame(combo = factor(combos, levels = combos), genes = as.integer(counts))
  grid <- do.call(rbind, lapply(seq_along(combos), function(i) {
    inside <- as.integer(strsplit(combos[i], "-", fixed = TRUE)[[1]])
    data.frame(combo = combos[i], term = names(sets), inside = seq_along(sets) %in% inside)
  }))
  grid$combo <- factor(grid$combo, levels = combos)
  grid$term <- factor(grid$term, levels = rev(names(sets)))
  top <- ggplot2::ggplot(bars, ggplot2::aes(combo, genes)) +
    ggplot2::geom_col(fill = "#3c8dbc") +
    ggplot2::geom_text(ggplot2::aes(label = genes), vjust = -0.3, size = 3) +
    ggplot2::labs(x = NULL, y = "Genes in the intersection", title = "Genes shared by the top terms") +
    davis_theme(11) + ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
  lines <- grid[grid$inside, , drop = FALSE]
  bottom <- ggplot2::ggplot(grid, ggplot2::aes(combo, term)) +
    ggplot2::geom_point(ggplot2::aes(colour = inside), size = 3, show.legend = FALSE) +
    ggplot2::geom_line(data = lines, ggplot2::aes(group = combo), colour = "#2b2b2b") +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "#2b2b2b", `FALSE` = "#d9d9d9")) +
    ggplot2::labs(x = NULL, y = NULL) + davis_theme(10) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
  if (requireNamespace("patchwork", quietly = TRUE))
    return(patchwork::wrap_plots(top, bottom, ncol = 1L, heights = c(2, 1.4)))
  top
}

# Fallback of the tree plot: terms clustered by shared genes (Jaccard index).
davis_term_similarity_plot <- function(d, gsea = FALSE, n = 15L) {
  sets <- davis_enrich_genes(utils::head(d, n), gsea)
  sets <- sets[lengths(sets) > 0L]
  if (length(sets) < 2L) return(davis_notice_plot("Term similarity", "At least two terms with genes are needed."))
  nm <- make.unique(davis_wrap(names(sets), 40L))
  jac <- outer(seq_along(sets), seq_along(sets), Vectorize(function(i, j)
    length(intersect(sets[[i]], sets[[j]])) / length(union(sets[[i]], sets[[j]]))))
  ord <- stats::hclust(stats::as.dist(1 - jac), method = "average")$order
  long <- expand.grid(a = seq_along(sets), b = seq_along(sets))
  long$value <- jac[cbind(long$a, long$b)]
  long$a <- factor(nm[long$a], levels = nm[ord]); long$b <- factor(nm[long$b], levels = nm[ord])
  ggplot2::ggplot(long, ggplot2::aes(a, b, fill = value)) + ggplot2::geom_tile(colour = "white") +
    ggplot2::scale_fill_gradient(low = "#f7fbff", high = "#08519c", name = "Shared genes\n(Jaccard)") +
    ggplot2::labs(x = NULL, y = NULL, title = "Terms clustered by shared genes") + davis_theme(10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1))
}

# GSEA table: for each top gene set, where its genes fall in the ranked list,
# with NES and FDR (the layout of fgsea::plotGseaTable).
davis_gsea_table_plot <- function(native, d = davis_enrich_df(native), n = 10L) {
  ranks <- tryCatch(native@geneList, error = function(e) NULL)
  gsets <- tryCatch(native@geneSets, error = function(e) NULL)
  if (!length(ranks) || is.null(gsets)) return(davis_notice_plot("GSEA table", "The ranked gene list is not stored in this result."))
  ranks <- sort(ranks, decreasing = TRUE)
  top <- utils::head(d, n)
  N <- length(ranks)
  hits <- do.call(rbind, lapply(seq_len(nrow(top)), function(i) {
    pos <- which(names(ranks) %in% gsets[[top$ID[i]]])
    if (!length(pos)) return(NULL)
    data.frame(term = top$Description[i], pos = pos, up = top$NES[i] > 0)
  }))
  if (is.null(hits)) return(davis_notice_plot("GSEA table", "No gene of the top sets is in the ranked list."))
  labs <- davis_wrap(top$Description, 50L)
  k <- length(labs)
  hits$row <- k + 1L - match(davis_wrap(hits$term, 50L), labs)   # first term on top
  txt <- data.frame(row = k + 1L - seq_len(k), nes = sprintf("%.2f", top$NES),
                    fdr = formatC(top$p.adjust, format = "e", digits = 1))
  ggplot2::ggplot(hits) +
    ggplot2::geom_segment(ggplot2::aes(x = pos, xend = pos, y = row - 0.38, yend = row + 0.38, colour = up),
                          linewidth = 0.3) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "#c0392b", `FALSE` = "#2471a3"),
                                 labels = c(`TRUE` = "NES > 0", `FALSE` = "NES < 0"), name = NULL) +
    ggplot2::geom_text(data = txt, ggplot2::aes(x = N * 1.09, y = row, label = nes), size = 3.2) +
    ggplot2::geom_text(data = txt, ggplot2::aes(x = N * 1.24, y = row, label = fdr), size = 3.2) +
    ggplot2::annotate("text", x = c(N * 1.09, N * 1.24), y = k + 0.9, label = c("NES", "FDR"),
                      fontface = "bold", size = 3.4) +
    ggplot2::scale_x_continuous(limits = c(0, N * 1.32), breaks = pretty(c(0, N)),
                                expand = ggplot2::expansion(mult = c(0.01, 0))) +
    ggplot2::scale_y_continuous(breaks = k + 1L - seq_len(k), labels = labs,
                                limits = c(0.5, k + 1.2), expand = c(0, 0)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = sprintf("Gene rank (1 = highest of %d genes)", N), y = NULL,
                  title = "GSEA table: gene-set members along the ranked list") +
    davis_theme(11) + ggplot2::theme(legend.position = "bottom")
}

# Term-gene expression boxplot from any expression matrix (genes x cells or
# genes x ROIs) and a grouping vector.
davis_term_boxplot <- function(expr, groups, genes, term_label = "Selected term",
                               group_label = "Group", value_label = "Mean normalized expression") {
  genes <- intersect(unique(genes), rownames(expr))
  if (!length(genes)) return(davis_notice_plot("Expression boxplot", "No gene of the selected term is measured."))
  score <- Matrix::colMeans(expr[genes, , drop = FALSE])
  keep <- !is.na(groups) & nzchar(as.character(groups)) & is.finite(score)
  df <- data.frame(group = factor(as.character(groups[keep])), value = as.numeric(score[keep]))
  ggplot2::ggplot(df, ggplot2::aes(group, value, fill = group)) +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.7) +
    ggplot2::scale_fill_manual(values = davis_palette(nlevels(df$group)), guide = "none") +
    ggplot2::labs(title = term_label, subtitle = paste(length(genes), "measured term genes"),
                  x = group_label, y = value_label) +
    davis_theme(12) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
}

# ---------------------------------------------------------------------------
# Volcano plot: same colours (up red, down blue), thresholds and labels in
# every app.
# ---------------------------------------------------------------------------
davis_volcano <- function(df, logfc = "avg_log2FC", pval = "p_val_adj", gene = "gene",
                          lfc_cut = 0.25, p_cut = 0.05, n_labels = 15L, title = NULL,
                          highlight = NULL, xlab = "log2 fold change", ylab = "-log10 adjusted P") {
  df <- as.data.frame(df)
  if (!nrow(df) || !all(c(logfc, pval) %in% names(df)))
    return(davis_notice_plot("Volcano plot", "No differential-expression result to plot."))
  if (!gene %in% names(df)) df[[gene]] <- rownames(df)
  x <- suppressWarnings(as.numeric(df[[logfc]])); p <- suppressWarnings(as.numeric(df[[pval]]))
  p[!is.finite(p)] <- 1
  y <- -log10(pmax(p, .Machine$double.xmin))
  status <- ifelse(p <= p_cut & x >= lfc_cut, "Up", ifelse(p <= p_cut & x <= -lfc_cut, "Down", "Not significant"))
  plot_df <- data.frame(x = x, y = y, gene = as.character(df[[gene]]),
                        status = factor(status, levels = c("Up", "Down", "Not significant")))
  lab <- if (length(highlight)) plot_df[plot_df$gene %in% highlight, , drop = FALSE] else {
    l <- plot_df[plot_df$status != "Not significant", , drop = FALSE]
    utils::head(l[order(-l$y, -abs(l$x)), , drop = FALSE], n_labels)
  }
  p1 <- ggplot2::ggplot(plot_df, ggplot2::aes(x, y, colour = status)) +
    ggplot2::geom_point(size = 1.4, alpha = 0.75) +
    ggplot2::scale_colour_manual(values = c(Up = "#c0392b", Down = "#2471a3", `Not significant` = "#b0b0b0"),
                                 drop = FALSE, name = NULL) +
    ggplot2::geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = 2, colour = "#777777") +
    ggplot2::geom_hline(yintercept = -log10(p_cut), linetype = 2, colour = "#777777") +
    ggplot2::labs(x = xlab, y = ylab, title = title) + davis_theme(12)
  if (length(highlight) && nrow(lab))
    p1 <- p1 + ggplot2::geom_point(data = lab, colour = "#ffb000", size = 2.4)
  if (nrow(lab)) {
    if (requireNamespace("ggrepel", quietly = TRUE))
      p1 <- p1 + ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = gene), size = 3,
                                          max.overlaps = 50, show.legend = FALSE)
    else p1 <- p1 + ggplot2::geom_text(data = lab, ggplot2::aes(label = gene), size = 3, vjust = -0.6,
                                       show.legend = FALSE)
  }
  p1
}

# ---------------------------------------------------------------------------
# Run report: the settings of every step in one text file (RUN_REPORT.txt in
# the Bulk Downloads ZIP). history: data frame with started/finished, section,
# action, status and parameters columns (the Run History table).
# ---------------------------------------------------------------------------
davis_run_report <- function(app, version, history, file) {
  lines <- c(sprintf("%s %s - run report", app, version),
             paste("Written:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
             paste("R:", R.version.string), strrep("=", 72), "")
  if (is.null(history) || !nrow(history)) {
    lines <- c(lines, "No analysis was run in this session.")
  } else {
    h <- as.data.frame(history, stringsAsFactors = FALSE)
    names(h) <- tolower(gsub("[^A-Za-z]+", "_", names(h)))
    col <- function(...) { for (k in c(...)) if (k %in% names(h)) return(as.character(h[[k]])); rep("", nrow(h)) }
    started <- col("started_at", "started", "start")
    ord <- order(started)
    for (i in ord) {
      lines <- c(lines,
        sprintf("[%s] %s > %s", started[i], col("section", "page", "module")[i], col("action", "title")[i]),
        sprintf("  Status: %s   Finished: %s   Duration: %s", col("status")[i],
                col("finished_at", "finished", "end")[i], col("duration")[i]),
        "  Parameters:",
        paste0("    ", strsplit(col("parameters", "params")[i], "\n", fixed = TRUE)[[1]] %davis_or% ""),
        "")
    }
  }
  writeLines(lines, file, useBytes = TRUE)
  invisible(file)
}

# ---------------------------------------------------------------------------
# Bulk Downloads ZIP layout (the TetonFlow layout, used by all six apps)
#   <menu label>/          one folder per page, named as in the sidebar menu
#   EXPORT_LOG.txt         every file written and every item skipped (app)
#   RUN_REPORT.txt         the settings each step ran with (davis_run_report)
#   CONSOLE_LOG.txt        the whole live console of the session
#   Run Log/run-log.csv    the Run History table
#   Session Info/session-info.txt
# ---------------------------------------------------------------------------
davis_safe_dirname <- function(x) {
  x <- gsub('[<>:"/\\\\|?*]', "-", as.character(x %davis_or% "misc"))
  x <- gsub("[[:cntrl:]]", "", x)
  x <- trimws(gsub("[ .]+$", "", x))
  if (!nzchar(x)) "misc" else x
}

davis_session_info_lines <- function(app, version = "") {
  c(sprintf("%s %s - session information", app, version),
    paste("Written:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")), "",
    utils::capture.output(utils::sessionInfo()))
}

davis_zip_extras <- function(root, app, version = "", console_lines = character(), history = NULL,
                             run_log_folder = "Run Log", session_folder = "Session Info") {
  writeLines(if (length(console_lines)) console_lines else "(the console log is empty)",
             file.path(root, "CONSOLE_LOG.txt"), useBytes = TRUE)
  davis_run_report(app, version, history, file.path(root, "RUN_REPORT.txt"))
  rl <- file.path(root, davis_safe_dirname(run_log_folder)); dir.create(rl, showWarnings = FALSE, recursive = TRUE)
  h <- if (is.data.frame(history)) history else data.frame(note = "No analysis was run in this session.")
  h[] <- lapply(h, function(col) if (is.list(col)) vapply(col, function(v) paste(v, collapse = "; "), "") else col)
  utils::write.csv(h, file.path(rl, "run-log.csv"), row.names = FALSE, na = "")
  si <- file.path(root, davis_safe_dirname(session_folder)); dir.create(si, showWarnings = FALSE, recursive = TRUE)
  writeLines(davis_session_info_lines(app, version), file.path(si, "session-info.txt"), useBytes = TRUE)
  invisible(c("CONSOLE_LOG.txt", "RUN_REPORT.txt", file.path(basename(rl), "run-log.csv"),
              file.path(basename(si), "session-info.txt")))
}

# ---------------------------------------------------------------------------
# Cell annotation: the same SingleR references and GPT models in every app
# ---------------------------------------------------------------------------
DAVIS_SINGLER_REFERENCES <- list(
  human = c("Human Primary Cell Atlas" = "human_hpca", "Blueprint / ENCODE" = "human_blueprint",
            "Database of Immune Cell Expression (DICE)" = "human_dice",
            "Novershtern hematopoietic" = "human_novershtern", "Monaco immune" = "human_monaco"),
  mouse = c("Mouse RNA-seq" = "mouse_rnaseq", "ImmGen (immune-focused)" = "mouse_immgen"))

davis_singler_reference <- function(reference) {
  if (!requireNamespace("SingleR", quietly = TRUE) || !requireNamespace("celldex", quietly = TRUE))
    stop("SingleR annotation requires the Bioconductor packages 'SingleR' and 'celldex'.")
  switch(reference,
    mouse_rnaseq = celldex::MouseRNAseqData(), mouse_immgen = celldex::ImmGenData(),
    human_hpca = celldex::HumanPrimaryCellAtlasData(), human_blueprint = celldex::BlueprintEncodeData(),
    human_dice = celldex::DatabaseImmuneCellExpressionData(),
    human_novershtern = celldex::NovershternHematopoieticData(), human_monaco = celldex::MonacoImmuneData(),
    stop("Unknown SingleR reference selection: ", reference))
}

# OpenAI models offered for GPTCelltype (the VisiumFlow list) plus "Other".
DAVIS_GPT_MODELS <- c(
  "GPT-6 Astra (limited rollout)" = "gpt-6-astra", "GPT-5.6 Sol" = "gpt-5.6-sol",
  "GPT-5.6 Terra" = "gpt-5.6-terra", "GPT-5.6 Luna" = "gpt-5.6-luna", "GPT-5.5" = "gpt-5.5",
  "GPT-5.4" = "gpt-5.4", "GPT-5.4 Mini" = "gpt-5.4-mini", "GPT-5.4 Nano" = "gpt-5.4-nano",
  "GPT-5.2" = "gpt-5.2", "GPT-5.1" = "gpt-5.1", "GPT-5" = "gpt-5", "GPT-5 Mini" = "gpt-5-mini",
  "GPT-5 Nano" = "gpt-5-nano", "GPT-4.1" = "gpt-4.1", "GPT-4.1 Mini" = "gpt-4.1-mini",
  "GPT-4o" = "gpt-4o", "GPT-4o Mini" = "gpt-4o-mini", "Other (type the model name)" = "other")
DAVIS_GPT_DEFAULT <- "gpt-5.6-terra"

# selectInput of DAVIS_GPT_MODELS with a text box for "Other".
# A www file with a version query (its modification time), so that a browser
# loads a changed script or stylesheet instead of the copy in its cache.
davis_asset <- function(file, dir = "www") {
  p <- file.path(dir, file)
  v <- if (file.exists(p)) gsub("[^0-9]", "", format(as.numeric(file.mtime(p)), scientific = FALSE)) else "0"
  paste0(file, "?v=", v)
}

davis_gpt_model_input <- function(id, label = "OpenAI model", selected = DAVIS_GPT_DEFAULT) {
  shiny::tagList(
    shiny::selectInput(id, label, DAVIS_GPT_MODELS, selected),
    shiny::conditionalPanel(sprintf("input['%s'] == 'other'", id),
      shiny::textInput(paste0(id, "_other"), "Model name", placeholder = "e.g. gpt-4o-mini")))
}
davis_gpt_model_value <- function(choice, other = "") {
  if (identical(choice, "other")) {
    other <- trimws(other %davis_or% "")
    if (!nzchar(other)) stop("Type the OpenAI model name, or choose a model from the list.")
    return(other)
  }
  choice %davis_or% DAVIS_GPT_DEFAULT
}

# ---------------------------------------------------------------------------
# Offline MSigDB gene sets (Hallmark, KEGG, Reactome, WikiPathways)
# Reads data/enrichment_cache/msigdb_<species>_<collection>.rds (the cache
# format written by XeniumFlow, MerscopeFlow and CosmxFlow); a missing cache is
# built once from the installed msigdbr package and saved, so pathway analysis
# never needs the KEGG web service.
# ---------------------------------------------------------------------------
DAVIS_MSIGDB_SOURCE <- list(
  hallmark = list(collection = "H", subcollection = NULL),
  kegg = list(collection = "C2", subcollection = c("CP:KEGG_LEGACY", "CP:KEGG_MEDICUS", "CP:KEGG")),
  reactome = list(collection = "C2", subcollection = "CP:REACTOME"),
  wikipathways = list(collection = "C2", subcollection = "CP:WIKIPATHWAYS"))

davis_msigdb_species <- function(species) {
  key <- tolower(gsub("[^A-Za-z]+", " ", as.character(species %davis_or% "human")))
  if (grepl("mouse|mus musculus|^mm$|org mm eg db", key)) return("mouse")
  if (grepl("rat|rattus|org rn eg db", key)) return("rat")
  "human"
}

davis_msigdb_sets <- function(species, collection = c("kegg", "hallmark", "reactome", "wikipathways"),
                              cache_dirs = NULL) {
  collection <- match.arg(collection)
  species <- davis_msigdb_species(species)
  if (is.null(cache_dirs))
    cache_dirs <- c(Sys.getenv("DAVIS_CACHE_DIR", ""), file.path(getwd(), "data", "enrichment_cache"),
                    tryCatch(tools::R_user_dir("DAVis", which = "cache"), error = function(e) file.path(tempdir(), "DAVis")))
  cache_dirs <- unique(cache_dirs[nzchar(cache_dirs)])
  file_name <- sprintf("msigdb_%s_%s.rds", species, collection)
  for (d in cache_dirs) {
    p <- file.path(d, file_name)
    if (!file.exists(p)) next
    payload <- tryCatch(readRDS(p), error = function(e) NULL)
    t2g <- if (is.data.frame(payload)) payload else payload$term2gene
    if (is.data.frame(t2g) && nrow(t2g)) {
      t2g <- data.frame(term = as.character(t2g[[1]]), gene = as.character(t2g[[2]]), stringsAsFactors = FALSE)
      attr(t2g, "term2name") <- if (is.list(payload) && is.data.frame(payload$term2name)) payload$term2name else NULL
      attr(t2g, "source") <- p
      return(t2g)
    }
  }
  if (!requireNamespace("msigdbr", quietly = TRUE))
    stop("No offline ", collection, " gene-set cache was found and the 'msigdbr' package is not installed.")
  sp <- switch(species, mouse = "Mus musculus", rat = "Rattus norvegicus", "Homo sapiens")
  src <- DAVIS_MSIGDB_SOURCE[[collection]]
  fetch <- function(sub) {
    out <- tryCatch(if (is.null(sub)) msigdbr::msigdbr(species = sp, collection = src$collection) else
      msigdbr::msigdbr(species = sp, collection = src$collection, subcollection = sub), error = function(e) NULL)
    if (is.null(out) || !nrow(out)) out <- tryCatch(if (is.null(sub)) msigdbr::msigdbr(species = sp, category = src$collection) else
      msigdbr::msigdbr(species = sp, category = src$collection, subcategory = sub), error = function(e) NULL)
    out
  }
  tab <- NULL
  for (sub in (if (is.null(src$subcollection)) list(NULL) else as.list(src$subcollection))) {
    tab <- fetch(sub); if (!is.null(tab) && nrow(tab)) break
  }
  if (is.null(tab) || !nrow(tab)) stop("msigdbr returned no ", collection, " gene sets for ", sp, ".")
  t2g <- unique(data.frame(term = tab$gs_name, gene = tab$gene_symbol, stringsAsFactors = FALSE))
  t2n <- unique(data.frame(term = tab$gs_name, name = gsub("_", " ", sub("^[A-Z]+_", "", tab$gs_name)), stringsAsFactors = FALSE))
  payload <- list(schema_version = 1L, species = species, collection = collection, database = "MSigDB",
                  database_version = as.character(utils::packageVersion("msigdbr")),
                  retrieved_at = format(Sys.time(), tz = "UTC", usetz = TRUE), term2gene = t2g, term2name = t2n,
                  provenance = list(source = "msigdbr", built_by = "davis_msigdb_sets"))
  for (d in cache_dirs) {
    ok <- tryCatch({ dir.create(d, recursive = TRUE, showWarnings = FALSE); saveRDS(payload, file.path(d, file_name)); TRUE },
                   error = function(e) FALSE, warning = function(w) FALSE)
    if (isTRUE(ok)) break
  }
  attr(t2g, "term2name") <- t2n
  t2g
}

# Over-representation of a gene list against an offline MSigDB collection
# (clusterProfiler::enricher on gene symbols); returns an enrichResult.
davis_msigdb_enrich <- function(genes, species, collection = "kegg", universe = NULL, p_adjust = "BH",
                                pvalue_cutoff = 0.05, qvalue_cutoff = 0.2, min_size = 3, max_size = 500) {
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) stop("Pathway analysis needs the 'clusterProfiler' package.")
  t2g <- davis_msigdb_sets(species, collection)
  t2n <- attr(t2g, "term2name")
  clusterProfiler::enricher(gene = unique(as.character(genes)), TERM2GENE = t2g[, c("term", "gene")],
                            TERM2NAME = if (is.data.frame(t2n)) t2n else NA, universe = universe,
                            pAdjustMethod = p_adjust, pvalueCutoff = pvalue_cutoff, qvalueCutoff = qvalue_cutoff,
                            minGSSize = min_size, maxGSSize = max_size)
}

# ---------------------------------------------------------------------------
# Replicate-aware pseudobulk differential expression (edgeR quasi-likelihood)
# Counts are summed per biological replicate (sample_col) within each
# condition; at least two replicates per condition are required.
# ---------------------------------------------------------------------------
davis_pseudobulk_de <- function(obj, condition_col, ident_1, ident_2, sample_col = "sample",
                                assay = NULL, min_cells = 10L, block_col = NULL, cells = NULL) {
  if (!requireNamespace("edgeR", quietly = TRUE)) stop("Pseudobulk DE needs the Bioconductor package 'edgeR'.")
  md <- obj[[]]
  for (col in c(condition_col, sample_col))
    if (!col %in% names(md)) stop("The column '", col, "' is not in the metadata.")
  if (!is.null(cells)) md <- md[rownames(md) %in% cells, , drop = FALSE]
  md <- md[as.character(md[[condition_col]]) %in% c(ident_1, ident_2), , drop = FALSE]
  assay <- assay %davis_or% Seurat::DefaultAssay(obj)
  if (identical(assay, "SCT")) assay <- setdiff(names(obj@assays), "SCT")[1]
  a <- obj[[assay]]
  if (inherits(a, "Assay5") && length(SeuratObject::Layers(a, search = "counts")) > 1L) a <- SeuratObject::JoinLayers(a)
  counts <- SeuratObject::LayerData(a, layer = "counts")[, rownames(md), drop = FALSE]
  rep_id <- paste(md[[condition_col]], md[[sample_col]], sep = "__")
  n_cells <- table(rep_id)
  keep_rep <- names(n_cells)[n_cells >= min_cells]
  if (!length(keep_rep)) stop("No replicate has at least ", min_cells, " cells.")
  sel <- rep_id %in% keep_rep
  mm <- Matrix::sparse.model.matrix(~ 0 + factor(rep_id[sel], levels = keep_rep))
  pb <- as.matrix(counts[, sel, drop = FALSE] %*% mm); colnames(pb) <- keep_rep
  info <- data.frame(replicate = keep_rep, condition = sub("__.*$", "", keep_rep),
                     sample = sub("^.*?__", "", keep_rep), cells = as.integer(n_cells[keep_rep]), stringsAsFactors = FALSE)
  reps <- table(factor(info$condition, levels = c(ident_2, ident_1)))
  if (any(reps < 2L))
    stop("Pseudobulk DE needs at least two independent biological replicates (samples) per condition; found ",
         paste(names(reps), reps, sep = ": ", collapse = ", "), ".")
  group <- factor(info$condition, levels = c(ident_2, ident_1))
  design <- if (!is.null(block_col) && block_col %in% names(md)) {
    blk <- tapply(as.character(md[[block_col]])[sel], rep_id[sel], function(x) x[1])[keep_rep]
    stats::model.matrix(~ factor(blk) + group)
  } else stats::model.matrix(~ group)
  y <- edgeR::DGEList(pb, group = group)
  keep <- edgeR::filterByExpr(y, design = design)
  y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  y <- edgeR::estimateDisp(y, design)
  fit <- edgeR::glmQLFit(y, design)
  res <- edgeR::glmQLFTest(fit, coef = ncol(design))
  tt <- edgeR::topTags(res, n = Inf)$table
  out <- data.frame(gene = rownames(tt), avg_log2FC = tt$logFC, logCPM = tt$logCPM, F = tt$F,
                    p_val = tt$PValue, p_val_adj = tt$FDR, comparison = paste(ident_1, "vs", ident_2),
                    method = "pseudobulk edgeR QL", stringsAsFactors = FALSE)
  attr(out, "replicates") <- info
  out
}

# One call for every Visualization style: dot / bar / lollipop from the term
# table, every other style from the clusterProfiler result (enrichResult or
# gseaResult). Used by apps that keep one result object per run.
davis_enrich_plot <- function(native, style = "dot", n = 10L, title = NULL, fold_change = NULL, term = NULL) {
  if (is.null(native)) return(davis_notice_plot("No enrichment result", "Run the analysis first."))
  if (style %in% c("dot", "bar", "lollipop")) {
    tab <- davis_enrich_df(native)
    return(davis_enrich_term_plot(tab, style, gsea = davis_enrich_is_gsea(native), n = n, title = title))
  }
  if (identical(style, "box"))
    return(davis_notice_plot("Not available here", "The expression boxplot needs per-cell expression; choose another style."))
  davis_enrich_native_plot(native, style, n = n, fold_change = fold_change, term = term, title = title)
}

# ---------------------------------------------------------------------------
# Session Info page: the same three value boxes in every app (XeniumFlow format)
# UI:     davis_session_value_boxes_ui()
# server: davis_session_value_boxes(output, session, "Seurat")
# ---------------------------------------------------------------------------
# ns: the page's namespace function when the page is a Shiny module (TetonFlow)
davis_session_value_boxes_ui <- function(ns = identity) {
  shiny::fluidRow(
    shinydashboard::valueBoxOutput(ns("session_r")),
    shinydashboard::valueBoxOutput(ns("session_mainpkg")),
    shinydashboard::valueBoxOutput(ns("session_memory")))
}
davis_session_value_boxes <- function(output, session, main_pkg = "Seurat") {
  output$session_r <- shinydashboard::renderValueBox(shinydashboard::valueBox(
    paste("R", getRversion()), "R version", icon = shiny::icon("r-project"), color = "light-blue"))
  output$session_mainpkg <- shinydashboard::renderValueBox(shinydashboard::valueBox(
    tryCatch(as.character(utils::packageVersion(main_pkg)), error = function(e) "not installed"),
    main_pkg, icon = shiny::icon("circle-nodes"), color = "green"))
  # memory of this R process as the operating system counts it (no garbage
  # collection every 30 s: that can take seconds with large data)
  output$session_memory <- shinydashboard::renderValueBox({
    shiny::invalidateLater(30000, session)
    shinydashboard::valueBox(davis_memory_text(davis_memory_mb()), "Memory used by this R session",
                             icon = shiny::icon("memory"), color = "purple")
  })
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# Memory: give back the memory of a finished analysis
# ---------------------------------------------------------------------------
# davis_drop_hidden_copies(result)
#   A ggplot keeps the environment it was made in (its plot_env and the
#   environments of its aes() mappings), and a function kept in a result (a
#   figure drawn later) keeps its own. When the figure is made inside an
#   analysis function, that environment holds all the function's local
#   variables: the unfiltered object, the per-sample objects, intermediate
#   copies. They stay in memory as long as the figure does, and travel with it
#   from a background R process. This removes from those environments every
#   variable the figures and functions of the result cannot use: a variable is
#   kept when its name appears in their code (or when that code looks names up
#   at run time, get(), eval() ...); functions, environments and variables
#   under 1 MB are always kept. In frames of package functions only whole
#   Seurat objects are removed (a Seurat plot keeps the object, often a
#   subset copy, it was drawn from); environments that are data (ggproto
#   layers, R6 objects), the global environment and running functions are
#   never changed. Arguments a plotting function never evaluated are followed
#   to the frame of the call (davis_promise_envs()), which is tidied too:
#   through them every Seurat plot kept the frame of SpatialPlot(), VlnPlot()
#   ... and with it the whole object (with rlang >= 1.2 this was not seen).
#   Returns the number of variables removed (invisibly).
# davis_release_memory(log)
#   Full garbage collection; on Linux the freed memory is then handed back to
#   the operating system (malloc_trim). Without that, glibc keeps freed memory
#   inside the R process and top/htop keep showing the peak of the largest
#   analysis. log: optional function(text) for the Run Log.
# davis_memory_mb()        memory of this R process (resident set) in MB
# davis_release_on_session_end(session)
#   releases a closed browser session's results once Shiny has dropped them
# ---------------------------------------------------------------------------
.davis_mem <- new.env(parent = emptyenv())

# davis_promise_envs(e)
#   The arguments of function frame `e` that were never evaluated (promises,
#   `...` included): list of list(env, expr, dynamic) -- the environment each
#   would be evaluated in and its code (dynamic = TRUE when the code could not
#   be read). Nothing is evaluated. An argument a plotting function never used
#   keeps the environment of its call alive, and with it every variable there
#   (often the whole Seurat object): the memory walkers below follow it.
#   rlang >= 1.2 reads the environment with env_binding_delayed_env() (R's
#   binding API; promise_env() no longer exists there), older rlang with
#   promise_env(). Without either, only the arguments in `...` are followed.
.davis_promise_reader <- function() {
  r <- .davis_mem$promise_reader
  if (!is.null(r)) return(r)
  ns <- tryCatch(asNamespace("rlang"), error = function(e) NULL)
  getf <- function(n) if (is.null(ns)) NULL else get0(n, envir = ns, inherits = FALSE, mode = "function")
  f <- getf("env_binding_delayed_env")
  g <- getf("promise_env")
  r <- if (is.function(f)) {
    function(e, nm) f(e, as.name(nm))
  } else if (is.function(g)) {
    function(e, nm) g(as.name(nm), e)
  } else {
    FALSE
  }
  .davis_mem$promise_reader <- r
  r
}

davis_promise_envs <- function(e) {
  out <- list()
  if (!is.environment(e) || !requireNamespace("rlang", quietly = TRUE)) return(out)
  nms <- ls(e, all.names = TRUE, sorted = FALSE)
  if (!length(nms)) return(out)
  add <- function(env, expr, dynamic) {
    if (is.environment(env) && !identical(env, emptyenv())) {
      out[[length(out) + 1L]] <<- list(env = env, expr = expr, dynamic = dynamic)
    }
  }
  reader <- .davis_promise_reader()
  named <- setdiff(nms, "...")
  if (length(named) && is.function(reader)) {
    lazy <- tryCatch(rlang::env_binding_are_lazy(e, named), error = function(err) rep(FALSE, length(named)))
    for (nm in named[lazy]) {
      env <- tryCatch(reader(e, nm), error = function(err) NULL)
      # substitute() in `e` returns the code of the promise without running it
      expr <- tryCatch(list(eval(call("substitute", as.name(nm)), e)), error = function(err) NULL)
      add(env, if (is.null(expr)) NULL else expr[[1L]], is.null(expr))
    }
  }
  if ("..." %in% nms) {
    qs <- tryCatch(eval(quote(rlang::enquos(...)), e), error = function(err) NULL)
    for (q in qs) {
      add(tryCatch(rlang::quo_get_env(q), error = function(err) NULL),
          tryCatch(rlang::quo_get_expr(q), error = function(err) NULL), FALSE)
    }
  }
  out
}

davis_drop_hidden_copies <- function(x, keep_envs = list(), max_nodes = 2e5, min_bytes = 1e6) {
  if (!requireNamespace("rlang", quietly = TRUE)) return(invisible(0L))
  addr <- function(e) rlang::obj_address(e)
  stop_set <- new.env(parent = emptyenv())
  for (e in c(keep_envs, sys.frames())) if (is.environment(e)) stop_set[[addr(e)]] <- TRUE
  # environments never changed nor walked into: global, base, empty, packages,
  # namespaces, and the ones the caller keeps (with their parents)
  special <- function(e) {
    identical(e, globalenv()) || identical(e, baseenv()) || identical(e, emptyenv()) ||
      isNamespace(e) || nzchar(environmentName(e)) || !is.null(attr(e, "name", exact = TRUE)) ||
      !is.null(stop_set[[addr(e)]])
  }
  for (e in keep_envs) {
    while (is.environment(e) && !identical(e, emptyenv())) {
      stop_set[[addr(e)]] <- TRUE
      e <- parent.env(e)
    }
  }
  dynamic_fns <- c("get", "get0", "mget", "exists", "eval", "evalq", "eval_tidy", "eval_bare", "do.call",
                   "match.fun", "sys.function", "sys.frame", "sys.frames", "parent.frame", "environment",
                   "ls", "objects", "local", "source", "sys.source", "assign", "rm", "attach",
                   "env_get", "env_get_list", "list2env", "as.environment", "new.env")
  frames <- new.env(parent = emptyenv())   # environments of figures and functions
  data_envs <- new.env(parent = emptyenv()) # environments that are values (never changed)
  # the parts still to look at: a list used as a stack with its top index (a
  # list that is shortened at each step is copied each time, which made the
  # walk take minutes for results with long lists)
  stk <- vector("list", 1024L)
  stk[[1L]] <- x
  top <- 1L
  seen_parts <- new.env(parent = emptyenv())  # lists, S4 objects and functions already looked at
  pending <- list()                         # unevaluated arguments of the frames seen
  pending_i <- 0L
  nodes <- 0L

  push <- function(v) {
    if (is.null(v) || (is.atomic(v) && is.null(attributes(v)))) return(invisible())
    # `...` and other values that cannot be list elements hold nothing to walk
    if (typeof(v) %in% c("...", "promise", "char", "any")) return(invisible())
    top <<- top + 1L
    if (top > length(stk)) length(stk) <<- 2L * length(stk)
    stk[[top]] <<- v
    invisible()
  }
  # (a forced promise can hold the missing argument, rlang::missing_arg():
  # read into a variable it fails on first use, so it is skipped)
  is_missing <- function(e, nm) {
    isTRUE(tryCatch(identical(get(nm, envir = e, inherits = FALSE), quote(expr = )), error = function(err) TRUE))
  }
  binding <- function(e, nm) {
    if (identical(nm, "...") || bindingIsActive(nm, e)) return(NULL)
    if (isTRUE(tryCatch(rlang::env_binding_are_lazy(e, nm), error = function(err) TRUE))) return(NULL)
    if (is_missing(e, nm)) return(NULL)
    get(nm, envir = e, inherits = FALSE)
  }
  frame_rec <- function(e) {
    a <- addr(e)
    rec <- frames[[a]]
    if (is.null(rec)) {
      rec <- new.env(parent = emptyenv())
      rec$env <- e
      rec$names <- new.env(parent = emptyenv())
      rec$keep_all <- FALSE
      frames[[a]] <- rec
      # an argument of this frame that was never evaluated (the frames of
      # Seurat's plotting functions have many) can still run in the frame of
      # the call: the names its code reads are used there, the rest of that
      # frame is tidied like the others (it held the whole object)
      for (p in davis_promise_envs(e)) pending[[length(pending) + 1L]] <<- p
    }
    rec
  }
  # code in `names` can run in environment e: keep those names in e and its parents
  use <- function(e, names, dynamic = FALSE) {
    while (is.environment(e) && !special(e)) {
      rec <- frame_rec(e)
      if (isTRUE(dynamic) && !rec$keep_all) {
        rec$keep_all <- TRUE
        for (nm in ls(e, all.names = TRUE, sorted = FALSE)) push(binding(e, nm))
      }
      for (nm in unique(names)) {
        if (!is.null(rec$names[[nm]])) next
        rec$names[[nm]] <- TRUE
        if (!rec$keep_all && exists(nm, envir = e, inherits = FALSE)) push(binding(e, nm))
      }
      e <- parent.env(e)
    }
    invisible()
  }
  # names in code: a call, a symbol, or a list / pairlist of them (the formals
  # and body of a function). all.names() itself returns nothing for a list, so
  # the parts are read one by one; if the code cannot be read, everything in
  # its environment is kept.
  code_names <- function(expr) {
    parts_names <- function(x) {
      if (is.null(x)) return(character())
      if (is.list(x) || is.pairlist(x)) return(unlist(lapply(as.list(x), parts_names), use.names = FALSE))
      if (is.language(x)) return(all.names(x))
      character()
    }
    nms <- tryCatch(unique(parts_names(expr)), error = function(err) NULL)
    if (is.null(nms)) return(list(names = character(), dynamic = TRUE))
    list(names = nms, dynamic = any(nms %in% dynamic_fns))
  }
  walk_data_env <- function(e) {
    if (special(e) || !is.null(data_envs[[addr(e)]])) return(invisible())
    data_envs[[addr(e)]] <- TRUE
    # Shiny sessions, reactive values and other R6 objects are not walked
    if (inherits(e, "R6") || inherits(e, c("ShinySession", "session_proxy", "ReactiveValues", "reactivevalues"))) {
      return(invisible())
    }
    for (nm in ls(e, all.names = TRUE, sorted = FALSE)) {
      v <- binding(e, nm)
      # the frame a figure was made in (ggplot2's layer() records it as
      # user_env) is a frame to tidy, not data to keep whole
      if (nm %in% frame_ref_names && is.environment(v)) use(v, character()) else push(v)
    }
    invisible()
  }
  frame_ref_names <- c("plot_env", "user_env")
  skip_attr <- c("names", "class", "row.names", "dim", "dimnames", "levels", "srcref", "srcfile",
                 "comment", "tsp")
  walk_parts <- function(parts) {
    nms <- names(parts)
    for (i in seq_along(parts)) {
      p <- parts[[i]]
      if (is.null(p) || (is.atomic(p) && is.null(attributes(p)))) next
      if (!is.null(nms) && nms[[i]] %in% frame_ref_names && is.environment(p)) {
        use(p, character())
      } else {
        push(p)
      }
    }
  }

  ok <- tryCatch({
    while (top > 0L || pending_i < length(pending)) {
      if (top == 0L) {
        pending_i <- pending_i + 1L
        p <- pending[[pending_i]]
        pending[pending_i] <- list(NULL)
        cn <- if (isTRUE(p$dynamic)) list(names = character(), dynamic = TRUE) else code_names(p$expr)
        use(p$env, cn$names, cn$dynamic)
        next
      }
      v <- stk[[top]]
      stk[top] <- list(NULL)
      top <- top - 1L
      nodes <- nodes + 1L
      if (nodes > max_nodes) stop("too many parts")
      # a list, S4 object or function reached again (shared by several
      # figures) is not looked at twice
      if (!is.environment(v) && !is.language(v)) {
        a <- addr(v)
        if (!is.null(seen_parts[[a]])) next
        seen_parts[[a]] <- TRUE
      }
      if (is.environment(v)) {
        walk_data_env(v)
      } else if (is.function(v)) {
        if (typeof(v) == "closure") {
          cn <- code_names(list(formals(v), body(v)))
          use(environment(v), cn$names, cn$dynamic)
        }
      } else if (inherits(v, "formula") || rlang::is_quosure(v)) {
        env <- attr(v, ".Environment", exact = TRUE)
        if (is.environment(env)) {
          cn <- code_names(v)
          use(env, cn$names, cn$dynamic)
        }
      } else if (is.language(v) || typeof(v) %in% c("externalptr", "weakref", "bytecode", "symbol")) {
        next
      } else {
        if (is.list(v) && !isS4(v)) walk_parts(unclass(v))
        a <- attributes(v)
        a <- a[setdiff(names(a), skip_attr)]
        if (length(a)) walk_parts(a)
      }
    }
    TRUE
  }, error = function(e) FALSE)
  if (!isTRUE(ok)) return(invisible(0L))

  removed <- 0L
  for (a in ls(frames, all.names = TRUE)) {
    rec <- frames[[a]]
    if (rec$keep_all || !is.null(data_envs[[a]]) || !is.null(stop_set[[a]])) next
    e <- rec$env
    # Frames of package functions: only whole Seurat objects are let go there.
    # A plot drawn by a Seurat function keeps the object it was given in its
    # frame -- often a per-sample subset, i.e. a full copy of that sample's
    # data -- and drawing the plot later never needs it again.
    pkg <- isNamespace(topenv(e))
    for (nm in ls(e, all.names = TRUE, sorted = FALSE)) {
      if (!is.null(rec$names[[nm]]) || bindingIsActive(nm, e) || bindingIsLocked(nm, e)) next
      if (pkg) {
        if (isTRUE(tryCatch(rlang::env_binding_are_lazy(e, nm), error = function(err) TRUE)) || is_missing(e, nm)) next
        if (!inherits(get(nm, envir = e, inherits = FALSE), "Seurat")) next
        rm(list = nm, envir = e)
        removed <- removed + 1L
        next
      }
      # an argument never used is still a promise; it holds the environment of
      # the call (often the whole dataset) and is removed without running it
      lazy <- tryCatch(isTRUE(rlang::env_binding_are_lazy(e, nm)), error = function(err) NA)
      if (is.na(lazy)) next
      if (!lazy) {
        if (is_missing(e, nm)) next
        val <- get(nm, envir = e, inherits = FALSE)
        if (is.function(val) || is.environment(val)) next
        if (as.numeric(utils::object.size(val)) < min_bytes) next
      }
      rm(list = nm, envir = e)
      removed <- removed + 1L
    }
  }
  invisible(removed)
}

davis_memory_mb <- function() {
  status <- "/proc/self/status"
  if (file.exists(status)) {
    line <- grep("^VmRSS:", readLines(status, warn = FALSE), value = TRUE)
    if (length(line)) return(as.numeric(gsub("[^0-9]", "", line[[1]])) / 1024)
  }
  if (requireNamespace("ps", quietly = TRUE)) {
    rss <- tryCatch(ps::ps_memory_info()[["rss"]], error = function(e) NA_real_)
    if (is.finite(rss)) return(rss / 1024^2)
  }
  sum(gc(verbose = FALSE)[, 2])
}

davis_memory_text <- function(mb) {
  if (!length(mb) || !is.finite(mb)) return("unknown")
  if (mb >= 1024) sprintf("%.1f GB", mb / 1024) else sprintf("%.0f MB", mb)
}

# glibc's malloc_trim(), called through .C (Linux only; nothing elsewhere)
davis_malloc_trim <- function() {
  if (!identical(Sys.info()[["sysname"]], "Linux")) return(FALSE)
  if (is.null(.davis_mem$trim)) {
    .davis_mem$trim <- tryCatch({
      maps <- readLines("/proc/self/maps", warn = FALSE)
      lib <- unique(sub("^.*\\s(/\\S+)$", "\\1", grep("/libc(\\.so\\.6|-[0-9.]+\\.so)$", maps, value = TRUE)))[1]
      if (is.na(lib)) NULL else getNativeSymbolInfo("malloc_trim", PACKAGE = dyn.load(lib))
    }, error = function(e) NULL)
    if (is.null(.davis_mem$trim)) .davis_mem$trim <- FALSE
  }
  if (identical(.davis_mem$trim, FALSE)) return(FALSE)
  isTRUE(tryCatch({ .C(.davis_mem$trim, 0L); TRUE }, error = function(e) FALSE))
}

davis_release_memory <- function(log = NULL) {
  before <- davis_memory_mb()
  invisible(gc(verbose = FALSE, full = TRUE))
  g <- gc(verbose = FALSE, full = TRUE)
  davis_malloc_trim()
  after <- davis_memory_mb()
  # the R objects themselves (gc "used"); the rest of the process is the
  # loaded packages and memory the system has not taken back yet
  objects_mb <- tryCatch(sum(g[, 2]), error = function(e) NA_real_)
  if (is.function(log)) {
    try(log(sprintf("Memory released: this R process used %s, now %s (R data %s).", davis_memory_text(before),
                    davis_memory_text(after), davis_memory_text(objects_mb))),
        silent = TRUE)
  }
  invisible(list(before_mb = before, after_mb = after, objects_mb = objects_mb))
}

davis_release_on_session_end <- function(session) {
  session$onSessionEnded(function() {
    if (requireNamespace("later", quietly = TRUE)) {
      later::later(function() davis_release_memory(), 3)
    }
  })
  invisible(TRUE)
}

# davis_held_memory(results)
#   Memory held by the results an app keeps for its pages, as a data frame
#   (one row per result, in order): MB of data each result adds to the ones
#   before it. Parts shared between results (the same count matrix in the
#   objects of two steps) are counted once, at the first result that holds
#   them, so the column adds up to what the results really occupy. Follows
#   lists, S4 slots, attributes and the environments of figures and functions
#   (and those of arguments never evaluated, davis_promise_envs()).
davis_held_memory <- function(results, max_nodes = 5e5) {
  if (!requireNamespace("rlang", quietly = TRUE) || !length(results)) {
    return(data.frame(result = character(), new_mb = numeric(), stringsAsFactors = FALSE))
  }
  seen <- new.env(parent = emptyenv())
  nms <- names(results)
  if (is.null(nms)) nms <- paste("result", seq_along(results))
  out <- data.frame(result = nms,
                    new_mb = vapply(results, function(r) tryCatch(davis_memory_walk(r, seen, max_nodes = max_nodes),
                                                                  error = function(e) NA_real_), numeric(1)),
                    stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

# davis_memory_walk(x, seen, max_nodes, base = NULL, on_leaf = NULL)
#   MB of data in `x` not already in `seen` (an environment of the addresses
#   met so far; the addresses of `x` are added to it) nor in `base` (another
#   such environment, only read). on_leaf(address, bytes) is called for each
#   piece of data counted. The walker of davis_held_memory().
davis_memory_walk <- function(x, seen, max_nodes = 5e5, base = NULL, on_leaf = NULL) {
  leaf_bytes <- function(v) {
    switch(typeof(v), double = 8, integer = 4, logical = 4, complex = 16, character = 8, raw = 1, 0) *
      as.numeric(length(v))
  }
  special <- function(e) {
    identical(e, globalenv()) || identical(e, baseenv()) || identical(e, emptyenv()) ||
      isNamespace(e) || nzchar(environmentName(e))
  }
  skip_types <- c("...", "symbol", "language", "promise", "externalptr", "weakref",
                  "bytecode", "builtin", "special", "char")
  skip_attr <- c("names", "class", "dim", "dimnames", "row.names", "levels", "srcref")
  obj_address <- rlang::obj_address
  total <- 0
  # a list used as a stack with its top index (shortening a list copies it:
  # the walk took minutes for results with long lists)
  stk <- vector("list", 1024L)
  stk[[1L]] <- x
  top <- 1L
  push <- function(v) {
    if (is.null(v) || typeof(v) %in% skip_types) return(invisible())
    top <<- top + 1L
    if (top > length(stk)) length(stk) <<- 2L * length(stk)
    stk[[top]] <<- v
    invisible()
  }
  nodes <- 0L
  while (top > 0L && nodes < max_nodes) {
    v <- stk[[top]]
    stk[top] <- list(NULL)
    top <- top - 1L
    nodes <- nodes + 1L
    a <- obj_address(v)
    if (!is.null(seen[[a]]) || (!is.null(base) && !is.null(base[[a]]))) next
    seen[[a]] <- TRUE
    if (is.environment(v)) {
      if (special(v) || inherits(v, c("R6", "ShinySession", "session_proxy", "reactivevalues"))) next
      nms <- setdiff(ls(v, all.names = TRUE, sorted = FALSE), "...")
      lazy <- tryCatch(rlang::env_binding_are_lazy(v, nms), error = function(e) rep(TRUE, length(nms)))
      active <- tryCatch(rlang::env_binding_are_active(v, nms), error = function(e) rep(TRUE, length(nms)))
      for (nm in nms[!lazy & !active]) {
        if (isTRUE(tryCatch(identical(get(nm, envir = v, inherits = FALSE), quote(expr = )), error = function(e) TRUE))) next
        push(tryCatch(get(nm, envir = v, inherits = FALSE), error = function(e) NULL))
      }
      # an argument never evaluated keeps the environment of its call
      for (p in tryCatch(davis_promise_envs(v), error = function(e) list())) push(p$env)
      push(parent.env(v))
      next
    }
    if (is.function(v)) {
      if (typeof(v) == "closure") push(environment(v))
      next
    }
    if (is.atomic(v)) {
      b <- leaf_bytes(v)
      total <- total + b
      if (is.function(on_leaf)) on_leaf(a, b)
    } else if (isS4(v)) {
      for (s in tryCatch(methods::slotNames(class(v)), error = function(e) character())) {
        push(tryCatch(methods::slot(v, s), error = function(e) NULL))
      }
    } else if (is.list(v)) {
      for (el in unclass(v)) push(el)
    }
    at <- attributes(v)
    if (!is.null(at)) for (el in at[!(names(at) %in% skip_attr)]) push(el)
  }
  total / 1024^2
}

# One line for the Run Log: "Load input data 2.1 GB, QC filtering 150 MB, ..."
davis_held_memory_text <- function(held, min_mb = 1) {
  if (!is.data.frame(held) || !nrow(held)) return("none")
  held <- held[is.finite(held$new_mb) & held$new_mb >= min_mb, , drop = FALSE]
  if (!nrow(held)) return("less than 1 MB")
  paste(paste(held$result, vapply(held$new_mb, davis_memory_text, "")), collapse = ", ")
}

# ---------------------------------------------------------------------------
# Idle timeout: a browser session with no mouse, keyboard or scroll activity
# for `hours` is closed, and the page says why (all six apps)
# ---------------------------------------------------------------------------
#   UI (in the page head)   davis_idle_timeout_ui(hours = 24)
#   server                  davis_idle_timeout_server(session, app = "XeniumFlow",
#                                                     busy = function() FALSE)
# While busy() is TRUE (an analysis or a download is running) the session is
# kept and the timer starts again.
davis_idle_timeout_ui <- function(hours = 24) {
  ms <- format(round(as.numeric(hours) * 3600 * 1000), scientific = FALSE)
  shiny::tags$script(shiny::HTML(paste0("
(function () {
  if (window.davisIdleReady) return;
  window.davisIdleReady = true;
  var limit = ", ms, ", timer = null;
  function fire() {
    if (window.Shiny && Shiny.setInputValue) Shiny.setInputValue('davis_idle_timeout', Date.now(), { priority: 'event' });
  }
  function reset() { if (timer) clearTimeout(timer); timer = setTimeout(fire, limit); }
  ['mousemove', 'mousedown', 'click', 'scroll', 'keydown', 'wheel', 'touchstart'].forEach(function (ev) {
    window.addEventListener(ev, reset, { passive: true, capture: true });
  });
  $(document).on('shiny:connected', function () {
    Shiny.addCustomMessageHandler('davis_idle_reset', function (m) { reset(); });
    Shiny.addCustomMessageHandler('davis_idle_close', function (m) {
      var box = document.createElement('div');
      box.id = 'davis-idle-closed';
      box.setAttribute('role', 'alertdialog');
      box.style.cssText = 'position:fixed;inset:0;z-index:100000;background:rgba(30,40,50,.82);display:flex;' +
        'align-items:center;justify-content:center;font-family:inherit';
      var card = document.createElement('div');
      card.style.cssText = 'background:#fff;max-width:520px;margin:16px;padding:26px 28px;border-radius:8px;' +
        'box-shadow:0 8px 30px rgba(0,0,0,.35);border-top:5px solid #3c8dbc';
      var h = document.createElement('h3');
      h.style.cssText = 'margin:0 0 10px 0;color:#2c3e50';
      h.textContent = m.title || 'Session closed';
      var p = document.createElement('p');
      p.style.cssText = 'font-size:15px;line-height:1.5;margin:0 0 16px 0;color:#333';
      p.textContent = m.text || '';
      var b = document.createElement('button');
      b.className = 'btn btn-primary';
      b.textContent = 'Reload the app';
      b.onclick = function () { window.location.reload(); };
      card.appendChild(h); card.appendChild(p); card.appendChild(b);
      box.appendChild(card);
      document.body.appendChild(box);
    });
    reset();
  });
})();")))
}

davis_idle_timeout_server <- function(session, app = "This app", hours = 24, busy = NULL) {
  shiny::observeEvent(session$input$davis_idle_timeout, {
    if (is.function(busy) && isTRUE(tryCatch(busy(), error = function(e) FALSE))) {
      session$sendCustomMessage("davis_idle_reset", list())
      return(invisible())
    }
    h <- if (abs(hours - round(hours)) < 1e-9) format(round(hours)) else format(hours)
    session$sendCustomMessage("davis_idle_close", list(
      title = paste(app, "was closed"),
      text = paste0("The app closed because it was idle for ", h, " hours. Reload the page to start a new ",
                    "session; results that were not downloaded are not kept.")))
    message(sprintf("[%s] session %s closed after %s hours without activity (%s)", app,
                    substr(as.character(session$token), 1, 8), h, format(Sys.time())))
    if (requireNamespace("later", quietly = TRUE)) later::later(function() session$close(), 3) else session$close()
  }, ignoreInit = TRUE)
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# Manual page (the layout of the ScMDAVis manual, shared by the six apps)
# ---------------------------------------------------------------------------
# A manual is a header box, then one pill tab per workflow, each a list of
# collapsible sections. A section shows the page's menu screenshot, a table
# of its controls (what each does, how to choose it, the value used in the
# reference run), the outputs, a gallery of real exported figures from the
# reference run (file names as in the Bulk Downloads ZIP) and the
# approximate time read from the reference run's Run Log.
#   dir: folder under www/ holding the images (e.g. "manual")
davis_man_img <- function(file, caption = NULL, dir = "manual", app_dir = ".") {
  if (is.null(file) || !length(file)) return(NULL)
  path <- file.path(app_dir, "www", dir, file)
  if (!file.exists(path)) {
    return(shiny::tags$p(style = paste("font-size:12.5px; color:#8a6d3b; background:#fcf8e3; border:1px solid #faebcc;",
                                       "border-radius:4px; padding:8px 10px; margin:10px 0 18px 0"),
                         shiny::tags$b("Screenshot pending: "), "save this page's menu screenshot as ",
                         shiny::tags$code(file.path("www", dir, file)), " and it appears here."))
  }
  shiny::tags$figure(style = "margin:10px 0 18px 0",
    shiny::tags$img(src = paste(c(dir, file), collapse = "/"), loading = "lazy", alt = caption %davis_or% file,
                    style = paste("width:100%; max-width:100%; border:1px solid #d6d9de; border-radius:6px;",
                                  "box-shadow:0 1px 4px rgba(0,0,0,.12)")),
    if (!is.null(caption)) shiny::tags$figcaption(style = "color:#666; font-size:12.5px; padding-top:5px", caption))
}

davis_man_results <- function(files, note = NULL, dir = "manual/results", cols = 2, run = "reference",
                              app_dir = ".") {
  files <- files[file.exists(file.path(app_dir, "www", dir, files))]
  if (!length(files)) return(NULL)
  w <- if (cols == 1) "100%" else paste0(round(100 / cols, 1), "%")
  shiny::tags$div(style = "margin:14px 0 4px 0",
    shiny::tags$div(style = "font-weight:600; color:#2c3e50; font-size:13.5px; padding-bottom:6px",
                    shiny::icon("images"), paste0(" Example results from the ", run, " run")),
    if (!is.null(note)) shiny::tags$p(style = "color:#666; font-size:12.5px; margin:0 0 8px 0", note),
    shiny::tags$div(style = "display:flex; flex-wrap:wrap; gap:12px",
      lapply(files, function(f) shiny::tags$figure(
        style = paste0("flex:0 1 calc(", w, " - 14px); min-width:260px; margin:0"),
        shiny::tags$a(href = paste(c(dir, f), collapse = "/"), target = "_blank",
          shiny::tags$img(src = paste(c(dir, f), collapse = "/"), loading = "lazy", alt = basename(f),
                          style = paste("width:100%; border:1px solid #d6d9de; border-radius:6px; background:#fff;",
                                        "box-shadow:0 1px 4px rgba(0,0,0,.10)"))),
        shiny::tags$figcaption(style = "color:#666; font-size:12px; padding-top:4px; font-family:monospace",
                               sub("^[^/]*__", "", basename(f)))))))
}

# rows: list(c(control, what it does / how to choose, value in the reference run))
davis_man_params <- function(rows, value_label = "Reference run") {
  has_value <- any(vapply(rows, function(r) length(r) >= 3 && nzchar(r[[3]]), logical(1)))
  shiny::tags$div(class = "table-responsive",
    shiny::tags$table(class = "table table-condensed table-striped", style = "font-size:13px; margin-bottom:12px",
      shiny::tags$thead(shiny::tags$tr(
        shiny::tags$th(style = "width:24%", "Control"),
        shiny::tags$th("What it does, and how to choose it"),
        if (has_value) shiny::tags$th(style = "width:16%", value_label))),
      shiny::tags$tbody(lapply(rows, function(r) shiny::tags$tr(
        shiny::tags$td(shiny::tags$code(r[[1]])),
        shiny::tags$td(shiny::HTML(r[[2]])),
        if (has_value) shiny::tags$td(shiny::HTML(if (length(r) >= 3) r[[3]] else "")))))))
}

davis_man_outputs <- function(items) {
  shiny::tags$ul(style = "font-size:13px; margin-bottom:12px", lapply(items, function(x) shiny::tags$li(shiny::HTML(x))))
}
davis_man_time <- function(txt) {
  shiny::tags$p(style = "background:#eef6ff; border-left:4px solid #3c8dbc; padding:7px 11px; margin:10px 0; font-size:13px",
                shiny::tags$b("Approximate time: "), shiny::HTML(txt))
}
davis_man_tip <- function(txt) {
  shiny::tags$p(style = "background:#fff8e1; border-left:4px solid #f0ad4e; padding:7px 11px; margin:10px 0; font-size:13px",
                shiny::tags$b("Note: "), shiny::HTML(txt))
}
# "Input" of a manual section: what the step works on and what it needs first
davis_man_input <- function(txt) {
  shiny::tags$p(style = "background:#eef8f1; border-left:4px solid #00a65a; padding:7px 11px; margin:10px 0; font-size:13px",
                shiny::tags$b("Input: "), shiny::HTML(txt))
}
# Output files of a manual section, as named in the Bulk Downloads ZIP:
# rows = list(c(file name, format, contents))
davis_man_files <- function(rows, head = c("Output (file in the Bulk Downloads ZIP)", "Format", "Contents")) {
  shiny::tags$div(class = "table-responsive",
    shiny::tags$table(class = "table table-condensed table-striped", style = "font-size:13px; margin-bottom:12px",
      shiny::tags$thead(shiny::tags$tr(
        shiny::tags$th(style = "width:30%", head[1]), shiny::tags$th(style = "width:12%", head[2]), shiny::tags$th(head[3]))),
      shiny::tags$tbody(lapply(rows, function(r) shiny::tags$tr(
        shiny::tags$td(shiny::tags$code(shiny::HTML(r[[1]]))),
        shiny::tags$td(shiny::HTML(r[[2]])),
        shiny::tags$td(shiny::HTML(r[[3]])))))))
}
davis_man_h <- function(txt) shiny::tags$h5(style = "font-weight:700; margin:16px 0 6px 0; color:#2c3e50", txt)
davis_man_p <- function(...) shiny::tags$p(style = "font-size:13.5px", ...)

davis_man_sec <- function(title, ..., collapsed = TRUE, icon_name = "circle-dot") {
  shinydashboard::box(width = 12, title = shiny::tagList(shiny::icon(icon_name), " ", title), status = "primary",
                      solidHeader = FALSE, collapsible = TRUE, collapsed = collapsed, ...)
}

# rows: list(c(step, time in the reference run, notes))
davis_man_runtime <- function(rows, head = c("Step", "Reference run", "Notes")) {
  hd <- "background:#3c8dbc; color:#fff; padding:6px 10px; text-align:left"
  td <- "padding:5px 10px; border-bottom:1px solid #e3e3e3; vertical-align:top"
  shiny::tags$table(style = "width:100%; border-collapse:collapse; font-size:13px; margin:8px 0",
    shiny::tags$thead(shiny::tags$tr(lapply(head, function(h) shiny::tags$th(style = hd, h)))),
    shiny::tags$tbody(lapply(rows, function(r) shiny::tags$tr(
      shiny::tags$td(style = paste(td, "; font-weight:600"), shiny::HTML(r[[1]])),
      shiny::tags$td(style = td, shiny::HTML(r[[2]])),
      shiny::tags$td(style = td, shiny::HTML(if (length(r) >= 3) r[[3]] else ""))))))
}

davis_man_pending <- function(what) {
  shiny::tags$div(style = "padding:26px 20px",
    shiny::tags$h4(style = "color:#2c3e50", paste(what, "- manual in preparation")),
    shiny::tags$p(style = "font-size:14px; color:#555; max-width:760px",
                  "This part of the manual is not written yet. The menu-by-menu guide, the screenshots and the",
                  "runtime estimates will be added once the reference results for it are available."))
}

# The page: a header box and one pill tab per workflow.
#   tabs: named list of tag lists (names are the pill labels)
davis_man_page <- function(app, intro, tabs, id = "davis_manual_tabs", selected = names(tabs)[1]) {
  shiny::tagList(
    shiny::fluidRow(shinydashboard::box(width = 12, status = "primary", solidHeader = TRUE,
      title = paste(app, "- user manual"),
      shiny::tags$p(style = "font-size:14px; margin-bottom:6px",
                    "A page-by-page guide to the app: what each menu does, what every control means, which figures and",
                    "tables it produces, and roughly how long it takes."),
      if (!is.null(intro)) shiny::tags$p(style = "font-size:14px; color:#555", intro))),
    shiny::fluidRow(shiny::column(12,
      if (length(tabs) == 1L) shiny::tags$div(style = "padding-top:4px", tabs[[1]]) else
        do.call(shiny::tabsetPanel, c(list(id = id, type = "pills", selected = selected),
          lapply(names(tabs), function(nm) shiny::tabPanel(nm, shiny::tags$div(style = "padding-top:14px", tabs[[nm]]))))))))
}

# davis_release_locals(env, keep)
#   Removes the Seurat objects (and lists of them) bound in an analysis
#   function's frame, except the names in `keep`, and the arguments named in
#   `args` (the input objects; arguments are only looked at when named, so
#   that an argument the function never used is not evaluated here). Call it
#   just before the function returns its result: figures made in the function
#   keep the frame alive, and with it every intermediate copy of the data (the
#   unfiltered object, per-sample objects); the result itself is not affected.
davis_release_locals <- function(env = parent.frame(), keep = character(), args = character()) {
  args <- intersect(setdiff(args, keep), ls(env, all.names = TRUE))
  if (length(args)) rm(list = args, envir = env)
  is_big <- function(v) inherits(v, "Seurat") ||
    (is.list(v) && !is.object(v) && length(v) && any(vapply(seq_along(v), function(i) inherits(v[[i]], "Seurat"), logical(1))))
  n <- 0L
  for (nm in setdiff(ls(env, all.names = TRUE), keep)) {
    if (bindingIsActive(nm, env) || bindingIsLocked(nm, env)) next
    if (isTRUE(tryCatch(rlang::env_binding_are_lazy(env, nm), error = function(e) TRUE))) next
    if (isTRUE(tryCatch(identical(get(nm, envir = env, inherits = FALSE), quote(expr = )), error = function(e) TRUE))) next
    if (is_big(get(nm, envir = env, inherits = FALSE))) { rm(list = nm, envir = env); n <- n + 1L }
  }
  invisible(n + length(args))
}

# davis_render_plot(): renderPlot() that keeps no copy of the figure
#   shiny::renderPlot() keeps every figure it has drawn - the recorded plot and
#   the built ggplot (data, grobs, the tissue image as a raster) - to redraw it
#   when the window is resized. A spatial plot of Visium HD or imaging data is
#   tens of MB, so with every page visited the memory of the app kept growing.
#   This version draws the figure into a PNG file at the size of the output and
#   sends the file (shiny::renderImage()); a resize draws the figure again from
#   the step's result. Same arguments as renderPlot(); click and brush are not
#   supported (no app uses them).
#   Turn it off with options(davis.light_plots = FALSE).
davis_render_plot <- function(expr, width = "auto", height = "auto", res = 72, ..., alt = NA,
                              env = parent.frame(), quoted = FALSE, execOnResize = FALSE, outputArgs = list()) {
  if (!quoted) expr <- substitute(expr)
  if (identical(getOption("davis.light_plots", TRUE), FALSE)) {
    return(shiny::renderPlot(expr, width = width, height = height, res = res, ..., alt = alt, env = env,
                             quoted = TRUE, execOnResize = execOnResize, outputArgs = outputArgs))
  }
  func <- shiny::exprToFunction(expr, env, quoted = TRUE)
  png_args <- list(...)
  dim_value <- function(x) if (is.function(x)) x() else x
  shiny::renderImage({
    session <- shiny::getDefaultReactiveDomain()
    info <- tryCatch(session$getCurrentOutputInfo(), error = function(e) NULL)
    client <- function(what) {
      f <- info[[what]]
      v <- if (is.function(f)) f() else NULL
      if (is.null(v) && !is.null(info$name)) v <- session$clientData[[paste0("output_", info$name, "_", what)]]
      v
    }
    w <- dim_value(width)
    h <- dim_value(height)
    if (identical(w, "auto")) w <- client("width")
    if (identical(h, "auto")) h <- client("height")
    w <- suppressWarnings(as.numeric(w))
    h <- suppressWarnings(as.numeric(h))
    shiny::req(length(w) == 1, length(h) == 1, is.finite(w), is.finite(h), w > 0, h > 0)
    pr <- suppressWarnings(as.numeric(session$clientData$pixelratio))
    if (!length(pr) || !is.finite(pr) || pr <= 0) pr <- 1
    file <- tempfile(fileext = ".png")
    a <- dim_value(alt)
    do.call(shiny::plotPNG, c(list(function() {
      v <- withVisible(func())
      if (isTRUE(v$visible) && !is.null(v$value)) print(v$value)
      invisible(NULL)
    }, filename = file, width = w * pr, height = h * pr, res = res * pr), png_args))
    list(src = file, width = w, height = h, contentType = "image/png",
         alt = if (length(a) == 1 && !is.na(a)) a else "Plot object")
  }, deleteFile = TRUE, outputArgs = outputArgs)
}

# ---------------------------------------------------------------------------
# Step-by-step sidebar (XeniumFlow, MerscopeFlow, CosmxFlow, GeomxFlow, TetonFlow;
# VisiumFlow has its own version in global.R/server.R)
#   A page whose step before it has not finished is greyed out with a lock
#   and cannot be opened; it unlocks as soon as that step has finished (or a
#   saved object that already holds the step is loaded), and locks again when
#   new data are loaded.
#   UI:     davis_lock_menu(sidebarMenu(...), tabs) and davis_lock_ui() in the page
#   server: davis_lock_server(session, ready, input_id) with
#           ready = list(tab = function() TRUE/FALSE, ...) (reactive reads)
# ---------------------------------------------------------------------------
DAVIS_LOCKED_TITLE <- "Complete the previous step to unlock this page"

davis_lock_menu <- function(menu, tabs, title = DAVIS_LOCKED_TITLE) {
  walk <- function(x) {
    if (!inherits(x, "shiny.tag")) {
      if (is.list(x) && !inherits(x, "shiny.tag")) return(lapply(x, walk))
      return(x)
    }
    if (identical(x$name, "li") && length(x$children)) {
      a <- x$children[[1]]
      tab <- if (inherits(a, "shiny.tag") && identical(a$name, "a")) a$attribs[["data-value"]] else NULL
      if (!is.null(tab) && tab %in% tabs) {
        a <- htmltools::tagAppendChild(a, shiny::tags$span(class = "davis-lock-icon", shiny::icon("lock")))
        a <- htmltools::tagAppendAttributes(a, `aria-disabled` = "true", tabindex = "-1")
        x$children[[1]] <- a
        x <- htmltools::tagAppendAttributes(x, class = "davis-menu-locked", title = title)
        return(x)
      }
    }
    x$children <- lapply(x$children, walk)
    x
  }
  walk(menu)
}

davis_lock_ui <- function(title = DAVIS_LOCKED_TITLE) {
  shiny::tagList(
    shiny::tags$style(shiny::HTML(paste(
      ".sidebar-menu li .davis-lock-icon { display: none; }",
      ".sidebar-menu li.davis-menu-locked { cursor: not-allowed; }",
      ".sidebar-menu li.davis-menu-locked > a { pointer-events: none; opacity: .45; }",
      ".sidebar-menu li.davis-menu-locked .davis-lock-icon { display: inline-block; float: right; margin: 2px 4px 0 6px; font-size: 11px; }",
      sep = "\n"))),
    shiny::tags$script(shiny::HTML(paste0("
(function() {
  var title = ", jsonlite::toJSON(title, auto_unbox = TRUE), ";
  function setLocked(tab, locked) {
    var li = $('.sidebar-menu a[data-value=' + JSON.stringify(tab) + ']').closest('li');
    if (!li.length) return;
    li.toggleClass('davis-menu-locked', locked);
    var a = li.children('a');
    if (locked) { li.attr('title', title); a.attr('aria-disabled', 'true').attr('tabindex', '-1'); }
    else { li.removeAttr('title'); a.removeAttr('aria-disabled').removeAttr('tabindex'); }
  }
  function register() {
    Shiny.addCustomMessageHandler('davis_menu_lock', function(m) {
      var tabs = [].concat(m.tabs || []), locked = [].concat(m.locked || []);
      for (var i = 0; i < tabs.length; i++) setLocked(tabs[i], !!locked[i]);
    });
  }
  if (window.Shiny && Shiny.addCustomMessageHandler) register(); else $(document).on('shiny:connected', register);
})();"))))
}

# ready: named list, tab -> function returning TRUE when the page can be used
davis_lock_server <- function(session, ready, input_id = "tabs", home = "data",
                              labels = NULL, input = session$input) {
  state <- new.env(parent = emptyenv())
  state$locked <- stats::setNames(rep(TRUE, length(ready)), names(ready))
  state$last_ok_tab <- home
  shiny::observe({
    ok <- vapply(names(ready), function(tab) isTRUE(tryCatch(ready[[tab]](), error = function(e) FALSE)), logical(1))
    locked <- !ok
    changed <- names(locked)[locked != state$locked[names(locked)]]
    state$locked <- locked
    if (length(changed) || isTRUE(state$first %davis_or% TRUE)) {
      send <- if (isTRUE(state$first %davis_or% TRUE)) names(locked) else changed
      state$first <- FALSE
      session$sendCustomMessage("davis_menu_lock", list(tabs = as.list(send), locked = as.list(unname(locked[send]))))
    }
    # the page that is open now locked (new data loaded): back to Data Upload
    cur <- shiny::isolate(input[[input_id]])
    if (!is.null(cur) && cur %in% names(locked) && isTRUE(locked[[cur]])) {
      shinydashboard::updateTabItems(session, input_id, selected = home)
    }
  })
  # a locked page opened anyway (a NEXT button or a link): stay where we were
  shiny::observeEvent(input[[input_id]], {
    tab <- input[[input_id]]
    if (tab %in% names(state$locked) && isTRUE(state$locked[[tab]])) {
      lab <- if (!is.null(labels) && !is.na(labels[tab])) labels[[tab]] else tab
      shiny::showNotification(paste0("'", lab, "' unlocks when the step before it has finished."), type = "warning", duration = 6)
      shinydashboard::updateTabItems(session, input_id, selected = state$last_ok_tab)
    } else {
      state$last_ok_tab <- tab
    }
  })
  invisible(state)
}
