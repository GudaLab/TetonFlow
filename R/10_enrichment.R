# =====================================================================
# TetonFlow :: R/10_enrichment.R  --  GO, KEGG and GSEA
#
# Gene-set analysis of a differential-analysis contrast or of one
# cluster's markers, after the design used in XeniumFlow and the Vizgen
# MERSCOPE app (R/enrichment.R there): clusterProfiler for the tests,
# org.*.eg.db for GO, MSigDB collections (msigdbr) for KEGG, Hallmark and
# Reactome, kept in a local cache so they are fetched once.
#
# What is different here is the panel. A cytoprofiling run measures a
# few hundred targeted genes, not a transcriptome, so:
#
#   * the background (universe) is the genes this run measured, never the
#     genome. Against the genome, any term holding panel genes looks
#     enriched merely because the panel was designed around it;
#   * the background is further restricted, as clusterProfiler does, to
#     measured genes with at least one annotation in the collection; the
#     page states both numbers;
#   * the minimum set size is low by default (3 for over-representation,
#     5 for GSEA), counted within the measured genes, and every term
#     reports the genes behind it, so a two-gene "pathway" is visible as
#     what it is;
#   * antibody targets can be added as genes (AKT1 -> AKT1, p38 ->
#     MAPK14, JNK1_JNK2_JNK3 -> MAPK8, MAPK9, MAPK10), through a mapping
#     table the page shows, so every assignment can be checked.
#
# Tests (tests/test_enrich.R) recompute the over-representation p-values
# by the hypergeometric distribution and the GSEA enrichment scores from
# the ranking, independently of clusterProfiler.
# =====================================================================

CD_EN_SPECIES <- c("Human" = "human", "Mouse" = "mouse")
CD_EN_GO_ONT  <- c("ALL (BP, MF and CC)" = "ALL", "Biological process" = "BP", "Molecular function" = "MF",
                   "Cellular component" = "CC")
CD_EN_COLLECTIONS <- c(
  "KEGG pathways (MSigDB KEGG legacy)" = "KEGG_LEGACY",
  "KEGG Medicus pathways (MSigDB)"     = "KEGG_MEDICUS",
  "Hallmark gene sets (MSigDB)"        = "HALLMARK",
  "Reactome pathways (MSigDB)"         = "REACTOME")
CD_EN_GSEA_SETS <- c(
  "GO, all three ontologies" = "GO:ALL",
  "GO biological process" = "GO:BP", "GO molecular function" = "GO:MF",
  "GO cellular component" = "GO:CC", CD_EN_COLLECTIONS)
.CD_EN_MSIG <- list(
  KEGG_LEGACY  = list(collection = "C2", subcollection = "CP:KEGG_LEGACY"),
  KEGG_MEDICUS = list(collection = "C2", subcollection = "CP:KEGG_MEDICUS"),
  HALLMARK     = list(collection = "H",  subcollection = NULL),
  REACTOME     = list(collection = "C2", subcollection = "CP:REACTOME"))
CD_EN_MIN_ORA  <- 3L
CD_EN_MIN_GSEA <- 5L
CD_EN_MAX_SET  <- 500L

# Antibody target names that are not gene symbols, by convention of the
# vendors' panels. Anything not here is looked up as a symbol, then as an
# alias in org.*.eg.db, and kept only when that gives exactly one gene.
CD_EN_ALIASES <- c(
  p38 = "MAPK14", erk1 = "MAPK3", erk2 = "MAPK1", jnk1 = "MAPK8", jnk2 = "MAPK9",
  jnk3 = "MAPK10", mek1 = "MAP2K1", mek2 = "MAP2K2", cjun = "JUN", jund = "JUND",
  cfos = "FOS", cmyc = "MYC", p53 = "TP53", p27 = "CDKN1B", p21 = "CDKN1A",
  tak1 = "MAP3K7", chk1 = "CHEK1", chk2 = "CHEK2", rb = "RB1", pka = "PRKACA",
  creb = "CREB1", hsp27 = "HSPB1", hsp60 = "HSPD1", hsp70 = "HSPA1A",
  bcl2 = "BCL2", nfat2 = "NFATC1", raf1 = "RAF1", smad2 = "SMAD2",
  smad3 = "SMAD3", p65 = "RELA", s6 = "RPS6", plk1 = "PLK1", stat3 = "STAT3",
  ikba = "NFKBIA", gsk3b = "GSK3B", pdpk1 = "PDPK1")

# Colour-legend labels for the enrichment figures: two significant digits.
.cd_en_lab <- function(x) signif(x, 2)

.cd_en_orgdb <- function(species) {
  pkg <- if (identical(species, "mouse")) "org.Mm.eg.db" else "org.Hs.eg.db"
  if (!requireNamespace(pkg, quietly = TRUE))
    cd_stop("GO needs the Bioconductor package ", pkg, ", which is not installed")
  getExportedValue(pkg, pkg)
}
cd_en_available <- function()
  all(vapply(c("clusterProfiler", "AnnotationDbi"), requireNamespace, logical(1), quietly = TRUE))

# ---------------------------------------------------------------------
# Measured targets -> genes
# ---------------------------------------------------------------------
#' One row per (measured target, gene): Column, Assay, Target, Gene, How.
#' RNA targets are their own gene. A protein or phospho reagent is split
#' into the proteins it reports (JNK1_JNK2_JNK3, phosT202-ERK1_phosY204-
#' ERK2), its phospho-site removed, and each mapped to a symbol.
cd_en_target_genes <- function(cd, assays = "rna", species = "human") {
  cls <- cd$cls
  k <- !is.na(cls$class) & cls$class %in% assays & cls$compartment == "cell"
  x <- cls[k, c("col", "class", "feature"), drop = FALSE]
  empty <- data.frame(Column = character(0), Assay = character(0), Target = character(0),
                      Gene = character(0), How = character(0), stringsAsFactors = FALSE)
  if (!nrow(x)) return(empty)
  db <- .cd_en_orgdb(species)
  syms <- AnnotationDbi::keys(db, "SYMBOL")
  up <- stats::setNames(syms, toupper(syms))
  one <- function(p) {
    if (p %in% syms) return(c(p, "symbol"))
    if (toupper(p) %in% names(up) && !identical(species, "mouse")) return(c(unname(up[toupper(p)]), "symbol (case)"))
    a <- CD_EN_ALIASES[tolower(p)]
    if (!is.na(a)) {
      g <- if (identical(species, "mouse")) paste0(substr(a, 1, 1), tolower(substring(a, 2))) else unname(a)
      if (g %in% syms) return(c(g, "panel alias table"))
    }
    m <- tryCatch(suppressMessages(AnnotationDbi::mapIds(db, p, "SYMBOL", keytype = "ALIAS",
                                                          multiVals = "list"))[[1]],
                  error = function(e) NULL)
    m <- unique(stats::na.omit(m))
    if (length(m) == 1L) return(c(m, "alias (org.db)"))
    c(NA_character_, if (length(m) > 1L) sprintf("ambiguous alias (%d genes)", length(m)) else "no gene found")
  }
  rows <- lapply(seq_len(nrow(x)), function(i) {
    f <- x$feature[i]; a <- x$class[i]
    if (identical(a, "rna")) return(data.frame(Column = x$col[i], Assay = a, Target = f,
                                               Gene = f, How = "transcript", stringsAsFactors = FALSE))
    parts <- strsplit(f, PHOSPHO_SPLIT, fixed = TRUE)[[1]]
    parts <- sub(PHOSPHO_RX, "\\3", parts, perl = TRUE)
    parts <- unique(parts[nzchar(parts)])
    m <- t(vapply(parts, one, character(2)))
    data.frame(Column = x$col[i], Assay = a, Target = f, Gene = m[, 1], How = m[, 2],
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# ---------------------------------------------------------------------
# The input: one statistic per gene
# ---------------------------------------------------------------------
#' What the page can test: the differential-analysis contrast the DE page
#' ran, and each cluster of the marker run.
cd_en_sources <- function(cd) {
  out <- character(0)
  de <- cd[["de"]]
  if (!is.null(de$table) && nrow(de$table))
    out <- c(out, stats::setNames("de", sprintf("Differential analysis: %s vs %s",
                                                 de$meta$alt %||% "?", de$meta$ref %||% "?")))
  # Cluster markers first: they are the default on the GO Enrichment, GSEA
  # and Pathway Analysis pages (as in the other SpatioProfiler apps)
  if (!is.null(cd$markers) && nrow(cd$markers))
    out <- c(stats::setNames("markers", "Cluster markers (one cluster against the rest)"), out)
  out
}

#' Per-gene statistics from a source: Gene, Assay, Target, log2FC (DE) or
#' Delta (markers), Stat (signed), P, FDR. A gene measured more than once
#' (RNA and protein, or two reagents) keeps the row with the largest
#' |Stat|, so it counts once.
cd_en_gene_stats <- function(cd, source = "de", group = NULL, assays = "rna",
                             species = "human", map = NULL) {
  map <- map %||% cd_en_target_genes(cd, assays, species)
  map <- map[!is.na(map$Gene) & map$Assay %in% assays, , drop = FALSE]
  if (identical(source, "de")) {
    t <- as.data.frame(cd[["de"]]$table)
    t <- t[t$Feature %in% map$Column, , drop = FALSE]
    d <- data.frame(Column = t$Feature, log2FC = t$log2FC, Stat = t$Stat, P = t$P, FDR = t$FDR,
                    stringsAsFactors = FALSE)
    # A limma or DESeq2 statistic is signed; where an engine gave none,
    # the signed -log10 p stands in.
    miss <- !is.finite(d$Stat)
    d$Stat[miss] <- sign(d$log2FC[miss]) * -log10(pmax(d$P[miss], 1e-300))
  } else {
    m <- as.data.frame(cd$markers)
    # one or several clusters: every marker of the chosen clusters, a gene in
    # more than one keeping its strongest statistic
    g <- as.character(group %||% m$Group[1])
    # The marker table names features "assay:column" (cd_marker_test); the
    # gene map is keyed by the column. Matching the full name found no gene,
    # so enrichment of a cluster's markers always stopped at "fewer than two
    # of the selected genes are in the background".
    m$Feature <- ifelse(m$Feature %in% map$Column, m$Feature, sub("^[^:]+:", "", m$Feature))
    m <- m[as.character(m$Group) %in% g & m$Feature %in% map$Column, , drop = FALSE]
    # AUC 0.5 is no difference; the signed statistic is the AUC's
    # distance from it, so a marker below the rest ranks at the bottom.
    d <- data.frame(Column = m$Feature, log2FC = m$Delta, Stat = (m$AUC - 0.5) * 2,
                    P = m$p, FDR = m$padj, stringsAsFactors = FALSE)
  }
  d <- merge(map[, c("Column", "Assay", "Target", "Gene")], d, by = "Column")
  d <- d[is.finite(d$Stat), , drop = FALSE]
  d <- d[order(-abs(d$Stat)), , drop = FALSE]
  d <- d[!duplicated(d$Gene), , drop = FALSE]
  rownames(d) <- NULL
  d
}

# ---------------------------------------------------------------------
# Gene sets
# ---------------------------------------------------------------------
.cd_en_cache_dir <- function() {
  d <- cd_file("cache", "genesets")
  if (!dir.exists(d)) suppressWarnings(dir.create(d, recursive = TRUE, showWarnings = FALSE))
  if (dir.exists(d) && file.access(d, 2L) == 0L) return(d)
  d <- file.path(tools::R_user_dir("TC-DAVis", "cache"), "genesets")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

#' TERM2GENE for an MSigDB collection: data.frame(term, gene), plus the
#' collection's version. Read from the local cache; fetched once through
#' msigdbr when it is not there.
cd_en_sets <- function(collection = "KEGG_LEGACY", species = "human") {
  spec <- .CD_EN_MSIG[[collection]]
  if (is.null(spec)) cd_stop("unknown gene-set collection '", collection, "'")
  f <- file.path(.cd_en_cache_dir(), sprintf("%s_%s.rds", species, collection))
  if (file.exists(f)) return(readRDS(f))
  if (!requireNamespace("msigdbr", quietly = TRUE))
    cd_stop("the ", collection, " gene sets come from the msigdbr package, which is not installed")
  sp <- if (identical(species, "mouse")) "Mus musculus" else "Homo sapiens"
  # msigdbr >= 10 takes collection / subcollection; older releases take
  # category / subcategory and call the KEGG legacy sets "CP:KEGG".
  new_api <- "collection" %in% names(formals(msigdbr::msigdbr))
  m <- tryCatch(suppressMessages(
    if (new_api) {
      if (is.null(spec$subcollection)) msigdbr::msigdbr(species = sp, collection = spec$collection)
      else msigdbr::msigdbr(species = sp, collection = spec$collection, subcollection = spec$subcollection)
    } else {
      sub <- if (identical(spec$subcollection, "CP:KEGG_LEGACY")) "CP:KEGG" else spec$subcollection
      if (is.null(sub)) msigdbr::msigdbr(species = sp, category = spec$collection)
      else msigdbr::msigdbr(species = sp, category = spec$collection, subcategory = sub)
    }),
    error = function(e) cd_stop("the ", collection, " gene sets could not be fetched (",
                                conditionMessage(e), "); they are downloaded once, so connect ",
                                "this computer to the internet for the first use"))
  out <- list(t2g = unique(data.frame(term = m$gs_name, gene = m$gene_symbol, stringsAsFactors = FALSE)),
              version = as.character(m$db_version[1] %||% NA), collection = collection, species = species,
              fetched = format(Sys.time(), "%Y-%m-%d"))
  tmp <- paste0(f, ".tmp"); saveRDS(out, tmp); file.rename(tmp, f)
  out
}

.cd_en_pretty_term <- function(x) {
  x <- sub("^(KEGG_MEDICUS|KEGG|HALLMARK|REACTOME)_", "", x)
  x <- gsub("_", " ", x)
  paste0(substr(x, 1, 1), tolower(substring(x, 2)))
}

# ---------------------------------------------------------------------
# The tests
# ---------------------------------------------------------------------
#' Over-representation of `genes` among `universe`, in GO (sets = "GO:BP"
#' etc.) or an MSigDB collection. Every term is returned (cut-offs are
#' the page's to apply), as a data.frame with the clusterProfiler result
#' attached as attr "result".
cd_en_ora <- function(genes, universe, sets = "GO:BP", species = "human",
                      min_size = CD_EN_MIN_ORA, max_size = CD_EN_MAX_SET) {
  genes <- intersect(unique(genes), universe)
  if (length(genes) < 2L) cd_stop("fewer than two of the selected genes are in the background")
  r <- if (grepl("^GO:", sets))
    suppressMessages(clusterProfiler::enrichGO(
      gene = genes, universe = universe, OrgDb = .cd_en_orgdb(species), keyType = "SYMBOL",
      ont = sub("^GO:", "", sets), pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
      minGSSize = min_size, maxGSSize = max_size))
  else {
    gs <- cd_en_sets(sets, species)
    suppressMessages(clusterProfiler::enricher(
      gene = genes, universe = universe, TERM2GENE = gs$t2g, pAdjustMethod = "BH",
      pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = min_size, maxGSSize = max_size))
  }
  d <- if (is.null(r)) data.frame() else as.data.frame(r)
  if (nrow(d)) {
    d$Term <- if (grepl("^GO:", sets)) d$Description else .cd_en_pretty_term(d$ID)
    nk <- as.integer(sub("/.*$", "", d$GeneRatio)); nn <- as.integer(sub("^.*/", "", d$GeneRatio))
    bm <- as.integer(sub("/.*$", "", d$BgRatio)); bn <- as.integer(sub("^.*/", "", d$BgRatio))
    d$FoldEnrichment <- (nk / nn) / (bm / bn)
    d <- d[order(d$pvalue, -d$Count), , drop = FALSE]
  }
  attr(d, "result") <- r
  attr(d, "query") <- genes
  attr(d, "annotated") <- if (nrow(d)) as.integer(sub("^.*/", "", d$BgRatio[1])) else NA_integer_
  d
}

#' Gene-set enrichment of a ranking (named numeric, any order) in GO or
#' an MSigDB collection. fgsea's multilevel test, a fixed seed, and every
#' set returned.
cd_en_gsea <- function(ranks, sets = "GO:BP", species = "human",
                       min_size = CD_EN_MIN_GSEA, max_size = CD_EN_MAX_SET, seed = 1L) {
  ranks <- ranks[is.finite(ranks) & !is.na(names(ranks))]
  ranks <- ranks[!duplicated(names(ranks))]
  # A tiny tie-break, so equal statistics do not leave the order to the
  # sort's whim; far below any real difference.
  ranks <- ranks + seq_along(ranks) * 1e-12 * stats::sd(ranks)
  ranks <- sort(ranks, decreasing = TRUE)
  if (length(ranks) < 10L) cd_stop("fewer than ten genes to rank")
  set.seed(seed)
  r <- if (grepl("^GO:", sets))
    suppressMessages(suppressWarnings(clusterProfiler::gseGO(
      geneList = ranks, OrgDb = .cd_en_orgdb(species), keyType = "SYMBOL",
      ont = sub("^GO:", "", sets), minGSSize = min_size, maxGSSize = max_size,
      pvalueCutoff = 1, eps = 0, seed = TRUE, verbose = FALSE, by = "fgsea")))
  else {
    gs <- cd_en_sets(sets, species)
    suppressMessages(suppressWarnings(clusterProfiler::GSEA(
      geneList = ranks, TERM2GENE = gs$t2g, minGSSize = min_size, maxGSSize = max_size,
      pvalueCutoff = 1, eps = 0, seed = TRUE, verbose = FALSE, by = "fgsea")))
  }
  d <- if (is.null(r)) data.frame() else as.data.frame(r)
  if (nrow(d)) {
    d$Term <- if (grepl("^GO:", sets)) d$Description else .cd_en_pretty_term(d$ID)
    d <- d[order(d$pvalue, -abs(d$NES)), , drop = FALSE]
  }
  attr(d, "result") <- r
  attr(d, "ranks") <- ranks
  d
}

#' The running enrichment score of one set over a ranking (weight 1, as
#' fgsea and clusterProfiler use): a data.frame of position, score and
#' whether the gene is in the set. Used for the figure and, in the tests,
#' to check clusterProfiler's score independently.
cd_en_running_score <- function(ranks, set) {
  ranks <- sort(ranks, decreasing = TRUE)
  hit <- names(ranks) %in% set
  nh <- sum(hit); n <- length(ranks)
  if (!nh || nh == n) return(data.frame(Position = seq_len(n), Score = 0, Hit = hit))
  w <- abs(ranks) * hit
  step <- ifelse(hit, w / sum(w), -1 / (n - nh))
  data.frame(Position = seq_len(n), Gene = names(ranks), Score = cumsum(step), Hit = hit,
             stringsAsFactors = FALSE)
}
cd_en_es <- function(ranks, set) {
  s <- cd_en_running_score(ranks, set)$Score
  s[which.max(abs(s))]
}

# ---------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------
.cd_en_top <- function(d, n = 15L, fdr = 0.05) {
  if (!nrow(d)) return(d)
  s <- d[is.finite(d$p.adjust) & d$p.adjust <= fdr, , drop = FALSE]
  if (!nrow(s)) s <- utils::head(d, min(n, 10L))   # nothing passes: the best terms, marked as such
  utils::head(s, n)
}
.cd_en_wrap <- function(x, w = 42L) vapply(x, function(s) paste(strwrap(s, w), collapse = "\n"), "")

cd_en_dotplot <- function(d, title, subtitle = NULL, n = 15L, fdr = 0.05, gsea = FALSE) {
  if (!nrow(d)) return(cd_placeholder("No term could be tested: see the note above the figures.", title))
  s <- .cd_en_top(d, n, fdr)
  pass <- any(s$p.adjust <= fdr)
  s$Lab <- factor(.cd_en_wrap(s$Term), levels = rev(unique(.cd_en_wrap(s$Term))))
  s$lq <- -log10(pmax(s$p.adjust, 1e-300))
  p <- if (gsea)
    ggplot2::ggplot(s, ggplot2::aes(NES, Lab, size = setSize, colour = lq)) +
      ggplot2::geom_vline(xintercept = 0, colour = "grey70") +
      ggplot2::labs(x = "Normalized enrichment score (NES)", size = "Genes in set")
  else
    ggplot2::ggplot(s, ggplot2::aes(FoldEnrichment, Lab, size = Count, colour = lq)) +
      ggplot2::labs(x = "Fold enrichment over the measured genes", size = "Genes")
  p + ggplot2::geom_point() +
    # Two significant digits: with one FDR shared by every term the legend
    # has a single break, which otherwise printed as 0.05938673.
    ggplot2::scale_colour_gradient(low = "#9ecae1", high = "#08306b", name = "-log10 FDR",
                                   labels = .cd_en_lab) +
    ggplot2::scale_size_area(max_size = 7) +
    ggplot2::labs(y = NULL, title = title,
                  subtitle = subtitle,
                  caption = if (!pass) sprintf(paste(
                    "No term reaches FDR <= %.2f; the %d with the smallest p-values are shown,",
                    "so read them as leads, not findings."), fdr, nrow(s)) else NULL) +
    cd_theme() + ggplot2::theme(plot.title.position = "plot", plot.caption.position = "plot")
}

cd_en_barplot <- function(d, title, n = 15L, fdr = 0.05, gsea = FALSE) {
  if (!nrow(d)) return(cd_placeholder("No term could be tested.", title))
  s <- .cd_en_top(d, n, fdr)
  s$Lab <- factor(.cd_en_wrap(s$Term), levels = rev(unique(.cd_en_wrap(s$Term))))
  s$lq <- -log10(pmax(s$p.adjust, 1e-300))
  if (gsea) {
    s$Dir <- ifelse(s$NES > 0, "higher in the first group", "lower in the first group")
    p <- ggplot2::ggplot(s, ggplot2::aes(NES, Lab, fill = Dir)) + ggplot2::geom_col(width = 0.7) +
      ggplot2::scale_fill_manual(values = c("higher in the first group" = "#c0392b",
                                            "lower in the first group" = "#2c7fb8"), name = NULL) +
      ggplot2::geom_vline(xintercept = 0, colour = "grey40") +
      ggplot2::labs(x = "NES", y = NULL)
  } else {
    p <- ggplot2::ggplot(s, ggplot2::aes(lq, Lab)) + ggplot2::geom_col(fill = "#3c8dbc", width = 0.7) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%d gene%s", Count, ifelse(Count == 1, "", "s"))),
                         hjust = -0.1, size = 3, colour = "grey25") +
      ggplot2::geom_vline(xintercept = -log10(fdr), linetype = 2, colour = "grey45") +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.2))) +
      ggplot2::labs(x = sprintf("-log10 FDR (dashed: FDR %.2f)", fdr), y = NULL)
  }
  p + ggplot2::labs(title = title) + cd_theme() +
    ggplot2::theme(plot.title.position = "plot", legend.position = "bottom")
}

#' Genes x terms, filled with each gene's statistic: which genes carry
#' which term, and in which direction.
cd_en_heatmap <- function(d, stats, title, n = 12L, fdr = 0.05, value = "log2FC") {
  if (!nrow(d)) return(cd_placeholder("No term could be tested.", title))
  s <- .cd_en_top(d, n, fdr)
  col <- if ("core_enrichment" %in% names(s)) "core_enrichment" else "geneID"
  long <- do.call(rbind, lapply(seq_len(nrow(s)), function(i)
    data.frame(Term = s$Term[i], Gene = strsplit(s[[col]][i], "/", fixed = TRUE)[[1]],
               stringsAsFactors = FALSE)))
  long$V <- stats[[value]][match(long$Gene, stats$Gene)]
  gl <- names(sort(tapply(long$V, long$Gene, mean), decreasing = TRUE))
  long$Gene <- factor(long$Gene, levels = gl)
  long$Term <- factor(.cd_en_wrap(long$Term, 38L), levels = rev(unique(.cd_en_wrap(s$Term, 38L))))
  lim <- max(abs(long$V), na.rm = TRUE); if (!is.finite(lim) || lim == 0) lim <- 1
  ggplot2::ggplot(long, ggplot2::aes(Gene, Term, fill = V)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::scale_fill_gradient2(low = "#2c7fb8", mid = "grey95", high = "#c0392b",
                                  limits = c(-lim, lim), name = value, labels = .cd_en_lab) +
    ggplot2::labs(x = NULL, y = NULL, title = title,
                  subtitle = sprintf("%d genes behind the %d terms shown", nlevels(long$Gene), nrow(s))) +
    cd_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = 8),
                   plot.title.position = "plot")
}

#' Running score for the top sets of a GSEA (up to four, faceted), with
#' each set's genes as ticks.
cd_en_running_plot <- function(d, ranks, title, n = 4L, fdr = 0.05) {
  if (!nrow(d)) return(cd_placeholder("No gene set could be tested.", title))
  s <- utils::head(.cd_en_top(d, n, fdr), n)
  gsets <- tryCatch(attr(d, "result")@geneSets, error = function(e) NULL)
  parts <- lapply(seq_len(nrow(s)), function(i) {
    genes <- strsplit(s$core_enrichment[i], "/", fixed = TRUE)[[1]]
    members <- intersect(gsets[[s$ID[i]]] %||% genes, names(ranks))
    if (!length(members)) members <- genes
    r <- cd_en_running_score(ranks, members)
    r$Set <- sprintf("%s\nNES %.2f, FDR %.2g", .cd_en_wrap(s$Term[i], 46L), s$NES[i], s$p.adjust[i])
    r
  })
  r <- do.call(rbind, parts)
  r$Set <- factor(r$Set, levels = unique(r$Set))
  ggplot2::ggplot(r, ggplot2::aes(Position, Score)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    ggplot2::geom_line(colour = "#2c7fb8", linewidth = 0.8) +
    ggplot2::geom_rug(data = r[r$Hit, ], sides = "b", colour = "grey20", length = grid::unit(0.06, "npc")) +
    ggplot2::facet_wrap(~ Set, ncol = 2, scales = "free_y") +
    ggplot2::labs(x = sprintf("Rank among the %d measured genes (left: highest statistic)", length(ranks)),
                  y = "Running enrichment score", title = title) +
    cd_theme() + ggplot2::theme(plot.title.position = "plot", strip.text = ggplot2::element_text(size = 8.5))
}

#' The statistic of each top set's core genes against all ranked genes.
cd_en_ridge <- function(d, ranks, title, n = 12L, fdr = 0.05) {
  if (!nrow(d)) return(cd_placeholder("No gene set could be tested.", title))
  s <- .cd_en_top(d, n, fdr)
  long <- do.call(rbind, lapply(seq_len(nrow(s)), function(i) {
    g <- strsplit(s$core_enrichment[i], "/", fixed = TRUE)[[1]]
    data.frame(Term = s$Term[i], Stat = unname(ranks[g]), stringsAsFactors = FALSE)
  }))
  long$Term <- factor(.cd_en_wrap(long$Term, 40L), levels = rev(unique(.cd_en_wrap(s$Term, 40L))))
  ggplot2::ggplot(long, ggplot2::aes(Stat, Term)) +
    ggplot2::geom_vline(xintercept = stats::median(ranks), linetype = 2, colour = "grey50") +
    ggplot2::geom_jitter(height = 0.15, width = 0, size = 1.2, alpha = 0.6, colour = "#2c7fb8") +
    ggplot2::stat_summary(fun = stats::median, geom = "point", shape = 124, size = 6, colour = "black") +
    ggplot2::labs(x = "Ranking statistic of the set's core genes (dashed: median of all genes)",
                  y = NULL, title = title) +
    cd_theme() + ggplot2::theme(plot.title.position = "plot")
}

# The result cut to exactly the terms the other figures show, in their
# order: enrichplot picks terms by its own ordering otherwise, and a name
# outside its top set was a "subscript out of bounds".
.cd_en_subset <- function(r, ids) {
  r@result <- r@result[match(ids, r@result$ID), , drop = FALSE]
  r
}

#' clusterProfiler's gene-concept network and term map, when there is a
#' result with at least two terms to draw.
cd_en_cnet <- function(d, stats, title, n = 6L, fdr = 0.05) {
  r <- attr(d, "result")
  if (is.null(r) || !nrow(d)) return(cd_placeholder("No term could be tested.", title))
  fc <- stats::setNames(stats$log2FC, stats$Gene)
  ids <- .cd_en_top(d, n, fdr)$ID
  p <- tryCatch(suppressMessages(suppressWarnings(
    enrichplot::cnetplot(.cd_en_subset(r, ids), showCategory = length(ids), foldChange = fc))),
    error = function(e) cd_placeholder(paste("The network could not be drawn:", conditionMessage(e)), title))
  # Red up, blue down, as on the heatmap and every volcano in the app
  # (enrichplot's own scale runs the other way).
  if (!isTRUE(attr(p, "cd_placeholder")))
    p <- suppressMessages(p + ggplot2::scale_colour_gradient2(
      low = "#2c7fb8", mid = "grey92", high = "#c0392b", name = "log2FC", labels = .cd_en_lab) +
      ggplot2::labs(title = title, size = "Genes in term"))
  p
}
cd_en_emap <- function(d, title, n = 20L, fdr = 0.05) {
  r <- attr(d, "result")
  ids <- .cd_en_top(d, n, fdr)$ID
  if (is.null(r) || length(ids) < 2L)
    return(cd_placeholder("Fewer than two terms to relate to each other.", title))
  rs <- .cd_en_subset(r, ids)
  p <- tryCatch(suppressMessages(suppressWarnings(
    enrichplot::emapplot(enrichplot::pairwise_termsim(rs, showCategory = length(ids)),
                         showCategory = length(ids)))),
    error = function(e) cd_placeholder(paste("The term map could not be drawn:", conditionMessage(e)), title))
  if (!isTRUE(attr(p, "cd_placeholder"))) p <- p + ggplot2::labs(title = title)
  p
}

#' Every tested term as an export table.
# The Visualization list of each page: the styles shared by the six SpatioProfiler
# apps (R/davis_common.R), GO hierarchy on the GO page only, and the ridge
# plot, running score and GSEA table on the GSEA page.
cd_en_styles <- function(kind) {
  davis_enrich_styles(switch(kind, go = "go", gsea = "gsea", "pathway"), box = TRUE)
}

# Term-gene expression boxplot: the mean normalized value of the term's
# measured genes in each embedded cell, by cluster (or annotated cell state)
# for a markers result and by condition group for a contrast.
cd_en_term_boxplot <- function(cd, r, term = NULL) {
  d <- as.data.frame(r$d)
  if (!nrow(d)) return(davis_notice_plot("No enriched terms", "No term passed the selected cutoffs."))
  term <- as.character(term %||% "")[1]
  i <- if (!is.na(term) && nzchar(term)) match(term, d$ID) else NA_integer_
  if (is.na(i)) i <- 1L
  field <- if ("core_enrichment" %in% names(d)) "core_enrichment" else "geneID"
  genes <- strsplit(as.character(d[[field]][i]), "/", fixed = TRUE)[[1]]
  st <- r$st[r$st$Gene %in% genes, , drop = FALSE]
  if (!nrow(st)) return(davis_notice_plot("Expression boxplot", "No gene of this term is measured."))
  if (!cd_has_emb(cd) || !cd_has_norm(cd))
    return(davis_notice_plot("Expression boxplot", "Needs the normalized values and the embedding: run Normalization and Clustering."))
  group <- if (identical(r$source, "markers")) attr(cd$markers, "run")$group %||% "Cluster" else "Group"
  # features are named "assay:column" (cd_feature_long matches the column)
  long <- cd_feature_long(cd, paste0(st$Assay, ":", st$Column), group = group)
  if (is.null(long) || !nrow(long)) return(davis_notice_plot("Expression boxplot", "No per-cell values for this term's genes."))
  long <- as.data.frame(long)
  gene_of <- stats::setNames(st$Gene, paste0(st$Assay, ":", st$Column))
  m <- tapply(long$Value, list(gene_of[long$Feature], long$Cell), mean)
  grp <- tapply(as.character(long$Group), long$Cell, function(x) x[1])
  davis_term_boxplot(m, grp[colnames(m)], rownames(m),
                     term_label = d$Term[i] %||% d$Description[i], group_label = cd_group_label(group),
                     value_label = "Mean normalized value")
}

cd_en_table <- function(d, gsea = FALSE) {
  if (!nrow(d)) return(data.frame(note = "No term could be tested."))
  if (gsea)
    data.frame(ID = d$ID, Term = d$Term, SetSize = d$setSize, ES = round(d$enrichmentScore, 4),
               NES = round(d$NES, 4), P = signif(d$pvalue, 4), FDR = signif(d$p.adjust, 4),
               LeadingEdge = d$leading_edge, CoreGenes = d$core_enrichment, check.names = FALSE)
  else
    data.frame(ID = d$ID, Term = d$Term, Genes = d$Count, GeneRatio = d$GeneRatio,
               BgRatio = d$BgRatio, FoldEnrichment = round(d$FoldEnrichment, 3),
               P = signif(d$pvalue, 4), FDR = signif(d$p.adjust, 4), GeneList = d$geneID,
               check.names = FALSE)
}
