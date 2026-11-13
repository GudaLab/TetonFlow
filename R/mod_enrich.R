# =====================================================================
# TetonFlow :: R/mod_enrich.R  --  the GO Enrichment, GSEA and
#                                    Pathway Analysis tabs
#
# One module, three tabs. GO and KEGG test over-representation of the
# genes that pass a cut in a contrast or a cluster's markers; GSEA ranks
# every measured gene by its statistic and needs no cut. The engine is
# R/10_enrichment.R; the background is always the run's measured genes,
# and the page says how many.
# =====================================================================

CD_EN_KINDS <- list(
  go   = list(title = "GO Enrichment", button = "Run GO enrichment", gsea = FALSE,
              sets = CD_EN_GO_ONT, sets_label = "Ontology", sets_default = "BP"),
  kegg = list(title = "Pathway Analysis", button = "Run pathway analysis", gsea = FALSE,
              sets = CD_EN_COLLECTIONS, sets_label = "Pathway collection",
              sets_default = "KEGG_LEGACY"),
  gsea = list(title = "GSEA", button = "Run GSEA", gsea = TRUE,
              sets = CD_EN_GSEA_SETS, sets_label = "Gene sets", sets_default = "KEGG_LEGACY"))

enrichUI <- function(id, kind = "go") {
  ns <- NS(id); K <- CD_EN_KINDS[[kind]]
  tagList(
    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE, title = "What to test",
          uiOutput(ns("source_pick")),
          uiOutput(ns("group_pick")),
          uiOutput(ns("assay_pick")),
          selectInput(ns("species"), "Species of the panel", choices = CD_EN_SPECIES,
                      selected = "human"),
          cd_run_button(ns("go"), K$button),
          div(id = ns("pstatus"), style = "margin-top:6px;"),
          uiOutput(ns("run_note"))),
      box(width = 4, status = "primary", solidHeader = TRUE, title = "Settings",
          selectInput(ns("sets"), K$sets_label, choices = K$sets, selected = K$sets_default),
          if (!K$gsea) tagList(
            radioButtons(ns("direction"), "Genes to test",
                         choices = c("Higher in the first group" = "up",
                                     "Lower in the first group" = "down",
                                     "Both directions" = "both"), selected = "both"),
            fluidRow(
              column(6, numericInput(ns("gene_fdr"), "Gene FDR at most", 0.05, 0.001, 1, 0.01)),
              column(6, numericInput(ns("gene_lfc"), "|log2 fold change| at least", 0, 0, 10, 0.1))))
          else
            radioButtons(ns("rankby"), "Rank genes by",
                         choices = c("The test statistic (signed)" = "stat",
                                     "Signed -log10 p-value" = "signedp",
                                     "log2 fold change" = "lfc"), selected = "stat"),
          fluidRow(
            column(6, numericInput(ns("minsize"), "Smallest set (measured genes)",
                                   if (K$gsea) CD_EN_MIN_GSEA else CD_EN_MIN_ORA, 2, 100, 1)),
            column(6, numericInput(ns("term_fdr"), "Term FDR at most", 0.05, 0.001, 1, 0.01))),
          numericInput(ns("topn"), "Terms in the figures", 15, 3, 40, 1),
          # One Visualization list with every style, the list shared by the
          # six SpatioProfiler apps (R/davis_common.R); a change redraws at once.
          selectInput(ns("style"), "Visualization", choices = cd_en_styles(kind), selected = "dot"),
          conditionalPanel(sprintf("['running', 'box'].indexOf(input['%s']) >= 0", ns("style")),
                           selectInput(ns("term"), "Term (running score / expression boxplot)", choices = NULL))),
      box(width = 4, status = "info", solidHeader = TRUE, title = "Reading the result",
          uiOutput(ns("about_bg")))
    ),
    fluidRow(plotBoxUI(ns("viz"), paste(K$title, "-- figure"), width = 12, height = "640px")),
    fluidRow(tableBoxUI(ns("terms"), "Every term tested", width = 12)),
    fluidRow(tableBoxUI(ns("genes"), "The genes and their statistics", width = 6),
             tableBoxUI(ns("map"), "How each measured target became a gene", width = 6))
  )
}

enrichServer <- function(id, shared, registry, goto, kind = "go") {
  K <- CD_EN_KINDS[[kind]]
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    res <- reactiveVal(NULL)

    sources <- reactive(cd_en_sources(shared$cd))
    output$source_pick <- renderUI({
      s <- sources()
      if (!length(s))
        return(div(class = "cd-note cd-warn", HTML(paste0(
          "Nothing to test yet. Run <strong>Differential analysis</strong> (a contrast) or ",
          "<strong>Find markers</strong> on Markers and DE first; this page tests ",
          "their results."))))
      radioButtons(ns("source"), "Test the result of", choices = s, selected = s[[1]])
    })
    src <- reactive({ s <- sources(); v <- cd_picked(input, "source", if (length(s)) s[[1]] else NULL)
                      if (length(s) && !v %in% s) s[[1]] else v })
    output$group_pick <- renderUI({
      req(identical(src(), "markers"))
      g <- attr(shared$cd$markers, "groups") %||% unique(as.character(shared$cd$markers$Group))
      # The markers were found per cluster or per annotated cell state
      # (Markers and pathways > Compare); the menu is named after it.
      by <- attr(shared$cd$markers, "run")$group %||% "Cluster"
      cur <- intersect(isolate(input$group), g)
      selectizeInput(ns("group"), paste0(cd_group_label(by), " (one or more)"), choices = g, multiple = TRUE,
                     selected = if (length(cur)) cur else g[[1]],
                     options = list(plugins = list("remove_button"), placeholder = "Choose one or more"))
    })
    assays_avail <- reactive({
      a <- intersect(c("rna", "protein", "phospho"), cd_assays(shared$cd)$assay)
      stats::setNames(a, c(rna = "RNA (the transcripts)", protein = "Protein (antibody targets, as genes)",
                           phospho = "Phospho-sites (as the protein's gene)")[a])
    })
    output$assay_pick <- renderUI({
      a <- assays_avail(); req(length(a))
      checkboxGroupInput(ns("assays"), "Genes from", choices = a,
                         selected = if ("rna" %in% a) "rna" else a)
    })
    eff_assays <- reactive({
      a <- cd_picked(input, "assays", NULL); av <- assays_avail()
      if (is.null(a)) a <- if ("rna" %in% av) "rna" else unname(av)
      intersect(a, av)
    })

    output$about_bg <- renderUI({
      r <- res()
      tagList(
        div(class = "cd-note", HTML(paste0(
          "<strong>The background is the genes this run measured</strong>, not the genome. ",
          "A targeted panel was designed around particular pathways, so against the genome ",
          "those pathways would look enriched whatever the experiment did. Only measured ",
          "genes with at least one annotation in the chosen collection count, and a set's ",
          "size is counted among them."))),
        if (!is.null(r)) div(class = "cd-small", style = "margin-top:8px;", HTML(r$note)),
        div(class = "cd-small cd-dim", style = "margin-top:8px;",
            if (K$gsea) "GSEA ranks every measured gene, so no gene cut-off is needed; NES > 0 means the set's genes sit towards the top (higher in the first group)."
            else "Over-representation asks whether a term holds more of the genes that pass the cut than its share of the background predicts (hypergeometric test, Benjamini-Hochberg FDR).")
      )
    })

    observeEvent(input$go, {
      cd <- shared$cd
      if (!length(sources())) {
        mark_failed(session, "no contrast or markers to test")
        cd_notify("Run Differential analysis or Find markers first.", "error"); return()
      }
      if (!cd_en_available()) {
        mark_failed(session, "clusterProfiler is not installed")
        cd_notify("This page needs the Bioconductor package clusterProfiler.", "error"); return()
      }
      a <- eff_assays(); sp <- input$species %||% "human"
      sets <- input$sets %||% K$sets_default
      if (kind == "go") sets <- paste0("GO:", sets)
      minsize <- as.integer(input$minsize %||% if (K$gsea) CD_EN_MIN_GSEA else CD_EN_MIN_ORA)
      runlog_note(shared, sprintf("%s on %s, genes from %s, %s", K$title, src(),
                                  paste(a, collapse = " + "), sets), level = "ENRICH")
      out <- withProgress(message = cd_progress_msg(kind, K$button), value = 0.2, with_runlog(shared, tryCatch({
        map <- cd_en_target_genes(cd, a, sp)
        incProgress(0.2, detail = "per-gene statistics")
        st <- cd_en_gene_stats(cd, src(), input$group, a, sp, map = map)
        universe <- unique(st$Gene)
        if (length(universe) < 10L) cd_stop("fewer than ten measured genes to test")
        incProgress(0.2, detail = if (K$gsea) "ranking and testing" else "testing")
        if (K$gsea) {
          rk <- switch(input$rankby %||% "stat",
                       signedp = sign(st$log2FC) * -log10(pmax(st$P, 1e-300)),
                       lfc = st$log2FC, st$Stat)
          d <- cd_en_gsea(stats::setNames(rk, st$Gene), sets, sp, min_size = minsize)
          q <- NULL
        } else {
          gfdr <- as.numeric(input$gene_fdr %||% 0.05); glfc <- as.numeric(input$gene_lfc %||% 0)
          ok <- is.finite(st$FDR) & st$FDR <= gfdr & is.finite(st$log2FC) & abs(st$log2FC) >= glfc
          dir <- input$direction %||% "both"
          ok <- ok & switch(dir, up = st$Stat > 0, down = st$Stat < 0, TRUE)
          q <- st$Gene[ok]
          if (length(q) < 2L)
            cd_stop(sprintf(paste("only %d gene(s) pass FDR <= %g and |log2FC| >= %g %s;",
                                  "loosen the cut, change the direction, or use GSEA, which needs no cut"),
                            length(q), gfdr, glfc, switch(dir, up = "upwards", down = "downwards", "")))
          d <- cd_en_ora(q, universe, sets, sp, min_size = minsize)
        }
        list(d = d, st = st, map = map, q = q, universe = universe, sets = sets, assays = a,
             species = sp, source = src(), group = input$group, minsize = minsize,
             rankby = input$rankby, direction = input$direction,
             term_fdr = as.numeric(input$term_fdr %||% 0.05))
      }, error = function(e) e)))
      if (inherits(out, "error")) {
        mark_failed(session, conditionMessage(out))
        cd_notify(paste(K$title, "could not run:", conditionMessage(out)), "error"); return()
      }
      d <- out$d
      nsig <- if (nrow(d)) sum(d$p.adjust <= out$term_fdr, na.rm = TRUE) else 0L
      ann <- if (K$gsea) NA else attr(d, "annotated")
      src_lab <- names(sources())[match(out$source, sources())] %||% out$source
      if (identical(out$source, "markers")) {
        by <- attr(shared$cd$markers, "run")$group %||% "Cluster"
        src_lab <- paste0(src_lab, if (identical(by, "cellstate")) ", cell state" else ", cluster",
                          if (length(out$group) > 1L) "s " else " ", paste(out$group, collapse = ", "))
      }
      out$note <- paste0(
        "<strong>", htmltools::htmlEscape(src_lab), "</strong>. Genes from ",
        paste(cd_assay_label(out$assays), collapse = " + "), ": ", length(out$universe),
        " measured genes", if (!K$gsea) sprintf(
          " (%s with an annotation in the collection); %d passed the cut and were tested",
          if (is.finite(ann)) ann else "?", length(out$q)) else " ranked",
        ". ", nrow(d), " term(s) of at least ", out$minsize, " measured genes tested; ",
        nsig, " at FDR <= ", out$term_fdr, ".")
      res(out)
      cd <- shared$cd
      # Its own slot: cd$enrich is the Markers page's module-enrichment
      # table, and writing into it replaced that table.
      gt <- cd[["geneset_tests"]] %||% list()
      gt[[kind]] <- list(table = cd_en_table(d, K$gsea), sets = out$sets, assays = out$assays,
                         source = out$source, n_sig = nsig, at = Sys.time())
      cd[["geneset_tests"]] <- gt
      shared$cd <- stage_mark(cd, kind, detail = sprintf(
        "%s, %s: %d of %d terms at FDR <= %g; background %d measured genes",
        out$sets, src_lab, nsig, nrow(d), out$term_fdr, length(out$universe)))
      mark_done(session)
      runlog_note(shared, sprintf("%s: %d of %d terms at FDR <= %g", K$title, nsig, nrow(d),
                                  out$term_fdr), level = "ENRICH")
    })

    # A new run, a new design or new upstream results make a stored result
    # describe something that is no longer there.
    seen <- reactiveVal(NULL)
    observe({
      cd <- shared$cd
      k <- paste(cd_labels_key(cd), cd[["de"]]$meta$at %||% "", attr(cd$markers, "run")$cells %||% "",
                 nrow(cd$markers %||% data.frame()))
      old <- isolate(seen()); seen(k)
      if (!is.null(old) && !identical(old, k)) res(NULL)
    })
    output$run_note <- renderUI({
      r <- res(); if (is.null(r)) return(NULL)
      div(class = "cd-small", style = "margin-top:8px;", HTML(r$note))
    })

    NEED <- paste("Not run yet: choose what to test, then press", K$button, ".")
    need <- function(title) cd_placeholder(cd_wrap(NEED, 60), title)
    sub_of <- function(r) sprintf("%s; background: %d measured genes", r$sets, length(r$universe))
    topn <- reactive(as.integer(input$topn %||% 15L))
    tfdr <- reactive(as.numeric(input$term_fdr %||% 0.05))

    # ---- the figure: one Visualization list ----------------------------
    # Every style is drawn from the clusterProfiler result of the run by
    # davis_enrich_plot() (R/davis_common.R), the function the other five
    # SpatioProfiler apps use, so a style looks the same in all of them. Only terms at
    # the page's term FDR are drawn. The expression boxplot shows the mean
    # normalized value of the term's measured genes in each cell, by cluster
    # (markers) or by condition group (a contrast).
    native_of <- function(r) {
      n <- attr(r$d, "result")
      if (is.null(n)) return(NULL)
      res_df <- n@result
      if (!grepl("^GO:", r$sets %||% "")) res_df$Description <- .cd_en_pretty_term(res_df$ID)
      n@result <- res_df[is.finite(res_df$p.adjust) & res_df$p.adjust <= tfdr(), , drop = FALSE]
      n
    }
    observe({
      r <- res()
      d <- if (is.null(r)) data.frame() else as.data.frame(r$d)
      ch <- if (nrow(d)) utils::head(stats::setNames(as.character(d$ID), as.character(d$Term %||% d$Description)), 200L) else character(0)
      updateSelectInput(session, "term", choices = ch, selected = cd_keep_choice(isolate(input$term), ch, if (length(ch)) ch[[1]] else ""))
    })
    draw_style <- function(style) {
      r <- res(); if (is.null(r)) return(need(K$title))
      lab <- names(cd_en_styles(kind))[match(style, cd_en_styles(kind))] %||% style
      if (identical(style, "box")) return(cd_en_term_boxplot(shared$cd, r, input$term))
      davis_enrich_plot(native_of(r), style = style, n = topn(), title = paste(K$title, "--", lab),
                        fold_change = stats::setNames(r$st$log2FC, r$st$Gene), term = input$term)
    }
    plotBoxServer("viz", function() draw_style(input$style %||% "dot"), registry, paste0(kind, "_figure"),
      about = function() if (!is.null(res())) paste(
        "Terms at the term FDR set on the left; change the Visualization to redraw the same result.",
        if (K$gsea) "NES > 0: the set's genes rank towards the top (higher in the first group)."
        else "The tested genes are those that passed the gene cut."))
    # The Bulk Downloads ZIP carries every style (register_view_variants),
    # not only the one shown; the box's own registration would repeat one.
    isolate(registry$plots[[paste0(kind, "_figure")]] <- NULL)
    register_view_variants(registry, session, kind, function(v) draw_style(v), cd_en_styles(kind))

    tableBoxServer("terms", function() {
      r <- res(); if (is.null(r)) return(data.frame(note = NEED))
      cd_en_table(r$d, K$gsea)
    }, registry, paste0(kind, "_terms"))
    tableBoxServer("genes", function() {
      r <- res(); if (is.null(r)) return(data.frame(note = NEED))
      g <- r$st
      if (!K$gsea) g$Tested <- g$Gene %in% r$q
      g$log2FC <- round(g$log2FC, 4); g$Stat <- round(g$Stat, 4)
      g$P <- signif(g$P, 4); g$FDR <- signif(g$FDR, 4)
      g[order(-g$Stat), setdiff(names(g), "Column"), drop = FALSE]
    }, registry, paste0(kind, "_genes"))
    tableBoxServer("map", function() {
      r <- res()
      m <- if (!is.null(r)) r$map else tryCatch(cd_en_target_genes(shared$cd, eff_assays(),
                                                                    input$species %||% "human"),
                                                 error = function(e) NULL)
      if (is.null(m) || !nrow(m)) return(data.frame(note = NEED))
      m[order(m$Assay != "rna", m$Assay, m$Target), c("Assay", "Target", "Gene", "How")]
    }, registry, paste0(kind, "_gene_mapping"))
  })
}
