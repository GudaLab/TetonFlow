# =====================================================================
# TetonFlow :: R/mod_markers.R
#
# Markers, signalling-module enrichment and per-cell module scores.
#
# The page is built around one honesty problem. With 10^5 cells, a
# per-cell rank-sum returns padj < 1e-300 for half the panel, and a
# reader who takes that at face value will report a plate effect as
# biology. So: the effect size (AUC) is what every figure is ordered
# and coloured by, the p-value is shown but never used to rank, the
# well-paired test is one click away, and the panel says which test
# produced the column being read.
# =====================================================================

CD_MARKER_VIEWS <- c("Heatmap" = "heat", "Dot plot" = "dot",
                     "Ranked AUC" = "rank")

markersUI <- function(id) {
  ns <- NS(id)
  tagList(

    # ---- 1. controls ------------------------------------------------
    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Find markers",
          uiOutput(ns("group_pick")),
          uiOutput(ns("assay_pick")),
          radioButtons(ns("mode"), "Test",
                       choices = c("Per cell (rank-sum)" = "cell",
                                   "Per well, paired (signed-rank)" = "well"),
                       selected = "cell"),
          div(class = "cd-note",
              cd_wrap(paste(
                "Cells in a well are not independent replicates. The",
                "per-cell test answers 'do these cells differ', which with",
                "this many cells is almost always yes; the well-paired test",
                "answers 'does the condition differ', which is usually the",
                "claim. Effect sizes are identical either way -- only the",
                "p-value changes."), 110)),
          fluidRow(
            column(6, numericInput(ns("mincells"), "Min cells per group",
                                   value = 20, min = 5, max = 1000,
                                   step = 5)),
            column(6, numericInput(ns("minwell"), "Min cells per well side",
                                   value = 10, min = 3, max = 500,
                                   step = 1))),
          checkboxInput(ns("alsoscore"),
                        "Also score the signalling modules (the five module panels below)",
                        value = TRUE),
          cd_run_button(ns("go"), "Find markers"),
          uiOutput(ns("run_note"))),

      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Signalling modules",
          radioButtons(ns("setsrc"), "Module sets",
                       choices = cd_set_sources(),
                       selected = "builtin"),
          conditionalPanel(
            sprintf("input['%s'] == 'hallmark' || input['%s'] == 'reactome'",
                    ns("setsrc"), ns("setsrc")),
            div(class = "cd-note",
                cd_wrap(paste(
                  "MSigDB sets are written in gene symbols and a targeted",
                  "panel carries tens of proteins, so most of a collection",
                  "misses it entirely. Only sets with at least",
                  CD_SET_MIN_EXTERNAL, "measured members are kept, and the",
                  "table shows how much of each set was actually scored."),
                  110))),
          conditionalPanel(
            sprintf("input['%s'] == 'text'", ns("setsrc")),
            textAreaInput(ns("settext"), NULL, rows = 5,
                          placeholder = paste0(
                            "One set per line:\n",
                            "My arm: AKT1, pS473-AKT1, PDPK1\n",
                            "Damage: ATM, Chk1, p53")),
            div(class = "cd-note",
                cd_wrap(paste(
                  "Names are matched loosely, so pS473-AKT1,",
                  "phosS473-AKT1 and p-AKT1 S473 all find the same probe."),
                  110))),
          conditionalPanel(
            sprintf("input['%s'] == 'gmt'", ns("setsrc")),
            fileInput(ns("gmtfile"), NULL, accept = c(".gmt", ".txt", ".tsv"),
                      buttonLabel = "Browse", placeholder = "no file")),
          radioButtons(ns("scoremethod"), "Per-cell score",
                       choices = c("Rank-based (UCell)" = "ucell",
                                   "Control-corrected z" = "zscore"),
                       selected = "ucell"),
          div(class = "cd-note",
              cd_wrap(paste(
                "The rank-based score needs no scaling and cannot be",
                "carried by a single bright probe; the z score is the",
                "familiar one. Both are per cell, so either can be a UMAP",
                "colour."), 110)),
          cd_run_button(ns("goscore"), "Score modules"),
          uiOutput(ns("set_note"))),

      box(width = 4, status = "info", solidHeader = TRUE,
          title = "What this page can and cannot say",
          div(class = "cd-help",
              cd_wrap(paste(
                "A targeted panel has no transcriptome-wide background, so",
                "the usual over-representation test has nothing to draw a",
                "background from. The primary set statistic here is",
                "competitive: it asks whether one arm of the panel is",
                "shifted relative to the other arms measured in the same",
                "cells. Fisher's test on the count of significant probes",
                "is reported beside it, and when the two disagree the set",
                "is usually one strong probe rather than an arm."), 120)),
          div(class = "cd-help",
              cd_wrap(paste(
                "Effect size is AUC, the chance that a cell from the group",
                "reads higher than a cell from the rest. 0.5 is no",
                "difference; 0.75 is a clear shift. It is used instead of",
                "a fold change because these values are stain intensities",
                "and, after CLR or Pearson residuals, are not even",
                "positive -- a ratio of them means nothing."), 120)),
          uiOutput(ns("panel_note")))),

    # ---- 2. marker figures ------------------------------------------
    fluidRow(
      box(width = 12, status = "primary", solidHeader = TRUE,
          title = "Markers per group", collapsible = TRUE,
          fluidRow(
            column(3, selectInput(ns("view"), "View",
                                  choices = CD_MARKER_VIEWS,
                                  selected = "heat", width = "100%")),
            column(3, numericInput(ns("topn"), "Targets per group",
                                   value = 5, min = 1, max = 25, step = 1)),
            column(3, numericInput(ns("alpha"), "Adjusted p cut-off",
                                   value = 0.05, min = 1e-10, max = 1,
                                   step = 0.01)),
            column(3, checkboxInput(ns("uponly"), "Up in the group only",
                                    value = TRUE))),
          plotBoxUI(ns("markermap"), NULL, height = 560, width = 12))),

    fluidRow(
      box(width = 12, status = "info", solidHeader = TRUE,
          title = "Splitting and labels", collapsible = TRUE,
          collapsed = TRUE,
          fluidRow(
            column(4, uiOutput(ns("split_ui"))),
            column(4, checkboxInput(ns("labels"),
                                    "Label the groups on the maps", TRUE)),
            column(4, div(class = "cd-note",
                          cd_wrap(paste(
                            "The split applies to the cell-level panels on",
                            "this page -- the target map and violin, and the",
                            "module map and violin. The marker table itself",
                            "is one test per group over the whole run and is",
                            "not split: splitting the test would be a",
                            "different analysis, which the Differential",
                            "analysis tab does properly."), 120)))))),

    fluidRow(
      box(width = 6, status = "primary", solidHeader = TRUE,
          title = "Effect against significance", collapsible = TRUE,
          uiOutput(ns("focus_pick")),
          plotBoxUI(ns("volcano"), NULL, height = 350, width = 12)),
      box(width = 6, status = "primary", solidHeader = TRUE,
          title = "One target, everywhere", collapsible = TRUE,
          uiOutput(ns("feature_pick")),
          plotBoxUI(ns("featmap"), NULL, height = 330, width = 12))),

    fluidRow(plotBoxUI(ns("featviolin"), "That target across the groups",
                       height = 400, width = 12)),

    fluidRow(tableBoxUI(ns("markertab"), "Marker statistics", width = 12)),

    # ---- 3. module figures ------------------------------------------
    fluidRow(
      plotBoxUI(ns("setmap"), "Module enrichment across groups",
                height = 480, width = 7),
      box(width = 5, status = "primary", solidHeader = TRUE,
          title = "One module, per cell", collapsible = TRUE,
          uiOutput(ns("set_pick")),
          plotBoxUI(ns("scoremap"), NULL, height = 360, width = 12))),

    fluidRow(plotBoxUI(ns("scoreviolin"),
                       "Module score across the groups, with the well spread",
                       height = 420, width = 12)),

    fluidRow(plotBoxUI(ns("scoreheat"), "Every module against every group",
                       height = 520, width = 12)),

    fluidRow(
      tableBoxUI(ns("enrichtab"), "Module enrichment", width = 7),
      tableBoxUI(ns("scoretab"), "Module scores per group", width = 5))
  )
}


markersServer <- function(id, shared, registry, goto) {
  moduleServer(id, function(input, output, session) {

    # ---- 0. small helpers -------------------------------------------
    # Display label for a feature id. Feature ids are "assay:rawcolumn"
    # and the raw column is the instrument's ("AKT1.B05"), so the label
    # has to come from the run's column classification -- and it has to
    # be unique across the vector shown, or a dcast would quietly average
    # two rows into one. cd_feature_labels does both.
    .flabs <- function(f) cd_feature_labels(shared$cd, f)
    .flab  <- .flabs

    # One feature's values over the embedded cells, read from the stored
    # assay matrix rather than by rebuilding the whole feature matrix.
    .fvec <- function(cd, f) {
      a <- sub(":.*$", "", f); t <- sub("^[^:]*:", "", f)
      m <- cd$norm$assays[[a]]$mat
      j <- match(t, cd$norm$assays[[a]]$targets)
      if (is.null(m) || is.na(j)) return(NULL)
      m[cd$emb$rows, j]
    }

    need_emb <- function(what) {
      cd <- shared$cd
      if (!cd_has_norm(cd))
        return(cd_placeholder(cd_wrap(paste0(
          what, " needs normalized values. Run the Normalization tab first.")),
          "Not normalized yet"))
      if (!cd_has_emb(cd))
        return(cd_placeholder(cd_wrap(paste0(
          what, " needs clusters. Run the Clustering tab first.")),
          "No clusters yet"))
      NULL
    }
    need_markers <- function(what) {
      ph <- need_emb(what); if (!is.null(ph)) return(ph)
      if (!cd_has_markers(shared$cd))
        return(cd_placeholder(cd_wrap(paste0(
          what, " appears once the marker test has run. Press Find markers.")),
          "No markers yet"))
      NULL
    }
    need_scores <- function(what) {
      ph <- need_emb(what); if (!is.null(ph)) return(ph)
      if (is.null(shared$cd$scores))
        return(cd_placeholder(cd_wrap(paste0(
          what, " appears once the modules are scored: press Find markers with",
          " 'Also score the signalling modules' ticked, or Score modules.")),
          "Not scored yet"))
      NULL
    }

    # Features available for testing, given the assay selection.
    # Lives in the markers engine (cd_assay_features) so the annotation
    # page scores the same feature ids this page tests; kept under the
    # local name so the call sites below read as they always did.
    avail_features <- cd_assay_features

    # ---- 1. reactive control surfaces -------------------------------
    output$group_pick <- renderUI({
      cd <- shared$cd
      if (!cd_has_emb(cd))
        return(div(class = "cd-note cd-warn",
                   "Cluster the run first -- the Clustering tab."))
      ch <- cd_marker_group_choices(cd)
      selectInput(session$ns("group"), "Compare", choices = ch,
                  selected = cd_keep_choice(isolate(input$group), ch), width = "100%")
    })

    output$assay_pick <- renderUI({
      cd <- shared$cd
      if (!cd_has_norm(cd)) return(NULL)
      a <- names(cd$norm$assays)
      ch <- stats::setNames(a, vapply(a, function(x)
        sprintf("%s (%d)", CD_ASSAY_LABELS[[x]] %|% x,
                length(cd$norm$assays[[x]]$targets)), character(1)))
      checkboxGroupInput(session$ns("assays"), "Targets from",
                         choices = ch, selected = a)
    })

    output$panel_note <- renderUI({
      cd <- shared$cd
      f <- avail_features(cd, input$assays)
      if (!length(f)) return(NULL)
      s <- cd_signature_list(f, labels = cd_feature_labels(shared$cd, f))
      div(class = "cd-note",
          cd_wrap(sprintf(paste(
            "This run carries %d target(s) in the selected assays, and %d",
            "of the %d built-in modules have enough members in it to be",
            "scored."), length(f), length(s), length(CD_SIGNATURES)), 120))
    })

    output$run_note <- renderUI({
      mk <- shared$cd$markers
      if (is.null(mk)) return(NULL)
      r <- attr(mk, "run") %||% list()
      div(class = "cd-note",
          cd_wrap(sprintf(paste(
            "Last run: %s, %s test, %d target(s) over %s cell(s) in %d",
            "group(s)."),
            cd_group_label(r$group %||% "?"),
            if (identical(r$mode, "well")) "well-paired" else "per-cell",
            r$features %||% 0L, cd_n(r$cells %||% 0L),
            length(r$groups %||% character(0))), 110))
    })

    output$set_note <- renderUI({
      S <- shared$cd$scores
      if (is.null(S)) return(NULL)
      div(class = "cd-note",
          cd_wrap(sprintf("Scored %d module(s) with the %s statistic.",
                          ncol(S), attr(S, "method") %||% "?"), 110))
    })

    output$focus_pick <- renderUI({
      mk <- shared$cd$markers
      if (is.null(mk)) return(NULL)
      g <- unique(mk$Group)
      selectInput(session$ns("focus"), "Group", choices = g,
                  selected = g[1], width = "260px")
    })

    output$feature_pick <- renderUI({
      cd <- shared$cd
      mk <- cd$markers
      f <- if (!is.null(mk)) unique(mk$Feature) else avail_features(cd)
      if (!length(f)) return(NULL)
      # Default to the strongest marker anywhere, so the box opens on
      # something worth looking at rather than on the alphabet.
      sel <- if (!is.null(mk)) mk$Feature[which.max(mk$AUC)] else f[1]
      selectInput(session$ns("feature"), "Target",
                  choices = stats::setNames(f, .flabs(f)),
                  selected = sel, width = "100%")
    })

    output$set_pick <- renderUI({
      S <- shared$cd$scores
      if (is.null(S)) return(NULL)
      lab <- attr(S, "labels") %||% stats::setNames(colnames(S), colnames(S))
      ch <- stats::setNames(colnames(S),
                            ifelse(nzchar(lab[colnames(S)]),
                                   lab[colnames(S)], colnames(S)))
      selectInput(session$ns("set"), "Module", choices = ch,
                  selected = colnames(S)[1], width = "100%")
    })

    # ---- 2. the sets currently in force ------------------------------
    raw_sets <- reactive({
      src <- input$setsrc %|% "builtin"
      if (identical(src, "builtin")) return(CD_SIGNATURES)
      if (identical(src, "curated")) return(cd_curated_sets())
      if (src %in% c("hallmark", "reactome")) {
        withProgress(message = cd_progress_msg("markers", "Read MSigDB"), value = 0.4, {
          out <- tryCatch(
            if (identical(src, "hallmark")) cd_msigdb_sets("H")
            else cd_msigdb_sets("C2", subcollection = "CP:REACTOME"),
            error = function(e) { cd_notify(conditionMessage(e), "error")
                                  list() })
        })
        return(out)
      }
      if (identical(src, "text")) {
        txt <- input$settext %|% ""
        if (!nzchar(trimws(txt))) return(list())
        return(cd_parse_sets(txt))
      }
      fi <- input$gmtfile
      if (is.null(fi)) return(list())
      tryCatch(cd_parse_sets(fi$datapath, is_path = TRUE),
               error = function(e) list())
    })

    active_sets <- reactive({
      cd <- shared$cd
      f <- avail_features(cd, input$assays)
      if (!length(f)) return(list())
      # External collections are matched through gene symbols and held to
      # a higher member floor; the panel's own sets are matched by target
      # name, where two members is already a real signalling arm.
      ext <- (input$setsrc %|% "builtin") %in% c("curated", "hallmark",
                                                 "reactome", "gmt")
      cd_signature_list(
        f, sets = raw_sets(),
        min_size = if (ext) CD_SET_MIN_EXTERNAL else 2L,
        labels = cd_feature_labels(cd, f),
        genes  = cd_feature_genes(cd, f))
    })

    # ---- 3. the marker run ------------------------------------------
    # Score the active module sets per cell, for the five module panels.
    # Called by Score modules and by Find markers, which scores them as
    # well unless the box is unticked: the module panels used to sit at
    # "Not scored yet" below a finished marker run, waiting for a second
    # button (the user's export of 2026-10-08 had none of the module
    # figures). Returns the run with $scores and $score_summary, or an
    # error.
    score_modules <- function(cd, sets, assays, progress = NULL) {
      runlog_note(shared, sprintf("scoring %d module(s) with %s", length(sets),
                                  input$scoremethod %|% "ucell"), level = "MARKER")
      out <- with_runlog(shared, tryCatch(
        cd_module_score(cd, sets, method = input$scoremethod %|% "ucell", assays = assays,
                        progress = function(msg) {
                          if (is.function(progress)) progress(msg)
                          runlog_note(shared, msg, level = "MARKER")
                        }),
        error = function(e) e))
      if (inherits(out, "error")) return(out)
      cd$scores <- out
      cd$score_summary <- cd_score_summary(
        cd, out, group = input$group %|% "Cluster",
        min_cells = as.integer(input$mincells %|% 20L))
      cd
    }

    observeEvent(input$go, {
      cd <- shared$cd
      if (!cd_has_emb(cd)) {
        mark_failed(session, "the run is not clustered")
        cd_notify("Cluster the run before testing markers.", "error")
        return()
      }
      a <- cd_picked(input, "assays", names(cd$norm$assays))
      if (!length(a)) { mark_failed(session, "no assay is selected"); return() }
      grp <- input$group %|% "Cluster"
      runlog_note(shared, sprintf(
        "markers on %s, %s test, assays %s", grp,
        if (identical(input$mode, "well")) "well-paired" else "per-cell",
        paste(a, collapse = " + ")), level = "MARKER")

      out <- withProgress(message = cd_progress_msg("markers", "Marker test"), value = 0.05, {
        with_runlog(shared, tryCatch(
          cd_marker_test(
            cd, group = grp, assays = a, mode = input$mode %|% "cell",
            min_cells = as.integer(input$mincells %|% 20),
            min_well_cells = as.integer(input$minwell %|% 10),
            progress = function(msg) {
              incProgress(0.08, detail = msg)
              runlog_note(shared, msg, level = "MARKER")
            }),
          error = function(e) e))
      })
      if (inherits(out, "error")) {
        mark_failed(session, conditionMessage(out))
        runlog_note(shared, paste("marker test failed:", conditionMessage(out)),
                    level = "FAIL")
        cd_notify(paste("Marker test failed:", conditionMessage(out)), "error")
        return()
      }
      cd$markers <- out
      cd$enrich <- if (length(active_sets()))
        cd_set_enrich(out, active_sets(), max_padj = input$alpha %|% 0.05)
      r <- attr(out, "run")
      nsig <- sum(!is.na(out$padj) & out$padj <= (input$alpha %|% 0.05) &
                    out$AUC > 0.5)
      # The home tab reads the stage record to tick this step off; the
      # engine cannot do it here because cd_marker_test returns a table.
      cd <- stage_mark(cd, "markers", detail = sprintf(
        "%d of %d %s-target pairs significant and up over %d group(s)",
        nsig, nrow(out), tolower(grp), length(r$groups)))
      scored <- NULL
      if (isTRUE(input$alsoscore %|% TRUE) && length(active_sets())) {
        sc <- withProgress(message = cd_progress_msg("markers", "Module scores"), value = 0.5,
                           score_modules(cd, active_sets(), a,
                                         progress = function(m) incProgress(0.15, detail = m)))
        if (inherits(sc, "error")) {
          runlog_note(shared, paste("module scoring failed:", conditionMessage(sc)), level = "WARN")
          cd_notify(paste("Markers found; the module scores could not be computed:",
                          conditionMessage(sc)), "warning")
        } else { cd <- sc; scored <- ncol(cd$scores) }
      }
      shared$cd <- cd
      runlog_note(shared, sprintf(
        "%d of %d group-target pairs significant and up (AUC > 0.5)",
        nsig, nrow(out)), level = "MARKER")
      mark_done(session)
      cd_notify(sprintf(paste("%d group(s) tested%s. Rank on AUC, not on the",
                              "p-value -- with %s cells everything is",
                              "significant."),
                        length(r$groups),
                        if (!is.null(scored)) sprintf(" and %d module(s) scored per cell", scored) else "",
                        cd_n(r$cells)), "message")
    })

    # Re-running the enrichment when only the set selection changed is
    # cheap, and leaving a stale table beside a new set list is not.
    observeEvent(list(active_sets(), input$alpha), {
      cd <- shared$cd
      if (!cd_has_markers(cd)) return()
      cd$enrich <- if (length(active_sets()))
        cd_set_enrich(cd$markers, active_sets(),
                      max_padj = input$alpha %|% 0.05) else NULL
      shared$cd <- cd
    }, ignoreInit = TRUE)

    # ---- 4. the scoring run -----------------------------------------
    observeEvent(input$goscore, {
      cd <- shared$cd
      if (!cd_has_emb(cd)) {
        mark_failed(session, "the run is not clustered")
        cd_notify("Cluster the run before scoring modules.", "error")
        return()
      }
      sets <- active_sets()
      if (!length(sets)) {
        mark_failed(session, "no module set has enough members in this run")
        cd_notify(paste("No module has two or more of its targets in this",
                        "run. Check the names against the panel."), "error")
        return()
      }
      a <- cd_picked(input, "assays", names(cd$norm$assays))
      out <- withProgress(message = cd_progress_msg("markers", "Module scores"), value = 0.1,
                          score_modules(cd, sets, a,
                                        progress = function(m) incProgress(0.3, detail = m)))
      if (inherits(out, "error")) {
        mark_failed(session, conditionMessage(out))
        cd_notify(paste("Scoring failed:", conditionMessage(out)), "error")
        return()
      }
      shared$cd <- out
      mark_done(session)
      cd_notify(sprintf(paste("%d module(s) scored per cell. Compare the",
                              "between-group spread with the between-well",
                              "spread in the table before reading it."),
                        ncol(out$scores)), "message")
    })

    # ---- 5. marker figures ------------------------------------------
    top_markers <- reactive({
      mk <- shared$cd$markers
      if (is.null(mk)) return(NULL)
      cd_marker_top(mk, n = as.integer(input$topn %|% 5),
                    max_padj = input$alpha %|% 0.05,
                    up_only = isTRUE(input$uponly))
    })

    build_markermap <- function(view = "heat",
                                what = "The marker panel") {
      ph <- need_markers(what); if (!is.null(ph)) return(ph)
      mk <- shared$cd$markers
      tp <- top_markers()
      if (is.null(tp) || !nrow(tp))
        return(cd_placeholder(cd_wrap(paste(
          "No target reaches the cut-off. Loosen the adjusted p cut-off,",
          "or untick 'up in the group only' if you are looking for what",
          "a group is missing."))))
      r <- attr(mk, "run") %||% list()
      feats <- unique(tp$Feature)
      d <- data.table::as.data.table(mk)[Feature %in% feats]
      d[, Label := .flabs(Feature)]
      # Feature order: cluster the AUC profile so related probes sit
      # together, which is what makes a block readable as a programme.
      w <- data.table::dcast(d, Label ~ Group, value.var = "AUC")
      m <- as.matrix(w[, -1L, with = FALSE]); rownames(m) <- w$Label
      ord <- if (nrow(m) > 2L)
        rownames(m)[stats::hclust(stats::dist(m))$order] else rownames(m)
      d[, Label := factor(Label, levels = ord)]

      test_line <- if (identical(r$mode, "well"))
        paste("P-values are from the well-paired signed-rank test, with the",
              "well as the replicate.") else
        paste("P-values are from the per-cell rank-sum; with",
              cd_n(r$cells %||% 0L), "cells they are small for almost",
              "everything, so the ordering here is on AUC.")

      if (identical(view, "heat")) {
        ggplot(d, aes(Group, Label, fill = AUC)) +
          geom_tile(colour = "white", linewidth = 0.3) +
          scale_fill_gradient2(low = "#2166AC", mid = "grey92",
                               high = "#B2182B", midpoint = 0.5,
                               limits = c(0, 1)) +
          labs(x = NULL, y = NULL, fill = "AUC",
               caption = cd_wrap(paste(
                 "Colour is AUC: the chance that a cell in that group reads",
                 "higher than a cell outside it. Rows are the top",
                 as.integer(input$topn %|% 5), "target(s) of each group,",
                 "ordered by similarity of their AUC profile.", test_line),
                 110)) +
          cd_theme() +
          theme(axis.text.x = element_text(angle = 45, hjust = 1),
                panel.grid = element_blank())
      } else if (identical(view, "dot")) {
        ggplot(d, aes(Group, Label)) +
          geom_point(aes(size = PctAbove, colour = AUC)) +
          scale_size_area(max_size = 6, labels = scales::percent) +
          scale_colour_gradient2(low = "#2166AC", mid = "grey80",
                                 high = "#B2182B", midpoint = 0.5,
                                 limits = c(0, 1)) +
          labs(x = NULL, y = NULL, size = "Cells above\npanel median",
               colour = "AUC",
               caption = cd_wrap(paste(
                 "Size is the fraction of the group's cells reading above",
                 "the panel-wide median for that target, so a large pale",
                 "dot is a target that is high everywhere and marks",
                 "nothing.", test_line), 110)) +
          cd_theme() +
          theme(axis.text.x = element_text(angle = 45, hjust = 1))
      } else {
        d2 <- data.table::as.data.table(mk)
        d2[, Label := .flabs(Feature)]
        data.table::setorder(d2, Group, -AUC)
        d2[, Rank := seq_len(.N), by = Group]
        lab <- d2[Feature %in% feats & Rank <= as.integer(input$topn %|% 5)]
        ggplot(d2, aes(Rank, AUC)) +
          geom_hline(yintercept = 0.5, linetype = 2, colour = "grey55") +
          geom_line(colour = "grey45", linewidth = 0.4) +
          geom_point(aes(colour = AUC), size = 1.1) +
          ggrepel::geom_text_repel(
            data = lab, aes(label = Label), size = 2.6, max.overlaps = 20,
            min.segment.length = 0, segment.colour = "grey60") +
          facet_wrap(~ Group) +
          scale_colour_gradient2(low = "#2166AC", mid = "grey80",
                                 high = "#B2182B", midpoint = 0.5,
                                 limits = c(0, 1)) +
          labs(x = "Rank within the group", y = "AUC",
               caption = cd_wrap(paste(
                 "Every target of the panel, ranked. A group whose curve",
                 "leaves 0.5 only at the ends has no marker -- it differs",
                 "in degree across the whole panel, which is what a depth",
                 "or a plate effect looks like.", test_line), 110)) +
          cd_theme() + theme(legend.position = "none")
      }
    }

    build_volcano <- function(g = NULL, what = "The volcano") {
      ph <- need_markers(what); if (!is.null(ph)) return(ph)
      mk <- data.table::as.data.table(shared$cd$markers)
      g <- g %||% mk$Group[1]
      if (!g %in% mk$Group) g <- mk$Group[1]
      d <- mk[Group == g]
      if (all(is.na(d$padj)))
        return(cd_placeholder(cd_wrap(paste(
          "No p-value for this group. In the well-paired test a group needs",
          "at least three wells carrying cells on both sides of the",
          "contrast."))))
      d[, Label := .flabs(Feature)]
      d[, Sig := !is.na(padj) & padj <= (input$alpha %|% 0.05)]
      # A floor at the smallest representable p, so a p of 0 plots at the
      # top of the axis instead of vanishing at infinity.
      fl <- .Machine$double.xmin
      d[, Y := -log10(pmax(padj, fl))]
      lab <- rbind(utils::head(d[order(-AUC)], 6),
                   utils::head(d[order(AUC)], 6))
      ggplot(d, aes(AUC, Y)) +
        geom_vline(xintercept = 0.5, linetype = 2, colour = "grey55") +
        geom_hline(yintercept = -log10(input$alpha %|% 0.05), linetype = 3,
                   colour = "grey55") +
        geom_point(aes(colour = Sig), size = 1.8, alpha = 0.85) +
        ggrepel::geom_text_repel(data = lab, aes(label = Label), size = 2.7,
                                 max.overlaps = 25, min.segment.length = 0,
                                 segment.colour = "grey65") +
        scale_colour_manual(values = c(`TRUE` = "#B2182B",
                                       `FALSE` = "grey70"), guide = "none") +
        labs(x = "AUC against the rest", y = "-log10 adjusted p",
             title = paste("Group", g),
             caption = cd_wrap(paste(
               "Left of the dashed line the target is lower in this group",
               "than outside it. Read the horizontal axis first: with this",
               "many cells the vertical axis separates almost nothing."),
               110)) +
        cd_theme()
    }

    build_featmap <- function(f = NULL, what = "The target map") {
      ph <- need_emb(what); if (!is.null(ph)) return(ph)
      cd <- shared$cd
      f <- f %||% input$feature
      v <- if (is.null(f)) NULL else .fvec(cd, f)
      if (is.null(v))
        return(cd_placeholder("Pick a target to colour the embedding by."))
      d <- cd_emb_df(cd)
      i <- .cd_thin(nrow(d), PLOT_MAX_CELLS)
      d <- d[i, , drop = FALSE]; d$Value <- v[i]
      # Split after the value is attached, so a cell cannot be separated
      # from its own measurement, and before the ordering, so the
      # bright-last rule holds inside each panel.
      sp <- cd_split_apply(d, split_by())
      d <- sp$d
      data.table::setorderv(d, "Value")  # bright cells drawn last
      # The colour limits come from the whole drawn set, so one colour
      # means one value in every panel of a split.
      p <- ggplot(d, aes(dim1, dim2)) +
        cd_geom_point(nrow(d), size = if (sp$n > 1L) 0.35 else 0.5,
                      alpha = 0.9, mapping = aes(colour = Value)) +
        cd_scale_c("viridis", limits = range(d$Value, na.rm = TRUE))
      p <- p + map_labels(d, sp$n)
      cd_facet(p, sp$n) +
        labs(x = NULL, y = NULL, colour = NULL, title = .flab(f),
             caption = cd_wrap(paste(
               "Normalized value per cell, on at most", cd_n(PLOT_MAX_CELLS),
               "cells. High cells are drawn last so a small bright",
               "population is not painted over by the background.",
               sp$note), 100)) +
        cd_theme() +
        theme(axis.text = element_blank(), axis.ticks = element_blank(),
              legend.position = "right")
    }

    # Groups too small to mean anything are dropped from the per-group
    # figures, on the same floor the marker test uses. Kept out of the
    # per-cell maps: those paint every cell and a small group is still a
    # real part of the picture there.
    # Splitting the cell-level panels. Offered from the run, so a run
    # with one well per condition is not offered a replicate split it
    # cannot honour.
    output$split_ui <- renderUI({
      ch <- cd_split_choices(shared$cd)
      selectInput(session$ns("split"), "Split the cell-level panels by",
                  choices = ch,
                  selected = cd_keep_choice(isolate(input$split), ch, "none"))
    })
    split_by <- reactive(input$split %|% "none")
    show_labels <- reactive(isTRUE(input$labels %|% TRUE))

    # Cluster labels on an embedding panel, placed from each panel's own
    # cells -- a label at a group's global centroid otherwise appears in
    # panels where that group has none.
    map_labels <- function(d, n_panels) {
      if (!show_labels() || !"Cluster" %in% names(d)) return(NULL)
      keys <- if (n_panels > 1L) list(d$.panel, d$Cluster) else list(d$Cluster)
      parts <- split(seq_len(nrow(d)), keys, drop = TRUE)
      ctr <- do.call(rbind, lapply(parts, function(i) data.frame(
        dim1 = stats::median(d$dim1[i]), dim2 = stats::median(d$dim2[i]),
        label = as.character(d$Cluster[i[1]]), n = length(i),
        .panel = if (n_panels > 1L) as.character(d$.panel[i[1]]) else
          NA_character_, stringsAsFactors = FALSE)))
      ctr <- ctr[ctr$n >= 10L, , drop = FALSE]
      if (!nrow(ctr)) return(NULL)
      if (n_panels > 1L)
        ctr$.panel <- factor(ctr$.panel, levels = levels(d$.panel))
      cd_label_layer(ctr, show = TRUE, size = if (n_panels > 1L) 3.2 else 4.2)
    }

    drop_small <- function(d, col = "Group") {
      n <- as.integer(input$mincells %|% 20L)
      sz <- table(d[[col]])
      d <- d[as.character(d[[col]]) %in% names(sz)[sz >= n], , drop = FALSE]
      d[[col]] <- droplevels(factor(d[[col]]))
      attr(d, "skipped") <- sum(sz < n)
      attr(d, "floor") <- n
      d
    }
    small_note <- function(d) {
      k <- attr(d, "skipped") %||% 0L
      if (k < 1L) "" else sprintf(
        " %d group(s) under %d cells are not drawn.", k, attr(d, "floor"))
    }

    build_featviolin <- function(f = NULL, what = "The target violin") {
      ph <- need_emb(what); if (!is.null(ph)) return(ph)
      cd <- shared$cd
      f <- f %||% input$feature
      v <- if (is.null(f)) NULL else .fvec(cd, f)
      if (is.null(v)) return(cd_placeholder("Pick a target."))
      g <- .cd_group_vec(cd, input$group %|% "Cluster")
      if (is.null(g)) return(cd_placeholder("That grouping is unavailable."))
      well <- as.character(cd$dt$Well[cd$emb$cells])
      d <- data.frame(Value = v, Group = g, Well = well,
                      stringsAsFactors = FALSE)
      d <- drop_small(d[!is.na(d$Group), , drop = FALSE])
      if (!nrow(d)) return(cd_placeholder(paste(
        "No group reaches the minimum cell count. Lower it and re-run.")))
      # A condition is a property of the well, so it reaches this frame
      # by join rather than being in it.
      sp <- cd_split_apply(cd_attach_split(cd, d, split_by()), split_by())
      d <- sp$d
      i <- .cd_thin(nrow(d), PLOT_MAX_CELLS)
      # Well means on top of the cell distribution: if the well points
      # within a group are as spread as the group means are apart, the
      # difference is a plate effect and the violins are misleading.
      # The panel is carried into the aggregation so a well's mean is
      # drawn in its own panel.
      wm <- data.table::as.data.table(d)[
        , .(Value = mean(Value)),
        by = c("Group", "Well", if (sp$n > 1L) ".panel")]
      p <- ggplot(d[i, , drop = FALSE], aes(Group, Value)) +
        cd_geom_violin(aes(fill = Group), scale = "width", colour = NA,
                    alpha = 0.55) +
        geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white",
                     colour = "grey25", linewidth = 0.3) +
        geom_point(data = wm, colour = "grey15", size = 1.4, alpha = 0.8,
                   position = position_jitter(width = 0.12, height = 0)) +
        cd_scale_fill(length(unique(d$Group)),
                      levels = sort(unique(as.character(d$Group))), cd = cd) +
        labs(x = NULL, y = "Normalized value", fill = NULL, title = .flab(f),
             caption = cd_wrap(paste(
               "Violins are cells; each dark point is one well's mean.",
               "Wells spread as wide as the groups are apart means the",
               "difference belongs to the plate, not to the group.",
               "Violins drawn on at most", cd_n(PLOT_MAX_CELLS), "cells;",
               "the well means use every cell.", small_note(d),
               sp$note), 110)) +
        cd_theme() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              legend.position = "none")
      cd_facet(p, sp$n)
    }

    # ---- 6. module figures ------------------------------------------
    build_setmap <- function(what = "The module panel") {
      ph <- need_markers(what); if (!is.null(ph)) return(ph)
      en <- shared$cd$enrich
      if (is.null(en) || !nrow(en))
        return(cd_placeholder(cd_wrap(paste(
          "No module has two or more of its targets among the tested",
          "features. Check the set names against the panel, or widen the",
          "assay selection."))))
      d <- data.table::as.data.table(en)
      d[, Lab := ifelse(nzchar(Label), Label, Set)]
      d[, Shift := MeanAUC - RestAUC]
      d[, Sig := !is.na(padj) & padj <= (input$alpha %|% 0.05)]
      lv <- d[, .(m = mean(Shift)), by = Lab]
      data.table::setorder(lv, m)
      d[, Lab := factor(Lab, levels = lv$Lab)]
      ggplot(d, aes(Group, Lab)) +
        geom_point(aes(size = Size, colour = Shift)) +
        geom_point(data = d[Sig == TRUE], shape = 21, colour = "grey10",
                   aes(size = Size), stroke = 0.5, fill = NA) +
        scale_size_area(max_size = 7) +
        scale_colour_gradient2(low = "#2166AC", mid = "grey88",
                               high = "#B2182B", midpoint = 0) +
        labs(x = NULL, y = NULL, size = "Targets\nin module",
             colour = "Mean AUC\nabove panel",
             caption = cd_wrap(paste(
               "Colour is how far the module's targets sit above the rest",
               "of the panel in that group -- a competitive shift, not an",
               "over-representation. A ringed dot passes the adjusted",
               "cut-off. Module size is drawn because a two-target module",
               "shifts easily and means little."), 110)) +
        cd_theme() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
    }

    build_scoremap <- function(s = NULL, what = "The module map") {
      ph <- need_scores(what); if (!is.null(ph)) return(ph)
      cd <- shared$cd; S <- cd$scores
      s <- s %||% input$set
      if (is.null(s) || !s %in% colnames(S))
        s <- colnames(S)[1]
      d <- cd_emb_df(cd)
      i <- .cd_thin(nrow(d), PLOT_MAX_CELLS)
      d <- d[i, , drop = FALSE]; d$Score <- S[i, s]
      sp <- cd_split_apply(d, split_by())
      d <- sp$d
      data.table::setorderv(d, "Score")
      lab <- (attr(S, "labels") %||% stats::setNames(s, s))[[s]]
      # One score scale across the panels: a module score is a rank
      # inside a feature universe, and rescaling it per panel would make
      # the same colour mean a different rank in each.
      p <- ggplot(d, aes(dim1, dim2)) +
        cd_geom_point(nrow(d), size = if (sp$n > 1L) 0.35 else 0.5,
                      alpha = 0.9, mapping = aes(colour = Score)) +
        cd_scale_c("magma", limits = range(d$Score, na.rm = TRUE))
      p <- p + map_labels(d, sp$n)
      cd_facet(p, sp$n) +
        labs(x = NULL, y = NULL, colour = NULL,
             title = if (nzchar(lab)) lab else s,
             caption = cd_wrap(paste(sprintf(paste(
               "%s score over %d target(s), per cell, on at most %s cells."),
               if (identical(attr(S, "method"), "ucell"))
                 "Rank-based" else "Control-corrected z",
               (attr(S, "sizes") %||% stats::setNames(NA, s))[[s]],
               cd_n(PLOT_MAX_CELLS)), sp$note), 100)) +
        cd_theme() +
        theme(axis.text = element_blank(), axis.ticks = element_blank())
    }

    # The whole scoring run on one page. Module scores live on different
    # scales -- a four-target set and a forty-target set do not produce
    # comparable numbers -- so the fill is each module's mean standardised
    # across groups. That makes the comparison within a row honest and
    # between rows meaningless, which is what the caption says.
    build_scoreheat <- function(what = "The module overview") {
      ph <- need_scores(what); if (!is.null(ph)) return(ph)
      cd <- shared$cd
      d <- cd$score_summary
      if (is.null(d) || !nrow(d))
        return(cd_placeholder("Score the modules to fill this in."))
      d <- data.table::copy(d)
      d[, Z := {
        s <- stats::sd(Mean)
        if (!is.finite(s) || s == 0) rep(0, .N) else (Mean - mean(Mean)) / s
      }, by = Set]
      d[, Row := ifelse(nzchar(Label), Label, Set)]
      # Order rows by where their strongest group sits, so the diagonal
      # structure is visible instead of alphabetical noise.
      ord <- d[, .(k = Group[which.max(Z)], z = max(Z)), by = Row]
      data.table::setorder(ord, k, -z)
      d[, Row := factor(Row, levels = rev(ord$Row))]
      lim <- max(abs(d$Z), na.rm = TRUE)
      ggplot(d, aes(Group, Row, fill = Z)) +
        geom_tile(colour = "white", linewidth = 0.4) +
        geom_text(aes(label = sprintf("%.2f", Mean)), size = 2.7,
                  colour = ifelse(abs(d$Z) > 0.75 * lim, "white", "grey20")) +
        scale_fill_gradient2(low = COL_SIG_DOWN, mid = "white",
                             high = COL_SIG_UP, midpoint = 0,
                             limits = c(-lim, lim)) +
        labs(x = NULL, y = NULL, fill = "z across\ngroups",
             title = sprintf("%d module(s), %d group(s)",
                             data.table::uniqueN(d$Set),
                             data.table::uniqueN(d$Group)),
             caption = cd_wrap(paste(
               "Colour is each module's mean score standardised across",
               "groups; the printed number is the raw mean, which is the",
               "one to quote. Rows are comparable left to right, not top",
               "to bottom -- a big set and a small set do not share a",
               "scale. Well-level spread is in the table below.",
               if ((attr(d, "skipped") %||% 0L) > 0L) sprintf(
                 "%d group(s) under %d cells are left out.",
                 attr(d, "skipped"), attr(d, "min_cells")) else ""), 120)) +
        cd_theme() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              panel.grid = element_blank())
    }

    build_scoreviolin <- function(s = NULL, what = "The module violin") {
      ph <- need_scores(what); if (!is.null(ph)) return(ph)
      cd <- shared$cd; S <- cd$scores
      s <- s %||% input$set
      if (is.null(s) || !s %in% colnames(S)) s <- colnames(S)[1]
      g <- .cd_group_vec(cd, input$group %|% "Cluster")
      if (is.null(g)) return(cd_placeholder("That grouping is unavailable."))
      well <- as.character(cd$dt$Well[cd$emb$cells])
      d <- data.frame(Score = S[, s], Group = g, Well = well,
                      stringsAsFactors = FALSE)
      d <- drop_small(d[!is.na(d$Group), , drop = FALSE])
      if (!nrow(d)) return(cd_placeholder(paste(
        "No group reaches the minimum cell count. Lower it and re-run.")))
      sp <- cd_split_apply(cd_attach_split(cd, d, split_by()), split_by())
      d <- sp$d
      i <- .cd_thin(nrow(d), PLOT_MAX_CELLS)
      wm <- data.table::as.data.table(d)[
        , .(Score = mean(Score)),
        by = c("Group", "Well", if (sp$n > 1L) ".panel")]
      lab <- (attr(S, "labels") %||% stats::setNames(s, s))[[s]]
      p <- ggplot(d[i, , drop = FALSE], aes(Group, Score)) +
        cd_geom_violin(aes(fill = Group), scale = "width", colour = NA,
                    alpha = 0.55) +
        geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white",
                     colour = "grey25", linewidth = 0.3) +
        geom_point(data = wm, colour = "grey15", size = 1.4, alpha = 0.8,
                   position = position_jitter(width = 0.12, height = 0)) +
        cd_scale_fill(length(unique(d$Group)),
                      levels = sort(unique(as.character(d$Group))), cd = cd) +
        labs(x = NULL, y = "Module score", fill = NULL,
             title = if (nzchar(lab)) lab else s,
             caption = cd_wrap(paste(
               "Violins are cells; each dark point is one well's mean. The",
               "same reading as the target violin: a between-group",
               "difference smaller than the within-group well spread is a",
               "plate effect. The table beside it gives both numbers.",
               small_note(d), sp$note),
               110)) +
        cd_theme() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              legend.position = "none")
      cd_facet(p, sp$n)
    }

    # ---- 7. wiring --------------------------------------------------
    plotBoxServer("markermap", function()
      cd_try_plot(build_markermap(input$view %|% "heat"),
                  "The marker panel"), registry, "markers_panel")
    plotBoxServer("volcano", function()
      cd_try_plot(build_volcano(input$focus), "The volcano"),
      registry, "markers_volcano")
    plotBoxServer("featmap", function()
      cd_try_plot(build_featmap(input$feature), "The target map"),
      registry, "markers_target_umap")
    plotBoxServer("featviolin", function()
      cd_try_plot(build_featviolin(input$feature), "The target violin"),
      registry, "markers_target_violin")
    plotBoxServer("setmap", function()
      cd_try_plot(build_setmap(), "The module panel"),
      registry, "modules_enrichment")
    plotBoxServer("scoremap", function()
      cd_try_plot(build_scoremap(input$set), "The module map"),
      registry, "modules_score_umap")
    plotBoxServer("scoreviolin", function()
      cd_try_plot(build_scoreviolin(input$set), "The module violin"),
      registry, "modules_score_violin")
    plotBoxServer("scoreheat", function()
      cd_try_plot(build_scoreheat(), "The module overview"),
      registry, "module_scores")

    # Per-assay marker tables in the bulk export. One table per assay is
    # what a reader wants beside a protein or a morphology figure, and
    # the combined table stays on the page for filtering.
    observe({
      cd <- shared$cd
      if (!cd_has_markers(cd)) return()
      mk <- cd$markers
      isolate(for (a in unique(sub(":.*$", "", mk$Feature))) local({
        aa <- a
        nm <- paste0("markers_", aa)
        registry$tables[[nm]] <- function() {
          d <- shared$cd$markers
          if (is.null(d)) return(NULL)
          d[sub(":.*$", "", d$Feature) == aa]
        }
        registry$table_pages[[nm]] <- .page_of(session)
      }))
    })

    # Every view of the marker panel goes into the bulk export, not just
    # whichever one the dropdown was left on.
    observe({
      register_view_variants(registry, session, "markers_panel",
        function(v) cd_try_plot(build_markermap(v), "The marker panel"),
        CD_MARKER_VIEWS)
    })

    # One volcano per group, and one map and violin per module: the
    # export should carry the whole page, not the current selection.
    observe({
      mk <- shared$cd$markers
      if (is.null(mk)) return()
      g <- unique(mk$Group)
      register_view_variants(registry, session, "markers_volcano",
        function(v) cd_try_plot(build_volcano(v), "The volcano"),
        stats::setNames(g, g))
    })
    observe({
      S <- shared$cd$scores
      if (is.null(S)) return()
      v <- stats::setNames(colnames(S), colnames(S))
      register_view_variants(registry, session, "modules_score_umap",
        function(x) cd_try_plot(build_scoremap(x), "The module map"), v)
      register_view_variants(registry, session, "modules_score_violin",
        function(x) cd_try_plot(build_scoreviolin(x), "The module violin"), v)
    })

    tableBoxServer("markertab", function() {
      mk <- shared$cd$markers
      if (is.null(mk)) return(NULL)
      d <- data.table::as.data.table(mk)
      # Cells is the group's own count. This column was `n`, which no
      # marker table has: data.table found a function of that name in the
      # enclosing scope and the export wrote "<function>" in every row.
      cl <- shared$cd$cls
      d[, .(Group, Assay = unname(CD_ASSAY_LABELS[cl$class[match(sub("^[a-z]+:", "", Feature), cl$col)]]),
            Target = .flabs(Feature),
            AUC = round(AUC, 3), Delta = signif(Delta, 3),
            `Cells above median` = round(PctAbove, 3),
            `Outside` = round(PctAboveRest, 3),
            Cells = Cells, Wells, `Well delta` = signif(DeltaWell, 3),
            p = signif(p, 3), padj = signif(padj, 3))]
    }, registry, "marker_statistics")

    tableBoxServer("enrichtab", function() {
      en <- shared$cd$enrich
      if (is.null(en)) return(NULL)
      d <- data.table::as.data.table(en)
      d[, .(Group, Module = ifelse(nzchar(Label), Label, Set), Size,
            `Mean AUC` = round(MeanAUC, 3),
            `Rest of panel` = round(RestAUC, 3),
            Shift = round(MeanAUC - RestAUC, 3),
            `Significant targets` = nSig,
            p = signif(p, 3), padj = signif(padj, 3),
            `p Fisher` = signif(pFisher, 3))]
    }, registry, "module_enrichment")

    tableBoxServer("scoretab", function() {
      ss <- shared$cd$score_summary
      if (is.null(ss)) return(NULL)
      d <- data.table::as.data.table(ss)
      d[, .(Module = ifelse(nzchar(Label), Label, Set), Size, Group,
            Mean = signif(Mean, 3), Median = signif(Median, 3),
            `SD cells` = signif(SDCells, 3),
            `SD wells` = signif(SDWells, 3),
            `Plate risk` = ifelse(is.na(SDWells) | SDWells == 0, "",
                                  ifelse(SDWells > abs(Mean), "high", "")),
            Cells)]
    }, registry, "module_scores")
  })
}

