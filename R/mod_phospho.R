# =====================================================================
# TetonFlow :: R/mod_phospho.R
#
# Phospho signalling: the ratio assay, its contrast, and where in the
# population the signal sits.
#
# The page makes three things impossible to miss, because each of them
# is a way to read this assay wrongly:
#
#   1. The ratio is built at the well, not the cell. Per-cell counts
#      here run at a median of 1-2 with a large zero fraction, so a
#      per-cell phospho:total ratio is undefined or quantised. Every
#      caption says the unit is the well.
#   2. A ratio only cancels staining efficiency when both members were
#      stained together. A pair that reached across batches for its
#      total is marked, on the figure and in the table.
#   3. A partial pair normalises a multi-protein phospho reagent by one
#      total (phosS100-JunD_phosS73-cJun over JunD alone). Informative,
#      but not the clean pair it resembles, so it is labelled.
#
# Nuclear translocation is offered as its own mode rather than folded
# into activity: nuclear phospho over whole-cell phospho for the same
# site says where the phosphorylated protein went, which for a
# transcription factor is the half of the signal an activity ratio
# cannot see.
# =====================================================================

phosphoUI <- function(id) {
  ns <- NS(id)
  tagList(

    # ---- 1. controls ------------------------------------------------
    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Contrast",
          uiOutput(ns("factor_pick")),
          fluidRow(column(6, uiOutput(ns("ref_pick"))),
                   column(6, uiOutput(ns("alt_pick")))),
          radioButtons(ns("mode"), "Readout",
                       choices = c("Activity: phospho / total" = "activity",
                                   "Translocation: nuclear / whole-cell"
                                     = "translocation"),
                       selected = "activity"),
          div(class = "cd-note",
              cd_wrap(paste(
                "Activity divides the phosphorylated signal by the total",
                "protein, so a rise means a larger phosphorylated share",
                "and not simply more protein. Translocation divides the",
                "nuclear phospho signal by the whole-cell one for the",
                "same site: it answers where the phosphorylated protein",
                "is, which for a transcription factor is the question."),
                110)),
          radioButtons(ns("compartment"), "Compartment (activity)",
                       choices = cd_compartment_choices(),
                       selected = "cell"),
          div(class = "cd-small cd-dim", style = "margin:-6px 0 8px 0;",
              "Cytoplasm is whole cell minus nucleus, per cell, for both the",
              "phospho and the total signal; translocation always compares the",
              "nucleus with the whole cell."),
          cd_run_button(ns("go"), "Test ratios"),
          uiOutput(ns("run_note"))),

      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Pairing",
          checkboxGroupInput(ns("match"), "Pairs to include",
                             choices = c("Exact (same protein set)" = "exact",
                                         "Partial (overlapping set)" = "partial"),
                             selected = c("exact", "partial")),
          div(class = "cd-note",
              cd_wrap(paste(
                "A partial pair is a multi-site or multi-paralogue",
                "phospho reagent whose total partner covers only part of",
                "it. The ratio still moves with phosphorylation, but its",
                "denominator is not the same molecule set, so it is",
                "labelled wherever it appears rather than mixed in",
                "silently."), 110)),
          numericInput(ns("minwell"), "Min cells per well",
                       value = CD_DE_MIN_WELL, min = 10, max = 5000,
                       step = 10),
          div(class = "cd-note",
              cd_wrap(paste(
                "The replicate is the well, as on the differential page.",
                "A well under the floor is dropped from the design, not",
                "down-weighted."), 110)),
          uiOutput(ns("pair_note"))),

      box(width = 4, status = "info", solidHeader = TRUE,
          title = "Reporting",
          fluidRow(
            column(6, numericInput(ns("alpha"), "FDR", value = 0.05,
                                   min = 0.001, max = 0.5, step = 0.01)),
            column(6, numericInput(ns("floor"), "log2 ratio-change floor",
                                   value = 0.25, min = 0, max = 4,
                                   step = 0.05))),
          div(class = "cd-note",
              cd_wrap(paste(
                "Significance is the FDR; the floor is reported as the",
                "PassesFloor column and drawn as guides, never applied.",
                "A ratio of two channels on the same panel compresses",
                "harder than either channel alone, so an effect-size cut",
                "here removes real signalling before it removes noise."),
                110)),
          numericInput(ns("topn"), "Pairs in the heatmap",
                       value = 12, min = 3, max = 50, step = 1),
          uiOutput(ns("target_pick")))),

    # ---- 2. figures -------------------------------------------------
    fluidRow(
      plotBoxUI(ns("activity"), "Signalling activity, well by well",
                height = 520, width = 7),
      plotBoxUI(ns("effect"), "Ratio change per pair", height = 520,
                width = 5)),

    fluidRow(
      plotBoxUI(ns("wells"), "One pair, both channels, every well",
                height = 470, width = 5),
      plotBoxUI(ns("cluster"), "Which cluster carries it", height = 470,
                width = 7)),

    fluidRow(
      plotBoxUI(ns("translocation"), "Nuclear share of the phospho signal",
                height = 470, width = 12)),

    # ---- 3. tables --------------------------------------------------
    fluidRow(
      tableBoxUI(ns("stattab"), "Phospho contrasts", width = 7),
      tableBoxUI(ns("pairtab"), "Matched pairs", width = 5)),
    fluidRow(tableBoxUI(ns("ratiotab"), "Well ratios", width = 12))
  )
}

phosphoServer <- function(id, shared, registry, goto = NULL) {
  moduleServer(id, function(input, output, session) {
    # The compartments this run has: offered once per load.
    observeEvent(shared$cd$loaded_at, {
      ch <- cd_compartment_choices(shared$cd, "phospho")
      sel <- input$compartment %|% "cell"
      updateRadioButtons(session, "compartment", choices = ch,
                         selected = if (sel %in% ch) sel else "cell")
    }, ignoreNULL = TRUE)

    ns <- session$ns

    minwell <- reactive(as.integer(input$minwell %|% CD_DE_MIN_WELL))
    topn    <- reactive(as.integer(input$topn %|% 12L))
    mode    <- reactive(input$mode %|% "activity")
    compart <- reactive(if (identical(mode(), "translocation")) "cell"
                        else input$compartment %|% "cell")
    matchq  <- reactive({
      m <- input$match
      if (is.null(m) || !length(m)) "exact" else m
    })

    NEED_RUN <- cd_wrap(paste("Pick a baseline and a comparison group,",
                              "then press Test ratios."), 44)

    pairs_now <- reactive({
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt)) return(NULL)
      p <- try(cd_phospho_usable(cd, compart(), matchq()), silent = TRUE)
      if (inherits(p, "try-error")) NULL else p
    })

    # ---- pickers, built from the run --------------------------------
    output$factor_pick <- renderUI({
      cd <- shared$cd
      f <- if (is.null(cd) || is.null(cd$dt)) character(0)
           else cd_de_factors(cd, minwell())
      if (!length(f))
        return(div(class = "cd-note cd-warn",
                   cd_wrap(paste(
                     "No well-level column has two levels with two usable",
                     "wells each, so no ratio contrast can be tested with",
                     "the well as the replicate."), 110)))
      pref <- intersect(CD_DE_FACTOR_ORDER, unname(f))
      selectInput(ns("group"), "Compare wells by", choices = f,
                  selected = if (length(pref)) pref[[1L]] else unname(f)[[1L]])
    })

    lv <- reactive({
      cd <- shared$cd; g <- input$group
      if (is.null(cd) || is.null(g) || !nzchar(g)) character(0)
      else cd_de_levels(cd, g, minwell())
    })

    output$ref_pick <- renderUI({
      l <- lv(); if (!length(l)) return(NULL)
      selectInput(ns("ref"), "Baseline", choices = l, selected = l[[1L]])
    })
    output$alt_pick <- renderUI({
      l <- lv(); if (!length(l)) return(NULL)
      selectInput(ns("alt"), "Compared with", choices = l,
                  selected = l[[length(l)]])
    })

    output$target_pick <- renderUI({
      p <- pairs_now()
      if (is.null(p) || !nrow(p)) return(NULL)
      ch <- stats::setNames(p$phospho_col, p$Label)
      ph <- ph_or_null()
      sel <- if (!is.null(ph) && nrow(ph$table)) ph$table$Feature[[1L]]
             else ch[[1L]]
      selectInput(ns("target"), "Pair to show well by well",
                  choices = ch, selected = sel)
    })

    output$pair_note <- renderUI({
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt)) return(NULL)
      p <- pairs_now()
      if (is.null(p) || !nrow(p))
        return(div(class = "cd-note cd-warn",
                   cd_wrap(paste(
                     "This panel carries no matched phospho/total pair in",
                     "the selected compartment, so there is no ratio to",
                     "test. Ticking partial pairs may recover a",
                     "multi-site reagent."), 110)))
      xb <- sum(p$cross_batch, na.rm = TRUE)
      pt <- sum(p$match == "partial")
      div(class = "cd-note",
          cd_wrap(sprintf(paste(
            "%d pair%s across %d protein%s.%s%s"),
            nrow(p), if (nrow(p) == 1) "" else "s",
            length(unique(p$protein)),
            if (length(unique(p$protein)) == 1) "" else "s",
            if (pt) sprintf(" %d partial.", pt) else "",
            if (xb) sprintf(paste(
              " %d pair%s had to take its total from another staining",
              "batch, so that ratio does not cancel staining efficiency",
              "and is marked on every figure."), xb,
              if (xb == 1) "" else "s")
            else " Every pair was stained in one batch, so the ratio cancels that well's staining efficiency."),
            110))
    })

    output$run_note <- renderUI({
      ph <- ph_or_null()
      if (is.null(ph)) return(NULL)
      div(class = "cd-note",
          cd_wrap(sprintf("%s vs %s on %d wells: %s", ph$meta$alt,
                          ph$meta$ref, ph$meta$wells,
                          cd_phospho_phrase(ph$table)), 110))
    })

    # ---- the run ----------------------------------------------------
    observeEvent(input$go, {
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt)) {
        mark_failed(session, "no run is loaded")
        cd_notify("Load a run before testing ratios.", "error"); return()
      }
      # The pickers' own defaults until the browser has reported them
      # (cd_picked), as the DE page does: the pickers are drawn by the
      # server, so a click straight after the tab opens arrives first. It
      # used to return without a word -- nothing ran, and the click was
      # recorded as completed in 0.01 s (headless Firefox, 2026-10-09).
      f <- cd_de_factors(cd, minwell())
      pref <- intersect(CD_DE_FACTOR_ORDER, unname(f))
      g <- cd_picked(input, "group", if (length(pref)) pref[[1L]] else if (length(f)) unname(f)[[1L]])
      l <- if (is.null(g) || !nzchar(g)) character(0) else cd_de_levels(cd, g, minwell())
      ref <- cd_picked(input, "ref", if (length(l)) l[[1L]])
      alt <- cd_picked(input, "alt", if (length(l)) l[[length(l)]])
      if (length(l) && !is.null(ref) && !ref %in% l) ref <- l[[1L]]
      if (length(l) && !is.null(alt) && !alt %in% l) alt <- l[[length(l)]]
      if (is.null(g) || is.null(ref) || is.null(alt)) {
        mark_failed(session, "no contrast can be formed: no well-level column has two usable levels")
        cd_notify("No contrast can be tested on this run.", "error"); return()
      }
      if (identical(ref, alt)) {
        mark_failed(session, "the two sides are the same group")
        cd_notify("Pick two different groups to compare.", "warning")
        return()
      }
      out <- withProgress(message = cd_progress_msg("phospho", "Phospho ratios"), value = 0.05, {
        with_runlog(shared, tryCatch({
          tb <- cd_phospho_contrast(
            cd, group = g, ref = ref, alt = alt,
            compartment = compart(), mode = mode(),
            min_cells = minwell(), match = matchq(),
            floor = input$floor %|% 0.25,
            progress = function(msg) {
              incProgress(0.2, detail = msg)
              runlog_note(shared, msg, level = "PHOS")
            })
          list(table = tb, pb = attr(tb, "pb"),
               meta = list(group = g, ref = ref, alt = alt,
                           mode = mode(), compartment = compart(),
                           wells = attr(tb, "wells"),
                           fit = attr(tb, "fit"),
                           engine = attr(tb, "engine"),
                           floor = attr(tb, "floor"),
                           cross_batch = attr(tb, "cross_batch"),
                           partial = attr(tb, "partial")))
        }, error = function(e) e))
      })
      if (inherits(out, "error")) {
        mark_failed(session, conditionMessage(out))
        runlog_note(shared, paste("phospho failed:", conditionMessage(out)),
                    level = "FAIL")
        cd_notify(paste("Phospho contrast failed:", conditionMessage(out)),
                  "error")
        return()
      }
      al <- input$alpha %|% 0.05
      nsig <- sum(out$table$FDR <= al, na.rm = TRUE)
      cd$phospho <- out
      cd <- stage_mark(cd, "phospho", detail = sprintf(
        "%s: %s vs %s on %d wells, %d of %d pairs at FDR <= %s",
        out$meta$mode, alt, ref, out$meta$wells, nsig, nrow(out$table),
        format(al)))
      shared$cd <- cd

      # One CSV per contrast, so a second readout does not overwrite the
      # first one's export.
      isolate(local({
        snap <- data.table::copy(out$table)
        nm <- paste0("phospho_", gsub("^_+|_+$", "", gsub(
          "[^A-Za-z0-9]+", "_", sprintf("%s %s vs %s", out$meta$mode,
                                        alt, ref))))
        registry$tables[[nm]] <- function() snap
        registry$table_pages[[nm]] <- .page_of(session)
      }))
    })

    ph_or_null <- reactive({
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$phospho)) return(NULL)
      p <- cd$phospho
      if (is.null(p$table) || !nrow(p$table)) return(NULL)
      p
    })

    wgroups <- function(ph, wells) {
      cd <- shared$cd
      des <- cd_well_design(cd, minwell())
      as.character(des[[ph$meta$group]])[
        match(as.character(wells), as.character(des$Well))]
    }
    mark <- function(tb) {
      # one label, so a cross-batch or partial pair is never read as a
      # clean one just because the figure had no room for a legend
      ifelse(tb$CrossBatch, paste0(tb$Label, " \u2020"),
             ifelse(tb$Match == "partial", paste0(tb$Label, " *"),
                    tb$Label))
    }
    FOOT <- paste("* partial pair: the total covers only part of the",
                  "phospho reagent.  \u2020 cross-batch pair: the ratio",
                  "does not cancel staining efficiency.")

    # ---- figures ----------------------------------------------------
    # The heatmap shows the ratio CHANGE against the baseline group in
    # log2 units, not a z-score. A ratio already cancels well depth and
    # staining efficiency, so unlike a count assay it needs no
    # standardising, and keeping the units means the colour carries the
    # effect size the table reports.
    build_activity <- function() {
      ph <- ph_or_null()
      if (is.null(ph)) return(cd_placeholder(NEED_RUN))
      pb <- ph$pb; tb <- ph$table[is.finite(ph$table$FDR), ]
      if (!nrow(tb)) return(cd_placeholder(cd_wrap(paste(
        "No pair returned a usable p-value, so there is no ranking to",
        "take the top pairs from."), 44)))
      tb <- tb[order(tb$FDR), ]
      tb <- tb[seq_len(min(nrow(tb), max(3L, topn()))), ]
      j <- match(tb$Feature, rownames(pb$mat))
      d <- do.call(rbind, lapply(seq_along(j), function(i) {
        v <- as.numeric(pb$mat[j[i], ])
        data.frame(Label = mark(tb)[i], Well = colnames(pb$mat),
                   Ratio = v, stringsAsFactors = FALSE)
      }))
      d$Group <- wgroups(ph, d$Well)
      base <- tapply(d$Ratio[d$Group == ph$meta$ref],
                     d$Label[d$Group == ph$meta$ref], mean, na.rm = TRUE)
      d$Delta <- d$Ratio - as.numeric(base[d$Label])
      d$Label <- factor(d$Label, levels = rev(unique(mark(tb))))
      d$Well <- factor(d$Well, levels = sort_clusters(unique(d$Well)))
      # sort_clusters, not the alphabetical default: facet strips read
      # left to right, so a time course must be in time order or the
      # baseline lands second (IL_0.5r before IL_0hr)
      d$Group <- factor(d$Group, levels = sort_clusters(unique(d$Group)))
      lim <- max(abs(d$Delta), na.rm = TRUE)
      if (!is.finite(lim) || lim <= 0) lim <- 1
      ggplot2::ggplot(d, ggplot2::aes(Well, Label, fill = Delta)) +
        ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
        ggplot2::scale_fill_gradient2(
          low = COL_SIG_DOWN, mid = "white", high = COL_SIG_UP,
          midpoint = 0, limits = c(-lim, lim),
          name = sprintf("log2 change\nvs %s", ph$meta$ref)) +
        ggplot2::facet_grid(~ Group, scales = "free_x", space = "free_x") +
        ggplot2::labs(
          x = NULL, y = NULL,
          title = sprintf("Top %d pair%s by FDR, %s ratio per well",
                          nrow(tb), if (nrow(tb) == 1) "" else "s",
                          if (identical(ph$meta$mode, "translocation"))
                            "nuclear share" else "phospho/total"),
          caption = cd_wrap(paste(
            "One tile is one well's log2 ratio, shown as the change from",
            "the baseline group's mean for that pair, so the colour is in",
            "the same units as the table's fold change and not a z-score:",
            "a ratio already cancels well depth, so there is nothing to",
            "standardise away. Replicate wells of one group landing on",
            "opposite sides of white is a call the design does not",
            "support.", FOOT), 110)) +
        cd_theme() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(
          angle = 90, hjust = 1, vjust = 0.5, size = 7))
    }

    build_effect <- function() {
      ph <- ph_or_null()
      if (is.null(ph)) return(cd_placeholder(NEED_RUN))
      tb <- ph$table[is.finite(ph$table$log2FC), ]
      if (!nrow(tb)) return(cd_placeholder(cd_wrap(
        "No pair returned a usable estimate.", 44)))
      al <- input$alpha %|% 0.05
      fl <- input$floor %|% 0.25
      d <- data.frame(Label = mark(tb), log2FC = tb$log2FC,
                      SE = tb$SE %|% NA_real_, FDR = tb$FDR,
                      stringsAsFactors = FALSE)
      d$Call <- ifelse(is.na(d$FDR) | d$FDR > al, "not significant",
                       ifelse(d$log2FC > 0, "up", "down"))
      d$Label <- factor(d$Label, levels = d$Label[order(d$log2FC)])
      p <- ggplot2::ggplot(d, ggplot2::aes(log2FC, Label, colour = Call)) +
        ggplot2::geom_vline(xintercept = 0, colour = "grey40",
                            linewidth = 0.4)
      if (fl > 0)
        p <- p + ggplot2::geom_vline(xintercept = c(-fl, fl), linetype = 2,
                                     colour = "grey65", linewidth = 0.35)
      if (any(is.finite(d$SE)))
        # orientation = "y", not geom_errorbarh(): the horizontal
        # geom is deprecated from ggplot2 4.0
        p <- p + ggplot2::geom_errorbar(
          ggplot2::aes(xmin = log2FC - SE, xmax = log2FC + SE),
          orientation = "y", width = 0, linewidth = 0.5, na.rm = TRUE)
      p +
        ggplot2::geom_point(size = 2.6) +
        ggplot2::scale_colour_manual(
          values = c("up" = COL_SIG_UP, "down" = COL_SIG_DOWN,
                     "not significant" = "grey60"), name = NULL) +
        ggplot2::labs(
          x = sprintf("log2 ratio change, %s vs %s", ph$meta$alt,
                      ph$meta$ref),
          y = NULL,
          title = "Change in the phosphorylated share, every pair",
          subtitle = sprintf("%s; bars are one standard error",
                             ph$meta$fit),
          caption = cd_wrap(paste(
            "Every tested pair is shown, ordered by effect and coloured",
            "by FDR. The dashed guides are the reported floor: a pair",
            "inside them can still be significant, and on a two-antibody",
            "ratio it usually is, because dividing one panel channel by",
            "another compresses the change further than either channel",
            "alone.", FOOT), 110)) +
        cd_theme()
    }

    # Why a pair moved, not just that it did: a ratio can rise because
    # the phospho channel rose or because the total fell, and only one
    # of those is signalling.
    build_wells <- function() {
      ph <- ph_or_null()
      if (is.null(ph)) return(cd_placeholder(NEED_RUN))
      pb <- ph$pb
      f <- input$target %|% rownames(pb$mat)[1L]
      j <- match(f, rownames(pb$mat))
      if (is.na(j)) return(cd_placeholder(cd_wrap(paste(
        "That pair is not in the tested set. Pick another, or re-run",
        "with partial pairs included."), 44)))
      lab <- pb$labels[j]
      w <- colnames(pb$mat)
      nm <- if (identical(ph$meta$mode, "translocation"))
        c("nuclear phospho", "whole-cell phospho") else
        c("phospho", "total protein")
      d <- rbind(
        data.frame(Well = w, Channel = nm[1], Value = pb$num_sum[j, ]),
        data.frame(Well = w, Channel = nm[2], Value = pb$den_sum[j, ]),
        data.frame(Well = w, Channel = "log2 ratio", Value = pb$mat[j, ]))
      d$Group <- wgroups(ph, d$Well)
      d$Group <- factor(d$Group, levels = sort_clusters(unique(d$Group)))
      d$Well <- factor(d$Well, levels = sort_clusters(w))
      d$Channel <- factor(d$Channel, levels = c(nm, "log2 ratio"))
      ggplot2::ggplot(d, ggplot2::aes(Well, Value, fill = Group)) +
        ggplot2::geom_col(width = 0.75) +
        ggplot2::facet_wrap(~ Channel, ncol = 1L, scales = "free_y") +
        ggplot2::labs(
          x = NULL, y = NULL, fill = NULL,
          title = cd_wrap(sprintf("%s, well by well", lab), 44),
          caption = cd_wrap(paste(
            "The two channels behind the ratio are drawn above it, on",
            "their own scales. This is the panel that separates",
            "signalling from an artefact: a ratio that rose because the",
            "phospho sum rose is activation, and one that rose because",
            "the total fell is a loss of protein or of staining, which",
            "the ratio alone cannot tell apart."), 110)) +
        cd_theme() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(
          angle = 90, hjust = 1, vjust = 0.5, size = 7),
          legend.position = "top")
    }

    build_cluster <- function() {
      cd <- shared$cd
      ph <- ph_or_null()
      if (is.null(ph)) return(cd_placeholder(NEED_RUN))
      if (!cd_has_emb(cd)) return(cd_placeholder(cd_wrap(paste(
        "Per-cluster activity needs clusters. Run the clustering tab,",
        "then come back."), 44)))
      f <- input$target %|% ph$table$Feature[[1L]]
      bc <- try(cd_phospho_by_cluster(
        cd, group = ph$meta$group, compartment = ph$meta$compartment,
        mode = ph$meta$mode, min_cells = minwell(),
        match = matchq(), features = f), silent = TRUE)
      if (inherits(bc, "try-error") || !nrow(bc))
        return(cd_placeholder(cd_wrap(sprintf(paste(
          "No cluster reaches the %d-cell floor with this pair, so there",
          "is nothing to aggregate."), CLUSTER_MIN_CELLS), 44)))
      bc <- bc[bc$Group %in% c(ph$meta$ref, ph$meta$alt), ]
      if (!nrow(bc)) return(cd_placeholder(cd_wrap(paste(
        "Neither group in this contrast has clustered cells.", 44))))
      bc$Group <- factor(as.character(bc$Group),
                         levels = c(ph$meta$ref, ph$meta$alt))
      bc$Cluster <- factor(as.character(bc$Cluster),
                           levels = sort_clusters(unique(as.character(
                             bc$Cluster))))
      sm <- attr(bc, "small") %|% 0L
      ggplot2::ggplot(bc, ggplot2::aes(Cluster, LogRatio, colour = Group)) +
        ggplot2::geom_hline(yintercept = 0, colour = "grey60",
                            linewidth = 0.35) +
        ggplot2::geom_point(ggplot2::aes(size = Cells),
                            position = ggplot2::position_dodge(width = 0.6),
                            alpha = 0.85) +
        ggplot2::stat_summary(fun = mean, geom = "crossbar", width = 0.5,
                              # no middle.linewidth: stat_summary sets only
                              # y, so ymin == ymax and the crossbar collapses
                              # to its middle line -- the box is never drawn
                              linewidth = 0.35,
                              position = ggplot2::position_dodge(width = 0.6),
                              show.legend = FALSE) +
        ggplot2::scale_size_area(max_size = 5, name = "cells") +
        ggplot2::labs(
          x = NULL, y = "log2 ratio",
          colour = NULL,
          title = cd_wrap(sprintf("%s by cluster",
                                  bc$Label[[1L]]), 44),
          subtitle = sprintf("one point per cluster and well, %d cluster%s",
                             length(unique(bc$Cluster)),
                             if (length(unique(bc$Cluster)) == 1) "" else "s"),
          caption = cd_wrap(paste(sprintf(paste(
            "One point is one cluster within one well, so the spread",
            "inside a group is between-well variation and not",
            "between-cell noise; the bar is the group mean. Clusters",
            "under %d cells are dropped (%d here) because a ratio of two",
            "small sums is dominated by its pseudocount."),
            attr(bc, "min_cluster") %|% CLUSTER_MIN_CELLS, sm),
            "A shift confined to one cluster is a subpopulation",
            "response that the whole-well ratio reports as a weak",
            "global one."), 110)) +
        cd_theme()
    }

    # Independent of the run gate and of the selected readout: this is
    # the translocation view, always available once a group is chosen.
    build_transloc <- function() {
      cd <- shared$cd
      g <- input$group
      if (is.null(cd) || is.null(cd$dt) || is.null(g) || !nzchar(g))
        return(cd_placeholder(cd_wrap(paste(
          "Pick a column to compare wells by; the nuclear share is then",
          "shown for every site measured in both compartments."), 44)))
      pb <- try(cd_phospho_pb(cd, "cell", "translocation",
                              minwell(), matchq()), silent = TRUE)
      if (inherits(pb, "try-error"))
        return(cd_placeholder(cd_wrap(paste(
          "No phospho site is measured in both the whole cell and the",
          "nucleus in this panel, so there is no translocation readout.",
          "The activity panels above are unaffected."), 44)))
      d <- do.call(rbind, lapply(seq_len(nrow(pb$mat)), function(i)
        data.frame(Label = pb$labels[i], Well = colnames(pb$mat),
                   Frac = 2^as.numeric(pb$mat[i, ]),
                   stringsAsFactors = FALSE)))
      des <- cd_well_design(cd, minwell())
      d$Group <- as.character(des[[g]])[match(d$Well, as.character(des$Well))]
      d <- d[!is.na(d$Group), ]
      if (!nrow(d)) return(cd_placeholder(cd_wrap(
        "No usable well carries a group label.", 44)))
      ord <- names(sort(tapply(d$Frac, d$Label, mean, na.rm = TRUE)))
      d$Label <- factor(d$Label, levels = ord)
      d$Group <- factor(d$Group, levels = sort_clusters(unique(d$Group)))
      ggplot2::ggplot(d, ggplot2::aes(Label, Frac, colour = Group)) +
        ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.6),
                            size = 2.2, alpha = 0.9) +
        ggplot2::scale_y_continuous(labels = scales::percent_format(1)) +
        ggplot2::coord_flip() +
        ggplot2::labs(
          x = NULL, y = "nuclear share of the phospho signal",
          colour = NULL,
          title = "Where the phosphorylated protein sits",
          caption = cd_wrap(paste(
            "Nuclear phospho signal over whole-cell phospho signal for",
            "the same site, one point per well. This is a location",
            "readout, not an activity one: a site can gain nuclear share",
            "without any change in how much of it is phosphorylated,",
            "which for a transcription factor is often the event of",
            "interest. Both sums come from one staining round, so the",
            "share is comparable across wells."), 110)) +
        cd_theme()
    }

    # ---- registration ----------------------------------------------
    plotBoxServer("activity", build_activity, registry, "phospho_activity")
    plotBoxServer("effect", build_effect, registry, "phospho_effect_sizes")
    plotBoxServer("wells", build_wells, registry, "phospho_pair_by_well")
    plotBoxServer("cluster", build_cluster, registry, "phospho_by_cluster")
    plotBoxServer("translocation", build_transloc, registry,
                  "phospho_translocation")

    tableBoxServer("stattab", function() {
      ph <- ph_or_null(); if (is.null(ph)) return(NULL)
      d <- data.table::copy(ph$table)
      for (k in c("log2FC", "SE", "Stat", "RatioRef", "RatioAlt", "BaseMean"))
        if (k %in% names(d)) data.table::set(d, j = k, value = round(d[[k]], 4))
      d
    }, registry, "phospho_contrasts")

    tableBoxServer("pairtab", function() {
      p <- pairs_now(); if (is.null(p) || !nrow(p)) return(NULL)
      data.table::as.data.table(p[, intersect(
        c("Label", "protein", "site", "phospho_col", "total_col", "match",
          "batch", "total_batch", "cross_batch", "compartment"),
        names(p)), drop = FALSE])
    }, registry, "phospho_pairs")

    tableBoxServer("ratiotab", function() {
      ph <- ph_or_null(); if (is.null(ph)) return(NULL)
      pb <- ph$pb
      d <- data.table::rbindlist(lapply(seq_len(nrow(pb$mat)), function(i)
        data.table::data.table(
          Label = pb$labels[i], Feature = rownames(pb$mat)[i],
          Well = colnames(pb$mat), Cells = pb$cells,
          NumSum = as.numeric(pb$num_sum[i, ]),
          DenSum = as.numeric(pb$den_sum[i, ]),
          LogRatio = round(as.numeric(pb$mat[i, ]), 4))))
      data.table::set(d, j = "Group", value = wgroups(ph, d$Well))
      d
    }, registry, "phospho_ratios")

    invisible(NULL)
  })
}
