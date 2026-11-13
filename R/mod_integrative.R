# =====================================================================
# TetonFlow :: R/mod_integrative.R
#
# Integrative analysis page: where two things the app computed
# separately are asked whether they agree.
#
# Every other analysis page owns one modality or one contrast. This one
# owns none of them, and that is the point -- each panel here needs two
# halves that live on different tabs:
#
#   composition      clustering  x  condition      (counting noise out)
#   variance         every assay x  three groupings (biology or plate)
#   concordance      morphology  x  signalling     (same cells, two views)
#   cross-modal      morphology  x  targets        (which pairs track)
#   slope            states      x  conditions     (against well spread)
#
# The page runs on demand rather than reactively. The variance
# decomposition reads every feature of every assay and the concordance
# runs a second PCA and a k-means, so a page that recomputed on every
# control change would be unusable; the button is the honest interface
# for work that takes tens of seconds.
#
# The decomposition is the panel to read first on a new run, and the
# page says so. A target whose variance belongs to the well is a
# staining artefact that no downstream test can rescue, and the
# per-modality split says which assay the problem is in rather than
# that there is one.
# =====================================================================

integrativeUI <- function(id) {
  ns <- NS(id)
  tagList(

    fluidRow(
      box(width = 12, status = "primary", solidHeader = TRUE,
          title = "Integrative Analysis",
          div(class = "cd-note",
              cd_wrap(paste(
                "Five readings that need two tabs' worth of work each, so",
                "none of them can live on the page that owns its inputs.",
                "Start with the variance decomposition: it is the one that",
                "tells you whether the rest of the run is worth reading. A",
                "target whose variance belongs to the well is a staining",
                "artefact, and no test downstream of it will say so."), 150)))
    ),

    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "What to compare", collapsible = TRUE,
          uiOutput(ns("group_ui")),
          uiOutput(ns("split_ui")),
          uiOutput(ns("assay_ui")),
          numericInput(ns("mincells"), "Min cells per group",
                       value = CLUSTER_MIN_CELLS, min = 5, max = 500,
                       step = 5),
          div(class = "cd-note",
              cd_wrap(paste(
                "A group under this floor is dropped from every panel and",
                "the omission is stated in the caption. The neighbour",
                "graph routinely leaves isolated cells that each become",
                "their own cluster, and a residual computed on three",
                "cells is the brightest tile in the heatmap."), 104)),
          checkboxInput(ns("labels"), "Show the values and labels", TRUE),
          cd_run_button(ns("go"), "Run the integrative analysis"),
          uiOutput(ns("run_note"))),

      box(width = 8, status = "primary", solidHeader = TRUE,
          title = "Where each feature's variance lives", collapsible = TRUE,
          plotBoxUI(ns("variance"), NULL, height = 420, width = 12),
          div(class = "cd-note",
              cd_wrap(paste(
                "Condition and well are nested, so these do not add up to",
                "one: a well effect also appears in the condition column.",
                "That is what makes the comparison readable -- a target",
                "sitting as high on well as on condition has an apparent",
                "treatment effect carried by a handful of wells."), 140)))
    ),

    fluidRow(
      box(width = 7, status = "primary", solidHeader = TRUE,
          title = "Composition, with the counting noise removed",
          collapsible = TRUE,
          plotBoxUI(ns("residual"), NULL, height = 440, width = 12)),
      box(width = 5, status = "primary", solidHeader = TRUE,
          title = "A state's share across the conditions", collapsible = TRUE,
          plotBoxUI(ns("slope"), NULL, height = 440, width = 12))
    ),

    fluidRow(
      box(width = 12, status = "primary", solidHeader = TRUE,
          title = "Do morphology and signalling see the same cells as similar?",
          collapsible = TRUE,
          plotBoxUI(ns("concord"), NULL, height = 430, width = 12))
    ),

    fluidRow(
      box(width = 12, status = "primary", solidHeader = TRUE,
          title = "Which morphology feature tracks which target",
          collapsible = TRUE,
          plotBoxUI(ns("crossmodal"), NULL, height = 520, width = 12))
    ),

    fluidRow(
      tableBoxUI(ns("vartab"), "Variance shares per feature", width = 6),
      tableBoxUI(ns("restab"), "Composition residuals", width = 6)),

    fluidRow(
      tableBoxUI(ns("crosstab"), "Cross-modal pairs, strongest first",
                 width = 12))
  )
}


integrativeServer <- function(id, shared, registry, goto = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    NEED_RUN <- cd_wrap(paste(
      "Press \"Run the integrative analysis\". It needs the clustering",
      "and the normalization, and it reads every feature of every",
      "assay, so it is not run until asked."), 46)

    # ---- controls ---------------------------------------------------
    output$group_ui <- renderUI({
      ch <- if (is.null(shared$cd)) c(Cluster = "Cluster") else cd_marker_group_choices(shared$cd)
      selectInput(ns("group"), "Group by", choices = ch,
                  selected = cd_keep_choice(isolate(input$group), ch), width = "100%")
    })

    # Only well-level groupings are offered as the comparison axis. A
    # condition is a property of the well; comparing the clustering
    # against another per-cell grouping would be comparing it against
    # itself.
    output$split_ui <- renderUI({
      ch <- cd_split_choices(shared$cd, well_only = TRUE)
      ch <- ch[ch != "none"]
      selectInput(ns("split"), "Compare against",
                  choices = if (!length(ch)) c(Condition = "Condition") else ch,
                  selected = if ("Condition" %in% ch) "Condition" else ch[1],
                  width = "100%")
    })

    output$assay_ui <- renderUI({
      av <- if (cd_has_norm(shared$cd)) names(shared$cd$norm$assays) else
        character(0)
      if (!length(av)) return(NULL)
      checkboxGroupInput(ns("assays"), "Assays in the decomposition",
                         choices = stats::setNames(av, cd_assay_label(av)),
                         selected = av)
    })

    group <- reactive(input$group %|% "Cluster")
    split <- reactive(input$split %|% "Condition")
    minc  <- reactive(max(1L, as.integer(input$mincells %|%
                                           CLUSTER_MIN_CELLS)))
    # NOT named labs(): a reactive by that name shadows ggplot2::labs()
    # everywhere in this module, and every panel then fails at render
    # with "unused arguments (x = ..., y = ...)". The five panels here
    # all failed that way once.
    show_lab <- reactive(isTRUE(input$labels %|% TRUE))
    assays <- reactive({
      a <- input$assays
      if (is.null(a) || !length(a)) NULL else a
    })

    res <- reactiveVal(NULL)

    # The settings a run uses, with every picker that has not reported
    # at the value the run itself falls back to (no assay ticked = every
    # assay). Run can be pressed before the server-drawn pickers report;
    # keyed on the raw inputs, the key changed when they reported a moment
    # later -- "all" became "cellpaint,phospho,protein" -- and the
    # finished result was discarded: every panel and table read "Not run
    # yet." straight after a run (reproduced in Firefox; the export of
    # 2026-10-08 had these three tables empty for this reason).
    eff_assays <- reactive({
      av <- if (cd_has_norm(shared$cd)) names(shared$cd$norm$assays) else character(0)
      a <- assays()
      sort(if (is.null(a)) av else intersect(a, av))
    })
    eff_key <- reactive(paste(group(), split(), minc(),
                              paste(eff_assays(), collapse = ","), sep = "|"))

    # A new load or a design change makes a stored result describe groups
    # that no longer exist, and clears it. A write to the run by another
    # tab does not (checked on the labels key, not on shared$cd). A change
    # of this page's own settings keeps the result, marked in run_note as
    # from the earlier settings: every panel draws from the stored run
    # (r$group, r$split), so nothing on the page mixes the two.
    seen_labels <- reactiveVal(NULL)
    observe({
      k <- cd_labels_key(shared$cd)
      old <- isolate(seen_labels()); seen_labels(k)
      if (!is.null(old) && !identical(old, k)) res(NULL)
    })

    observeEvent(input$go, {
      cd <- shared$cd
      if (!cd_has_emb(cd) || !cd_has_norm(cd)) {
        cd_notify(paste("Cluster and normalize the run first --",
                        "the Clustering tab."), "warning")
        return()
      }
      out <- withProgress(message = cd_progress_msg("integrative", "Run integrative analysis"), value = 0.02, {
        with_runlog(shared, tryCatch({
          note <- function(frac, what) setProgress(value = frac, detail = what)
          note(0.08, "composition residuals")
          rs <- tryCatch(cd_cluster_residuals(cd, group(), split(), minc()),
                         error = function(e) e)
          note(0.22, "variance decomposition")
          vd <- tryCatch(cd_variance_decomp(
            cd, assays = assays(),
            groupings = unique(c(group(), split(), "Well")),
            progress = function(m) note(0.30, m)), error = function(e) e)
          note(0.55, "morphology against signalling")
          mc <- tryCatch(cd_modal_concordance(cd, group()),
                         error = function(e) e)
          note(0.75, "cross-modal correlation")
          cc <- tryCatch(cd_cross_modal_corr(cd, assays = assays()),
                         error = function(e) e)
          note(0.92, "composition across the conditions")
          sl <- tryCatch(cd_composition_slope(cd, group(), split(), minc()),
                         error = function(e) e)
          list(rs = rs, vd = vd, mc = mc, cc = cc, sl = sl,
               group = group(), split = split(), floor = minc(),
               assays_used = eff_assays(), key = eff_key())
        }, error = function(e) e))
      })
      if (inherits(out, "error")) {
        cd_notify(paste("The integrative analysis failed:",
                        conditionMessage(out)), "error")
        return()
      }
      res(out)

      # Every panel is allowed to fail on its own -- a run with no
      # morphology has no concordance and that is not an error -- so
      # the stage detail reports what was produced rather than claiming
      # the whole page ran.
      made <- c(rs = !inherits(out$rs, "error"),
                vd = !inherits(out$vd, "error"),
                mc = !inherits(out$mc, "error"),
                cc = !inherits(out$cc, "error"),
                sl = !inherits(out$sl, "error"))
      det <- sprintf("%s vs %s, floor %d cells; %d of 5 analyses produced",
                     group(), split(), minc(), sum(made))
      if (!inherits(out$mc, "error"))
        det <- paste0(det, sprintf("; ARI %.3f over %d morphology cluster(s)",
                                   out$mc$ari, out$mc$k))
      shared$cd <- stage_mark(shared$cd, "integrative", detail = det)
      runlog_note(shared, paste("integrative:", det), level = "INTG")
      if (!all(made))
        cd_notify(paste("Some analyses could not run:",
                        paste(names(made)[!made], collapse = ", "),
                        "-- the captions say why."), "warning")
      else cd_notify("Integrative Analysis complete.", "message")
    })

    output$run_note <- renderUI({
      r <- res()
      if (is.null(r)) return(div(class = "cd-small", NEED_RUN))
      bad <- vapply(r[c("rs", "vd", "mc", "cc", "sl")],
                    function(x) inherits(x, "error"), logical(1))
      stale <- !identical(r$key, eff_key())
      tagList(
        div(class = "cd-small", style = "margin-top:8px;",
            sprintf("%d of 5 analyses produced.%s", sum(!bad),
                    if (any(bad)) " The rest say why in their panel." else "")),
        if (stale)
          div(class = "cd-note cd-pending", style = "margin-top:8px;",
              cd_wrap(sprintf(paste(
                "The settings have changed since this run, which used %s",
                "against %s, a %d-cell floor and %s. Every panel and table on",
                "this page is from that run; press Run the integrative",
                "analysis to update them."),
                r$group, tolower(r$split), r$floor,
                paste(cd_assay_label(r$assays_used %||% character(0)), collapse = " + ")), 52)))
    })

    # ---- a panel's own refusal -------------------------------------
    # An analysis that could not run carries its reason, and the panel
    # prints that rather than "nothing to draw": the reason is almost
    # always a missing upstream stage the reader can go and run.
    need <- function(x, what) {
      if (is.null(x)) return(cd_placeholder(NEED_RUN, what))
      if (inherits(x, "error"))
        return(cd_placeholder(cd_wrap(paste0(
          "This panel could not be produced: ", conditionMessage(x), "."),
          46), what))
      NULL
    }

    # ---- 1. variance decomposition ---------------------------------
    build_variance <- function() {
      r <- res(); if (is.null(r)) return(cd_placeholder(NEED_RUN, "Variance"))
      ph <- need(r$vd, "Variance"); if (!is.null(ph)) return(ph)
      d <- data.table::copy(r$vd)
      # The distribution per block, not one bar per feature: a block
      # holds up to 400 features and the question is where that block's
      # variance sits, with the worst offenders named beside it.
      d[, Grouping := factor(Grouping, levels = unique(c(
        r$group, r$split, setdiff(unique(Grouping),
                                  c(r$group, r$split)))))]
      med <- d[, .(Med = stats::median(EtaSq), N = .N),
               by = .(Block, Grouping)]
      p <- ggplot(d, aes(EtaSq, Block, fill = Grouping)) +
        geom_boxplot(outlier.size = 0.5, outlier.alpha = 0.4,
                     linewidth = 0.3, position = position_dodge(width = 0.75),
                     width = 0.65) +
        cd_scale_fill(nlevels(d$Grouping)) +
        scale_x_continuous(limits = c(0, 1), expand = expansion(c(0, 0.02))) +
        labs(x = expression("variance share (" * eta^2 * ")"), y = NULL,
             fill = NULL,
             title = "Where each feature's variance lives",
             caption = cd_wrap(paste(
               "One box per modality per grouping, over",
               cd_n(data.table::uniqueN(d$Feature)), "feature(s) on",
               cd_n(attr(r$vd, "n_cells") %||% 0L), "cell(s).",
               "A modality whose box sits as far right on the well as on",
               "the condition has no treatment effect that survives the",
               "plate. Condition and well are nested, so the shares do",
               "not sum to one.",
               if (isTRUE(attr(r$vd, "capped")))
                 "Measured on a capped sample of cells." else ""), 112)) +
        cd_theme()
      if (show_lab())
        # hjust = 0 with the x clamped away from zero: at a median of
        # 0.004 a centred label sits half outside the panel and is
        # clipped, which is what the first render of this panel did.
        p <- p + geom_text(data = med, aes(x = pmax(Med, 0.004), y = Block,
                                           label = sprintf("%.2f", Med)),
                           position = position_dodge(width = 0.75),
                           hjust = -0.18, size = 2.5, colour = "grey25",
                           show.legend = FALSE)
      p
    }

    # ---- 2. composition residuals ----------------------------------
    build_residual <- function() {
      r <- res(); if (is.null(r)) return(cd_placeholder(NEED_RUN, "Composition"))
      ph <- need(r$rs, "Composition"); if (!is.null(ph)) return(ph)
      d <- data.table::copy(r$rs)
      m <- max(abs(d$Residual), na.rm = TRUE)
      if (!is.finite(m) || m <= 0) m <- 1
      p <- ggplot(d, aes(Level, Group, fill = Residual)) +
        geom_tile(colour = "white", linewidth = 0.3) +
        # Centred on zero, which here means "exactly what independence
        # predicts". Centred on the data midpoint instead, a table where
        # every cell is enriched would still show blue.
        cd_scale_c("RdBu", fill = TRUE, direction = -1,
                   limits = c(-m, m)) +
        labs(x = NULL, y = r$group, fill = "std. residual",
             title = sprintf("%s against %s, departure from independence",
                             r$group, tolower(r$split)),
             caption = cd_wrap(paste(
               sprintf(paste("Pearson standardised residuals: red is",
                             "over-represented, blue under. Beyond about 2",
                             "is a departure larger than counting noise.",
                             "Chi-square %s on %d df, p %s; smallest",
                             "expected count %.1f%s."),
                       format(signif(attr(r$rs, "chisq"), 4)),
                       attr(r$rs, "df"),
                       format.pval(attr(r$rs, "p"), digits = 2, eps = 1e-300),
                       attr(r$rs, "min_expected"),
                       if (attr(r$rs, "min_expected") < 5)
                         " -- under 5, so read the test as indicative only"
                       else ""),
               if (attr(r$rs, "dropped"))
                 sprintf(paste("%d group(s) holding %s cell(s) are under the",
                               "%d-cell floor and are not drawn."),
                         attr(r$rs, "dropped"),
                         cd_n(attr(r$rs, "dropped_cells")), r$floor)
               else ""), 112)) +
        cd_theme() +
        theme(axis.text.x = element_text(angle = 30, hjust = 1))
      if (show_lab())
        p <- p + geom_text(aes(label = sprintf("%+.0f", Residual),
                               colour = abs(Residual) > 0.6 * m),
                           size = 2.5, show.legend = FALSE) +
          scale_colour_manual(values = c(`TRUE` = "white",
                                         `FALSE` = "grey20"))
      p
    }

    # ---- 3. concordance --------------------------------------------
    build_concord <- function() {
      r <- res(); if (is.null(r)) return(cd_placeholder(NEED_RUN, "Concordance"))
      ph <- need(r$mc, "Concordance"); if (!is.null(ph)) return(ph)
      mc <- r$mc
      d <- data.table::copy(mc$confusion)
      p <- ggplot(d, aes(Morphology, Expression, fill = Share)) +
        geom_tile(colour = "white", linewidth = 0.3) +
        cd_scale_c("viridis", fill = TRUE, limits = c(0, 100)) +
        labs(x = "morphology cluster", y = paste(mc$group, "(signalling)"),
             fill = "% of row",
             title = sprintf(paste("Morphology against signalling:",
                                   "adjusted Rand index %.3f"), mc$ari),
             caption = cd_wrap(paste(
               sprintf(paste("Each row is one signalling %s, split over an",
                             "independent k-means of the morphology space",
                             "into %d cluster(s) at the same granularity --",
                             "the index is sensitive to that, and comparing",
                             "partitions of different granularity measures",
                             "the granularity gap instead. %s cell(s) carry",
                             "both; the morphology components used hold %.0f%%",
                             "of its variance."),
                       tolower(mc$group), mc$k, cd_n(mc$n), 100 * mc$var),
               if (isTRUE(mc$dropped > 0L)) sprintf(paste(
                 "%d %s(s) holding %s cell(s) are under the %d-cell floor",
                 "and are excluded from both sides -- the index is",
                 "sensitive to granularity, so comparing them would",
                 "measure the granularity gap."),
                 mc$dropped, tolower(mc$group), cd_n(mc$dropped_cells),
                 mc$floor) else "",
               if (is.finite(mc$ari) && mc$ari < 0.1)
                 paste("Near zero means the two modalities are carrying",
                       "different information -- an argument for keeping",
                       "both, not for dropping one.")
               else "",
               if (isTRUE(mc$capped))
                 "Morphology PCA on a capped sample of cells." else ""),
               112)) +
        cd_theme()
      if (show_lab())
        p <- p + geom_text(aes(label = ifelse(Share >= 1,
                                              sprintf("%.0f", Share), ""),
                               colour = Share > 55),
                           size = 2.5, show.legend = FALSE) +
          scale_colour_manual(values = c(`TRUE` = "grey10",
                                         `FALSE` = "white"))
      p
    }

    # ---- 4. cross-modal correlation --------------------------------
    build_crossmodal <- function() {
      r <- res(); if (is.null(r)) return(cd_placeholder(NEED_RUN, "Cross-modal"))
      ph <- need(r$cc, "Cross-modal"); if (!is.null(ph)) return(ph)
      d <- data.table::copy(r$cc)
      # The strongest pairs, not the whole rectangle: 3,000 tiles at
      # this size is a texture. Targets and features are chosen by the
      # strongest link each one has, so the block that survives is the
      # one carrying the signal.
      tk <- d[, .(S = max(AbsRho)), by = Target][order(-S)][
        seq_len(min(.N, 24L))]$Target
      # Representatives only on the morphology side: ten names for cell
      # size would otherwise take ten rows to make one point.
      fk <- d[Representative == TRUE][
        , .(S = max(AbsRho)), by = Feature][order(-S)][
        seq_len(min(.N, 24L))]$Feature
      dd <- d[Target %in% tk & Feature %in% fk]
      if (!nrow(dd))
        return(cd_placeholder("No cross-modal pair survived.", "Cross-modal"))
      ord_t <- dd[, .(S = max(AbsRho)), by = TargetLabel][order(-S)]$TargetLabel
      ord_f <- dd[, .(S = max(AbsRho)), by = FeatureLabel][order(-S)]$FeatureLabel
      # A representative standing for others says so on its own axis
      # label, so the collapse is visible rather than implied.
      dd[, FeatureLabel := ifelse(StandsFor > 1L,
                                  sprintf("%s  (+%d)", FeatureLabel,
                                          StandsFor - 1L),
                                  as.character(FeatureLabel))]
      ord_f <- unique(dd[, .(FeatureLabel, S = AbsRho)][
        order(-S)]$FeatureLabel)
      dd[, TargetLabel := factor(TargetLabel, levels = ord_t)]
      dd[, FeatureLabel := factor(FeatureLabel, levels = rev(ord_f))]
      m <- max(abs(dd$Rho), na.rm = TRUE)
      nsig <- sum(d$FDR < (attr(r$cc, "alpha") %||% FDR_ALPHA), na.rm = TRUE)
      p <- ggplot(dd, aes(TargetLabel, FeatureLabel, fill = Rho)) +
        geom_tile(colour = "white", linewidth = 0.25) +
        cd_scale_c("RdBu", fill = TRUE, direction = -1, limits = c(-m, m)) +
        labs(x = NULL, y = NULL, fill = "Spearman rho",
             title = "Morphology features against signalling targets",
             caption = cd_wrap(paste(
               sprintf(paste("The 24 strongest targets and features of %d",
                             "pair(s), ranked by the largest correlation",
                             "each one carries. %s of %d pair(s) reach FDR",
                             "<= %s, but n is %s CELLS: at that n almost",
                             "anything is distinguishable from zero, so rho",
                             "decides whether a pairing is worth following",
                             "and the FDR only decides whether it is real."),
                       nrow(d), cd_n(nsig), nrow(d),
                       format(attr(r$cc, "alpha") %||% FDR_ALPHA),
                       cd_n(attr(r$cc, "n_cells"))),
               sprintf(paste("%d morphology feature(s) collapse to %d",
                             "representative(s) at |r| >= %.1f -- a count",
                             "in brackets is how many others a row stands",
                             "for, and the ten AreaShape measures of size",
                             "are one of those sets."),
                       attr(r$cc, "n_morph") %||% 0L,
                       attr(r$cc, "n_reps") %||% 0L,
                       attr(r$cc, "collapse_r") %||% 0.9),
               "A plate effect shared by both blocks inflates this too --",
               "the pairs worth following are the ones whose targets are",
               "not well-dominated in the decomposition above."), 112)) +
        cd_theme() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
              axis.text.y = element_text(size = 6.5))
      p
    }

    # ---- 5. composition slope --------------------------------------
    build_slope <- function() {
      r <- res(); if (is.null(r)) return(cd_placeholder(NEED_RUN, "Composition"))
      ph <- need(r$sl, "Composition"); if (!is.null(ph)) return(ph)
      d <- data.table::copy(r$sl)
      p <- ggplot(d, aes(Level, Pct, colour = Group, group = Group)) +
        geom_errorbar(aes(ymin = pmax(0, Pct - SD), ymax = Pct + SD),
                      width = 0.12, linewidth = 0.35, alpha = 0.8) +
        geom_line(linewidth = 0.6, alpha = 0.9) +
        geom_point(size = 1.8) +
        cd_scale_colour(data.table::uniqueN(d$Group)) +
        labs(x = NULL, y = "% of the well's cells",
             colour = r$group,
             title = sprintf("%s share across %s", r$group,
                             tolower(r$split)),
             caption = cd_wrap(paste(
               "Each point is the mean over that level's wells and the bar",
               "is the spread between them, so a slope has to clear the",
               "bars to be a change rather than plate noise. Fractions are",
               "per well and then averaged -- pooling over cells would let",
               "one dense well speak for its condition.",
               if (attr(r$sl, "thin_wells"))
                 sprintf("%d well(s) under %d cells are excluded.",
                         attr(r$sl, "thin_wells"), attr(r$sl, "min_well"))
               else "",
               if (attr(r$sl, "dropped"))
                 sprintf("%d group(s) are under the %d-cell floor.",
                         attr(r$sl, "dropped"), r$floor) else ""), 104)) +
        cd_theme() +
        theme(axis.text.x = element_text(angle = 30, hjust = 1))
      if (show_lab()) p <- p + cd_label_layer(
        d[Level == levels(factor(d$Level))[data.table::uniqueN(d$Level)]][
          , .(x = Level, y = Pct, label = as.character(Group))],
        show = TRUE, x = "x", y = "y", size = 3)
      p
    }

    # ---- panels and tables -----------------------------------------
    plotBoxServer("variance", function()
      cd_try_plot(build_variance(), "The variance decomposition"),
      registry, "integrative_variance")
    plotBoxServer("residual", function()
      cd_try_plot(build_residual(), "The composition residuals"),
      registry, "integrative_residuals")
    plotBoxServer("concord", function()
      cd_try_plot(build_concord(), "The concordance panel"),
      registry, "integrative_concordance")
    plotBoxServer("crossmodal", function()
      cd_try_plot(build_crossmodal(), "The cross-modal panel"),
      registry, "integrative_cross_modal")
    plotBoxServer("slope", function()
      cd_try_plot(build_slope(), "The composition slope"),
      registry, "integrative_composition_slope")

    note_tab <- function(msg)
      data.frame(note = msg, stringsAsFactors = FALSE)

    tableBoxServer("vartab", function() {
      r <- res()
      if (is.null(r) || inherits(r$vd, "error"))
        return(note_tab(if (is.null(r)) "Not run yet: press Run the integrative analysis."
                        else conditionMessage(r$vd)))
      d <- data.table::dcast(data.table::copy(r$vd),
                             Block + Label ~ Grouping, value.var = "EtaSq",
                             fun.aggregate = mean)
      gs <- setdiff(names(d), c("Block", "Label"))
      # set() rounds in place; d[[g]] <- would copy the table and the
      # := below would have to repair it
      for (g in gs) data.table::set(d, j = g, value = round(d[[g]], 4))
      # Ordered by the largest share any grouping takes, so the features
      # whose variance is most structured -- by anything -- are first.
      d[, Max := do.call(pmax, c(.SD, na.rm = TRUE)), .SDcols = gs]
      data.table::setorderv(d, "Max", -1L)
      d[, Max := NULL]
      data.table::setnames(d, "Label", "Feature")
      d[]
    }, registry, "integrative_variance_shares")

    tableBoxServer("restab", function() {
      r <- res()
      if (is.null(r) || inherits(r$rs, "error"))
        return(note_tab(if (is.null(r)) "Not run yet: press Run the integrative analysis."
                        else conditionMessage(r$rs)))
      d <- data.table::as.data.table(r$rs)[, .(
        Group, Level, Cells, Expected = round(Expected, 1),
        Excess = round(Excess, 1), Residual = round(Residual, 2),
        `% of group` = round(Pct, 2))]
      data.table::setorderv(d, "Residual", -1L)
      d[]
    }, registry, "integrative_residuals")

    tableBoxServer("crosstab", function() {
      r <- res()
      if (is.null(r) || inherits(r$cc, "error"))
        return(note_tab(if (is.null(r)) "Not run yet: press Run the integrative analysis."
                        else conditionMessage(r$cc)))
      d <- data.table::as.data.table(r$cc)[seq_len(min(.N, 300L)), .(
        Assay, Target = TargetLabel, `Morphology feature` = FeatureLabel,
        Rho = round(Rho, 3), FDR = signif(FDR, 3))]
      d[]
    }, registry, "integrative_cross_modal_pairs")

    # Export-only: the concordance figure's table, and every cross-modal
    # pair -- the page shows the 300 strongest, which is a browser limit,
    # not a property of the result.
    register_tables(registry, session, list(
      integrative_concordance_crosstab = function() {
        r <- res()
        if (is.null(r) || is.null(r$mc) || inherits(r$mc, "error")) return(NULL)
        cf <- data.table::as.data.table(r$mc$confusion)
        out <- data.frame(as.character(cf$Expression), as.character(cf$Morphology),
                          cf$Cells, cf$Share, stringsAsFactors = FALSE)
        names(out) <- c(paste(r$mc$group, "(signalling)"), "Morphology cluster",
                        "Cells", "% of row")
        out
      },
      integrative_cross_modal_all = function() {
        r <- res()
        if (is.null(r) || is.null(r$cc) || inherits(r$cc, "error")) return(NULL)
        cc <- data.table::as.data.table(r$cc)
        keep <- intersect(c("Assay", "Target", "TargetLabel", "Feature", "FeatureLabel",
                            "Rho", "P", "FDR", "Representative", "StandsFor"), names(cc))
        as.data.frame(cc[, keep, with = FALSE])
      }))
  })
}
