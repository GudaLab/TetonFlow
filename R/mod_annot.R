# =====================================================================
# TetonFlow :: R/mod_annot.R
#
# Cell state annotation page.
#
# The page is built around one refusal: it will not hand back a tidy
# list of cell types. A targeted protein/phospho panel has no reference
# atlas behind it, so the strongest honest statement available is "this
# cluster scores highest on this curated module, by this margin, from
# this many measured members" -- and the page puts all four of those on
# screen together. The margin panel exists so that a cluster the data
# cannot characterise looks different from one it can.
#
# Labels are proposed, not imposed: nothing reaches the run object until
# Apply is pressed, every proposal is editable first, and applying adds
# a column beside the cluster ids rather than replacing them.
# =====================================================================

annotUI <- function(id) {
  ns <- NS(id)
  tagList(

    # ---- 1. controls ------------------------------------------------
    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Modules",
          uiOutput(ns("set_note")),
          numericInput(ns("minsize"), "Members the panel must carry",
                       value = CD_AN_MIN_SIZE, min = 2, max = 20, step = 1),
          selectInput(ns("method"), "Scoring",
                      choices = c("UCell (rank-based)" = "ucell",
                                  "Control-matched z" = "zscore"),
                      selected = "ucell", width = "100%"),
          div(class = "cd-note",
              cd_wrap(paste(
                "Scores come from the curated pathway sets, intersected",
                "against what this panel measures. A set the panel",
                "carries two members of is scored and labelled as such;",
                "one it carries none of is dropped rather than reported",
                "short."), 108))),

      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Assignment",
          uiOutput(ns("group_pick")),
          uiOutput(ns("margin_pick")),
          numericInput(ns("mincells"), "Min cells per group",
                       value = CD_AN_MIN_CELLS, min = 5, max = 500,
                       step = 5),
          div(class = "cd-note",
              cd_wrap(paste("A group with fewer cells than this is not",
                            "scored and keeps its own id as its label --",
                            "a handful of cells will take whichever",
                            "module happens to sit highest."), 104)),
          checkboxInput(ns("dophase"), "Also call cell cycle phase",
                        value = TRUE),
          uiOutput(ns("split_ui")),
          checkboxInput(ns("labels"), "Label the states on the map",
                        value = TRUE),
          cd_run_button(ns("go"), "Propose labels"),
          uiOutput(ns("run_note"))),

      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Apply to the run",
          div(class = "cd-note",
              cd_wrap(paste(
                "Edit anything you disagree with. Applying adds a",
                "cellstate column beside the cluster ids -- it does not",
                "replace them -- and makes \"Cell state (annotated)\" a",
                "grouping beside \"Cluster\" on the pages that follow:",
                "markers, feature views, morphology, cell images, spatial",
                "and integrative analysis, and the embedding's colours.",
                "Re-clustering discards it."), 108)),
          uiOutput(ns("label_edit")),
          uiOutput(ns("apply_btn")))),

    # ---- 2. the annotation ------------------------------------------
    fluidRow(
      plotBoxUI(ns("map"), "The embedding, by proposed state",
                height = "560px"),
      plotBoxUI(ns("heat"), "Which module each group takes",
                height = "560px")),

    # ---- 3. how far the call is from a coin flip --------------------
    fluidRow(
      plotBoxUI(ns("marg"), "How well each group is characterised",
                height = "520px"),
      plotBoxUI(ns("phase"), "Cell cycle phase", height = "520px")),

    # ---- 4. composition --------------------------------------------
    fluidRow(plotBoxUI(ns("comp"), "State composition, by condition",
                       height = "460px", width = 12)),

    # ---- 5. the numbers --------------------------------------------
    fluidRow(tableBoxUI(ns("asgtab"), "Assignments")),
    fluidRow(tableBoxUI(ns("modtab"), "Module support")),
    fluidRow(tableBoxUI(ns("comptab"), "Composition")))
}


annotServer <- function(id, shared, registry, goto = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    minsz  <- reactive(as.integer(input$minsize %|% CD_AN_MIN_SIZE))
    minc   <- reactive(as.integer(input$mincells %|% CD_AN_MIN_CELLS))
    grp    <- reactive(input$group %|% "Cluster")
    meth   <- reactive(input$method %|% "ucell")

    # How many groups the standardisation will run over. It sets both
    # the default margin and the ceiling that margin is judged against,
    # so it has to count the groups that will actually survive the
    # per-group floor -- not every level of the grouping.
    n_groups <- reactive({
      cd <- shared$cd
      if (is.null(cd) || !cd_has_emb(cd)) return(0L)
      g <- try(.cd_group_vec(cd, grp()), silent = TRUE)
      if (inherits(g, "try-error") || is.null(g)) return(0L)
      sz <- table(droplevels(factor(g[!is.na(g)])))
      as.integer(sum(sz >= minc()))
    })

    output$margin_pick <- renderUI({
      G <- n_groups()
      zm <- cd_annot_zmax(G)
      numericInput(
        ns("margin"),
        label = if (is.finite(zm))
          sprintf("Margin to the runner-up (z; %d groups reach %.2f at most)",
                  G, zm)
        else "Margin to the runner-up (z)",
        value = cd_annot_margin(G), min = 0, max = 4, step = 0.05)
    })

    margin <- reactive(as.numeric(input$margin %|% cd_annot_margin(n_groups())))

    NEED_RUN <- cd_wrap(paste("Press Propose labels to score the curated",
                              "modules and name each group after the one",
                              "it takes."), 44)
    NO_EMB <- cd_wrap(paste(
      "Annotation names groups of cells, so this page needs an",
      "embedding. Run the clustering first."), 58)
    NO_SETS <- cd_wrap(paste(
      "None of the curated modules has enough measured members in this",
      "panel to score. Lower the member floor, or annotate from the",
      "marker table instead -- a module score over one target is that",
      "target wearing a pathway's name."), 62)

    res <- reactiveVal(NULL)

    # A new load always clears. A design change clears only a result
    # computed on a well-level grouping: per-cluster labels do not see
    # condition names, and discarding them would cost a re-run for
    # nothing.
    seen_labels <- reactiveVal(NULL)
    observe({
      cd <- shared$cd
      k <- cd_labels_key(cd)
      old <- isolate(seen_labels()); seen_labels(k)
      if (is.null(old) || identical(old, k)) return()
      same_load <- identical(sub(":.*$", "", old), sub(":.*$", "", k))
      g <- isolate(res())$group %||% "Cluster"
      if (!same_load || !g %in% c("Cluster", "Guide")) res(NULL)
    })

    # ---- what the run can offer --------------------------------------
    sets <- reactive({
      cd <- shared$cd
      if (is.null(cd) || !cd_has_norm(cd)) return(list())
      cd_annot_sets(cd, min_size = minsz())
    })

    group_choices <- reactive({
      cd <- shared$cd
      if (is.null(cd) || !cd_has_emb(cd)) return(character(0))
      cand <- c("Cluster" = "Cluster", "Treatment group" = "Group",
                "Condition" = "Condition", "Well" = "Well")
      ok <- vapply(cand, function(g) {
        v <- try(.cd_group_vec(cd, g), silent = TRUE)
        !inherits(v, "try-error") && !is.null(v) &&
          length(unique(v[!is.na(v)])) > 1L
      }, logical(1))
      cand[ok]
    })

    output$group_pick <- renderUI({
      ch <- group_choices()
      if (!length(ch))
        return(div(class = "cd-note cd-warn",
                   "Cluster the run first -- the Clustering tab."))
      selectInput(ns("group"), "Annotate", choices = ch,
                  selected = "Cluster", width = "100%")
    })

    output$set_note <- renderUI({
      s <- sets()
      cd <- shared$cd
      if (is.null(cd) || !cd_has_norm(cd))
        return(div(class = "cd-note", "Load and normalize a run first."))
      n_all <- length(CURATED_SETS)
      if (!length(s))
        return(div(class = "cd-note cd-warn",
                   sprintf("0 of %d curated modules are scorable here.",
                           n_all)))
      sz <- vapply(s, function(x) length(x$features), integer(1))
      div(class = "cd-note",
          sprintf("%d of %d curated modules scorable; %d-%d members each.",
                  length(s), n_all, min(sz), max(sz)))
    })

    output$run_note <- renderUI({
      r <- res()
      if (is.null(r)) return(NULL)
      div(class = "cd-note", style = "margin-top:8px;",
          cd_wrap(cd_annot_phrase(shared$cd, r$asg), 44))
    })

    # ---- the proposal ------------------------------------------------
    observeEvent(input$go, {
      cd <- shared$cd
      if (!cd_has_emb(cd)) { cd_notify("Run the clustering first.",
                                       "warning"); return() }
      st <- sets()
      if (!length(st)) { cd_notify(paste("No curated module has enough",
                                         "measured members to score."),
                                   "warning"); return() }
      out <- withProgress(message = cd_progress_msg("annot", "Annotate"), value = 0.05, {
        with_runlog(shared, tryCatch({
          runlog_note(shared, sprintf(
            "annot: %d module(s), method=%s, group=%s, margin=%.2f",
            length(st), meth(), grp(), margin()), level = "ANNOT")
          incProgress(0.15, detail = "scoring modules")
          S <- cd_annot_scores(cd, st, method = meth(),
                               progress = function(m) incProgress(0, detail = m))
          incProgress(0.5, detail = "assigning")
          M <- cd_annot_matrix(cd, S, group = grp(), min_cells = minc())
          if (is.null(M))
            stop("no group clears the cell floor for annotation")
          asg <- cd_annot_assign(cd, S, group = grp(), min_cells = minc(),
                                 margin = margin())
          incProgress(0.2, detail = "cell cycle phase")
          ph <- if (isTRUE(input$dophase))
            cd_annot_phase(cd, S, sets = st) else NULL
          list(S = S, M = M, asg = asg, phase = ph, sets = st,
               group = grp(), method = meth())
        }, error = function(e) e))
      })
      if (inherits(out, "error")) {
        mark_failed(session, conditionMessage(out))
        runlog_note(shared, paste("annot failed:", conditionMessage(out)),
                    level = "FAIL")
        cd_notify(paste("Annotation failed:", conditionMessage(out)), "error")
        return()
      }
      res(out)
      a <- out$asg
      runlog_note(shared, sprintf(
        "annot: %d assigned, %d ambiguous, %d not distinctive of %d group(s)%s",
        sum(a$Call == "assigned"), sum(a$Call == "ambiguous"),
        sum(a$Call == "not distinctive"), nrow(a),
        if (is.null(out$phase)) "" else "; phase called"), level = "ANNOT")
      cd_notify(sprintf(paste("%d of %d group(s) took a module by %.2f z or",
                              "more. Check the margin panel before applying."),
                        sum(a$Call == "assigned"), nrow(a), margin()),
                "message")
    })

    # ---- editable proposal, then apply -------------------------------
    # One text box per group, keyed by position rather than by label:
    # cluster ids and condition names are not guaranteed to be legal
    # input ids, and a silently dropped box would look like a missing
    # group.
    output$label_edit <- renderUI({
      r <- res()
      if (is.null(r)) return(div(class = "cd-note", NEED_RUN))
      a <- r$asg
      tagList(lapply(seq_len(nrow(a)), function(i) {
        cls <- switch(a$Call[i], assigned = "cd-ok",
                      ambiguous = "cd-warn", "cd-warn")
        div(style = "margin-bottom:4px;",
            textInput(ns(paste0("lab_", i)),
                      label = span(
                        sprintf("%s (%s cells)", a$Group[i], cd_n(a$Cells[i])),
                        span(class = cls, style = "margin-left:6px;",
                             sprintf("%s, %+.2f z, margin %+.2f",
                                     a$Call[i], a$Z[i], a$Margin[i]))),
                      value = a$Label[i], width = "100%"))
      }))
    })

    output$apply_btn <- renderUI({
      if (is.null(res())) return(NULL)
      tagList(
        cd_run_button(ns("apply"), "Apply labels to the run"),
        if (cd_has_annot(shared$cd))
          actionButton(ns("clear"), "Remove annotation",
                       icon = icon("eraser"), class = "btn-default",
                       style = "margin-left:6px;"))
    })

    observeEvent(input$apply, {
      r <- res(); cd <- shared$cd
      if (is.null(r) || is.null(cd)) return()
      a <- r$asg
      lab <- vapply(seq_len(nrow(a)), function(i)
        trimws(input[[paste0("lab_", i)]] %|% a$Label[i]), character(1))
      lab[!nzchar(lab)] <- a$Group[!nzchar(lab)]
      map <- stats::setNames(lab, a$Group)
      cd <- tryCatch(cd_annot_apply(cd, map, asg = a, phase = r$phase,
                                    group = r$group),
                     error = function(e) e)
      if (inherits(cd, "error")) {
        cd_notify(paste("Could not apply:", conditionMessage(cd)), "error")
        return()
      }
      shared$cd <- cd
      mark_done(session)
      runlog_note(shared, sprintf(
        "annot: applied %d label(s) over %s cell(s)",
        length(unique(lab)), cd_n(cd$annot$n_assigned)), level = "ANNOT")
      cd_notify(sprintf(paste("%d label(s) written to cellstate over %s",
                              "cells. It is now a grouping on the other",
                              "pages."),
                        length(unique(lab)), cd_n(cd$annot$n_assigned)),
                "message")
    })

    observeEvent(input$clear, {
      cd <- shared$cd
      if (is.null(cd)) return()
      shared$cd <- cd_annot_forget(cd)
      runlog_note(shared, "annot: annotation removed", level = "ANNOT")
      cd_notify("Annotation removed; cluster ids are unchanged.", "message")
    })

    # ---- 1. the embedding, by state ----------------------------------
    output$split_ui <- renderUI({
      selectInput(session$ns("split"), "Split the map by",
                  choices = cd_split_choices(shared$cd, well_only = TRUE),
                  selected = "none")
    })
    split_by <- reactive(input$split %|% "none")

    build_map <- function() {
      cd <- shared$cd
      if (!cd_has_emb(cd)) return(cd_placeholder(NO_EMB, "Annotation"))
      r <- res()
      applied <- cd_has_annot(cd)
      if (is.null(r) && !applied)
        return(cd_placeholder(NEED_RUN, "Annotation"))

      lab <- if (!is.null(r)) {
        g <- .cd_group_vec(cd, r$group)
        unname((r$asg$Label)[match(as.character(g), r$asg$Group)])
      } else cd$dt$cellstate[cd$emb$cells]

      # The well travels with the cell, so a condition can be joined on
      # and the split cannot separate a cell from its own state.
      d <- data.table::data.table(x = cd$emb$xy[, 1], y = cd$emb$xy[, 2],
                                  val = cd_lump_levels(lab),
                                  Well = as.character(cd$dt$Well[cd$emb$cells]))
      d <- d[!is.na(x) & !is.na(y)]
      if (!nrow(d)) return(cd_placeholder("Nothing to draw.", "Annotation"))
      sp <- cd_split_apply(cd_attach_split(cd, d, split_by()), split_by())
      d <- sp$d
      p <- ggplot2::ggplot(d, ggplot2::aes(x, y, colour = val)) +
        cd_geom_point(nrow(d), size = if (sp$n > 1L) 0.35 else 0.5) +
        cd_scale_colour(nlevels(d$val), na.value = "grey85",
                        na.translate = TRUE, levels = levels(d$val), cd = cd) +
        ggplot2::guides(colour = ggplot2::guide_legend(
          override.aes = list(size = 3)))
      # State labels in the map itself, from each panel's own cells: the
      # legend says which colour a state is, a label says where it is,
      # and a state absent from a condition is then not named there.
      if (isTRUE(input$labels %|% TRUE)) {
        keys <- if (sp$n > 1L) list(d$.panel, d$val) else list(d$val)
        parts <- split(seq_len(nrow(d)), keys, drop = TRUE)
        ctr <- do.call(rbind, lapply(parts, function(i) data.frame(
          x = stats::median(d$x[i]), y = stats::median(d$y[i]),
          label = as.character(d$val[i[1]]), n = length(i),
          .panel = if (sp$n > 1L) as.character(d$.panel[i[1]]) else
            NA_character_, stringsAsFactors = FALSE)))
        ctr <- ctr[ctr$n >= 10L & !is.na(ctr$label), , drop = FALSE]
        if (nrow(ctr)) {
          if (sp$n > 1L)
            ctr$.panel <- factor(ctr$.panel, levels = levels(d$.panel))
          p <- p + cd_label_layer(ctr, show = TRUE, x = "x", y = "y",
                                  size = if (sp$n > 1L) 3.0 else 4.0)
        }
      }
      p <- cd_facet(p, sp$n)
      p +
        ggplot2::labs(
          x = "dim 1", y = "dim 2", colour = NULL,
          title = if (applied && is.null(r)) "Applied cell states"
                  else "Proposed cell states",
          caption = cd_wrap(paste(
            "Each label is the curated module the cell's group scores",
            "highest on. Groups the data could not characterise keep",
            "their original id -- see the margin panel.", sp$note), 96)) +
        cd_theme()
    }

    # ---- 2. group x module heatmap -----------------------------------
    build_heat <- function() {
      r <- res()
      if (is.null(r)) return(cd_placeholder(NEED_RUN, "Modules"))
      M <- r$M; a <- r$asg
      z <- M$z
      d <- data.table::as.data.table(as.table(z))
      data.table::setnames(d, c("Group", "Module", "Z"))
      d[, Group := factor(as.character(Group),
                          levels = sort_clusters(rownames(z)))]
      d[, Module := factor(as.character(Module),
                           levels = colnames(z)[order(
                             apply(z, 2L, max), decreasing = TRUE)])]
      win <- data.table::data.table(Group = factor(a$Group, levels = levels(d$Group)),
                                    Module = factor(a$Module, levels = levels(d$Module)),
                                    Call = a$Call)
      ggplot2::ggplot(d, ggplot2::aes(Module, Group, fill = Z)) +
        ggplot2::geom_tile(colour = "white", linewidth = 0.35) +
        ggplot2::geom_point(data = win[Call == "assigned"],
                            ggplot2::aes(Module, Group), inherit.aes = FALSE,
                            shape = 21, size = 3.4, stroke = 1.1,
                            fill = NA, colour = "black") +
        ggplot2::geom_point(data = win[Call != "assigned"],
                            ggplot2::aes(Module, Group), inherit.aes = FALSE,
                            shape = 4, size = 2.6, stroke = 0.9,
                            colour = "grey30") +
        ggplot2::scale_fill_gradient2(
          low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
          name = if (isTRUE(M$scaled)) "z across groups" else "mean score") +
        ggplot2::labs(
          x = NULL, y = NULL,
          title = sprintf("Module scores by %s", tolower(r$group)),
          caption = cd_wrap(paste(
            "Circled: the module the group is named after. Crossed: the",
            "group's best module, not called -- either within the margin",
            "of the runner-up or below the group's own average.",
            if (isTRUE(M$scaled)) "" else
              "With fewer than three groups these are raw means, not z."),
            86)) +
        cd_theme() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(
          angle = 45, hjust = 1, size = 8),
          plot.caption.position = "plot")
    }

    # ---- 3. the margin panel -----------------------------------------
    build_marg <- function() {
      r <- res()
      if (is.null(r)) return(cd_placeholder(NEED_RUN, "Margins"))
      a <- data.table::copy(r$asg)
      a[, Group := factor(Group, levels = sort_clusters(Group))]
      a[, Runner_z := Z - Margin]
      lvl <- c("assigned", "ambiguous", "not distinctive")
      a[, Call := factor(Call, levels = lvl)]
      ggplot2::ggplot(a, ggplot2::aes(y = Group)) +
        ggplot2::geom_vline(xintercept = 0, colour = "grey70",
                            linewidth = 0.4) +
        ggplot2::geom_segment(ggplot2::aes(x = Runner_z, xend = Z,
                                           yend = Group, colour = Call),
                              linewidth = 1.1) +
        ggplot2::geom_point(ggplot2::aes(x = Runner_z), shape = 21,
                            fill = "white", colour = "grey45", size = 2.2) +
        ggplot2::geom_point(ggplot2::aes(x = Z, colour = Call), size = 3) +
        ggplot2::geom_text(ggplot2::aes(x = Z, label = Module), hjust = -0.12,
                           size = 3, colour = "grey20") +
        ggplot2::scale_colour_manual(
          values = c(assigned = "#117733", ambiguous = "#DDAA33",
                     "not distinctive" = "#BB5566"),
          drop = FALSE, name = NULL) +
        ggplot2::scale_x_continuous(
          expand = ggplot2::expansion(mult = c(0.06, 0.34))) +
        ggplot2::labs(
          x = if (isTRUE(r$M$scaled)) "score, z across groups"
              else "mean score",
          y = NULL, title = "Winner and runner-up, per group",
          caption = cd_wrap(sprintf(paste(
            "Open circle: the runner-up module. Filled: the winner, named",
            "beside it. The bar is the margin between them; a group is",
            "called only when that margin reaches %.2f and the winner is",
            "above zero."), margin()), 92)) +
        cd_theme() +
        ggplot2::theme(plot.caption.position = "plot")
    }

    # ---- 4. cell cycle -----------------------------------------------
    build_phase <- function() {
      r <- res()
      cd <- shared$cd
      ph <- if (!is.null(r)) r$phase else
        if (cd_has_annot(cd) && "phase" %in% names(cd$dt))
          factor(cd$dt$phase[cd$emb$cells]) else NULL
      if (is.null(r) && is.null(ph))
        return(cd_placeholder(NEED_RUN, "Cell cycle"))
      if (is.null(ph))
        return(cd_placeholder(cd_wrap(paste(
          "This panel needs both cell cycle modules (G1/S and G2/M) at",
          "two measured members each. This panel does not carry them, so",
          "no phase is called -- rather than a phase called from half a",
          "module."), 58), "Cell cycle"))

      g <- .cd_group_vec(cd, r$group %|% "Cluster")
      d <- data.table::data.table(Phase = as.character(ph),
                                  Group = as.character(g))[!is.na(Group)]

      # Hold the panel to the same cell floor the assignment uses. A
      # neighbour graph routinely leaves a tail of isolated cells and
      # Leiden makes each one its own cluster -- on the built-in example
      # that is 80 one-cell clusters beside 5 real ones. A one-cell
      # group's phase split is 0 or 100 and says nothing, so drawing the
      # tail only costs the panel its x axis.
      sz <- d[, .(Cells = .N), by = Group]
      small <- sz[Cells < minc()]
      d <- d[!Group %in% small$Group]
      if (!nrow(d))
        return(cd_placeholder(cd_wrap(sprintf(paste(
          "Every group holds fewer than %d cells, the floor for a phase",
          "split. Lower the floor, or cluster more coarsely."), minc()),
          58), "Cell cycle"))
      d <- d[, .(Cells = .N), by = .(Group, Phase)]
      d[, Pct := 100 * Cells / sum(Cells), by = Group]
      d[, Group := factor(Group, levels = sort_clusters(unique(Group)))]
      d[, Phase := factor(Phase, levels = c("G1/S", "G2/M", "Non-cycling"))]
      ggplot2::ggplot(d, ggplot2::aes(Group, Pct, fill = Phase)) +
        ggplot2::geom_col(width = 0.78) +
        ggplot2::scale_fill_manual(values = c("G1/S" = "#4477AA",
                                              "G2/M" = "#EE6677",
                                              "Non-cycling" = "grey75"),
                                   name = NULL) +
        ggplot2::labs(
          x = NULL, y = "percent of the group's cells",
          title = "Cell cycle phase",
          caption = cd_wrap(paste(
            "A cell is called for whichever phase module it scores",
            "highest on, provided that score clears its control-matched",
            "baseline. Non-cycling covers G0, G1 and anything these two",
            "modules cannot see -- a fixed-timepoint panel cannot tell",
            "those apart.",
            if (nrow(small)) sprintf(paste(
              "%d group(s) holding %s cell(s) in total are under the",
              "%d-cell floor and are not drawn."),
              nrow(small), cd_n(sum(small$Cells)), minc()) else ""),
            92)) +
        cd_theme() +
        ggplot2::theme(plot.caption.position = "plot")
    }

    # ---- 5. composition ----------------------------------------------
    # The labels the composition is reported for: the applied ones when
    # the run carries an annotation, otherwise the proposal as it stands
    # in the boxes, edits included, and titled as not yet applied. It used
    # to wait for Apply, and a proposal that had not been applied left
    # this panel and its table empty in the export.
    proposed_map <- function(r) {
      a <- r$asg
      lab <- vapply(seq_len(nrow(a)), function(i)
        trimws(input[[paste0("lab_", i)]] %|% a$Label[i]), character(1))
      lab[!nzchar(lab)] <- a$Group[!nzchar(lab)]
      stats::setNames(lab, a$Group)
    }
    comp_src <- reactive({
      cd <- shared$cd
      if (is.null(cd) || !cd_has_emb(cd)) return(NULL)
      if (cd_has_annot(cd)) return(list(labels = NULL, status = "applied"))
      r <- res(); if (is.null(r)) return(NULL)
      list(labels = cd_annot_cell_labels(cd, proposed_map(r), r$group), status = "proposed")
    })
    NEED_COMP <- cd_wrap(paste(
      "Press Propose labels: the composition of the proposed states is drawn",
      "here at once, and of the applied states after Apply."), 58)

    build_comp <- function() {
      cd <- shared$cd
      src <- comp_src()
      if (is.null(src))
        return(cd_placeholder(if (!cd_has_emb(cd)) NO_EMB else NEED_COMP, "Composition"))
      applied <- identical(src$status, "applied")
      d <- cd_annot_composition(cd, by = "Group", labels = src$labels)
      if (is.null(d) || !nrow(d))
        return(cd_placeholder("Nothing to draw.", "Composition"))
      d <- data.table::copy(d)

      # Same floor, same reason: a group too small to be scored keeps
      # its own id as its label, so a tail of singleton clusters arrives
      # here as a tail of single-cell states. They would fill the legend
      # and squeeze the bars that carry the run.
      tot <- d[, .(Cells = sum(Cells)), by = Label]
      thin <- tot[Cells < minc()]
      d <- d[!Label %in% thin$Label]
      if (!nrow(d))
        return(cd_placeholder(cd_wrap(sprintf(paste(
          "Every %s state holds fewer than %d cells. Lower the",
          "floor, or cluster more coarsely, then propose again."),
          if (applied) "applied" else "proposed", minc()), 58), "Composition"))
      d[, Label := factor(Label, levels = sort_clusters(unique(Label)))]
      ggplot2::ggplot(d, ggplot2::aes(Group, Pct, fill = Label)) +
        ggplot2::geom_col(position = ggplot2::position_dodge(0.82),
                          width = 0.78) +
        ggplot2::geom_errorbar(
          ggplot2::aes(ymin = pmax(0, Pct - PctSD), ymax = Pct + PctSD),
          position = ggplot2::position_dodge(0.82), width = 0.2,
          linewidth = 0.4, colour = "grey30", na.rm = TRUE) +
        cd_scale_fill(nlevels(d$Label)) +
        ggplot2::labs(
          x = NULL, y = "percent of the well's embedded cells", fill = NULL,
          title = if (applied) "State composition by condition (applied labels)"
                  else "State composition by condition (proposed labels, not yet applied)",
          caption = cd_wrap(paste(
            if (!applied) paste("These are the proposed labels as they stand in the",
                                "boxes; Apply writes them to the run.") else "",
            "Bars are the mean over wells and the whiskers the spread",
            "between them: a state whose between-well spread rivals its",
            "between-condition difference is a plate effect, and this is",
            "where that shows.",
            if (nrow(thin)) sprintf(paste(
              "%d state(s) holding %s cell(s) in total are under the",
              "%d-cell floor and are not drawn."),
              nrow(thin), cd_n(sum(thin$Cells)), minc()) else ""),
            96)) +
        cd_theme() +
        ggplot2::theme(plot.caption.position = "plot")
    }

    plotBoxServer("map", build_map, registry, "annot_map")
    plotBoxServer("heat", build_heat, registry, "annot_modules")
    plotBoxServer("marg", build_marg, registry, "annot_margins")
    plotBoxServer("phase", build_phase, registry, "annot_phase")
    plotBoxServer("comp", build_comp, registry, "annot_composition")

    tableBoxServer("asgtab", function() {
      r <- res()
      if (is.null(r)) return(data.frame(note = gsub("\\s+", " ", NEED_RUN)))
      a <- r$asg
      data.frame(Group = a$Group, Cells = a$Cells, Label = a$Label,
                 Module = a$Module,
                 Z = a$Z, Margin = a$Margin, Runner_up = a$Runner,
                 Members_carried = a$Size, Call = a$Call)
    }, registry, "annot_assignments")

    tableBoxServer("modtab", function() {
      cd <- shared$cd
      if (is.null(cd) || !cd_has_norm(cd))
        return(data.frame(note = paste("Normalize the run first (Normalization tab): this table",
                                       "then lists which curated modules the panel can score.")))
      s <- sets()
      if (!length(s)) return(data.frame(note = gsub("\\s+", " ", NO_SETS)))
      data.frame(
        Module = names(s),
        Members_carried = vapply(s, function(x) length(x$features), 1L),
        Members_declared = vapply(s, function(x) length(x$targets), 1L),
        Not_measured = vapply(s, function(x)
          paste(x$dropped, collapse = ", "), character(1)),
        row.names = NULL)
    }, registry, "annot_module_support")

    tableBoxServer("comptab", function() {
      cd <- shared$cd
      src <- comp_src()
      if (is.null(src)) return(data.frame(note = gsub("\\s+", " ", NEED_COMP)))
      d <- cd_annot_composition(cd, by = "Group", labels = src$labels)
      if (is.null(d) || !nrow(d)) return(data.frame(note = "No embedded cell carries a label."))
      data.frame(Labels = src$status, Group = d$Group, Label = d$Label, Wells = d$Wells,
                 Cells = d$Cells, Pct = round(d$Pct, 2),
                 Pct_SD_between_wells = round(d$PctSD, 2))
    }, registry, "annot_composition_table")

    invisible(list(result = res))
  })
}
