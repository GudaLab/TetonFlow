# =====================================================================
# TetonFlow :: R/mod_de.R
#
# Differential analysis between conditions.
#
# Every panel on this page is built around one claim: the replicate is
# the well. The engine aggregates cells to wells before testing, this
# page shows the wells behind each call (the "one target, well by well"
# panel is there so a p-value of 1e-12 from four wells can be judged
# rather than believed), and the model box says which engine, which
# dispersion fit and which depth correction produced the column being
# read.
#
# The fold-change floor is drawn as a pair of guide lines and reported
# as a column. It never filters: a targeted panel compresses fold
# changes -- on the bundled run every FDR-significant call sits under
# log2 0.5 -- so an effect-size cut would empty the page of exactly the
# findings it was meant to sharpen.
# =====================================================================

# Preference order for the default contrast factor: the condition
# column if the manifest has one, else whatever the run offers.
CD_DE_FACTOR_ORDER <- c("Group", "Condition", "WellLabel", "Treatment",
                        "TimeH", "CellType", "Replicate")

deUI <- function(id) {
  ns <- NS(id)
  tagList(

    # ---- 1. controls ------------------------------------------------
    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Contrast",
          uiOutput(ns("factor_pick")),
          fluidRow(column(6, uiOutput(ns("ref_pick"))),
                   column(6, uiOutput(ns("alt_pick")))),
          uiOutput(ns("assay_pick")),
          radioButtons(ns("compartment"), "Compartment",
                       choices = cd_compartment_choices(),
                       selected = "cell"),
          div(class = "cd-note",
              cd_wrap(paste(
                "One compartment at a time: the same target measured in",
                "the cell and in the nucleus shares a display name, and",
                "testing both at once would put two different",
                "measurements on one row. Cytoplasm is whole cell minus",
                "nucleus, per cell, computed when the run is loaded; a",
                "target that moves into the nucleus rises there and falls",
                "here."), 110)),
          checkboxInput(ns("morph_on"), "Also test morphology (well medians)", FALSE),
          conditionalPanel(
            condition = sprintf("input['%s'] === true", ns("morph_on")),
            uiOutput(ns("morph_pick"))),
          cd_run_button(ns("go"), "Run contrast"),
          uiOutput(ns("run_note"))),

      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Model",
          radioButtons(ns("size"), "Depth correction (count assays)",
                       choices = c("Median of ratios" = "ratio",
                                   "Total counts in the well" = "total"),
                       selected = "ratio"),
          div(class = "cd-note",
              cd_wrap(paste(
                "Wells differ in cells and in staining efficiency, so a",
                "raw total is not comparable. Median of ratios is robust",
                "to a few targets moving hard; the total is what you want",
                "if the panel as a whole is expected to shift. Both are",
                "reported in the run note so the choice is never",
                "invisible."), 110)),
          checkboxInput(ns("shrink"), "Shrink fold changes", TRUE),
          div(class = "cd-note",
              cd_wrap(paste(
                "A low-count target can post a huge fold change on noise.",
                "Shrinkage pulls those toward zero in proportion to their",
                "uncertainty; the p-value is unaffected."), 110)),
          fluidRow(
            column(6, numericInput(ns("minwell"), "Min cells per well",
                                   value = CD_DE_MIN_WELL, min = 10,
                                   max = 5000, step = 10)),
            column(6, checkboxInput(ns("composition"),
                                    "Cluster composition", TRUE))),
          div(class = "cd-note",
              cd_wrap(paste(
                "A well with a handful of surviving cells is not a",
                "replicate. Wells under the floor are dropped from the",
                "design and named in the run note."), 110))),

      box(width = 4, status = "info", solidHeader = TRUE,
          title = "Reporting",
          fluidRow(
            column(6, numericInput(ns("alpha"), "FDR", value = 0.05,
                                   min = 0.001, max = 0.5, step = 0.01)),
            column(6, numericInput(ns("floor"), "log2 fold-change floor",
                                   value = 0.25, min = 0, max = 4,
                                   step = 0.05))),
          div(class = "cd-note",
              cd_wrap(paste(
                "Significance is the FDR. The floor is REPORTED, not",
                "applied: it appears as the PassesFloor column and as",
                "dashed guides on the volcano, and the caption says how",
                "many significant calls fall under it. A 25-target panel",
                "of signalling proteins moves by tenths of a log2, and a",
                "filter at 1.0 would return an empty table from a real",
                "response."), 112)),
          numericInput(ns("topn"), "Labelled / heatmap targets",
                       value = 12, min = 3, max = 60, step = 1),
          uiOutput(ns("target_pick")),
          uiOutput(ns("design_note")))),

    # ---- 2. figures -------------------------------------------------
    fluidRow(
      plotBoxUI(ns("volcano"), "Volcano", height = 470, width = 6),
      plotBoxUI(ns("ma"), "Fold change against abundance",
                height = 470, width = 6)),

    fluidRow(
      plotBoxUI(ns("pbheat"), "Top targets, well by well",
                height = 520, width = 7),
      plotBoxUI(ns("targetwell"), "One target, every well",
                height = 520, width = 5)),

    fluidRow(
      plotBoxUI(ns("compshift"), "Cluster composition", height = 470,
                width = 7),
      plotBoxUI(ns("depth"), "What each well contributed", height = 470,
                width = 5)),

    # ---- 3. tables --------------------------------------------------
    fluidRow(
      tableBoxUI(ns("stattab"), "Differential statistics", width = 7),
      tableBoxUI(ns("comptab"), "Composition shifts", width = 5)),
    fluidRow(tableBoxUI(ns("designtab"), "Well design", width = 12)),

    # ---- 4. morphology (well medians) ---------------------------------
    fluidRow(
      plotBoxUI(ns("morph_plot"), "Morphology contrast (well medians)", width = 6,
                height = "470px"),
      tableBoxUI(ns("morph_tab"), "Morphology statistics", width = 6))
  )
}

deServer <- function(id, shared, registry, goto) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    minwell <- reactive(as.integer(input$minwell %|% CD_DE_MIN_WELL))

    # ---- pickers, built from the run --------------------------------
    # What each contrast picker selects by default -- shared with the run
    # observer, which uses it until the browser has reported the picker.
    default_group <- function(f) {
      if (!length(f)) return(NULL)
      pref <- intersect(CD_DE_FACTOR_ORDER, unname(f))
      if (length(pref)) pref[[1L]] else unname(f)[[1L]]
    }
    default_ref <- function(l) if (length(l)) l[[1L]] else NULL
    # last level by natural order: on a time course that is the furthest
    # point from the baseline, which is the contrast a reader nearly
    # always wants first.
    default_alt <- function(l) if (length(l)) l[[length(l)]] else NULL

    output$factor_pick <- renderUI({
      cd <- shared$cd
      f <- if (is.null(cd) || is.null(cd$dt)) character(0)
           else cd_de_factors(cd, minwell())
      if (!length(f))
        return(div(class = "cd-note cd-warn",
                   cd_wrap(paste(
                     "No well-level column has two levels with two usable",
                     "wells each, so no contrast can be tested with the",
                     "well as the replicate. Load a run with a plate",
                     "manifest, or lower the cells-per-well floor."), 110)))
      selectInput(ns("group"), "Compare wells by", choices = f,
                  selected = default_group(f))
    })

    lv <- reactive({
      cd <- shared$cd; g <- input$group
      if (is.null(cd) || is.null(g) || !nzchar(g)) character(0)
      else cd_de_levels(cd, g, minwell())
    })

    output$ref_pick <- renderUI({
      l <- lv(); if (!length(l)) return(NULL)
      selectInput(ns("ref"), "Baseline", choices = l, selected = default_ref(l))
    })
    output$alt_pick <- renderUI({
      l <- lv(); if (!length(l)) return(NULL)
      selectInput(ns("alt"), "Compared with", choices = l,
                  selected = default_alt(l))
    })
    output$assay_pick <- renderUI({
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt)) return(NULL)
      av <- cd_assays(cd)$assay
      if (!length(av)) return(NULL)
      ch <- stats::setNames(av, vapply(av, function(a) sprintf(
        "%s (%s)", unname(CD_ASSAY_LABELS[[a]]) %||% a,
        cd_assay_scale(cd, a, input$compartment %|% "cell")), character(1)))
      checkboxGroupInput(ns("assays"), "Assays", choices = ch, selected = av)
    })
    output$target_pick <- renderUI({
      de <- shared$cd[["de"]]
      if (is.null(de)) return(NULL)
      tb <- de$table[is.finite(FDR)]
      if (!nrow(tb)) return(NULL)
      ch <- paste0(tb$Assay, ":", tb$Feature)
      selectInput(ns("target"), "Target for the well panel",
                  choices = stats::setNames(ch, sprintf(
                    "%s  (FDR %.3g)", tb$Label, tb$FDR)),
                  selected = ch[[1L]])
    })

    # ---- run -------------------------------------------------------
    observeEvent(input$go, {
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt)) {
        mark_failed(session, "no run is loaded")
        cd_notify("Load a run before testing a contrast.", "error"); return()
      }
      # The pickers' own defaults until the browser has reported them
      # (cd_picked). A baseline or comparison not among the levels of the
      # chosen factor is the previous factor's, left until its picker
      # re-draws; the picker is about to show its default, so that is used.
      g <- cd_picked(input, "group", default_group(cd_de_factors(cd, minwell())))
      l <- if (is.null(g) || !nzchar(g)) character(0) else cd_de_levels(cd, g, minwell())
      ref <- cd_picked(input, "ref", default_ref(l))
      alt <- cd_picked(input, "alt", default_alt(l))
      if (length(l) && !is.null(ref) && !ref %in% l) ref <- default_ref(l)
      if (length(l) && !is.null(alt) && !alt %in% l) alt <- default_alt(l)
      if (is.null(g) || is.null(ref) || is.null(alt)) {
        mark_failed(session, "no contrast is selected"); return()
      }
      if (identical(ref, alt)) {
        mark_failed(session, "the two sides are the same group")
        cd_notify("Pick two different groups.", "error"); return()
      }
      a <- cd_picked(input, "assays", cd_assays(cd)$assay)
      if (!length(a)) { mark_failed(session, "no assay is selected"); return() }
      runlog_note(shared, sprintf("contrast %s: %s vs %s, assays %s",
                                  g, alt, ref, paste(a, collapse = " + ")),
                  level = "DE")

      out <- withProgress(message = cd_progress_msg("de", "Run differential analysis"), value = 0.05, {
        with_runlog(shared, tryCatch(
          cd_de_run(cd, group = g, ref = ref, alt = alt, assays = a,
                    compartment = input$compartment %|% "cell",
                    size = input$size %|% "ratio",
                    shrink = isTRUE(input$shrink),
                    floor = input$floor %|% 0.25,
                    min_cells = minwell(),
                    composition = isTRUE(input$composition),
                    progress = function(msg) {
                      incProgress(0.1, detail = msg)
                      runlog_note(shared, msg, level = "DE")
                    }),
          error = function(e) e))
      })
      if (inherits(out, "error")) {
        mark_failed(session, conditionMessage(out))
        runlog_note(shared, paste("contrast failed:", conditionMessage(out)),
                    level = "FAIL")
        cd_notify(paste("Contrast failed:", conditionMessage(out)), "error")
        return()
      }
      al <- input$alpha %|% 0.05
      nsig <- sum(out$table$FDR <= al, na.rm = TRUE)
      nfl <- sum(out$table$FDR <= al & !out$table$PassesFloor, na.rm = TRUE)
      # Morphology, when asked for: well medians of the chosen families
      # and stains (R/04b_contrasts.R, cd_de_morphology), on the same
      # contrast and the same usable wells. Kept as its own table: its
      # features are on several scales (log ratios and plain differences),
      # which do not belong in one fold-change column with the assays.
      if (isTRUE(input$morph_on)) {
        mc <- morph_cols()
        mo <- if (!length(mc)) simpleError("no morphology feature matches the chosen families and stains")
              else with_runlog(shared, tryCatch(
                cd_de_morphology(cd, g, ref, alt, features = mc, min_cells = minwell()),
                error = function(e) e))
        if (inherits(mo, "error")) {
          runlog_note(shared, paste("morphology contrast not run:", conditionMessage(mo)),
                      level = "FAIL")
          cd_notify(paste("Morphology contrast not run:", conditionMessage(mo)), "warning")
        } else {
          out$morph <- mo
          out$meta$morph_families <- input$morph_fam
          out$meta$morph_stains <- input$morph_stain
          runlog_note(shared, sprintf("morphology: %d of %d features at FDR <= %s",
                                      sum(mo$FDR <= al, na.rm = TRUE), nrow(mo), format(al)),
                      level = "DE")
        }
      }
      cd[["de"]] <- out
      cd <- stage_mark(cd, "de", detail = sprintf(
        "%s vs %s%s on %d wells: %d of %d tests at FDR <= %s%s",
        out$meta$alt, out$meta$ref,
        switch(out$meta$compartment %||% "cell", nuclear = " (nuclear)",
               cytoplasm = " (cytoplasm, whole cell minus nucleus)", ""),
        out$meta$wells, nsig, nrow(out$table), format(al),
        if (!is.null(out$morph)) sprintf("; morphology %d of %d features",
                                        sum(out$morph$FDR <= al, na.rm = TRUE),
                                        nrow(out$morph)) else ""))
      shared$cd <- cd

      # One CSV per contrast, snapshotted so a second contrast does not
      # rewrite the first one's export.
      isolate(local({
        snap <- data.table::copy(out$table)
        nm <- paste0("de_", gsub("^_+|_+$", "", gsub(
          "[^A-Za-z0-9]+", "_", cd_de_label(out))))
        registry$tables[[nm]] <- function() snap
        registry$table_pages[[nm]] <- .page_of(session)
      }))
      isolate(for (aa in unique(out$table$Assay)) local({
        a2 <- aa
        nm <- paste0("de_", a2)
        registry$tables[[nm]] <- function() {
          d <- shared$cd[["de"]]$table
          if (is.null(d)) NULL else d[d$Assay == a2]
        }
        registry$table_pages[[nm]] <- .page_of(session)
      }))

      runlog_note(shared, sprintf(
        "%d of %d tests significant at FDR <= %s; %d of those under the log2 %s floor",
        nsig, nrow(out$table), format(al), nfl, format(out$meta$floor)),
        level = "DE")
      mark_done(session)
      cd_notify(sprintf(paste("%s vs %s: %d significant of %d.",
                              "%d sit under the fold-change floor -- the",
                              "floor is reported, not applied."),
                        out$meta$alt, out$meta$ref, nsig, nrow(out$table),
                        nfl), "message")
    })

    # ---- shared accessors ------------------------------------------
    # Builders return a placeholder when the contrast has not been run:
    # that is a state with an instruction, not a failure, and routing it
    # through cd_try_plot would report it as "could not be drawn".
    de_or_null <- function() {
      de <- shared$cd[["de"]]
      if (is.null(de) || is.null(de$table) || !nrow(de$table)) NULL else de
    }
    NEED_RUN <- cd_wrap(paste("Pick a baseline and a comparison group,",
                              "then press Run contrast."), 44)
    alpha <- function() input$alpha %|% 0.05
    flr   <- function() input$floor %|% 0.25
    topn  <- function() as.integer(input$topn %|% 12)

    engine_line <- .cd_de_engine_line

    # ---- figures ----------------------------------------------------
    # The builders live in R/04c_de_plots.R, shared with the batch
    # comparisons page; this page supplies its own inputs and the
    # placeholder that says which button to press.
    build_volcano <- function() {
      de <- de_or_null(); if (is.null(de)) return(cd_placeholder(NEED_RUN))
      cd_de_volcano_plot(de, alpha = alpha(), floor = flr(), topn = topn())
    }
    build_ma <- function() {
      de <- de_or_null(); if (is.null(de)) return(cd_placeholder(NEED_RUN))
      cd_de_ma_plot(de, alpha = alpha(), floor = flr(), topn = topn())
    }
    build_pbheat <- function() {
      de <- de_or_null(); if (is.null(de)) return(cd_placeholder(NEED_RUN))
      cd_de_well_heatmap(de, topn = topn())
    }
    build_targetwell <- function() {
      de <- de_or_null(); if (is.null(de)) return(cd_placeholder(NEED_RUN))
      cd_de_target_plot(de, key = input$target)
    }
    build_compshift <- function() {
      de <- de_or_null(); if (is.null(de)) return(cd_placeholder(NEED_RUN))
      if (is.null(de$comp))
        return(cd_placeholder(cd_wrap(paste(
          "Cluster composition needs clusters. Run the clustering tab,",
          "then this contrast again with composition ticked."), 44)))
      cd_shares_plot(de$comp, de$meta$ref, de$meta$alt, alpha = alpha())
    }
    build_depth <- function() {
      de <- de_or_null(); if (is.null(de)) return(cd_placeholder(NEED_RUN))
      cd_de_depth_plot(de)
    }

    # ---- notes ------------------------------------------------------
    output$run_note <- renderUI({
      de <- shared$cd[["de"]]
      if (is.null(de)) return(NULL)
      m <- de$meta
      at <- de$table
      al <- alpha()
      lines <- c(
        sprintf("<strong>%s</strong>", htmltools::htmlEscape(cd_de_label(de))),
        sprintf("%d usable wells (%d vs %d); %d dropped under %s cells",
                m$wells, m$n_alt, m$n_ref, length(m$dropped),
                cd_n(m$min_cells)),
        sprintf("%d of %d tests at FDR <= %s, %d of those under the log2 %s floor",
                sum(at$FDR <= al, na.rm = TRUE), nrow(at), format(al),
                sum(at$FDR <= al & !at$PassesFloor, na.rm = TRUE),
                format(m$floor)),
        htmltools::htmlEscape(engine_line(de)),
        sprintf("depth: %s%s", m$size,
                if (isTRUE(m$shrink)) ", fold changes shrunk" else ""))
      if (length(m$dropped))
        lines <- c(lines, sprintf("dropped: %s",
                                  paste(m$dropped, collapse = ", ")))
      div(class = "cd-note", HTML(paste(lines, collapse = "<br/>")))
    })

    output$design_note <- renderUI({
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt)) return(NULL)
      des <- cd_well_design(cd, minwell())
      if (is.null(des)) return(NULL)
      div(class = "cd-note",
          cd_wrap(sprintf(paste(
            "%d of %d wells clear the %s-cell floor, %s cells in all.",
            "A contrast needs two on each side."),
            sum(des$Usable), nrow(des), cd_n(minwell()),
            cd_n(sum(des$CellsKept))), 110))
    })

    # The compartments this run has: offered once per load.
    observeEvent(shared$cd$loaded_at, {
      ch <- cd_compartment_choices(shared$cd)
      sel <- input$compartment %|% "cell"
      updateRadioButtons(session, "compartment", choices = ch,
                         selected = if (sel %in% ch) sel else "cell")
    }, ignoreNULL = TRUE)

    # ---- morphology (well medians) -----------------------------------
    output$morph_pick <- renderUI({
      cd <- shared$cd
      if (!isTRUE(cd_has_morph(cd)))
        return(div(class = "cd-note cd-dim", "This run carries no morphology features."))
      fam <- cd_morph_families(cd); st <- cd_morph_channels(cd)
      tagList(
        selectizeInput(ns("morph_fam"), "Morphology families", choices = fam,
                       selected = intersect(CD_MO_FAMILIES, fam), multiple = TRUE),
        selectizeInput(ns("morph_stain"), "Stains (intensity, texture, granularity...)",
                       choices = st, selected = st, multiple = TRUE),
        div(class = "cd-small cd-dim", textOutput(ns("morph_count"), inline = TRUE)))
    })
    morph_cols <- reactive({
      cd <- shared$cd
      if (!isTRUE(cd_has_morph(cd))) return(character(0))
      fam <- input$morph_fam %||% character(0)
      st <- input$morph_stain %||% character(0)
      cl <- cd$cls
      k <- !is.na(cl$class) & cl$class == "morph" & cl$family %in% fam &
        (is.na(cl$channel) | cl$channel %in% st)
      intersect(cl$col[k], names(cd$dt))
    })
    output$morph_count <- renderText(sprintf(
      "%d features selected. Shape (AreaShape) and location features have no stain.",
      length(morph_cols())))

    build_morph <- function() {
      de <- shared$cd[["de"]]
      if (is.null(de)) return(cd_placeholder("Run a contrast first.", "Morphology"))
      if (is.null(de$morph))
        return(cd_placeholder(cd_wrap(paste(
          "Tick 'Also test morphology (well medians)' beside the contrast and",
          "run it again to test the morphology features on the same wells.")), "Morphology"))
      m <- de$meta
      cd_contrast_effect_plot(de$morph, m$ref, m$alt, input$alpha %|% 0.05,
                              what = "morphology feature", labels = TRUE)
    }
    plotBoxServer("morph_plot", function() cd_try_plot(build_morph(), "The morphology contrast"),
                  registry, "de_morphology")
    tableBoxServer("morph_tab", function() {
      mo <- shared$cd[["de"]]$morph
      if (is.null(mo)) return(data.frame(note = "No morphology contrast has been run."))
      d <- data.table::copy(mo)
      fam <- shared$cd$cls$family[match(d$Feature, shared$cd$cls$col)]
      st <- shared$cd$cls$channel[match(d$Feature, shared$cd$cls$col)]
      d[, `:=`(Family = fam, Stain = st)]
      for (k in c("MedianRef", "MedianAlt", "Ratio", "Diff", "SE", "Stat"))
        if (k %in% names(d)) data.table::set(d, j = k, value = signif(d[[k]], 4))
      data.table::setcolorder(d, c("Feature", "Label", "Family", "Stain"))
      as.data.frame(d)
    }, registry, "de_morphology_statistics")

    # ---- wiring -----------------------------------------------------
    plotBoxServer("volcano", function()
      cd_try_plot(build_volcano(), "The volcano"), registry, "volcano")
    plotBoxServer("ma", function()
      cd_try_plot(build_ma(), "The abundance plot"), registry,
      "de_fold_change_vs_abundance")
    plotBoxServer("pbheat", function()
      cd_try_plot(build_pbheat(), "The well heatmap"), registry,
      "de_top_targets_by_well")
    plotBoxServer("targetwell", function()
      cd_try_plot(build_targetwell(), "The target panel"), registry,
      "de_target_by_well")
    plotBoxServer("compshift", function()
      cd_try_plot(build_compshift(), "The composition panel"), registry,
      "composition_shifts")
    plotBoxServer("depth", function()
      cd_try_plot(build_depth(), "The well contribution panel"), registry,
      "de_well_depth")

    de_display <- function() {
      de <- shared$cd[["de"]]
      if (is.null(de) || is.null(de$table)) return(NULL)
      d <- data.table::copy(de$table)
      for (k in c("BaseMean", "log2FC", "SE", "Stat"))
        if (k %in% names(d)) data.table::set(d, j = k, value = round(d[[k]], 4))
      d
    }
    tableBoxServer("stattab", de_display, registry, "de_statistics")
    # The well heatmap's numbers, export-only: each top target's value in
    # every well on the comparison scale and the z score the figure draws.
    register_tables(registry, session, list(
      de_top_targets_by_well_values = function() {
        de <- de_or_null(); if (is.null(de)) return(NULL)
        cd_de_well_values(de, topn = topn())
      }))
    tableBoxServer("comptab", function() {
      cm <- shared$cd[["de"]]$comp
      if (is.null(cm)) return(NULL)
      d <- data.table::copy(cm)
      for (k in c("FracRef", "FracAlt", "log2FC", "SE", "Stat", "Dispersion"))
        if (k %in% names(d)) data.table::set(d, j = k, value = round(d[[k]], 4))
      d
    }, registry, "composition_shifts")
    tableBoxServer("designtab", function() {
      cd <- shared$cd
      if (is.null(cd) || is.null(cd$dt)) return(NULL)
      cd_well_design(cd, minwell())
    }, registry, "well_design")

    invisible(NULL)
  })
}
