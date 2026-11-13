# =====================================================================
# TetonFlow :: R/mod_views.R
#
# Feature views: the top N targets per cluster, drawn five ways.
#
# The markers page answers "which targets mark this cluster, and how
# strongly" -- it is a statistics page and its figures are tests. This
# page answers the next question, "show me those targets", and its
# figures are distributions: a heatmap, a dot plot, a grid of embedding
# panels, violins and ridges over the same target set, any of them
# splittable by condition.
#
# Three decisions worth stating, because they are what make the five
# views comparable rather than five separate stories:
#
#   1. ONE TARGET SET, ONE ORDER. All five views read the same
#      cd_top_features() selection in the same cd_feature_order() order
#      -- by assay, then by the group each target marks, then by rank.
#      A heatmap in test order beside a violin in alphabetical order is
#      the same five targets read as two different figures.
#   2. THE SELECTION IS NOT RECOMPUTED HERE. It comes from the marker
#      statistics the markers page stored. When those were computed on
#      a different grouping, this page says so and draws nothing --
#      preferable to two numbers for one claim.
#   3. THE ASSAY IS ALWAYS NAMED. A panel mixing protein with
#      morphology is comparing an abundance to a shape, so every view
#      carries the assay: as a facet on the heatmap and the dot plot,
#      in the strip on the grid, on the axis elsewhere.
#
# One "Show labels" checkbox drives every label on the page -- cluster
# labels on the grid, values in the heatmap cells, n under each violin.
# It works because the engine's label layer is a no-op when off, so no
# view needs a branch for it.
# =====================================================================

CD_VIEW_KINDS <- c(
  "Heatmap (target x group)"        = "heat",
  "Dot plot (fraction and level)"   = "dot",
  "Feature plots on the embedding"  = "grid",
  "Violin by group"                 = "violin",
  "Ridges by group"                 = "ridge",
  "Panel profile (every target)"    = "profile",
  "Abundance (group x condition)"   = "abundance",
  "Target correlation"              = "corr"
)

# The profile view draws the whole measured panel rather than the top N.
# Beyond about this many rows the target names stop being readable at
# any figure height, so the panel is ranked by how much any group moves
# the target and cut here, with the omission stated.
CD_VIEW_PROFILE_MAX <- 80L

CD_VIEW_SCALES <- c(
  "z score within each target" = "z",
  "as measured"                = "native"
)


viewsUI <- function(id) {
  ns <- NS(id)
  tagList(

    fluidRow(
      box(width = 12, status = "primary", solidHeader = TRUE,
          title = "Gene Plots",
          div(class = "cd-note",
              cd_wrap(paste(
                "The targets that mark each group, drawn as distributions",
                "rather than as tests. The set comes from the markers",
                "page's own statistics, so these panels and that table",
                "can never disagree; run the markers page first. Any view",
                "can be split by condition, and every panel then states",
                "its own cell count."), 150)),
          uiOutput(ns("status")))
    ),

    fluidRow(
      box(width = 12, status = "primary", solidHeader = TRUE,
          title = "What to draw",
          fluidRow(
            column(2, selectInput(ns("kind"), "View",
                                  choices = CD_VIEW_KINDS,
                                  selected = "heat", width = "100%")),
            column(2, uiOutput(ns("group_ui"))),
            column(2, uiOutput(ns("split_ui"))),
            column(2, numericInput(ns("topn"), "Targets per group",
                                   value = 5, min = 1, max = 20, step = 1)),
            column(2, uiOutput(ns("assay_ui"))),
            column(2,
                   radioButtons(ns("scale"), "Values",
                                choices = CD_VIEW_SCALES, selected = "z"),
                   checkboxInput(ns("labels"), "Show labels", TRUE),
                   checkboxInput(ns("uponly"), "Up in the group only",
                                 TRUE))),
          div(class = "cd-note",
              cd_wrap(paste(
                "A z score is computed within each target over every drawn",
                "cell, so one colour means one value in every panel of a",
                "split. \"As measured\" keeps the normalized units, which",
                "are comparable within an assay and not across assays."),
                150)))
    ),

    fluidRow(plotBoxUI(ns("main"), NULL, height = "640px", width = 12)),

    fluidRow(
      tableBoxUI(ns("toptab"), "The target set these views draw",
                 width = 12)
    )
  )
}


viewsServer <- function(id, shared, registry, goto = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # ---- controls, from what the run can actually support ------------
    output$group_ui <- renderUI({
      cd <- shared$cd
      ch <- if (is.null(cd)) c(Cluster = "Cluster") else cd_marker_group_choices(cd)
      selectInput(ns("group"), "Group by", choices = ch,
                  selected = cd_keep_choice(isolate(input$group), ch), width = "100%")
    })

    output$split_ui <- renderUI({
      ch <- cd_split_choices(shared$cd)
      selectInput(ns("split"), "Split by",
                  choices = ch,
                  selected = cd_keep_choice(isolate(input$split), ch, "none"), width = "100%")
    })

    output$assay_ui <- renderUI({
      cd <- shared$cd
      av <- if (cd_has_norm(cd)) names(cd$norm$assays) else character(0)
      checkboxGroupInput(ns("assays"), "Assays",
                         choices = stats::setNames(av, cd_assay_label(av)),
                         selected = av)
    })

    group <- reactive(input$group %|% "Cluster")
    split <- reactive(input$split %|% "none")
    topn  <- reactive(max(1L, as.integer(input$topn %|% 5)))
    assays <- reactive({
      a <- input$assays
      if (is.null(a) || !length(a)) {
        if (cd_has_norm(shared$cd)) names(shared$cd$norm$assays) else NULL
      } else a
    })
    show_labels <- reactive(isTRUE(input$labels))
    use_z <- reactive(identical(input$scale %|% "z", "z"))

    # ---- the target set, shared by all five views --------------------
    top <- reactive({
      cd <- shared$cd
      if (!cd_has_emb(cd) || !cd_has_norm(cd)) return(NULL)
      cd_top_features(cd, group = group(), n = topn(), assays = assays(),
                      max_padj = FDR_ALPHA, up_only = isTRUE(input$uponly))
    })

    feats <- reactive({
      t <- top()
      if (is.null(t) || inherits(t, "cd_no_features")) return(character(0))
      cd_feature_order(t)
    })

    splitting <- reactive(!identical(split(), "none") && nzchar(split()))

    # The per-cell table every view reads, with the split's panel labels
    # already attached. Attached once, here, so the heatmap's columns and
    # the violin's panels carry the same levels with the same counts --
    # and counted by cell, since this table holds one row per cell per
    # target.
    # The groups the statistics cover.
    #
    # A neighbour graph leaves isolated cells behind and the community
    # detection makes each one its own cluster: on the full example that
    # is 80 one-cell clusters beside 5 real ones. The marker test never
    # tested them -- they sit under its cell floor -- so drawing them
    # gives 85 heatmap columns and 85 violin slots that the page has
    # nothing to say about, and costs every panel its axis. The groups
    # in the marker table are every group that WAS tested, significant
    # or not, which is the right set: a tested group with no marker is
    # a real result and belongs on the axis.
    kept_groups <- reactive({
      mk <- shared$cd$markers
      if (is.null(mk) || !NROW(mk)) return(NULL)
      unique(as.character(mk$Group))
    })

    # Filter a per-cell table to those groups, and hand back the
    # sentence that says what went.
    #
    # Returned, not stashed in a shared reactive. A shared note meant
    # the profile panel -- which builds its own table rather than
    # reading long() -- printed whichever note the last panel had left
    # behind: a caption claiming an omission that had not happened in
    # the figure it sat under. A note belongs to the table it describes.
    drop_untested <- function(d) {
      kg <- kept_groups()
      if (is.null(kg) || is.null(d) || !nrow(d))
        return(list(d = d, note = ""))
      n0 <- data.table::uniqueN(d$Group)
      gone <- d[!Group %in% kg]
      keep <- d[Group %in% kg]
      list(d = keep,
           note = if (!nrow(gone)) "" else sprintf(paste(
             "%d of %d group(s), holding %s cell(s), were too small for",
             "the marker test and are not drawn."),
             n0 - data.table::uniqueN(keep$Group), n0,
             cd_n(data.table::uniqueN(gone$Cell))))
    }

    # The per-cell table for a given split. long() is this for the page's
    # own split; the dot-plot tables call it for "none" and "Condition"
    # so the export carries both whatever the page shows.
    make_long <- function(split_by) {
      f <- feats(); if (!length(f)) return(NULL)
      split_on <- !is.null(split_by) && !identical(split_by, "none") && nzchar(split_by)
      d <- cd_feature_long(shared$cd, f, group = group(),
                           split = if (split_on) split_by else "none")
      if (is.null(d) || !nrow(d)) return(NULL)
      d[, Label := cd_short_label(Label)]
      dt0 <- drop_untested(d)
      d <- dt0$d
      if (is.null(d) || !nrow(d)) return(NULL)
      gnote <- dt0$note
      # setattr, not structure(): structure() copies, and a copy of a
      # 300,000-row table per reactive invalidation is a cost with no
      # benefit here.
      tag <- function(x, n, note) {
        data.table::setattr(x, "split_n", n)
        data.table::setattr(x, "split_note", note)
        data.table::setattr(x, "group_note", gnote)
        x
      }
      if (!split_on) return(tag(d, 1L, ""))
      sp <- cd_split_apply(d, "Split", count_by = "Cell")
      tag(sp$d, sp$n, sp$note)
    }
    long <- reactive(make_long(split()))

    split_n <- reactive({ d <- long(); if (is.null(d)) 1L else
      attr(d, "split_n") %||% 1L })
    split_note <- reactive({ d <- long(); if (is.null(d)) "" else
      attr(d, "split_note") %||% "" })
    group_note <- reactive({ d <- long(); if (is.null(d)) "" else
      attr(d, "group_note") %||% "" })

    # Panel budget.
    #
    # A split multiplies panels by its level count: 16 targets over 6
    # conditions is 96 violins, which is not a figure at any size. The
    # distribution views therefore draw the strongest few targets and
    # say how many they left out. The heatmap and the dot plot are not
    # capped -- a cell and a dot stay legible at 16 rows where a violin
    # does not.
    CD_VIEW_MAX_PANELS <- 24L
    draw_feats <- reactive({
      f <- feats(); if (!length(f)) return(f)
      budget <- max(2L, CD_VIEW_MAX_PANELS %/% max(1L, split_n()))
      if (length(f) <= budget) return(f)
      # keep the strongest, by the best AUC each target reaches in any
      # group -- the same statistic the selection was made on
      t <- top()
      best <- data.table::as.data.table(t)[, .(A = max(AUC)), by = Feature]
      keep <- best[order(-A)]$Feature[seq_len(budget)]
      f[f %in% keep]
    })
    dropped_note <- reactive({
      n <- length(feats()) - length(draw_feats())
      if (n <= 0) "" else sprintf(paste("%d of %d target(s) are not drawn",
                                        "here to keep the panels readable;",
                                        "the heatmap and dot views carry the",
                                        "full set."), n, length(feats()))
    })

    # What the page says about itself before anything is drawn. A page
    # whose plot area is a placeholder should explain the state in
    # words at the top, not only inside the panel.
    output$status <- renderUI({
      cd <- shared$cd
      if (is.null(cd))
        return(div(class = "cd-note cd-warn",
                   "Nothing is loaded. Load a run on the Data Upload tab."))
      if (!cd_has_emb(cd))
        return(div(class = "cd-note cd-warn",
                   "Run the clustering first; these views draw over the embedding."))
      t <- top()
      if (inherits(t, "cd_no_features"))
        return(div(class = "cd-note cd-warn",
                   cd_wrap(attr(t, "reason"), 150)))
      if (is.null(t)) return(NULL)
      sp <- cd_split_apply(cd_emb_df(cd, max_cells = PLOT_MAX_CELLS), split())
      div(class = "cd-small",
          HTML(sprintf(paste("<strong>%d</strong> target(s) over",
                             "<strong>%d</strong> group(s), from %s.%s"),
                       length(unique(t$Feature)),
                       length(unique(as.character(t$Group))),
                       paste(cd_assay_label(sort(unique(t$Assay))),
                             collapse = ", "),
                       if (nzchar(sp$note)) paste0(" ", sp$note) else "")))
    })

    # ---- shared pieces ----------------------------------------------
    need <- function(what) {
      cd <- shared$cd
      if (is.null(cd))
        return(cd_placeholder(cd_wrap(paste(
          "Nothing is loaded. Load a run on the Data Upload tab, or press",
          "\"Use the built-in example\" on the home page.")), what))
      if (!cd_has_emb(cd))
        return(cd_placeholder(cd_wrap(paste(
          "These views draw the targets that mark each group, so they need",
          "the clustering. Run it on the Clustering tab.")), what))
      t <- top()
      if (inherits(t, "cd_no_features"))
        return(cd_placeholder(cd_wrap(attr(t, "reason")), what))
      if (is.null(t) || !nrow(t))
        return(cd_placeholder(cd_wrap(paste(
          "No target is available to draw.")), what))
      NULL
    }

    val_lab <- function() if (use_z()) "z score" else "normalized value"

    # The value scale, as one object.
    #
    # Two traps live here. cd_scale_c()'s first argument IS the palette
    # name, so passing ggplot's `name =` to it silently sets the palette
    # to the legend title ("Unknown palette: z score") and draws with
    # the default ramp -- the legend title has to go through labs().
    # And a diverging ramp has to be centred on the value that means
    # "nothing here", which for a z score is zero: centred on the data
    # midpoint instead, a panel where every cell is above average still
    # comes out blue.
    val_scale <- function(v, fill = FALSE) {
      lab <- if (fill) ggplot2::labs(fill = val_lab()) else
        ggplot2::labs(colour = val_lab())
      if (!use_z()) return(list(cd_scale_c("viridis", fill = fill), lab))
      m <- suppressWarnings(max(abs(range(v, na.rm = TRUE, finite = TRUE))))
      if (!is.finite(m) || m <= 0) m <- 1
      list(cd_scale_c("RdBu", fill = fill, direction = -1,
                      limits = c(-m, m)), lab)
    }

    # Per-group means, the quantity the heatmap and the dot plot show.
    # Computed from the same long table the violins use, so the colour
    # and the distribution beside it cannot come from different values.
    group_means <- reactive({
      d <- long(); if (is.null(d)) return(NULL)
      col <- if (use_z()) "Zc" else "Value"
      # cd_view_means (R/10_views.R) is shared with the dot-plot tables,
      # so what is exported is what is drawn.
      m <- cd_view_means(d, col, splitting())
      m[, Feature := factor(Feature, levels = feats())]
      m[, Label := factor(Label, levels = unique(Label[order(Feature)]))]
      m[, Group := factor(as.character(Group),
                          levels = sort_clusters(unique(as.character(Group))))]
      m
    })

    # ---- 1. heatmap --------------------------------------------------
    build_heat <- function(what = "The heatmap") {
      ph <- need(what); if (!is.null(ph)) return(ph)
      m <- group_means(); if (is.null(m) || !nrow(m)) return(need(what))
      p <- ggplot(m, aes(Group, Label, fill = V)) +
        geom_tile(colour = "white", linewidth = 0.3) +
        val_scale(m$V, fill = TRUE) +
        # One row band per assay, because a protein row and a morphology
        # row in one stack invite a comparison that is not available.
        # Splitting adds the condition as columns: the same target row
        # read across conditions is the comparison a split is for.
        (if (splitting())
           facet_grid(Assay ~ .panel, scales = "free_y", space = "free_y",
                      labeller = labeller(
                        Assay = function(a) cd_assay_label(a)))
         else
           facet_grid(Assay ~ ., scales = "free_y", space = "free_y",
                      labeller = labeller(
                        Assay = function(a) cd_assay_label(a)))) +
        labs(x = group(), y = NULL,
             title = sprintf("Top %d target(s) per %s", topn(), group()),
             caption = cd_wrap(sprintf(paste(
               "Cell means per %s. %s. Targets are those the markers page",
               "ranks highest for each group at FDR <= %s%s; a target that",
               "marks two groups appears once. %s %s"),
               group(), if (use_z())
                 "z is computed within each target over every drawn cell, so a colour means the same value in every column"
               else "values are normalized units, comparable within an assay",
               format(FDR_ALPHA),
               if (isTRUE(input$uponly)) " and up in the group" else "",
               split_note(), group_note()), 108)) +
        cd_theme() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      if (show_labels())
        p <- p + geom_text(aes(label = sprintf("%.2f", V)), size = 2.7,
                           colour = "grey15")
      p
    }

    # ---- 2. dot plot -------------------------------------------------
    build_dot <- function(what = "The dot plot") {
      ph <- need(what); if (!is.null(ph)) return(ph)
      m <- group_means(); if (is.null(m) || !nrow(m)) return(need(what))
      p <- ggplot(m, aes(Group, Label)) +
        geom_point(aes(size = Frac, colour = V)) +
        scale_size_area(max_size = 7, limits = c(0, 1),
                        labels = scales::percent_format(accuracy = 1),
                        name = "cells above\nthe target's median") +
        val_scale(m$V) +
        (if (splitting())
           facet_grid(Assay ~ .panel, scales = "free_y", space = "free_y",
                      labeller = labeller(
                        Assay = function(a) cd_assay_label(a)))
         else
           facet_grid(Assay ~ ., scales = "free_y", space = "free_y",
                      labeller = labeller(
                        Assay = function(a) cd_assay_label(a)))) +
        labs(x = group(), y = NULL,
             title = sprintf("Top %d target(s) per %s", topn(), group()),
             caption = cd_wrap(paste(
               "Colour is the group's mean, size the fraction of the",
               "group's cells above that target's median over the whole",
               "run. A big pale dot is a target most of the group",
               "expresses weakly; a small dark one is a target a few",
               "cells carry strongly -- the two are different claims and",
               "a mean alone cannot tell them apart.", split_note(),
               group_note()), 108)) +
        cd_theme()
      if (show_labels())
        # Both channels, not either: a dot is worth a number when most of
        # the group is above the target's median AND the group's mean is
        # far from it. Labelling everything above half put a percentage
        # on two thirds of a 96-dot grid and hid the pattern it was
        # meant to help read.
        p <- p + ggrepel::geom_text_repel(
          data = m[Frac >= 0.75 & abs(V) >= 0.75],
          aes(label = sprintf("%.0f%%", 100 * Frac)),
          size = 2.6, colour = "grey25", seed = 1, min.segment.length = 0.4,
          max.overlaps = Inf, show.legend = FALSE)
      p
    }

    # ---- 3. feature plots on the embedding ---------------------------
    build_grid <- function(what = "The feature plots") {
      ph <- need(what); if (!is.null(ph)) return(ph)
      d <- long(); if (is.null(d) || !nrow(d)) return(need(what))
      col <- if (use_z()) "Zc" else "Value"
      # One panel per target, and when split, one column per condition.
      # The target set is capped against the panel budget: 16 targets
      # over 6 conditions is 96 embeddings the size of a postage stamp.
      fs <- draw_feats()
      dd <- d[Feature %in% fs]
      dd[, Panel := factor(Label, levels = unique(Label[order(
        factor(Feature, levels = fs))]))]
      # Point size against the panel count: the same 0.45 that reads
      # well in one large panel is invisible in twenty-four small ones,
      # and an empty-looking panel reads as "no cells here".
      n_pan <- length(fs) * max(1L, split_n())
      psz <- if (n_pan > 12L) 0.95 else if (n_pan > 4L) 0.7 else 0.45
      p <- ggplot(dd[order(get(col))], aes(dim1, dim2)) +
        cd_geom_point(nrow(dd), size = psz,
                      mapping = aes(colour = .data[[col]])) +
        val_scale(dd[[col]]) +
        labs(x = NULL, y = NULL,
             title = sprintf("Each target over the embedding (%s)",
                             val_lab()),
             caption = cd_wrap(paste(
               "One panel per target, on the same axes and the same colour",
               "scale, so panels are comparable.", split_note(),
               dropped_note(), group_note(),
               "Cells are drawn low value first, so a high-value cell is",
               "never hidden under a low-value one."), 108)) +
        cd_theme_map()
      p <- if (splitting())
        p + facet_grid(Panel ~ .panel) else p + facet_wrap(~ Panel)
      if (show_labels() && identical(group(), "Cluster")) {
        ct <- cd_centroids(unique(dd[, .(dim1, dim2, Group)]), "Group")
        p <- p + cd_label_layer(ct, show = TRUE, size = 3)
      }
      p
    }

    # ---- 4. violins --------------------------------------------------
    build_violin <- function(what = "The violins") {
      ph <- need(what); if (!is.null(ph)) return(ph)
      d <- long(); if (is.null(d) || !nrow(d)) return(need(what))
      col <- if (use_z()) "Zc" else "Value"
      fs <- draw_feats()
      dd <- d[Feature %in% fs]
      dd[, Panel := factor(Label, levels = unique(Label[order(
        factor(Feature, levels = fs))]))]
      dd[, G := factor(as.character(Group),
                       levels = sort_clusters(unique(as.character(Group))))]
      # A group with one cell in a panel (one cluster in one condition)
      # has no distribution: it is drawn as its point, not passed to the
      # density estimate, which cannot use it and warns on every render.
      by_cell <- c("Panel", "G", if (splitting()) ".panel" else NULL)
      dd[, nG := .N, by = by_cell]
      one <- dd[nG < 2L]
      p <- ggplot(dd[nG >= 2L], aes(G, .data[[col]], fill = G)) +
        cd_geom_violin(scale = "width", linewidth = 0.25, colour = "grey30",
                    trim = TRUE) +
        geom_boxplot(width = 0.12, outlier.shape = NA, linewidth = 0.25,
                     fill = "white", colour = "grey25") +
        (if (nrow(one)) geom_point(data = one, aes(G, .data[[col]]), inherit.aes = FALSE,
                                   shape = 21, size = 1.8, fill = "white", colour = "grey25")
         else NULL) +
        cd_scale_fill(length(unique(dd$G)), guide = "none",
                      levels = sort(unique(as.character(dd$G))), cd = shared$cd) +
        labs(x = group(), y = val_lab(),
             title = sprintf("Distribution per %s", group()),
             caption = cd_wrap(paste(
               "Violins are width-scaled, so a narrow group is as tall as",
               "a wide one and the shapes stay readable; the box inside is",
               "the quartiles.",
               if (nrow(one)) sprintf(paste("%d group(s) hold a single cell in a",
                                            "panel and are drawn as that cell's point."),
                                      nrow(one)) else "",
               split_note(), dropped_note(), group_note()), 108)) +
        cd_theme() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      p <- if (splitting()) p + facet_grid(Panel ~ .panel, scales = "free_y")
           else p + facet_wrap(~ Panel, scales = "free_y")
      if (show_labels()) {
        n_lab <- dd[, .(n = .N, y = min(get(col), na.rm = TRUE)),
                    by = c("Panel", "G", if (splitting()) ".panel" else NULL)]
        p <- p + geom_text(data = n_lab, aes(G, y, label = cd_n(n)),
                           inherit.aes = FALSE, vjust = 1.4, size = 2.4,
                           colour = "grey40")
      }
      p
    }

    # ---- 5. ridges ---------------------------------------------------
    build_ridge <- function(what = "The ridges") {
      ph <- need(what); if (!is.null(ph)) return(ph)
      if (!requireNamespace("ggridges", quietly = TRUE))
        return(cd_placeholder(cd_wrap(paste(
          "Ridge plots need the ggridges package, which is not installed",
          "here. install.packages(\"ggridges\") enables this view; the",
          "violin view shows the same distributions meanwhile.")), what))
      d <- long(); if (is.null(d) || !nrow(d)) return(need(what))
      col <- if (use_z()) "Zc" else "Value"
      fs <- draw_feats()
      dd <- d[Feature %in% fs]
      dd[, Panel := factor(Label, levels = unique(Label[order(
        factor(Feature, levels = fs))]))]
      dd[, G := factor(as.character(Group),
                       levels = rev(sort_clusters(unique(as.character(Group)))))]
      p <- ggplot(dd, aes(x = .data[[col]], y = G, fill = G)) +
        ggridges::geom_density_ridges(
          scale = 1.6, rel_min_height = 0.01, linewidth = 0.25,
          colour = "grey30", quantile_lines = TRUE, quantiles = 2) +
        cd_scale_fill(length(unique(dd$G)), guide = "none",
                      levels = sort(unique(as.character(dd$G))), cd = shared$cd) +
        labs(x = val_lab(), y = group(),
             title = sprintf("Distribution per %s, as ridges", group()),
             caption = cd_wrap(paste(
               "The line inside each ridge is the median. A ridge is a",
               "density, so its height is not a count -- the violin view",
               "carries the group sizes.", split_note(),
               dropped_note(), group_note()), 108)) +
        cd_theme()
      p <- if (splitting()) p + facet_grid(Panel ~ .panel, scales = "free_x")
           else p + facet_wrap(~ Panel, scales = "free_x")
      p
    }

    # ---- 6. panel profile: every measured target ---------------------
    #
    # The other views answer "what marks this group". This one answers
    # "what does the whole panel look like across the groups", which is
    # a different question and the one a reader asks when a top-N table
    # surprises them: a target absent from the top five because it moves
    # in every group looks identical, in a top-N heatmap, to one that
    # was never measured.
    profile_feats <- reactive({
      mk <- shared$cd$markers
      if (is.null(mk) || !NROW(mk)) return(character(0))
      d <- data.table::as.data.table(mk)
      if (length(assays())) d <- d[cd_feature_assay(Feature) %in% assays()]
      if (!nrow(d)) return(character(0))
      # Rank by the strongest move any group makes on the target, so a
      # cut keeps the informative rows rather than the alphabetical ones.
      s <- d[, .(A = max(abs(AUC - 0.5), na.rm = TRUE)), by = Feature]
      s <- s[order(-A)]
      f <- s$Feature
      if (length(f) > CD_VIEW_PROFILE_MAX) f <- f[seq_len(CD_VIEW_PROFILE_MAX)]
      # Draw in assay order so the bands are contiguous.
      f[order(cd_feature_assay(f), f)]
    })

    # The panel profile's numbers, for the figure and for its table.
    # This panel builds its own table, so it applies the group filter
    # itself and returns the note that filter wrote.
    profile_means <- function(f, split_by) {
      split_on <- !is.null(split_by) && !identical(split_by, "none") && nzchar(split_by)
      d <- cd_feature_long(shared$cd, f, group = group(),
                           split = if (split_on) split_by else "none")
      if (is.null(d) || !nrow(d)) return(NULL)
      d[, Label := cd_short_label(Label)]
      dt0 <- drop_untested(d)
      d <- dt0$d; gn <- dt0$note
      if (is.null(d) || !nrow(d)) return(NULL)
      col <- if (use_z()) "Zc" else "Value"
      by <- c("Feature", "Label", "Assay", "Group")
      if (split_on) {
        sp <- cd_split_apply(d, "Split", count_by = "Cell")
        d <- sp$d; by <- c(by, ".panel", "Split"); note <- sp$note
      } else note <- ""
      m <- d[, .(V = mean(get(col), na.rm = TRUE), Cells = .N), by = by]
      m[, Feature := factor(Feature, levels = f)]
      m[, Label := factor(Label, levels = unique(Label[order(Feature)]))]
      m[, Group := factor(as.character(Group),
                          levels = sort_clusters(unique(as.character(Group))))]
      list(m = m, gn = gn, note = note)
    }

    build_profile <- function(what = "The panel profile") {
      ph <- need(what); if (!is.null(ph)) return(ph)
      f <- profile_feats()
      if (!length(f)) return(cd_placeholder(cd_wrap(paste(
        "No measured target is available in the selected assay(s).")), what))
      pm <- profile_means(f, split())
      if (is.null(pm)) return(need(what))
      m <- pm$m; gn <- pm$gn; note <- pm$note
      # Count the panel the user selected, not the whole run: with
      # phospho alone chosen, "25 of 56" invites the reader to think 31
      # phospho targets were dropped.
      mk_all <- data.table::as.data.table(shared$cd$markers)
      if (length(assays()))
        mk_all <- mk_all[cd_feature_assay(Feature) %in% assays()]
      n_all <- length(unique(mk_all$Feature))
      p <- ggplot(m, aes(Group, Label, fill = V)) +
        geom_tile(colour = NA) +
        val_scale(m$V, fill = TRUE) +
        (if (splitting())
           facet_grid(Assay ~ .panel, scales = "free_y", space = "free_y",
                      labeller = labeller(
                        Assay = function(a) cd_assay_label(a)))
         else
           facet_grid(Assay ~ ., scales = "free_y", space = "free_y",
                      labeller = labeller(
                        Assay = function(a) cd_assay_label(a)))) +
        labs(x = group(), y = NULL,
             title = sprintf("The measured panel across %s", group()),
             caption = cd_wrap(paste(sprintf(paste(
               "Every measured target, not only the ones that mark a group:",
               "%d of %d drawn, ranked by the largest move any %s makes on",
               "the target."), length(f), n_all, tolower(group())),
               note, gn), 108)) +
        cd_theme() +
        theme(axis.text.y = element_text(size = 6),
              axis.text.x = element_text(angle = 45, hjust = 1),
              panel.grid = element_blank())
      p
    }

    # ---- 7. abundance: how the groups are distributed ----------------
    #
    # The clustering page stacks this as bars, which answers "what is
    # this condition made of". A matrix answers the other direction --
    # "where did this group go" -- and carries the between-replicate
    # spread, which a stacked bar cannot show at all. A group whose
    # spread between replicates rivals its change across conditions is
    # a plate effect, and this is where that shows.
    build_abundance <- function(what = "The abundance matrix") {
      cd <- shared$cd
      if (is.null(cd) || !cd_has_emb(cd))
        return(cd_placeholder(cd_wrap(paste(
          "Run the clustering first; abundance is a property of the",
          "groups it produces.")), what))
      d <- data.table::as.data.table(cd_emb_df(cd, max_cells = Inf))
      gv <- as.character(.cd_group_vec(cd, group()))
      if (length(gv) != nrow(d)) gv <- as.character(d$Cluster)
      d[, G := gv]
      by2 <- if (splitting()) split() else "Condition"
      if (!by2 %in% names(d) || all(is.na(d[[by2]])))
        return(cd_placeholder(cd_wrap(sprintf(paste(
          "This run carries no %s, so abundance cannot be broken down by",
          "it."), tolower(by2))), what))
      d <- d[!is.na(G) & !is.na(get(by2))]
      # This view reads no statistics, so it applies the app's own
      # describe-it floor instead: the singleton tail would otherwise
      # give one row per isolated cell, each present in exactly one
      # condition, and the matrix becomes a staircase of empty tiles.
      sz <- d[, .N, by = G]
      thin_g <- sz[N < CLUSTER_MIN_CELLS]
      d <- d[!G %in% thin_g$G]
      if (!nrow(d))
        return(cd_placeholder(cd_wrap(sprintf(paste(
          "No %s holds the %d cells needed to report an abundance.",
          "Cluster more coarsely."), tolower(group()), CLUSTER_MIN_CELLS)),
          what))
      # Fractions within the condition, not counts: wells differ
      # several-fold in yield, and counts would re-draw that instead.
      per_rep <- d[, .N, by = c("G", by2, "Well")]
      per_rep[, Tot := sum(N), by = c(by2, "Well")]
      per_rep[, Frac := N / Tot]
      m <- per_rep[, .(Pct = 100 * mean(Frac), SD = 100 * stats::sd(Frac),
                       Wells = .N, Cells = sum(N)), by = c("G", by2)]
      m[is.na(SD), SD := 0]
      m[, G := factor(G, levels = rev(sort_clusters(unique(G))))]
      xlev <- if (is.factor(d[[by2]])) levels(droplevels(d[[by2]])) else
        sort_clusters(unique(as.character(d[[by2]])))
      m[, X := factor(as.character(get(by2)), levels = xlev)]
      p <- ggplot(m, aes(X, G, fill = Pct)) +
        geom_tile(colour = "white", linewidth = 0.3) +
        cd_scale_c("viridis", fill = TRUE) +
        labs(x = by2, y = group(), fill = "% of the\ncondition",
             title = sprintf("Where each %s sits across %s",
                             tolower(group()), tolower(by2)),
             caption = cd_wrap(paste(
               "The mean over wells of the group's share of that well's",
               "cells, so a well's yield cannot inflate its condition.",
               "The number under each percentage is the spread between",
               "wells: where it rivals the change across conditions, the",
               "difference is a plate effect rather than a response.",
               if (nrow(thin_g)) sprintf(paste(
                 "%d group(s) holding %s cell(s) in total are under the",
                 "%d-cell floor and are not drawn."),
                 nrow(thin_g), cd_n(sum(thin_g$N)), CLUSTER_MIN_CELLS)
               else ""), 108)) +
        cd_theme() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              panel.grid = element_blank())
      if (show_labels()) {
        # Viridis runs dark at the low end, so a fixed dark label is
        # invisible on exactly the tiles a reader checks first -- the
        # small shares. Pick the ink from the tile it sits on.
        m[, Ink := ifelse(Pct > 0.55 * max(Pct, na.rm = TRUE), "grey10",
                          "white")]
        p <- p + geom_text(aes(label = sprintf("%.1f%%\n\u00b1%.1f", Pct, SD),
                               colour = Ink),
                           size = 2.5, lineheight = 0.95, show.legend = FALSE) +
          ggplot2::scale_colour_identity()
      }
      p
    }

    # ---- 8. target correlation ---------------------------------------
    #
    # Two targets that always move together are one measurement, and a
    # marker list that names both reads as two pieces of evidence. This
    # is the panel that says which of the drawn targets are redundant.
    build_corr <- function(what = "The correlation matrix") {
      ph <- need(what); if (!is.null(ph)) return(ph)
      d <- long(); if (is.null(d) || !nrow(d)) return(need(what))
      w <- data.table::dcast(d, Cell ~ Label, value.var = "Value")
      X <- as.matrix(w[, -1, with = FALSE])
      if (ncol(X) < 3)
        return(cd_placeholder(cd_wrap(paste(
          "At least three targets are needed for a correlation matrix;",
          "raise the number of targets per group.")), what))
      # Spearman: a targeted panel's values are skewed and a single
      # bright cell would otherwise set the correlation.
      C <- suppressWarnings(stats::cor(X, method = "spearman",
                                       use = "pairwise.complete.obs"))
      C[!is.finite(C)] <- 0
      ord <- tryCatch(stats::hclust(stats::as.dist(1 - C))$order,
                      error = function(e) seq_len(ncol(C)))
      nm <- colnames(C)[ord]
      m <- data.table::as.data.table(as.table(C[ord, ord]))
      data.table::setnames(m, c("A", "B", "R"))
      m[, A := factor(A, levels = nm)][, B := factor(B, levels = rev(nm))]
      p <- ggplot(m, aes(A, B, fill = R)) +
        geom_tile(colour = "white", linewidth = 0.25) +
        cd_scale_c("RdBu", fill = TRUE, direction = -1, limits = c(-1, 1)) +
        labs(x = NULL, y = NULL, fill = "Spearman r",
             title = "Which of these targets are the same measurement",
             caption = cd_wrap(paste(
               "Spearman correlation across cells, ordered by hierarchical",
               "clustering of 1 - r, so blocks are groups of targets that",
               "move together. A pair near 1 carries one piece of evidence",
               "between them, however many marker lists name both. Rank",
               "correlation, because one bright cell sets a Pearson",
               "coefficient on a skewed panel."), 108)) +
        cd_theme() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
              axis.text.y = element_text(size = 7),
              panel.grid = element_blank())
      if (show_labels() && ncol(C) <= 14)
        p <- p + geom_text(aes(label = sprintf("%.2f", R)), size = 2.2,
                           colour = "grey20")
      p
    }

    current <- reactive({
      switch(input$kind %|% "heat",
             heat = build_heat(), dot = build_dot(), grid = build_grid(),
             violin = build_violin(), ridge = build_ridge(),
             profile = build_profile(), abundance = build_abundance(),
             corr = build_corr(),
             build_heat())
    })

    plotBoxServer("main", function() cd_try_plot(current(), "This view"),
                  registry, "feature_view")

    # Each view is registered separately as well, so a bulk export
    # carries all five rather than whichever one was on screen when the
    # export button was pressed.
    # The numbers behind the views, for the export. The dot-plot data is
    # computed by the dot plot's own function on the page's target set
    # and scale, unsplit and split by condition; the group means cover
    # every feature of every assay on every analysed cell.
    scale_name <- function() if (use_z()) "z score (cells clipped at +/-4)" else "normalized value"
    view_table <- function(m, split_col = NULL) {
      if (is.null(m) || !nrow(m)) return(NULL)
      out <- data.frame(Assay = cd_assay_label(as.character(m$Assay)),
                        Feature = as.character(m$Feature), Target = as.character(m$Label),
                        G = as.character(m$Group), stringsAsFactors = FALSE)
      names(out)[4] <- group()
      if (!is.null(split_col) && "Split" %in% names(m)) out[[split_col]] <- as.character(m$Split)
      out$Cells <- m$Cells
      out$Mean <- m$V
      if ("Frac" %in% names(m)) out$`Fraction above the target's median` <- m$Frac
      out$Scale <- scale_name()
      out
    }
    dot_table <- function(split_by) {
      d <- make_long(split_by); if (is.null(d)) return(NULL)
      on <- !identical(split_by, "none")
      view_table(cd_view_means(d, if (use_z()) "Zc" else "Value", on),
                 if (on) split_by else NULL)
    }
    register_tables(registry, session, list(
      dotplot_data              = function() dot_table("none"),
      dotplot_data_by_condition = function() dot_table("Condition"),
      group_means_by_cluster    = function() cd_group_means_all(shared$cd, "Cluster"),
      group_means_by_cluster_condition = function()
        cd_group_means_all(shared$cd, "Cluster", split = "Condition"),
      multimodal_profile = function() {
        f <- profile_feats(); if (!length(f)) return(NULL)
        pm <- profile_means(f, split()); if (is.null(pm)) return(NULL)
        view_table(pm$m, if (splitting()) split() else NULL)
      }))

    register_view_variants(
      registry, session, "feature_view",
      function(v) cd_try_plot(switch(v,
        heat = build_heat(), dot = build_dot(), grid = build_grid(),
        violin = build_violin(), ridge = build_ridge(),
        profile = build_profile(), abundance = build_abundance(),
        corr = build_corr()), "This view"),
      CD_VIEW_KINDS)

    tableBoxServer("toptab", function() {
      t <- top()
      if (is.null(t) || inherits(t, "cd_no_features"))
        return(data.frame(note = if (inherits(t, "cd_no_features"))
          attr(t, "reason") else "Nothing to draw yet.",
          stringsAsFactors = FALSE))
      d <- data.table::as.data.table(t)[, .(
        Group, Rank, Assay = cd_assay_label(Assay), Target = Label,
        AUC = round(AUC, 3), Delta = signif(Delta, 3),
        `Cells above median` = round(PctAbove, 3),
        padj = signif(padj, 3))]
      d[]
    }, registry, "feature_view_targets")
  })
}
