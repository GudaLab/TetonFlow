# =====================================================================
# TetonFlow :: R/mod_morph.R
#
# What the cells look like, as opposed to what they express. This page
# is the one independent check the app can make on its own clustering:
# the molecular labels come from the probe counts, the morphology
# features never enter that embedding, so asking whether the labels
# separate in morphology space is a real question with a real answer.
#
# On the reference run the answer is: barely. Labels explain about 6%
# of morphological variance at p = 0.01 with a mean silhouette of
# -0.01 -- the groups differ on average and overlap almost completely
# cell by cell. The page is built to report that outcome as clearly as
# it would report a strong one, because the failure mode here is a
# reader seeing a significant p value and calling it separation.
#
# Three things about this feature space shape the panels (R/07_morph.R
# carries the measurements):
#
#   1. It is 55% texture, internally correlated, so an unweighted
#      decomposition of "all morphology" is largely a texture
#      decomposition. Every component is therefore attributed to
#      families, and the family selector is offered as the remedy.
#   2. Feature scales span four orders of magnitude, so the distance
#      panels standardise robustly and the feature tests report native
#      units. A reader gets pixels in the caption and MAD units in the
#      geometry, each where it belongs.
#   3. Location_* is a coordinate, not a shape, and is off by default.
# =====================================================================

morphUI <- function(id) {
  ns <- NS(id)
  tagList(

    # ---- 1. controls ------------------------------------------------
    fluidRow(
      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Feature space",
          uiOutput(ns("fam_pick")),
          uiOutput(ns("chan_pick")),
          div(class = "cd-note",
              cd_wrap(paste(
                "Texture is more than half of these columns and its",
                "members are correlated with each other, so a",
                "decomposition of every family at once is mostly a",
                "texture decomposition. Narrowing the families is how",
                "you ask a different question. Location features are",
                "the intensity-weighted centroid coordinates of a",
                "stain -- where a cell sits in its field rather than",
                "what it looks like -- so they are off by default."),
                110))),

      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Components and tests",
          numericInput(ns("npcs"), "Components kept",
                       value = CD_MO_NPCS, min = 4, max = 50, step = 1),
          numericInput(ns("sepk"), "Components entering the separation test",
                       value = 10, min = 2, max = 50, step = 1),
          numericInput(ns("nperm"), "PERMANOVA permutations",
                       value = CD_MO_NPERM, min = 49, max = 1999,
                       step = 50),
          numericInput(ns("mincells"), "Min cells per group",
                       value = CD_MO_MIN_CELLS, min = 5, max = 500,
                       step = 5),
          cd_run_button(ns("go"), "Run morphology analysis"),
          uiOutput(ns("run_note"))),

      box(width = 4, status = "primary", solidHeader = TRUE,
          title = "Display",
          uiOutput(ns("group_pick")),
          uiOutput(ns("colour_pick")),
          uiOutput(ns("feat_pick")),
          numericInput(ns("topn"), "Features per group in the heatmap",
                       value = CD_MO_TOP, min = 2, max = 15, step = 1),
          numericInput(ns("alpha"), "FDR threshold", value = 0.05,
                       min = 0.001, max = 0.5, step = 0.01))),

    # ---- 2. the space, and what it is made of -----------------------
    fluidRow(
      plotBoxUI(ns("pcs"), "Morphology space", height = "560px"),
      plotBoxUI(ns("comp"), "What each component is made of",
                height = "560px")),

    # ---- 3. the honest question ------------------------------------
    fluidRow(
      plotBoxUI(ns("sil"), "Do the molecular groups look different?",
                height = "540px"),
      plotBoxUI(ns("heat"), "Features that separate the groups",
                height = "540px")),

    # ---- 4. one feature at a time ----------------------------------
    fluidRow(plotBoxUI(ns("viol"), "One feature, by group",
                       height = "460px", width = 12)),

    # ---- 5. tables --------------------------------------------------
    fluidRow(tableBoxUI(ns("feattab"), "Morphology feature tests",
                        width = 12)),
    fluidRow(
      tableBoxUI(ns("redtab"), "Feature-space composition", width = 6),
      tableBoxUI(ns("invtab"), "Feature inventory", width = 6)),
    fluidRow(
      plotBoxUI(ns("famplot"), "What was measured: families x stains", width = 6,
                height = "420px"),
      tableBoxUI(ns("famtab"), "Morphology families: what each measures", width = 6))
  )
}

# =====================================================================
# server
# =====================================================================
morphServer <- function(id, shared, registry, goto = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    npcs  <- reactive(as.integer(input$npcs %|% CD_MO_NPCS))
    sepk  <- reactive(as.integer(input$sepk %|% 10L))
    nperm <- reactive(as.integer(input$nperm %|% CD_MO_NPERM))
    minc  <- reactive(as.integer(input$mincells %|% CD_MO_MIN_CELLS))
    topn  <- reactive(as.integer(input$topn %|% CD_MO_TOP))
    alpha <- reactive(as.numeric(input$alpha %|% 0.05))
    grp   <- reactive(input$group %|% "Cluster")
    colv  <- reactive(input$colour %|% "Cluster")

    NEED_RUN <- cd_wrap(paste("Press Run morphology analysis to build the",
                              "feature space and test it against the",
                              "selected grouping."), 44)
    NO_MORPH <- cd_wrap(paste(
      "This run carries no morphology features. The loader classifies a",
      "column as morphology when it matches a CellProfiler family",
      "(AreaShape, Texture, Intensity, Granularity, RadialDistribution,",
      "Location); a table with none of those has nothing to show here."),
      60)
    NO_EMB <- cd_wrap(paste(
      "Morphology is compared against the molecular grouping, so this",
      "page needs an embedding. Run the clustering first."), 60)

    res <- reactiveVal(NULL)
    cleared_note <- reactiveVal(NULL)   # why a result was cleared, until the next run

    # ---- what the run can offer --------------------------------------
    has_morph <- reactive({
      cd <- shared$cd
      !is.null(cd) && !is.null(cd$dt) && cd_has_morph(cd)
    })

    # Only groupings the engine can actually produce are offered. The
    # alternative -- a fixed list -- offers a choice that fails on a run
    # without that column.
    group_choices <- reactive({
      cd <- shared$cd
      if (is.null(cd) || !cd_has_emb(cd)) return(character(0))
      cand <- c("Cluster" = "Cluster", "Cell state (annotated)" = "cellstate",
                "Treatment group" = "Group",
                "Well" = "Well", "Cell line" = "CellLine",
                "Plate" = "Plate")
      ok <- vapply(cand, function(g) {
        v <- try(.cd_group_vec(cd, g), silent = TRUE)
        !inherits(v, "try-error") && !is.null(v) &&
          length(unique(v[!is.na(v)])) > 1L
      }, logical(1))
      cand[ok]
    })

    output$fam_pick <- renderUI({
      cd <- shared$cd
      if (!has_morph()) return(div(class = "cd-note", "No morphology features."))
      fam <- cd_morph_families(cd)
      n <- vapply(fam, function(f) length(cd_morph_cols(cd, f)), integer(1))
      lab <- sprintf("%s (%d)", cd_fam_label(fam), n)
      lab[fam == "location"] <- sprintf("%s (%d) -- position, not shape",
                                        cd_fam_label("location"),
                                        n[fam == "location"])
      ch <- stats::setNames(fam, lab)
      checkboxGroupInput(ns("families"), "Families",
                         choices = ch,
                         selected = intersect(CD_MO_FAMILIES, fam))
    })

    output$chan_pick <- renderUI({
      cd <- shared$cd
      ch <- if (has_morph()) cd_morph_channels(cd) else character(0)
      if (!length(ch)) return(NULL)
      selectInput(ns("channels"), "Stains (shape features are kept regardless)",
                  choices = ch, selected = ch, multiple = TRUE)
    })

    output$group_pick <- renderUI({
      gc <- group_choices()
      if (!length(gc)) return(div(class = "cd-note", "No grouping available."))
      selectInput(ns("group"), "Compare", choices = gc,
                  selected = cd_keep_choice(isolate(input$group), gc))
    })

    output$colour_pick <- renderUI({
      gc <- group_choices()
      ch <- c(gc, "Selected feature" = "__feature__")
      # The space's three controls together: what colours it, whether it
      # is split, and whether the groups are labelled in it. They are
      # rendered here rather than in the static UI because the choices
      # depend on what the loaded run carries.
      tagList(
        radioButtons(ns("space"), "Space",
                     choices = c("Principal components" = "pca",
                                 "UMAP of the components" = "umap"),
                     selected = isolate(input$space) %||% "pca", inline = TRUE),
        selectInput(ns("colour"), "Colour the space by", choices = ch,
                    selected = if ("Cluster" %in% ch) "Cluster" else ch[[1L]]),
        selectInput(ns("split"), "Split the space by",
                    choices = cd_split_choices(shared$cd, well_only = TRUE),
                    selected = "none"),
        checkboxInput(ns("labels"), "Label the groups in the space", TRUE))
    })

    output$feat_pick <- renderUI({
      cd <- shared$cd
      if (!has_morph()) return(NULL)
      cc <- cd_morph_cols(cd, fams(), chans())
      if (!length(cc)) return(NULL)
      # Default to the feature that separates the groups best, so the
      # panel opens on something worth looking at rather than the
      # alphabetically first texture bin.
      r <- res()
      dflt <- if (!is.null(r) && nrow(r$mt))
        r$mt[which.max(abs(AUC - 0.5))]$Feature else cc[[1L]]
      selectInput(ns("feature"), "Feature to show",
                  choices = stats::setNames(cc, cd_morph_label(cd, cc)),
                  selected = if (dflt %in% cc) dflt else cc[[1L]])
    })

    fams  <- reactive({
      f <- input$families
      if (is.null(f) || !length(f)) CD_MO_FAMILIES else f
    })
    chans <- reactive({
      cd <- shared$cd
      ch <- input$channels
      all_ch <- if (has_morph()) cd_morph_channels(cd) else character(0)
      if (is.null(ch) || !length(ch) || setequal(ch, all_ch)) NULL else ch
    })

    output$run_note <- renderUI({
      cd <- shared$cd
      if (!has_morph()) return(div(class = "cd-note", NO_MORPH))
      if (!cd_has_emb(cd)) return(div(class = "cd-note", NO_EMB))
      r <- res()
      if (is.null(r)) {
        n <- length(cd_morph_cols(cd, fams(), chans()))
        return(tagList(
          if (!is.null(cleared_note())) div(class = "cd-note cd-pending", cd_wrap(cleared_note(), 44)),
          div(class = "cd-note",
              cd_wrap(sprintf("%d feature(s) selected. %s", n, NEED_RUN), 44))))
      }
      div(class = "cd-note", cd_wrap(cd_morph_phrase(r$pca, r$sep), 44))
    })

    # ---- run ---------------------------------------------------------
    observeEvent(input$go, {
      cd <- shared$cd
      if (!has_morph()) { cd_notify("No morphology features to analyse.",
                                    "warning"); return() }
      if (!cd_has_emb(cd)) { cd_notify("Run the clustering first.",
                                       "warning"); return() }
      out <- withProgress(message = cd_progress_msg("morph", "Morphology analysis"), value = 0.05, {
        with_runlog(shared, tryCatch({
          runlog_note(shared, sprintf(
            "morph: families=%s, npcs=%d, sep_k=%d, nperm=%d, group=%s",
            paste(fams(), collapse = "+"), npcs(), sepk(), nperm(), grp()),
            level = "MORPH")
          incProgress(0.1, detail = "principal components")
          pca <- cd_morph_pca(cd, families = fams(), channels = chans(),
                              npcs = npcs(),
                              progress = function(m) incProgress(0, detail = m))
          incProgress(0.05, detail = "UMAP of the components")
          um <- tryCatch(cd_morph_umap(pca), error = function(e) {
            runlog_note(shared, paste("morph UMAP skipped:", conditionMessage(e)),
                        level = "MORPH"); NULL })
          incProgress(0.30, detail = "separation statistics")
          g <- .cd_group_vec(cd, grp())[pca$sel]
          sep <- tryCatch(
            cd_morph_separation(pca, g, npcs = sepk(), nperm = nperm(),
                                min_cells = minc(), seed = 1L,
                                progress = function(m) incProgress(0, detail = m)),
            error = function(e) { runlog_note(shared, paste(
              "morph separation skipped:", conditionMessage(e)),
              level = "MORPH"); NULL })
          incProgress(0.3, detail = "per-feature tests")
          mt <- cd_morph_test(cd, group = grp(), families = fams(),
                              channels = chans(), min_cells = minc(),
                              progress = function(m) incProgress(0, detail = m))
          incProgress(0.15, detail = "group profiles")
          list(pca = pca, umap = um, sep = sep, mt = mt,
               load = cd_morph_loadings(pca), group = grp())
        }, error = function(e) e))
      })
      if (inherits(out, "error")) {
        mark_failed(session, conditionMessage(out))
        runlog_note(shared, paste("morph failed:", conditionMessage(out)),
                    level = "FAIL")
        cd_notify(paste("Morphology analysis failed:",
                        conditionMessage(out)), "error")
        return()
      }
      res(out); cleared_note(NULL)
      nsig <- sum(out$mt$padj <= alpha(), na.rm = TRUE)
      # Mark the stage on the run -- see the same note on the spatial
      # page. A page that finishes without marking is invisible to the
      # run's own record, including to the export inventory.
      shared$cd <- stage_mark(
        shared$cd, "morph",
        detail = sprintf(paste("%d feature famil(ies), %d component(s), %d",
                               "permutation(s), grouped by %s; %d of %d",
                               "feature tests at FDR <= %s%s"),
                         length(fams()), npcs(), nperm(), grp(), nsig,
                         nrow(out$mt), format(alpha()),
                         if (is.null(out$sep)) "" else
                           sprintf("; R2 = %.3f", out$sep$R2)))
      runlog_note(shared, sprintf(
        "morph: %d of %d feature x group tests at FDR <= %s; R2 = %s",
        nsig, nrow(out$mt), format(alpha()),
        if (is.null(out$sep)) "n/a" else sprintf("%.3f", out$sep$R2)),
        level = "MORPH")
      cd_notify(sprintf("%d of %d feature tests significant at FDR <= %s",
                        nsig, nrow(out$mt), format(alpha())), "message")
    })

    # Re-running is required after a change of feature space or
    # grouping, and a stale panel is worse than an empty one.
    #
    # The guard compares the identity of the choice rather than firing
    # on every invalidation. chans() reads the run object to find which
    # channels exist, so ANY write to the run -- another page marking
    # its stage, an annotation being applied, a filter being re-applied
    # -- re-ran this observer and discarded a finished morphology
    # analysis with no message. The user's own choices still clear it,
    # because those change the key.
    # The key is seeded on the observer's FIRST run rather than skipped
    # with ignoreInit: skipping it means the first key the observer ever
    # sees arrives with a finished analysis behind it, and clearing on
    # "no key yet" would discard exactly the results this guard exists
    # to protect.
    # The labels key joins the choices: a new load or a design change
    # makes a stored result describe groups that no longer exist.
    # Families at their effective value: the families of this run that
    # are ticked. Unreported, fams() is every known family; reported, the
    # run's own -- the same features, but a different key, which cleared a
    # finished analysis when the boxes reported after Run was pressed.
    choice_key <- reactive(paste(c(sort(intersect(as.character(fams()),
                                                  as.character(cd_morph_families(shared$cd) %||% character(0)))),
                                   sort(as.character(chans() %||% "all")),
                                   as.character(grp() %||% ""),
                                   cd_labels_key(shared$cd)),
                                 collapse = "|"))
    last_key <- reactiveVal(NULL)
    observeEvent(choice_key(), {
      key <- choice_key()
      if (is.null(last_key())) { last_key(key); return() }
      if (identical(key, last_key())) return()
      last_key(key)
      if (!is.null(res())) {
        res(NULL)
        cleared_note(paste("The features or the grouping changed since the last run, so its",
                           "panels were cleared; press Run morphology analysis to redo them."))
      }
    })

    prof <- reactive({
      r <- res(); if (is.null(r)) return(NULL)
      cd <- shared$cd
      tryCatch(cd_morph_profile(cd, r$mt, top_n = topn()),
               error = function(e) NULL)
    })

    # ---- 1. the space -----------------------------------------------
    # The morphology space is the page's map, so it takes the same split
    # the embedding does. Only well-level variables: the score frame is
    # built from the PCA's own rows and a condition reaches a cell
    # through its well.
    split_by <- reactive(input$split %|% "none")

    # A UMAP keeps neighbourhoods, not distances, and the caption says so.
    umap_caption <- function(r, n_drawn, thin) {
      pr <- attr(r$umap, "params")
      cd_wrap(sprintf(paste(
        "UMAP of the first %d morphology components over %s cell(s) (%d",
        "neighbours, min_dist %.1f, seed %d). A UMAP keeps neighbourhoods, not",
        "distances: how far apart two groups sit and how large each looks carry",
        "no meaning here -- the principal components keep both.%s"),
        pr$npcs, cd_n(nrow(r$umap)), pr$n_neighbors, pr$min_dist, pr$seed,
        if (!is.na(thin)) sprintf(" %s of %s cells are drawn.", cd_n(n_drawn),
                                  cd_n(thin)) else ""), 110)
    }

    build_pcs <- function(space = input$space %|% "pca", colour = colv()) {
      if (!has_morph()) return(cd_placeholder(NO_MORPH, "Morphology space"))
      r <- res()
      if (is.null(r)) return(cd_placeholder(NEED_RUN, "Morphology space"))
      cd <- shared$cd
      use_umap <- identical(space, "umap")
      if (use_umap && is.null(r$umap))
        return(cd_placeholder(cd_wrap(paste(
          "The UMAP could not be computed for this run (see the run log);",
          "the principal components are still available."), 50), "Morphology space"))
      # Kept as PC1/PC2 inside the frame whichever space is drawn, so the
      # label and split code below serves both.
      xy <- if (use_umap) r$umap else r$pca$scores[, 1:2, drop = FALSE]
      p1 <- xy[, 1]; p2 <- xy[, 2]
      v <- colour
      d <- data.frame(PC1 = p1, PC2 = p2)
      if (identical(v, "__feature__")) {
        f <- input$feature %|% r$mt[which.max(abs(AUC - 0.5))]$Feature
        d$val <- as.numeric(cd$dt[[f]][r$pca$rows])
        lab <- cd_morph_label(cd, f)
      } else {
        gv <- as.character(.cd_group_vec(cd, v)[r$pca$sel])
        d$val <- if (identical(v, "Cluster")) cd_cluster_display(gv, cd) else cd_lump_levels(gv)
        lab <- names(group_choices())[match(v, group_choices())]
      }
      # The well rides along in the frame, so the thinning below cannot
      # separate a cell from the condition it came from.
      d$Well <- as.character(cd$dt$Well[cd$emb$cells[r$pca$sel]])
      if (nrow(d) > PLOT_MAX_CELLS) {
        thin <- nrow(d)
        d <- d[.cd_thin(nrow(d), PLOT_MAX_CELLS), , drop = FALSE]
      } else thin <- NA_integer_
      d <- d[!is.na(d$val), , drop = FALSE]
      spl <- cd_split_apply(cd_attach_split(shared$cd, d, split_by()),
                            split_by())
      d <- spl$d
      if (!nrow(d)) return(cd_placeholder("Nothing to draw.",
                                          "Morphology space"))
      ld1 <- r$load[PC == 1][which.max(Share)]
      ld2 <- r$load[PC == 2][which.max(Share)]
      p <- ggplot2::ggplot(d, ggplot2::aes(PC1, PC2, colour = val)) +
        cd_geom_point(nrow(d))
      p <- if (is.numeric(d$val))
        p + cd_scale_c("viridis", transform = "identity",
                       na.value = "grey85") + ggplot2::labs(colour = lab)
      else
        p + cd_scale_colour(nlevels(d$val), na.value = "grey85",
                            levels = levels(d$val), cd = shared$cd,
                            clusters = identical(v, "Cluster"),
                            guide = ggplot2::guide_legend(
                              override.aes = list(size = 2.5))) +
          ggplot2::labs(colour = lab)
      # Group labels in the space itself, per panel. A legend tells you
      # which colour is cluster 3; a label tells you where cluster 3 is,
      # which is the question a map is being asked.
      if (isTRUE(input$labels) && !is.numeric(d$val)) {
        keys <- if (spl$n > 1L) list(d$.panel, d$val) else list(d$val)
        parts <- split(seq_len(nrow(d)), keys, drop = TRUE)
        ctr <- do.call(rbind, lapply(parts, function(i) data.frame(
          PC1 = stats::median(d$PC1[i]), PC2 = stats::median(d$PC2[i]),
          label = as.character(d$val[i[1]]), n = length(i),
          .panel = if (spl$n > 1L) as.character(d$.panel[i[1]]) else
            NA_character_, stringsAsFactors = FALSE)))
        ctr <- ctr[ctr$n >= 10L, , drop = FALSE]
        if (spl$n > 1L && nrow(ctr))
          ctr$.panel <- factor(ctr$.panel, levels = levels(d$.panel))
        p <- p + cd_label_layer(ctr, show = TRUE, x = "PC1", y = "PC2",
                                size = if (spl$n > 1L) 3.2 else 4.2)
      }
      cd_facet(p, spl$n) + ggplot2::labs(
        x = if (use_umap) "UMAP 1" else
          sprintf("PC1 (%.1f%%, %.0f%% %s)", 100 * r$pca$var[1],
                  100 * ld1$Share, ld1$Family),
        y = if (use_umap) "UMAP 2" else
          sprintf("PC2 (%.1f%%, %.0f%% %s)", 100 * r$pca$var[2],
                  100 * ld2$Share, ld2$Family),
        title = if (use_umap) "Cells in morphology space (UMAP)" else
          "Cells in morphology space",
        caption = if (use_umap) umap_caption(r, nrow(d), thin) else cd_wrap(sprintf(paste(
          "Principal components of %d standardised morphology feature(s)",
          "over %s cell(s). Features are centred on their median and",
          "scaled by their median absolute deviation, because raw feature",
          "spreads here differ by four orders of magnitude; values beyond",
          "%g MAD are clipped. The axis labels name the family",
          "contributing most of each component's loading -- an unweighted",
          "decomposition of this feature space is dominated by whichever",
          "family has the most columns, which is why the family is stated",
          "rather than calling the axis 'morphology'.%s%s"),
          length(r$pca$features), cd_n(nrow(r$pca$scores)), CD_MO_CLIP,
          if (r$pca$dropped > 0)
            sprintf(" %d constant feature(s) were dropped.",
                    r$pca$dropped) else "",
          if (!is.na(thin))
            sprintf(" %s of %s cells are drawn.", cd_n(nrow(d)),
                    cd_n(thin)) else ""), 110),
        subtitle = if (nzchar(spl$note)) cd_wrap(spl$note, 110) else NULL) +
        cd_theme()
    }

    # ---- 2. composition ---------------------------------------------
    build_comp <- function() {
      if (!has_morph()) return(cd_placeholder(NO_MORPH, "Composition"))
      r <- res()
      if (is.null(r)) return(cd_placeholder(NEED_RUN, "Composition"))
      k <- min(12L, r$pca$npcs)
      d <- r$load[PC <= k]
      d[, Pct := 100 * Share * Variance]
      lev <- cd_fam_label(intersect(names(MORPH_FAMILY_RX), unique(d$Family)))
      d[, Family := factor(cd_fam_label(Family), levels = rev(lev))]
      tot <- d[, .(Pct = sum(Pct)), by = PC]
      ggplot2::ggplot(d, ggplot2::aes(factor(PC), Pct, fill = Family)) +
        ggplot2::geom_col(width = 0.78) +
        ggplot2::geom_text(data = tot, ggplot2::aes(factor(PC), Pct,
                                                    label = sprintf("%.0f%%", Pct)),
                           inherit.aes = FALSE, vjust = -0.45, size = 3,
                           colour = "grey25") +
        cd_scale_fill(nlevels(d$Family)) +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(c(0, 0.12))) +
        ggplot2::labs(
          x = "Component", y = "% of total morphological variance",
          fill = NULL,
          title = "Each component, attributed to feature families",
          caption = cd_wrap(paste(
            "Bar height is the share of total morphological variance the",
            "component carries; the stack splits it by family in",
            "proportion to each family's squared loading. This is an",
            "attribution, not an independent decomposition -- families",
            "are correlated with each other, so the shares say which",
            "family dominates a component, not how much variance that",
            "family owns alone. A family with many columns contributes",
            "many loadings, which is the reason the composition is shown",
            "at all: it is how you tell a component that means 'texture'",
            "from one that means 'shape'."), 110)) +
        cd_theme()
    }

    # ---- 3. separation ----------------------------------------------
    build_sil <- function() {
      if (!has_morph()) return(cd_placeholder(NO_MORPH, "Separation"))
      r <- res()
      if (is.null(r)) return(cd_placeholder(NEED_RUN, "Separation"))
      if (is.null(r$sep))
        return(cd_placeholder(cd_wrap(paste(
          "Fewer than two groups reached the cell floor, so there is",
          "nothing to separate. Lower the minimum, or cluster at a",
          "coarser resolution."), 60), "Separation"))
      s <- r$sep
      d <- data.table::copy(s$per_group)
      d[, Group := factor(Group, levels = sort_clusters(Group))]
      gl <- names(group_choices())[match(r$group, group_choices())]
      ggplot2::ggplot(d, ggplot2::aes(Group, Silhouette,
                                      fill = Silhouette > 0)) +
        ggplot2::geom_col(width = 0.75, show.legend = FALSE) +
        ggplot2::geom_hline(yintercept = 0, linewidth = 0.4,
                            colour = "grey35") +
        ggplot2::geom_hline(yintercept = s$silhouette, linetype = "dashed",
                            linewidth = 0.4, colour = "grey30") +
        ggplot2::geom_text(ggplot2::aes(label = cd_n(Cells),
                                        vjust = ifelse(Silhouette > 0, -0.5, 1.4)),
                           size = 2.9, colour = "grey30") +
        ggplot2::scale_fill_manual(values = c(`TRUE` = COL_SIG_UP,
                                              `FALSE` = COL_SIG_DOWN)) +
        ggplot2::labs(
          x = gl %|% r$group, y = "Mean silhouette width",
          title = sprintf("Labels explain %.1f%% of morphological variance",
                          100 * s$R2),
          caption = cd_wrap(sprintf(paste(
            "Two statistics on the same %s cell(s) and %d component(s)",
            "(%.0f%% of the variance). PERMANOVA asks whether the group",
            "centroids differ at all: R2 = %.3f, p = %s over %d",
            "permutations. The silhouette asks whether an individual cell",
            "sits nearer its own group's cells than another group's:",
            "mean %.3f, dashed line. Both are needed, because with this",
            "many cells a centroid difference of almost any size is",
            "significant. %s Numbers above each bar are cells tested;",
            "the cap is stratified by group.%s"),
            cd_n(s$cells), s$npcs, 100 * s$var_used, s$R2,
            format.pval(s$P, digits = 2, eps = 1 / (s$nperm + 1)),
            s$nperm, s$silhouette,
            if (s$silhouette < 0.1)
              paste("A silhouette this close to zero means the groups",
                    "overlap almost completely cell by cell: the",
                    "difference is a shift in average, not a boundary.")
            else if (s$silhouette < 0.25)
              paste("A silhouette in this range means the groups overlap",
                    "substantially while differing on average.")
            else paste("A silhouette this high means individual cells are",
                       "mostly nearer their own group."),
            if (length(s$dropped_groups))
              sprintf(" %d group(s) under the %s-cell floor were not tested.",
                      length(s$dropped_groups), minc()) else ""), 110)) +
        cd_theme()
    }

    # ---- 4. the discriminative features -----------------------------
    build_heat <- function() {
      if (!has_morph()) return(cd_placeholder(NO_MORPH, "Features"))
      r <- res()
      if (is.null(r)) return(cd_placeholder(NEED_RUN, "Features"))
      d <- prof()
      if (is.null(d) || !nrow(d))
        return(cd_placeholder("No feature survived the selection.",
                              "Features"))
      d <- data.table::copy(d)
      ord <- d[, .(m = max(abs(MedianZ))), by = .(Feature, Label, Family)][
        order(Family, -m)]
      d[, Label := factor(Label, levels = rev(ord$Label))]
      d[, Group := factor(Group, levels = sort_clusters(unique(Group)))]
      lim <- max(abs(d$MedianZ), na.rm = TRUE)
      gl <- names(group_choices())[match(r$group, group_choices())]
      ggplot2::ggplot(d, ggplot2::aes(Group, Label, fill = MedianZ)) +
        ggplot2::geom_tile(colour = "white", linewidth = 0.35) +
        ggplot2::scale_fill_gradient2(
          low = COL_SIG_DOWN, mid = "grey93", high = COL_SIG_UP,
          midpoint = 0, limits = c(-lim, lim)) +
        ggplot2::labs(
          x = gl %|% r$group, y = NULL, fill = "Median\n(MAD units)",
          title = sprintf("Top %d feature(s) per group", topn()),
          caption = cd_wrap(sprintf(paste(
            "Each group's median value for the %d feature(s) that",
            "separate it best, in robust z units (median-centred, MAD-",
            "scaled over all %s cell(s) tested), so a row is comparable",
            "across groups and a column is not comparable across rows.",
            "Features are chosen by rank-sum AUC within the group and",
            "ordered by family; %d distinct feature(s) result, since groups",
            "often separate on the same one. The same cells and the same",
            "selection as the table below -- both a seeded subsample",
            "stratified by well -- so the two panels describe one",
            "population."),
            topn(), cd_n(attr(r$mt, "run")$cells),
            data.table::uniqueN(d$Feature)), 100)) +
        cd_theme() +
        # CellProfiler feature names run to 45 characters, so the y axis
        # takes a third of the width and a panel-aligned caption runs off
        # the right edge. Align it to the plot instead, and keep the axis
        # text small enough that 25-odd rows stay legible.
        ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8),
                       plot.caption.position = "plot")
    }

    # ---- 5. one feature --------------------------------------------
    build_viol <- function() {
      if (!has_morph()) return(cd_placeholder(NO_MORPH, "One feature"))
      cd <- shared$cd
      f <- input$feature
      if (is.null(f) || !nzchar(f))
        return(cd_placeholder("Choose a feature.", "One feature"))
      d <- tryCatch(cd_morph_feature(cd, f, group = grp()),
                    error = function(e) NULL)
      if (is.null(d) || !nrow(d))
        return(cd_placeholder("That feature has no finite values.",
                              "One feature"))
      d <- data.table::copy(d)
      d[, Group := factor(cd_lump_levels(as.character(Group)))]
      d[, Group := factor(Group, levels = sort_clusters(levels(Group)))]
      # Heavy tails are the norm here (granularity spikes, clumps), and
      # one cell can otherwise squash every violin into a line. The view
      # is clipped to the central 99% and the caption says so; no data
      # is removed from the statistics, which ran on every cell.
      q <- stats::quantile(d$Value, c(0.005, 0.995), na.rm = TRUE)
      r <- res()
      st <- if (!is.null(r)) r$mt[Feature == f][order(-abs(AUC - 0.5))] else NULL
      ggplot2::ggplot(d, ggplot2::aes(Group, Value, fill = Group)) +
        cd_geom_violin(scale = "width", linewidth = 0.25,
                             colour = "grey40", show.legend = FALSE) +
        ggplot2::geom_boxplot(width = 0.14, outlier.shape = NA,
                              linewidth = 0.3, fill = "white",
                              show.legend = FALSE) +
        cd_scale_fill(nlevels(d$Group), levels = levels(d$Group), cd = cd) +
        ggplot2::coord_cartesian(ylim = as.numeric(q)) +
        ggplot2::labs(
          x = attr(d, "group") %|% grp(),
          y = sprintf("%s (native units)", attr(d, "label")),
          title = attr(d, "label"),
          caption = cd_wrap(sprintf(paste(
            "%s over %s cell(s), in the units the feature is measured in",
            "rather than standardised, because a difference is only",
            "reportable in pixels or intensity units. The view is clipped",
            "to the central 99%% of values -- these distributions are",
            "heavy-tailed and a single clump would otherwise flatten every",
            "violin -- but nothing is excluded from the test.%s"),
            attr(d, "label"), cd_n(nrow(d)),
            if (!is.null(st) && nrow(st))
              sprintf(paste(" Best-separating group: %s, AUC %.2f,",
                            "difference of means %.3g, FDR %s."),
                      st$Group[1], st$AUC[1], st$Delta[1],
                      format.pval(st$padj[1], digits = 2))
            else ""), 110)) +
        cd_theme()
    }

    plotBoxServer("pcs", build_pcs, registry, "morph_space")
    # The UMAP by cluster and by condition always go into the export, with
    # the split currently chosen, whichever space is on screen.
    register_view_variants(registry, session, "morph_umap",
                           function(v) build_pcs(space = "umap", colour = v),
                           c("by cluster" = "Cluster", "by condition" = "Group"))
    # The coordinates of every cell in both spaces. Registered without a
    # table on the page -- tens of thousands of rows are for a file, not a
    # browser. Reads are isolated: the export calls this outside any
    # reactive context when it is built from a script.
    isolate({
      registry$tables[["morph_space_coordinates"]] <- function() {
        r <- isolate(res()); cd <- isolate(shared$cd)
        if (is.null(r) || is.null(cd)) return(NULL)
        rows <- r$pca$rows
        w <- as.data.frame(cd$wells)
        wl <- as.character(cd$dt$Well[rows])
        out <- data.frame(Cell = as.character(cd$dt$Cell[rows]), Well = wl,
                          Condition = as.character(w$WellLabel[match(wl, w$Well)]),
                          Cluster = as.character(.cd_group_vec(cd, "Cluster")[r$pca$sel]),
                          stringsAsFactors = FALSE)
        k <- min(5L, ncol(r$pca$scores))
        out <- cbind(out, round(r$pca$scores[, seq_len(k), drop = FALSE], 5))
        if (!is.null(r$umap)) out <- cbind(out, round(r$umap, 5))
        out
      }
      registry$table_pages[["morph_space_coordinates"]] <- .page_of(session)
    })
    plotBoxServer("comp", build_comp, registry, "morph_composition")
    plotBoxServer("sil", build_sil, registry, "morph_separation")
    plotBoxServer("heat", build_heat, registry, "morph_features")
    plotBoxServer("viol", build_viol, registry, "morph_feature_one")

    tableBoxServer("feattab", function() {
      r <- res(); if (is.null(r)) return(NULL)
      d <- r$mt[padj <= alpha()]
      if (!nrow(d)) d <- r$mt[order(p)][seq_len(min(200L, .N))]
      data.frame(Group = d$Group, Feature = d$Label, Family = d$Family,
                 Stain = d$Channel, AUC = round(d$AUC, 3),
                 Difference = signif(d$Delta, 4),
                 Group_mean = signif(d$Mean, 4),
                 Rest_mean = signif(d$MeanRest, 4),
                 Cells = d$Cells, P = signif(d$p, 3),
                 FDR = signif(d$padj, 3))
    }, registry, "morph_feature_tests")

    tableBoxServer("redtab", function() {
      if (!has_morph()) return(NULL)
      d <- tryCatch(cd_morph_redundancy(shared$cd, fams(), chans()),
                    error = function(e) NULL)
      if (is.null(d)) return(NULL)
      data.frame(Family = cd_fam_label(d$Family),
                 Columns = d$Columns,
                 Share = sprintf("%.1f%%", 100 * d$Share),
                 Sampled = d$Sampled,
                 Mean_abs_r = round(d$MeanAbsR, 3))
    }, registry, "morph_composition")

    plotBoxServer("famplot", function() cd_morph_family_plot(shared$cd), registry,
                  "morph_family_stain_map")
    tableBoxServer("famtab", function() {
      s <- cd_morph_family_summary(shared$cd)
      if (is.null(s)) return(data.frame(note = "This run carries no morphology features."))
      data.frame(Family = s$FamilyLabel, Stain = s$Stain, Features = s$Features,
                 `Measured on` = ifelse(s$Compartment == "cell", "whole cell", s$Compartment),
                 `What it measures` = s$Measures, Examples = s$Examples, check.names = FALSE)
    }, registry, "morph_family_stain")

    tableBoxServer("invtab", function() {
      if (!has_morph()) return(NULL)
      d <- tryCatch(cd_morph_inventory(shared$cd), error = function(e) NULL)
      if (is.null(d)) return(NULL)
      data.frame(Feature = d$Label, Family = d$Family, Stain = d$Channel,
                 Batch = d$Batch, Cells = d$Cells,
                 Missing = sprintf("%.1f%%", 100 * d$Missing),
                 Median = signif(d$Median, 4), MAD = signif(d$MAD, 4),
                 Constant = d$Constant)
    }, registry, "morph_inventory")

    invisible(list(result = res))
  })
}
