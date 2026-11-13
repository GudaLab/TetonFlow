# =====================================================================
# TetonFlow :: R/mod_images.R
#
# Cell images page.
#
# The stain images the measurements came from, with each cell's own
# segmentation drawn on it and coloured by whatever the analysis says
# about that cell: its cluster, its condition, its CRISPR target, its
# cell state, whether QC kept it, or any measured feature. Drag to zoom,
# double-click to zoom out, click a cell for its numbers. A gallery shows
# what the cells of each group look like, side by side.
#
# The tab appears only when the run carries images (R/06c_images.R).
# Nothing here is computed beyond what the other tabs computed; this
# page is where their results meet the pixels, so a cluster can be
# checked against what its cells actually look like.
# =====================================================================

imagesUI <- function(id) {
  ns <- NS(id)
  tagList(
    fluidRow(
      box(width = 12, status = "primary", solidHeader = TRUE, title = "Spatial Images",
          div(class = "cd-note", cd_wrap(paste(
            "The stain images the measurements came from, with every cell's own",
            "segmentation drawn on it. Colour the cells by cluster, condition, CRISPR",
            "target, cell state, QC outcome or any measured feature; drag a box on the",
            "image to zoom in, double-click to zoom out, and click a cell to see its",
            "numbers. Every field uses the same display range for a stain, so two",
            "wells shown side by side compare honestly."), 150)))),
    fluidRow(
      box(width = 3, status = "primary", solidHeader = TRUE, title = "What to show",
          uiOutput(ns("field_ui")),
          uiOutput(ns("stain_ui")),
          sliderInput(ns("gain"), "Brightness", min = 0.5, max = 4, value = 1, step = 0.1),
          uiOutput(ns("colour_ui")),
          conditionalPanel(sprintf("input['%s'] == 'Feature'", ns("colour")),
                           selectizeInput(ns("feature"), "Feature", choices = NULL)),
          radioButtons(ns("mode"), "Cells drawn as",
                       c("Outlines" = "outline", "Filled" = "fill"), inline = TRUE),
          checkboxInput(ns("nucleus"), "Show nuclear outlines", FALSE),
          checkboxInput(ns("labels"), "Label the groups on the image", TRUE),
          cd_run_button(ns("show"), "Show images"),
          uiOutput(ns("pending")),
          uiOutput(ns("note"))),
      box(width = 9, status = "primary", solidHeader = TRUE, title = "Imaging field", collapsible = TRUE,
          div(class = "cd-result-actions",
              shinyWidgets::actionBttn(ns("dlg"), "Download plot", style = "unite", color = "primary",
                                       icon = icon("download"), size = "sm")),
          withSpinner(plotOutput(ns("img"), height = "720px",
                                 brush = brushOpts(ns("brush"), resetOnNew = TRUE),
                                 dblclick = ns("dbl"), click = ns("click")), type = 4),
          div(class = "cd-small cd-dim",
              "Drag a box to zoom in; double-click to see the whole field again; click a cell for its values."))),
    fluidRow(tableBoxUI(ns("cell"), "The cell you clicked", width = 12)),
    # ---- Groups and samples: counts, target genes, then their images -----
    fluidRow(
      box(width = 12, status = "primary", solidHeader = TRUE,
          title = "Groups and samples: cell counts, target genes and what the cells look like",
          fluidRow(
            column(3, uiOutput(ns("ggroup_ui"))),
            column(3, sliderInput(ns("gtop"), "Target genes shown", min = 3, max = 15,
                                  value = 8, step = 1)),
            column(2, div(style = "margin-top:24px;", cd_run_button(ns("show_groups"), "Show images")),
                   uiOutput(ns("pending_groups"))),
            column(4, div(class = "cd-note", cd_wrap(paste(
              "Pick how to group the cells -- by condition, by well (one sample), by",
              "cluster, by CRISPR target gene or by cell state. The table counts every",
              "cell once, the two figures show which target genes each group carries,",
              "and the gallery below shows typical cells of each group from the images,",
              "each row labelled with its cell count."), 70)))))),
    fluidRow(tableBoxUI(ns("grouptab"), "Cells per group", width = 12)),
    fluidRow(
      plotBoxUI(ns("groupcounts"), "Cells per group", width = 6, height = "470px"),
      plotBoxUI(ns("groupgenes"), "Target genes per group", width = 6, height = "470px")),
    fluidRow(tableBoxUI(ns("groupcomp"), "Cells per group and target gene", width = 12)),
    fluidRow(
      box(width = 3, status = "primary", solidHeader = TRUE, title = "Cell gallery",
          div(class = "cd-small cd-dim", style = "margin-bottom:8px;",
              "Grouped as chosen above."),
          sliderInput(ns("gn"), "Cells per group", min = 3, max = 12, value = 6, step = 1),
          sliderInput(ns("gsize"), "Window (um)", min = 30, max = 150, value = 60, step = 10),
          radioButtons(ns("gpick"), "Which cells",
                       c("Most typical" = "typical", "Random" = "random"), inline = TRUE),
          cd_run_button(ns("show_gallery"), "Show images"),
          uiOutput(ns("pending_gallery")),
          div(class = "cd-note", cd_wrap(paste(
            "Stains and brightness follow the field view. 'Most typical' takes the",
            "cells nearest their group's centre in the embedding, so the gallery",
            "shows what a group is like, not its oddest members."), 60))),
      plotBoxUI(ns("gallery"), "What the cells in each group look like",
                height = "760px", width = 9)),
    fluidRow(
      box(width = 12, status = "info", solidHeader = FALSE,
          div(class = "cd-note", cd_wrap(paste(
            "The last column is the share of the nuclear stain (above Otsu's threshold for",
            "that field) lying outside every segmented cell: nuclei of cells the instrument",
            "did not segment, which have no row in the table and so are in no count or",
            "composition this app reports. A field well above the others has lost cells to",
            "segmentation, and its well's numbers rest on the cells that were found."), 150))),
      tableBoxUI(ns("fields"), "Imaged fields and how they were checked", width = 12))
  )
}

imagesServer <- function(id, shared, registry, goto) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    region <- reactiveVal(NULL)
    clicked <- reactiveVal(NULL)
    cdr <- reactive(shared$cd)
    has <- reactive({ x <- cdr(); !is.null(x) && cd_has_images(x) })
    fields <- reactive(if (has()) cd_image_fields(cdr()) else NULL)
    Hum <- function() { im <- cdr()$images; im$height * im$px_um }

    output$field_ui <- renderUI({
      f <- fields(); if (is.null(f)) return(NULL)
      selectInput(ns("field"), "Imaging field", choices = stats::setNames(f$Tile, f$Label))
    })
    output$stain_ui <- renderUI({
      if (!has()) return(NULL)
      ch <- cdr()$images$channels
      checkboxGroupInput(
        ns("stains"), "Stains",
        choiceNames = lapply(seq_len(nrow(ch)), function(i) tags$span(
          tags$span(style = sprintf(paste0("display:inline-block;width:11px;height:11px;",
                                           "margin-right:5px;background:%s;border:1px solid #555;"),
                                    ch$Colour[i])), ch$Stain[i])),
        choiceValues = ch$Stain, selected = ch$Stain[ch$Default])
    })
    output$colour_ui <- renderUI({
      if (!has()) return(NULL)
      ch <- cd_image_colour_choices(cdr())
      selectInput(ns("colour"), "Colour the cells by", choices = ch,
                  selected = cd_keep_choice(isolate(input$colour), ch,
                                            if ("Cluster" %in% ch) "Cluster" else "none"))
    })
    # Server-side: a run carries hundreds of features.
    observe({
      if (!has()) return()
      f <- tryCatch(cd_spatial_features(cdr()), error = function(e) NULL)
      if (is.null(f) || !nrow(f)) return()
      updateSelectizeInput(session, "feature", server = TRUE,
                           choices = stats::setNames(f$Feature, paste0(f$Label, "  [", f$Assay, "]")),
                           selected = isolate(input$feature) %||% f$Feature[1])
    })
    output$note <- renderUI({
      x <- cdr(); if (is.null(x) || is.null(x$img_note)) return(NULL)
      div(class = "cd-note", cd_wrap(x$img_note, 60))
    })

    # ---- the settings the figures are drawn with --------------------
    # Every control on this page waits for Show images: a figure redraws
    # when the button is pressed, not at each tick of a stain or step of a
    # slider (a field of a few thousand outlined cells takes seconds to
    # draw). On arrival the figures use the controls' starting values, so
    # neither the page nor the export is ever empty; after that a note says
    # when the controls differ from what is drawn. The export and the
    # per-figure downloads take what is drawn.
    defaults <- reactive({
      x <- cdr(); if (is.null(x)) return(NULL)
      gc <- cd_group_choices(x); img <- cd_has_images(x)
      ch <- if (img) x$images$channels else NULL
      cc <- if (img) cd_image_colour_choices(x) else character(0)
      list(field = if (img) fields()$Tile[1] else NULL,
           stains = if (img) ch$Stain[ch$Default] else NULL, gain = 1,
           colour = if ("Cluster" %in% cc) "Cluster" else "none", feature = NULL,
           mode = "outline", nucleus = FALSE, labels = TRUE,
           ggroup = if ("Cluster" %in% gc) "Cluster" else if (length(gc)) unname(gc[[1]]) else "Condition",
           gtop = 8, gn = 6, gsize = 60, gpick = "typical")
    })
    current <- reactive({
      d <- defaults(); if (is.null(d)) return(NULL)
      out <- lapply(stats::setNames(names(d), names(d)), function(nm) input[[nm]] %||% d[[nm]])
      out$feature <- if (identical(out$colour, "Feature")) input$feature %||% NULL else NULL
      out
    })
    applied <- reactiveVal(NULL)
    shown <- reactive({
      d <- defaults(); if (is.null(d)) return(NULL)
      a <- applied() %||% d
      if (is.null(a$field) || !a$field %in% (fields()$Tile %||% character(0))) a$field <- d$field
      if (!a$colour %in% c("none", cd_image_colour_choices(cdr()))) a$colour <- d$colour
      if (!a$ggroup %in% cd_group_choices(cdr())) a$ggroup <- d$ggroup
      a
    })
    .canon <- function(s) vapply(s, function(v) paste(as.character(v), collapse = "|"), "")
    changed <- reactive({
      s <- current(); a <- shown()
      !is.null(s) && !is.null(a) && !identical(.canon(s), .canon(a))
    })
    apply_now <- function() {
      s <- current(); if (is.null(s)) return()
      if (!identical(s$field, shown()$field)) { region(NULL); clicked(NULL) }
      applied(s)
      mark_done(session)
    }
    observeEvent(input$show, apply_now())
    observeEvent(input$show_groups, apply_now())
    observeEvent(input$show_gallery, apply_now())
    pending_ui <- function() renderUI({
      if (!isTRUE(changed())) return(NULL)
      div(class = "cd-note cd-pending", style = "margin-top:8px;",
          "Settings changed -- press Show images to redraw.")
    })
    output$pending <- pending_ui()
    output$pending_groups <- pending_ui()
    output$pending_gallery <- pending_ui()

    # A new run starts at its own defaults and at the whole field.
    load_key <- reactive({ x <- cdr(); if (is.null(x)) "" else sub(":.*$", "", cd_labels_key(x)) })
    observeEvent(load_key(), { applied(NULL); region(NULL); clicked(NULL) }, ignoreInit = TRUE)
    observeEvent(shared$cd, { if (!has()) { region(NULL); clicked(NULL) } }, ignoreInit = TRUE)
    observeEvent(input$brush, {
      b <- input$brush; if (is.null(b) || !has()) return()
      region(c(b$xmin, b$xmax, Hum() - b$ymax, Hum() - b$ymin))
    })
    observeEvent(input$dbl, region(NULL))
    observeEvent(input$click, {
      if (!has() || is.null(shown()$field)) return()
      i <- cd_image_cell_at(cdr(), shown()$field, input$click$x, Hum() - input$click$y)
      clicked(if (is.na(i)) NULL else i)
    })

    build <- function(full = FALSE) {
      x <- cdr()
      if (is.null(x)) return(cd_placeholder("Load a run on the Data Upload tab first.", "Spatial Images"))
      if (!cd_has_images(x)) return(cd_placeholder(cd_wrap(x$img_note %||% paste(
        "This run carries no images. A bundle with an images/ folder (images.json,",
        "one JPEG or PNG per stain and a cell mask per field) is shown here."), 60), "Spatial Images"))
      a <- shown()
      cd_try_plot(cd_image_plot(
        x, a$field, stains = a$stains, gain = a$gain %||% 1,
        colour_by = a$colour %||% "none", feature = a$feature,
        mode = a$mode %||% "outline", nucleus = isTRUE(a$nucleus),
        region = if (isTRUE(full)) NULL else region(),
        labels = isTRUE(a$labels %||% TRUE)), "The image")
    }
    output$img <- cd_console_render(renderPlot(build(), bg = "white"))
    # "Download plot", the dialog every figure has (R/download_helpers.R):
    # the view as it stands, 11 x 8.4 in at the export resolution unless
    # changed there.
    observeEvent(input$dlg, {
      m <- cd_plot_dialog(session$ns, "cell_image_field")
      showModal(m)
      updateNumericInput(session, "w", value = 11); updateNumericInput(session, "h", value = 8.4)
      updateNumericInput(session, "dpi", value = EXPORT_DPI)
    }, ignoreInit = TRUE)
    output$dl <- downloadHandler(
      filename = function() sprintf("cell_image_%s.%s", shown()$field %||% "field", .cd_fmt(input$fmt)),
      content = cd_log_download("download the cell image view", function(file)
        render_plot_to_file(build(), file, .cd_fmt(input$fmt), .cd_clamp(input$w, 1, 49, 11),
                            .cd_clamp(input$h, 1, 49, 8.4), dpi = .cd_clamp(input$dpi, 72, 600, EXPORT_DPI))))
    # The export takes the view as it stands, read once, outside any
    # reactive context.
    isolate({
      registry$plots[["cell_image_field"]] <- function() isolate(build())
      registry$plot_pages[["cell_image_field"]] <- .page_of(session)
    })

    tableBoxServer("cell", function() {
      i <- clicked(); x <- cdr()
      if (is.null(i) || is.null(x))
        return(data.frame(note = "Click a cell on the image to see its values here."))
      w <- as.data.frame(x$wells)
      gcol <- cd_guide_col(x)
      cl <- if (cd_has_emb(x)) {
        j <- match(i, x$emb$cells); if (is.na(j)) NA else as.character(x$emb$clusters[j])
      } else NA
      ch <- x$images$channels
      st <- vapply(ch$Column, function(k) if (k %in% names(x$dt))
        signif(as.numeric(x$dt[[k]][i]), 4) else NA_real_, 0)
      data.frame(
        Measure = c("Field", "Well", "Condition", "Cell id", "Kept by QC", "Cluster",
                    "CRISPR target gene", "Cell area (um2)", "Nuclear area (um2)",
                    paste("Mean", ch$Stain, "(table units)")),
        Value = c(as.character(x$dt$Tile[i]), as.character(x$dt$Well[i]),
                  as.character(w$WellLabel[match(x$dt$Well[i], w$Well)]),
                  as.character(x$dt$Cell[i]),
                  if (is.null(x$keep)) "QC not applied" else if (isTRUE(x$keep[i])) "yes" else "no",
                  if (is.na(cl)) "not clustered" else cl,
                  if (is.null(gcol)) "-" else cd_guide_label(x$dt[[gcol]][i]),
                  if ("AreaUm" %in% names(x$dt)) format(round(x$dt$AreaUm[i], 1)) else "-",
                  if ("NuclearAreaUm" %in% names(x$dt)) format(round(x$dt$NuclearAreaUm[i], 1)) else "-",
                  format(st)),
        stringsAsFactors = FALSE)
    }, registry, "clicked_cell", register = FALSE)

    output$ggroup_ui <- renderUI({
      x <- cdr(); if (is.null(x)) return(NULL)
      ch <- cd_group_choices(x)
      # Cluster or annotated cell state (once Cell state annotation has
      # applied labels), kept when the run changes under it.
      selectInput(ns("ggroup"), "Group the cells by", choices = ch,
                  selected = cd_keep_choice(isolate(input$ggroup), ch))
    })
    grp_by <- reactive(shown()$ggroup %||% "Condition")
    grp_name <- function() names(cd_group_choices(cdr()))[cd_group_choices(cdr()) == grp_by()] %||% grp_by()

    tableBoxServer("grouptab", function() {
      x <- cdr(); if (is.null(x)) return(NULL)
      s <- as.data.frame(cd_group_summary(x, grp_by()))
      out <- data.frame(s$Group, s$Cells, s$Kept, s$OnImages, s$Wells, s$Fields,
                        round(s$Share, 1), check.names = FALSE)
      names(out) <- c(grp_name(), "Cells", "Kept by QC", "Kept, on images", "Wells", "Fields",
                      "% of the run")
      if ("Condition" %in% names(s)) out <- cbind(out[1], Condition = s$Condition, out[-1])
      top <- intersect(c("Top target genes", "Top conditions"), names(s))
      if (length(top)) out[[top]] <- s[[top]]
      out
    }, registry, "groups_summary")
    plotBoxServer("groupcounts", function() {
      x <- cdr(); if (is.null(x)) return(cd_placeholder("Load a run first.", "Cells per group"))
      cd_try_plot(cd_group_counts_plot(x, grp_by(), n_items = shown()$gtop %||% 8L), "The group counts")
    }, registry, "groups_cells_by_gene",
    about = function() if (is.null(cdr())) NULL else sprintf(paste(
      "How many cells each %s holds, every cell counted once, with each bar split by the",
      "cells' CRISPR target gene (by condition when grouping by gene)."), tolower(grp_name())))
    plotBoxServer("groupgenes", function() {
      x <- cdr(); if (is.null(x)) return(cd_placeholder("Load a run first.", "Target genes per group"))
      cd_try_plot(cd_group_share_heatmap(x, grp_by(), n_items = shown()$gtop %||% 8L), "The gene shares")
    }, registry, "groups_gene_share",
    about = function() if (is.null(cdr())) NULL else sprintf(paste(
      "For each %s (a column), the share of its cells carrying each target gene; columns",
      "sum to 100%%. Compare a cell with the gene's overall share in brackets."), tolower(grp_name())))
    tableBoxServer("groupcomp", function() {
      x <- cdr(); if (is.null(x)) return(NULL)
      m <- cd_group_composition(x, grp_by())
      if (is.null(m)) return(data.frame(note = "This run has no CRISPR guide calls."))
      m <- as.data.frame(m)
      for (k in grep("^ShareOf", names(m), value = TRUE)) m[[k]] <- round(m[[k]], 2)
      names(m)[names(m) == "Group"] <- grp_name()
      # "% of the condition", "% of the gene": the shares name what they
      # are a share of. (The two substitutions used to run in the wrong
      # order and printed "% of the Group".)
      names(m)[names(m) == "ShareOfGroup"] <- paste("% of the", tolower(grp_name()))
      names(m) <- sub("^ShareOf(.*)$", "% of the \\L\\1", names(m), perl = TRUE)
      m
    }, registry, "groups_gene_composition")
    plotBoxServer("gallery", function() {
      x <- cdr()
      if (is.null(x) || !cd_has_images(x))
        return(cd_placeholder("Load a run with images to see its cells.", "Cell gallery"))
      a <- shown()
      cd_try_plot(cd_cell_gallery(x, group = grp_by(),
                                  n = a$gn %||% 6L, stains = a$stains,
                                  gain = a$gain %||% 1, size_um = a$gsize %||% 60,
                                  choose = a$gpick %||% "typical"), "The gallery")
    }, registry, "cell_gallery")

    tableBoxServer("fields", function() {
      x <- cdr(); if (is.null(x) || !cd_has_images(x)) return(NULL)
      f <- cd_image_fields(x)
      v <- x$images$meta$fields
      ver <- do.call(rbind, lapply(v, function(z) data.frame(
        Tile = z$tile,
        `Ids, areas and nuclei match the masks` = if (is.null(z$verified)) "not recorded" else
          if (isTRUE(z$verified$area_exact == 1 && z$verified$nuclear_area_exact == 1)) "all cells" else "no",
        `Weakest channel match (r)` = z$verified$channel_r_min %||% NA,
        check.names = FALSE, stringsAsFactors = FALSE)))
      out <- merge(f[, c("Well", "Tile", "Condition", "Cells", "Kept")], ver, by = "Tile", sort = FALSE)
      cov <- cd_image_seg_coverage(x)
      out$`Image area inside cells (%)` <- round(cov$PctAreaInCells[match(out$Tile, cov$Tile)], 1)
      out$`Nuclear stain outside any cell (%)` <- round(cov$PctNucleusOutside[match(out$Tile, cov$Tile)], 1)
      out <- out[order(match(out$Tile, f$Tile)), ]
      out[, c("Well", "Tile", "Condition", "Cells", "Kept",
              "Ids, areas and nuclei match the masks", "Weakest channel match (r)",
              "Image area inside cells (%)", "Nuclear stain outside any cell (%)")]
    }, registry, "imaged_fields")

    invisible(list(region = region, clicked = clicked, shown = shown))
  })
}
