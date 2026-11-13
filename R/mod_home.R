# =====================================================================
# TetonFlow :: R/mod_home.R  --  front page
#
# Carries the visitor number, states plainly what the app does and what
# it needs, and offers the two ways in: the built-in example run, or the
# user's own Cells2Stats output.
# =====================================================================

# The front page's example button, named in the card's messages too.
HOME_EXAMPLE_BUTTON <- "Load example run"

homeUI <- function(id) {
  ns <- NS(id)
  n_pages <- length(c(CD_TAB_CORE, CD_TAB_SPATIAL, CD_TAB_ADVANCED))
  n_examples <- tryCatch(length(cd_example_ids()), error = function(e) NA_integer_)
  step <- function(title, text, new = FALSE)
    div(class = if (new) "step new" else "step", tags$b(title), tags$span(text))
  arrow <- function() div(class = "arrow", HTML("&#10140;"))
  tagList(

    # ---- banner, as GeomxFlow and VisiumFlow -------------------------
    div(class = "cd-hero",
        h1(APP_NAME),
        p(APP_TAGLINE,
          "Load a Cells2Stats output folder (.zip) or a built-in public run and move from QC,",
          "normalization and clustering to markers, differential analysis, phospho signalling,",
          "cell images and morphology, spatial statistics and GO, KEGG and GSEA enrichment,",
          "without writing code."),
        div(class = "cd-hero-actions",
            actionButton(ns("hero_start"), "Start an analysis", icon = icon("play"),
                         class = "btn-default btn-lg cd-hero-main"),
            actionButton(ns("hero_example"), "Try the example data", icon = icon("flask"),
                         class = "btn-default btn-lg"),
            actionButton(ns("hero_spatial"), CD_SPATIAL_LABEL, icon = icon("map-location-dot", verify_fa = FALSE),
                         class = "btn-default btn-lg"),
            actionButton(ns("hero_runlog"), "Run Log", icon = icon("terminal"),
                         class = "btn-default btn-lg")),
        div(class = "cd-hero-meta",
            HTML(paste0("closes after ", cd_idle_phrase(),
                        " idle &nbsp;&middot;&nbsp; runs in a browser or standalone")))
    ),

    # ---- four numbers ---------------------------------------------------
    fluidRow(
      valueBox(n_pages, "Analysis pages, from Data Upload to Pathway Analysis",
               icon = icon("list-check"), color = "light-blue", width = 3),
      valueBox(if (is.na(n_examples)) "-" else n_examples,
               "Built-in public example runs, downloaded when first chosen",
               icon = icon("database"), color = "green", width = 3),
      valueBox(length(IMG_FORMATS), "Figure formats, CSV tables and a one-click bulk ZIP",
               icon = icon("file-image"), color = "purple", width = 3),
      valueBoxOutput(ns("views"), width = 3)
    ),

    # ---- the two ways in ------------------------------------------------
    fluidRow(
      box(width = 6, status = "primary", solidHeader = TRUE,
          title = "Start with the built-in example",
          p(style = "font-size:13.3px;line-height:1.6;",
            "A public AVITI24 cytoprofiling run with RNA, protein, phospho-protein, ",
            "Cell Painting and morphology for the same cells, and their images. ",
            "It is downloaded once, the first time you choose it, with a progress ",
            "bar; after that it loads at once."),
          uiOutput(ns("example_card")),
          br(),
          cd_run_button(ns("load_example"), HOME_EXAMPLE_BUTTON),
          div(class = "cd-small cd-dim", style = "margin-top:8px;",
              HTML(paste0("Provenance, licence and citation: <code>example_data/",
                          cd_example_default(), "/SOURCE.md</code>. A second example, ",
                          "an A549 CRISPR screen without RNA, is offered on ",
                          "<strong>Data Upload</strong>.")))
      ),
      box(width = 6, status = "primary", solidHeader = TRUE,
          title = "Or analyse your own run",
          p(style = "font-size:13.3px;line-height:1.6;",
            "Upload a Cells2Stats output folder as a ", strong(".zip"),
            ", or pick the individual files. The validator lists exactly ",
            "which files it found, which it needs, and what each one is for ",
            "-- before anything is loaded."),
          tags$ul(class = "cd-small", style = "padding-left:20px;line-height:1.85;",
                  tags$li(HTML("<strong>required</strong>&nbsp; RawCellStats.parquet (or .csv)")),
                  tags$li(HTML("<strong>required</strong>&nbsp; RunManifest.json (or .csv)")),
                  tags$li(HTML("<strong>used if present</strong>&nbsp; Panel.json, RunStats.json, TargetCounts.json, AverageNormWellStats.csv, TargetCellAssignmentManifest.csv"))),
          actionButton(ns("go_upload"), "Go to Data Upload",
                       icon = icon("upload", verify_fa = FALSE),
                       class = "btn-block")
      )
    ),

    # ---- workflow ---------------------------------------------------------
    fluidRow(
      box(width = 12, title = "Workflow", status = "primary", solidHeader = TRUE,
          div(class = "cd-flow",
              step("1. Data Upload", "A Cells2Stats output folder (.zip) or its files, or a built-in public run"),
              arrow(),
              step("2. Quality Control", "Cell and nuclear area, assigned counts and guide calls, with a live filter cascade"),
              arrow(),
              step("3. Normalize, cluster and annotate", "Batch-aware normalization per assay; PCA, UMAP and Leiden or Louvain clustering; cell state labels for the clusters"),
              arrow(),
              step("4. Markers and condition comparison", "Markers of clusters or annotated cell states, signalling modules, gene plots and condition contrasts"),
              arrow(),
              step("5. Spatial Analysis", "Phospho-to-total ratios; stain images with each cell's outline, spatial statistics and CellProfiler morphology", new = TRUE),
              arrow(),
              step("6. Advanced and export", "Batch comparisons, integrative analysis, GO enrichment, GSEA and pathway analysis; bulk ZIP and Run Log")))
    ),

    # ---- what it does -------------------------------------------------------
    fluidRow(
      box(width = 4, title = "Core workflow", status = "primary", solidHeader = TRUE,
          tags$ul(class = "cd-feature-list",
            tags$li(tags$b("Cytoprofiling Analysis:"), " Data Upload and validation, Quality Control, Normalization, Clustering and UMAP, Cell Annotation, Markers and DE, Gene Plots, Condition Comparison and Phospho Signaling. Every page after annotation can group cells by cluster or by annotated cell state."),
            tags$li(tags$b("Inputs:"), " the Cells2Stats output of an AVITI24 run, as one .zip or as files; the column families, batches and compartments are read from the format itself."),
            tags$li(tags$b("Assays:"), " RNA, protein, phospho-protein and Cell Painting are normalized and clustered together or one at a time; the sample sheet assigns wells to conditions."))),
      box(width = 4, title = "Spatial Analysis", status = "success", solidHeader = TRUE,
          tags$ul(class = "cd-feature-list",
            tags$li(tags$b("Spatial Images:"), " the stain images with every cell's segmentation, coloured by cluster, condition or any feature; groups and samples with their cell counts, target genes and a gallery of typical cells."),
            tags$li(tags$b("Spatial Statistics:"), " neighbourhood composition, local density, Ripley's L, Moran's I and Geary's C on the measured cell positions."),
            tags$li(tags$b("Morphology:"), " several hundred CellProfiler descriptors as their own space, compared between groups."))),
      box(width = 4, title = "Advanced analysis", status = "primary", solidHeader = TRUE,
          tags$ul(class = "cd-feature-list",
            tags$li(tags$b("Phospho Signaling:"), " each phospho reagent paired with its total-protein partner, and ratios tested between conditions (Cytoprofiling Analysis)."),
            tags$li(tags$b("Batch Comparisons:"), " every contrast in one batch."),
            tags$li(tags$b("Integrative Analysis:"), " variance shares across assays, morphology against signalling, and composition across conditions."),
            tags$li(tags$b("GO Enrichment, GSEA and Pathway Analysis:"), " enrichment of the markers and contrasts against the measured panel as background, with one Visualization list of every plot style shared by the six SpatioProfiler apps."),
            tags$li(tags$b("Run Log and Bulk Downloads:"), " a live console of every step, and one ZIP with all figures, tables, the run log and session information.")))
    ),

    # ---- quick start, and running it on your own computer ------------------------
    fluidRow(
      box(width = 6, title = "Quick start", status = "primary", solidHeader = TRUE,
          tags$ol(class = "cd-feature-list",
            tags$li("Open ", tags$b(paste(CD_CORE_LABEL, "> Data Upload")), ", choose the built-in example or upload your run, and press ",
                    tags$b("Validate and load"), "."),
            tags$li("Work through Quality Control, Normalization, Clustering and UMAP and, if you want named ",
                    "groups, Cell Annotation; then Markers and DE, Gene Plots and Condition Comparison, each with its ",
                    "page's run button at the top of the settings column. Pages that group cells offer the clusters or ",
                    "the annotated cell states."),
            tags$li("Use Phospho Signaling, ", tags$b(CD_SPATIAL_LABEL), " and ", tags$b(CD_ADVANCED_LABEL),
                    " for the downstream analyses. Every table has ", tags$b("Download as csv"),
                    " and every figure ", tags$b("Download plot"), "."),
            tags$li("Watch progress in ", tags$b("Run Log"), " and download everything at once from ",
                    tags$b("Bulk Downloads"), "."))),
      box(width = 6, title = paste("Run", APP_NAME, "locally"), status = "primary", solidHeader = TRUE,
          p("Install the R packages once, then launch the app from its folder:"),
          tags$pre("Rscript setup/install_R_packages.R   # once\nRscript run_app.R                    # opens in your browser\nRscript run_app.R --standalone       # as a desktop-style window"),
          p("Or from R: ", tags$code("shiny::runApp('/path/to/TetonFlow', launch.browser = TRUE)"),
            ". On Windows, double-click ", tags$code("run.bat"), "; on Linux and macOS, ", tags$code("./run.sh"), "."),
          p(tags$b("GitHub:"), tags$a(href = "https://github.com/GudaLab/TetonFlow", target = "_blank", rel = "noopener noreferrer", "https://github.com/GudaLab/TetonFlow")),
          p("The examples are not part of the code: each is downloaded from ",
            tags$a(href = paste0(APP_LAB_URL, "/TetonFlow/example/"), target = "_blank",
                   "gudalab-rtools.net/TetonFlow/example"),
            " the first time it is chosen. Package and R version details are on the ",
            tags$b("Session Info"), " page."))
    ),

    # ---- developers, citation ------------------------------------------------
    fluidRow(
      box(width = 12, title = "Developers and contact", status = "primary", solidHeader = TRUE,
          p(paste0(APP_NAME, " was developed and is maintained by ", APP_AUTHORS, ", ", APP_AFFILIATION, ". "),
            "We share a passion for developing user-friendly tools for biologists, particularly those who ",
            "do not have access to bioinformaticians or programming expertise. Part of ",
            tags$a(href = APP_LAB_URL, target = "_blank", APP_LAB_NAME), "."))
    )
  )
}

homeServer <- function(id, shared, registry, goto) {
  moduleServer(id, function(input, output, session) {

    # ---- visitors: the counter every session adds one to ---------------
    output$views <- renderValueBox({
      n <- shared$visits
      valueBox(if (is.null(n) || is.na(n)) "-" else cd_n(n),
               if (identical(n, 1L)) "Total views: you are the first one here" else
                 "Total views since this app was installed",
               icon = icon("users"), color = "teal")
    })

    # ---- example dataset card --------------------------------------
    # The default example's card. While its download runs the card
    # re-reads the download's status every second, so the user sees it
    # arrive; otherwise it is drawn once.
    output$example_card <- renderUI({
      shared$example_tick      # Data input started or finished a download
      id <- cd_example_default()
      info <- cd_example_info(id)
      av <- cd_example_available(EXAMPLE_DIR(id), id = id, action = HOME_EXAMPLE_BUTTON)
      s <- av$status
      if (!is.null(s) && identical(s$state, "downloading")) invalidateLater(1000)
      tiles <- if (isTRUE(av$ok)) {
        m <- av$meta
        div(class = "cd-tiles", style = "margin-bottom:6px;",
            div(class = "cd-tile",
                div(class = "cd-tile-n", cd_n(av$cells %|% NA)),
                div(class = "cd-tile-lab", "cells"),
                div(class = "cd-tile-note", info$short %||% "")),
            div(class = "cd-tile",
                div(class = "cd-tile-n", length(m$fields$well %||% m$fields)),
                div(class = "cd-tile-lab", "wells"),
                div(class = "cd-tile-note", "one whole imaging field each")),
            div(class = "cd-tile",
                div(class = "cd-tile-n", HTML("&#10003;")),
                div(class = "cd-tile-lab", "readouts"),
                div(class = "cd-tile-note", info$readouts %||% "")))
      }
      tagList(
        tiles,
        div(class = if (isTRUE(av$ok)) "cd-note cd-good" else "cd-note cd-warn",
            HTML(av$msg), if (!is.null(s)) cd_example_progress_bar(s))
      )
    })

    # The example button: Data input loads the example, or downloads it
    # first (with a progress bar) and loads it when that is done.
    observeEvent(input$load_example, {
      shared$autoload_example <- list(id = cd_example_default(), t = Sys.time())
      goto("data")
    })
    observeEvent(input$go_upload, goto("data"))

    # ---- the banner's buttons ------------------------------------------
    observeEvent(input$hero_start, goto("data"))
    # Data input with the built-in example chosen; Validate and load there
    # loads it (or downloads it first).
    observeEvent(input$hero_example, {
      updateRadioButtons(session$rootScope(), "data-route", selected = "example")
      goto("data")
    })
    # The first advanced page this run supports; they all need a run.
    # The first Spatial Analysis page this run supports (as the Spatial
    # Analysis button of the other SpatioProfiler apps); they all need a run.
    observeEvent(input$hero_spatial, {
      cd <- shared$cd
      sp <- if (is.null(cd)) character(0) else
        Filter(function(t) isTRUE(cd_tab_applies(t, cd = cd)), CD_TAB_SPATIAL)
      if (!length(sp))
        cd_notify("Load a run first (Data Upload): the spatial analyses work on a loaded run.", "warning")
      else goto(sp[1])
    })
    observeEvent(input$hero_runlog, goto("runlog"))

  })
}
