# =====================================================================
# TetonFlow :: R/mod_about.R
#
# The About page, as in the lab's other apps: what the app is, its
# workflow, what it writes, and who made it. Static: no server part.
# =====================================================================

aboutUI <- function(id) {
  fluidRow(
    box(width = 12, title = paste("About", APP_NAME), status = "primary", solidHeader = TRUE,
        tags$p(tags$b(APP_NAME), paste0(" is an R Shiny application for ",
               "spatial single-cell cytoprofiling runs: Cells2Stats output with RNA, protein, ",
               "phospho-protein, Cell Painting and morphology measured in the same cells, ",
               "with their images. It runs in a browser or standalone.")),
        tags$p(tags$b("Workflow:"), paste(
          " load a run (a Cells2Stats folder as a .zip, its files, or a built-in example),",
          "Quality Control, per-assay normalization, embedding and clustering, cell-state",
          "annotation (the clusters or the annotated cell states then group cells on every",
          "page after it), markers and module scores, feature views, differential analysis",
          "with the well as the unit, phospho/total ratios, cell images and morphology; then",
          "batch comparisons, spatial analysis, integrative analysis, and GO, KEGG and GSEA",
          "enrichment.")),
        tags$p(tags$b("Outputs:"), paste0(
          " every figure can be downloaded as ", paste(names(IMG_FORMATS), collapse = ", "),
          " and every table as CSV, one at a time or together in the Bulk Downloads ZIP, ",
          "which also holds the run log, the session information and RUN_REPORT.txt (the settings each step ran with).")),
        tags$p(tags$b("Data and method provenance:")),
        tags$ul(
          tags$li(tags$a(href = "https://doi.org/10.1101/2025.05.03.651997", target = "_blank", rel = "noopener noreferrer", "HeLa, untreated vs lambda phosphatase (Element public run ACE-3376): preprint")),
          tags$li(tags$a(href = "https://www.elementbiosciences.com/resources/dataset-direct-in-sample-sequencing-optical-pooled-screening", target = "_blank", rel = "noopener noreferrer", "A549 IL-1β time course and CRISPR screen (Element public run WHTF-1078): dataset")),
          tags$li(tags$a(href = "https://doi.org/10.1101/2025.10.11.681797", target = "_blank", rel = "noopener noreferrer", "Preprint accompanying run WHTF-1078"))),
        tags$p(tags$b("Session policy:"), paste0(" a session closes after ", cd_idle_phrase(), " without activity. The visitor counter increments once for every new Shiny session (not unique people) and persists across app restarts; no third-party analytics are used.")),
        tags$p(tags$b("Developers:"), paste0(" ", APP_AUTHORS, ", ", APP_AFFILIATION, ". Part of "),
               tags$a(href = APP_LAB_URL, target = "_blank", rel = "noopener", APP_LAB_NAME, .noWS = "after"), "."))
  )
}
