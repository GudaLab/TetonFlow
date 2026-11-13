# =====================================================================
# TetonFlow :: R/zz_stubs.R
#
# Loaded last. For every tab in CD_TAB_LABELS that has no module yet,
# this defines a *UI()/*Server() pair that renders an honest "not in
# this build" panel.
#
# The point is that the app boots and navigates correctly at every stage
# of development, and that a tab which is genuinely absent says so
# rather than throwing "object 'qcUI' not found" at startup. Once a real
# module file defines the function, the exists() check below skips it --
# so deleting stubs is never necessary.
# =====================================================================

local({
  mk_ui <- function(tab_id) function(id) {
    ns <- NS(id)
    lab <- unname(CD_TAB_LABELS[[tab_id]]) %||% tab_id
    box(width = 12, status = "warning", solidHeader = TRUE,
        title = lab,
        div(class = "cd-note cd-warn",
            HTML(paste0("<strong>", htmltools::htmlEscape(lab),
                        " is not included in this build.</strong> The tab is ",
                        "listed so the workflow is visible, but the module ",
                        "file <code>R/mod_", tab_id, ".R</code> has not been ",
                        "written yet."))))
  }
  mk_server <- function(tab_id) function(id, shared, registry, goto) {
    moduleServer(id, function(input, output, session) invisible(NULL))
  }

  # Tabs drawn by a module shared with other tabs (ui.R / server.R call
  # enrichUI(id, kind) and enrichServer(..., kind) for GO, GSEA and Pathway
  # Analysis): no stub, and no "no module yet" line at start-up.
  shared_module <- c(go = "enrich", kegg = "enrich", gsea = "enrich")
  missing <- character(0)
  for (tab in names(CD_TAB_LABELS)) {
    if (tab %in% names(shared_module) &&
        exists(paste0(shared_module[[tab]], "UI"), mode = "function", inherits = TRUE)) next
    uif <- paste0(tab, "UI"); svf <- paste0(tab, "Server")
    if (!exists(uif, mode = "function", inherits = TRUE)) {
      assign(uif, mk_ui(tab), envir = globalenv()); missing <- c(missing, tab)
    }
    if (!exists(svf, mode = "function", inherits = TRUE))
      assign(svf, mk_server(tab), envir = globalenv())
  }
  if (length(missing))
    cd_msg("stub tabs (no module yet): ", paste(missing, collapse = ", "))
})
