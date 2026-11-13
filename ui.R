# =====================================================================
# TetonFlow :: ui.R
#
# Shell only, in the dashboard layout of the lab's other apps (VisiumFlow,
# GeomxFlow): a black-skin header with the lab link, a 290 px sidebar
# menu, and one page per tab. Every tab's interface comes from its
# module's *UI() function in R/, and each page but Home opens with the
# page header (cd_tab_item, R/00_layout.R).
#
# The sidebar menu is rendered server-side (sidebarMenuOutput) so tabs
# that need loaded data can be greyed out until there is data, rather
# than letting a user click into an empty analysis and wonder why.
# =====================================================================

dashboardPage(
  skin = "black",
  title = APP_NAME,

  # ---------------------------------------------------------------
  # Header
  # ---------------------------------------------------------------
  dashboardHeader(
    title = APP_NAME,
    titleWidth = 290,
    # What the app is doing, for screen readers: updated by
    # www/tetondavis.js from the server's start/finish messages. Sighted
    # users see the same state as the Run Log badge in the sidebar, the
    # progress notification and the Run Log page's progress bar.
    tags$li(class = "dropdown cd-run-status-li",
            tags$span(id = "cd-run-indicator", class = "cd-run-indicator cd-idle sr-only",
                      role = "status", `aria-live` = "polite", "Idle")),
    tags$li(class = "dropdown",
            tags$a(href = APP_LAB_URL, target = "_blank", rel = "noopener",
                   icon("globe", verify_fa = FALSE), paste0(" ", APP_LAB_NAME)))
  ),

  # ---------------------------------------------------------------
  # Sidebar
  # ---------------------------------------------------------------
  dashboardSidebar(
    width = 290,
    sidebarMenuOutput("menu")
  ),

  # ---------------------------------------------------------------
  # Body
  # ---------------------------------------------------------------
  dashboardBody(
    useShinyjs(),
    davis_lock_ui(),
    tags$head(
      tags$link(rel = "stylesheet", type = "text/css", href = "tetondavis.css"),
      tags$script(src = "tetondavis.js"),
      tags$meta(name = "viewport", content = "width=device-width, initial-scale=1")
    ),

    tabItems(
      tabItem("home", homeUI("home")),
      cd_tab_item("data",    dataUI("data")),
      cd_tab_item("qc",      qcUI("qc")),
      cd_tab_item("norm",    normUI("norm")),
      cd_tab_item("cluster", clusterUI("cluster")),
      cd_tab_item("annot",   annotUI("annot")),
      cd_tab_item("markers", markersUI("markers")),
      cd_tab_item("views",   viewsUI("views")),
      cd_tab_item("de",      deUI("de")),
      cd_tab_item("phospho", phosphoUI("phospho")),
      cd_tab_item("images",  imagesUI("images")),
      cd_tab_item("morph",   morphUI("morph")),
      cd_tab_item("compare", compareUI("compare")),
      cd_tab_item("spatial", spatialUI("spatial")),
      cd_tab_item("integrative", integrativeUI("integrative")),
      cd_tab_item("traj",    trajUI("traj")),
      cd_tab_item("go",      enrichUI("go", "go")),
      cd_tab_item("kegg",    enrichUI("kegg", "kegg")),
      cd_tab_item("gsea",    enrichUI("gsea", "gsea")),
      cd_tab_item("runlog",  runlogUI("runlog")),
      cd_tab_item("export",  exportUI("export")),
      # page by page guide with the reference run (R/tc_manual.R)
      cd_tab_item("manual",  tc_manual_ui()),
      cd_tab_item("session", sessionUI("session")),
      cd_tab_item("about",   aboutUI("about"))
    )
  )
)
