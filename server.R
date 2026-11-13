# =====================================================================
# TetonFlow :: server.R
#
# Wiring only. Each tab's logic lives in its module's *Server() function
# in R/; this file creates the state they share and hands it to them.
#
# The shared state is one reactiveValues:
#
#   shared$cd       the data object (see R/01_object.R) or NULL
#   shared$log      run log lines, newest last
#   shared$visits   this visitor's number
#
# and one export registry (R/download_helpers.R), so every figure and
# table produced anywhere in the app can be downloaded individually or
# collected into a single .zip from the Bulk Downloads tab.
# =====================================================================

function(input, output, session) {
  # memory of a closed browser session is given back (R/davis_common.R)
  if (exists("davis_release_on_session_end", mode = "function")) davis_release_on_session_end(session)

  # ---------------------------------------------------------------
  # The session's log and the Run status machinery (R/00_console.R).
  # Set up first, so even the "session opened" line is recorded: every
  # line the app prints goes to this file and, live, to the Run Log's
  # console; every action-button click is timed from start to finish.
  # ---------------------------------------------------------------
  logfile <- file.path(tempdir(),
                       paste0("tetondavis_", substr(session$token, 1, 8), ".log"))
  session$userData$cd_logfile <- logfile
  cd_track_actions(input, session)
  # Cancel running analysis (Run Log page): the session's cancel URL.
  cd_cancel_init(session)
  # Every page change is a line of its own (Navigation, in the Run Log),
  # as in GeomxFlow.
  observeEvent(input$tabs, {
    lab <- if (input$tabs %in% names(CD_TAB_LABELS)) unname(CD_TAB_LABELS[[input$tabs]]) else input$tabs
    cd_console_emit(sprintf("page: %s", lab), "NAV", session)
  }, ignoreInit = TRUE)

  # ---------------------------------------------------------------
  # Visitor number + idle watchdog registration
  # ---------------------------------------------------------------
  visits <- cd_session_init(input, output, session)
  cd_msg(sprintf("session %s opened (visitor #%s, %d open)",
                 substr(session$token, 1, 8), visits, cd_n_sessions()))

  # ---------------------------------------------------------------
  # Shared state
  # ---------------------------------------------------------------
  shared <- reactiveValues(
    cd     = NULL,
    log    = character(0),
    visits = visits,
    # Every module's runlog_note() appends here, so the Run status tab
    # can show one chronological record of what the app actually did --
    # including the lines a long step emits while it is still running.
    logfile = logfile
  )
  registry <- new_registry()

  # ---------------------------------------------------------------
  # Sidebar menu.
  #
  # Rendered server-side so the analysis tabs are visible-but-inert
  # before data is loaded: a new user can see the whole workflow
  # without being able to click into an empty panel.
  # ---------------------------------------------------------------
  #
  # The menu is rebuilt only when what it shows changes -- whether data
  # is loaded, and which tabs the loaded run supports. It used to read
  # shared$cd directly, so every finished job (each writes to shared$cd)
  # rebuilt it, and a rebuilt shinydashboard menu selects its first item:
  # the user was thrown back to Home after every run. menu_state() is a
  # reactiveVal, which does not invalidate when set to an identical
  # value, so a job that changes neither leaves the menu alone.
  # Step-by-step sidebar (R/davis_common.R): a page unlocks when the step it
  # needs has finished (CD_TAB_NEEDS, R/00_config.R)
  cd_lock_level <- reactive({
    cd <- shared$cd
    if (is.null(cd)) return(character())
    c("loaded", if (!is.null(cd$filters)) "qc", if (!is.null(cd$norm)) "norm",
      if (!is.null(cd$emb) && !is.null(cd$emb$clusters)) "clustered")
  })
  cd_lock_needs <- CD_TAB_NEEDS[names(CD_TAB_NEEDS) %in% names(CD_TAB_LABELS)]
  cd_lock <- davis_lock_server(session,
    ready = lapply(stats::setNames(nm = names(cd_lock_needs)), function(tab) {
      need <- cd_lock_needs[[tab]]
      function() need %in% cd_lock_level()
    }),
    input_id = "tabs", home = "data", labels = CD_TAB_LABELS)
  menu_state <- reactiveVal(NULL)
  observe({
    cd <- shared$cd
    have <- !is.null(cd)
    menu_state(list(
      have = have,
      shown = names(CD_TAB_LABELS)[vapply(names(CD_TAB_LABELS), function(id)
        !have || cd_tab_applies(id, cd), logical(1))]))
  })
  session$userData$menu_renders <- 0L
  output$menu <- renderMenu({
    st <- menu_state(); req(st)
    session$userData$menu_renders <- session$userData$menu_renders + 1L
    # When the menu does have to be rebuilt (data loaded, or a tab that
    # only some runs support appears), the tab the user is on stays
    # selected. If the new run does not support it, the user lands on
    # Data input, where the run was loaded.
    cur <- isolate(input$tabs) %||% "home"
    if (!cur %in% st$shown || (!st$have && cur %in% CD_TABS_NEED_DATA))
      cur <- if (st$have) "data" else "home"
    one <- function(id, sub = FALSE) {
      lab <- unname(CD_TAB_LABELS[[id]])
      ic  <- icon(unname(CD_TAB_ICONS[[id]]), verify_fa = FALSE)
      if (!st$have && id %in% CD_TABS_NEED_DATA) {
        tags$li(class = "cd-needs-data",
                title = "Load data first (Data Upload tab)",
                tags$a(href = "#", onclick = "return false;", ic, span(lab)))
      } else if (!id %in% st$shown) {
        # The loaded panel cannot support this page at all (CD_TAB_APPLIES)
        NULL
      } else if (sub) {
        menuSubItem(lab, tabName = id, icon = ic, selected = identical(id, cur))
      } else {
        menuItem(lab, tabName = id, icon = ic, selected = identical(id, cur))
      }
    }
    # As in the lab's other apps: Home; the core workflow as one group
    # ("Cytoprofiling Analysis"; open unless a page of another group is in
    # view); "Spatial Analysis" (images, spatial statistics, morphology) and
    # "Advanced Analysis" (open when one of their pages is in view); then
    # Run Log, Bulk Downloads, Session Info and About at the top level.
    ids  <- names(CD_TAB_LABELS)
    core <- intersect(ids, CD_TAB_CORE)
    spat <- intersect(ids, CD_TAB_SPATIAL)
    adv  <- intersect(ids, CD_TAB_ADVANCED)
    group <- function(members, label, ic, open) {
      subs <- Filter(Negate(is.null), lapply(members, one, sub = TRUE))
      if (!length(subs)) return(NULL)
      do.call(menuItem, c(list(label, icon = icon(ic, verify_fa = FALSE),
                               startExpanded = open), subs))
    }
    items <- c(list(one("home"),
                    group(core, CD_CORE_LABEL, CD_GROUP_ICONS[["core"]], !cur %in% c(spat, adv)),
                    group(spat, CD_SPATIAL_LABEL, CD_GROUP_ICONS[["spatial"]], cur %in% spat),
                    group(adv, CD_ADVANCED_LABEL, CD_GROUP_ICONS[["advanced"]], cur %in% adv)),
               lapply(setdiff(ids, c("home", core, spat, adv)), one))
    items <- Filter(Negate(is.null), items)
    # pages whose step before has not finished yet stay greyed out with a lock
    davis_lock_menu(do.call(sidebarMenu, c(list(id = "tabs"), items)),
                    names(cd_lock$locked)[cd_lock$locked])
  })


  # ---------------------------------------------------------------
  # Navigation helper. Modules request a jump by returning through
  # this, rather than each one knowing the menu's input id.
  # ---------------------------------------------------------------
  goto_tab <- function(id) updateTabItems(session, "tabs", id)

  # ---------------------------------------------------------------
  # Modules. Every one gets the same three things: the shared state,
  # the export registry, and the navigation helper.
  # ---------------------------------------------------------------
  mods <- list(
    home = homeServer, data = dataServer, qc = qcServer, norm = normServer,
    cluster = clusterServer, annot = annotServer,
    markers = markersServer, views = viewsServer,
    de = deServer, compare = compareServer,
    phospho = phosphoServer, spatial = spatialServer, images = imagesServer,
    morph = morphServer, integrative = integrativeServer, traj = trajServer,
    go   = function(...) enrichServer(..., kind = "go"),
    kegg = function(...) enrichServer(..., kind = "kegg"),
    gsea = function(...) enrichServer(..., kind = "gsea"),
    export = exportServer, runlog = runlogServer, session = sessionServer
  )
  for (id in names(mods)) {
    mods[[id]](id, shared = shared, registry = registry, goto = goto_tab)
  }

  # ---------------------------------------------------------------
  # Session teardown
  # ---------------------------------------------------------------
  session$onSessionEnded(function() {
    cd_msg(sprintf("session %s closed (%d still open)",
                   substr(session$token, 1, 8), max(0L, cd_n_sessions() - 1L)))
  })
}
