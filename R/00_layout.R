# =====================================================================
# TetonFlow :: R/00_layout.R
#
# Page furniture shared by every tab, in the layout of the lab's other
# apps (GeomxFlow helpers_dashboard.R, VisiumFlow ui_restyle.R):
#   cd_page_header()  the icon and name of the page, its sidebar group
#                     in grey beside it
#   cd_tab_item()     a tabItem that opens with that header, its boxes
#                     laid out settings-left (cd_page_layout)
#   cd_page_layout()  GeomxFlow's analysis page: the settings boxes in a
#                     column on the left (3/12), the figure and table boxes
#                     on the right (9/12)
# =====================================================================

cd_page_header <- function(tab) {
  label <- if (tab %in% names(CD_TAB_LABELS)) unname(CD_TAB_LABELS[[tab]]) else tab
  ic    <- if (tab %in% names(CD_TAB_ICONS)) unname(CD_TAB_ICONS[[tab]]) else "file"
  group <- cd_tab_group(tab)
  tags$div(class = "cd-page-header",
           tags$h2(icon(ic, verify_fa = FALSE), label),
           if (nzchar(group)) tags$span(class = "cd-page-group", group))
}

# The tabs laid out settings-left: every analysis page and Data input.
CD_LAYOUT_TABS <- setdiff(names(CD_TAB_LABELS), c("home", "runlog", "export", "manual", "session", "about"))

cd_tab_item <- function(tab, ..., layout = tab %in% CD_LAYOUT_TABS) {
  content <- tagList(...)
  if (isTRUE(layout)) content <- cd_page_layout(content, tab)
  tabItem(tabName = tab, cd_page_header(tab), content)
}

# ---- the settings-left layout ------------------------------------------------
# A page module draws its boxes in rows, as before; this sorts them. Each
# box is one of
#   results   a figure or table box (plotBoxUI / tableBoxUI), a box with a
#             plot, image, widget or text output, or a uiOutput placed in
#             a row (the server draws boxes into it);
#   settings  a box with inputs or buttons and none of those outputs;
#   note      a box with neither (help text).
# A page is cut into sections, each starting at a row with settings: the
# section's settings boxes (and the notes beside them) go in the left
# column, its other boxes in the right column, row by row, widened to
# fill the column when a settings box left their row. cd_place("left" |
# "right", box(...)) overrides the sorting for one box.

.cd_cls <- function(t) {
  if (!inherits(t, "shiny.tag")) return(character(0))
  a <- unlist(t$attribs[names(t$attribs) == "class"])
  if (!length(a)) character(0) else unlist(strsplit(paste(a, collapse = " "), "\\s+"))
}
.cd_flat <- function(x) {
  k <- if (inherits(x, "shiny.tag")) x$children else x
  out <- list()
  for (e in k) {
    if (is.null(e)) next
    if (is.list(e) && !inherits(e, "shiny.tag") && !inherits(e, "html_dependency"))
      out <- c(out, .cd_flat(e))
    else out[[length(out) + 1L]] <- e
  }
  out
}
.cd_some <- function(x, pred) {
  if (inherits(x, "shiny.tag")) { if (isTRUE(pred(x))) return(TRUE); x <- x$children }
  if (is.list(x) && !inherits(x, "html_dependency")) for (e in x) if (.cd_some(e, pred)) return(TRUE)
  FALSE
}
.CD_RESULT_CLS <- c("shiny-plot-output", "shiny-image-output", "html-widget-output", "datatables",
                    "cd-box-figure", "cd-box-table")
.CD_INPUT_CLS  <- c("shiny-input-container", "form-group", "action-button", "shiny-download-link",
                    "btn-file")
.cd_is_result <- function(t) any(.cd_cls(t) %in% .CD_RESULT_CLS)
.cd_is_input  <- function(t) any(.cd_cls(t) %in% .CD_INPUT_CLS) || t$name %in% c("input", "select", "textarea")
.cd_is_output <- function(t) any(.cd_cls(t) %in% c("shiny-html-output", "shiny-text-output"))

#' Place one box on the left or the right, whatever it holds.
cd_place <- function(side = c("left", "right"), tag) {
  side <- match.arg(side)
  tagAppendAttributes(tag, class = paste0("cd-place-", side))
}

.cd_kind <- function(it) {
  cl <- .cd_cls(it)
  if ("cd-place-left" %in% cl) return("settings")
  if ("cd-place-right" %in% cl) return("results")
  if (!inherits(it, "shiny.tag")) return("note")
  if ("shiny-html-output" %in% cl) return("results")          # a uiOutput in the row itself
  if (.cd_some(it, .cd_is_result)) return("results")
  if (.cd_some(it, .cd_is_input)) return("settings")
  if (.cd_some(it, .cd_is_output)) return("results")
  "note"
}
.cd_width <- function(it) {
  m <- regmatches(paste(.cd_cls(it), collapse = " "), regexpr("(?<=col-sm-)[0-9]+", paste(.cd_cls(it), collapse = " "), perl = TRUE))
  if (length(m)) as.integer(m) else NA_integer_
}
.cd_set_width <- function(it, w) {
  if (!inherits(it, "shiny.tag")) return(it)
  i <- which(names(it$attribs) == "class")
  if (length(i) && any(grepl("col-sm-[0-9]+", unlist(it$attribs[i])))) {
    for (j in i) it$attribs[[j]] <- gsub("col-sm-[0-9]+", paste0("col-sm-", w), it$attribs[[j]])
  }
  it
}
.cd_title <- function(it) {
  found <- NULL
  walk <- function(x) {
    if (!is.null(found)) return()
    if (inherits(x, "shiny.tag")) {
      if ("box-title" %in% .cd_cls(x)) {
        txt <- unlist(Filter(is.character, .cd_flat(x)))
        found <<- trimws(paste(txt, collapse = " ")); return()
      }
      x <- x$children
    }
    if (is.list(x) && !inherits(x, "html_dependency")) for (e in x) walk(e)
  }
  walk(it)
  if (is.null(found) || !nzchar(found)) {
    id <- if (inherits(it, "shiny.tag")) it$attribs$id else NULL
    found <- if (!is.null(id)) paste0("(", id, ")") else "(untitled)"
  }
  found
}
# Widen the boxes left in a row so they fill it again (when their widths
# summed to no more than a row).
.cd_refit <- function(items) {
  w <- vapply(items, .cd_width, 0L)
  if (!length(w) || anyNA(w) || sum(w) >= 12L) return(items)
  nw <- pmax(1L, floor(w / sum(w) * 12))
  extra <- 12L - sum(nw)
  if (extra > 0L) { o <- order(-(w / sum(w) * 12 - nw)); nw[o[seq_len(extra)]] <- nw[o[seq_len(extra)]] + 1L }
  Map(.cd_set_width, items, nw)
}
.cd_mark <- function(it, cls) {
  # add `cls` to every box in `it`
  if (inherits(it, "shiny.tag")) {
    if ("box" %in% .cd_cls(it)) it <- tagAppendAttributes(it, class = cls)
    it$children <- lapply(it$children, .cd_mark, cls = cls)
    return(it)
  }
  if (is.list(it) && !inherits(it, "html_dependency")) return(lapply(it, .cd_mark, cls = cls))
  it
}

# Apply f to every tag in x, outermost first.
.cd_map_tags <- function(x, f) {
  if (inherits(x, "shiny.tag")) {
    x <- f(x)
    if (length(x$children)) x$children[] <- lapply(x$children, .cd_map_tags, f = f)
    return(x)
  }
  if (is.list(x) && !inherits(x, "html_dependency") && length(x)) x[] <- lapply(x, .cd_map_tags, f = f)
  x
}
.cd_has_run <- function(x) .cd_some(x, function(z) "cd-run" %in% .cd_cls(z))
# Inside a settings box, now a quarter of the page wide: a row of narrow
# columns, or one holding a run button, is stacked, one control under the
# other (a run button then spans the box). Pairs of half-width inputs stay.
.cd_stack_rows <- function(t) {
  if (!"row" %in% .cd_cls(t)) return(t)
  cols <- .cd_flat(t)
  w <- vapply(cols, function(k) if (inherits(k, "shiny.tag")) .cd_width(k) else NA_integer_, 0L)
  if (!any(vapply(cols, .cd_has_run, TRUE)) && !any(w < 6L, na.rm = TRUE)) return(t)
  t$children <- lapply(cols, function(k) .cd_set_width(k, 12L))
  t
}
# A result box that is not a plotBoxUI / tableBoxUI is coloured by what it
# holds: a figure orange, a table green. One with a run button is a
# settings box (blue, www/tetondavis.js), wherever it sits.
.cd_kind_box <- function(t) {
  cl <- .cd_cls(t)
  if (!"box" %in% cl || any(c("cd-box-figure", "cd-box-table", "cd-box-settings") %in% cl) || .cd_has_run(t))
    return(t)
  if (.cd_some(t, function(z) any(c("shiny-plot-output", "shiny-image-output") %in% .cd_cls(z))))
    return(tagAppendAttributes(t, class = "cd-box-figure"))
  if (.cd_some(t, function(z) any(c("datatables", "html-widget-output") %in% .cd_cls(z))))
    return(tagAppendAttributes(t, class = "cd-box-table"))
  t
}

#' Lay a page out settings-left. Returns the page; with `report = TRUE`,
#' a data.frame of where each box went.
cd_page_layout <- function(ui, tab = "", report = FALSE) {
  items <- .cd_flat(ui)
  secs <- list(); cur <- list(left = list(), right = list())
  rep_rows <- list()
  note <- function(side, kind, it, w0, w1)
    rep_rows[[length(rep_rows) + 1L]] <<- data.frame(tab = tab, section = length(secs) + 1L,
      side = side, kind = kind, title = .cd_title(it), width = w0, new_width = w1,
      stringsAsFactors = FALSE)
  for (it in items) {
    is_row <- "row" %in% .cd_cls(it)
    cols <- if (is_row) .cd_flat(it) else list(it)
    kinds <- vapply(cols, .cd_kind, "")
    has_set <- any(kinds == "settings")
    to_left <- kinds == "settings" | (kinds == "note" & has_set)
    if (has_set && length(cur$right)) { secs[[length(secs) + 1L]] <- cur; cur <- list(left = list(), right = list()) }
    for (k in which(to_left)) {
      note("left", kinds[k], cols[[k]], .cd_width(cols[[k]]), 12L)
      it2 <- .cd_map_tags(.cd_set_width(cols[[k]], 12L), .cd_stack_rows)
      cur$left[[length(cur$left) + 1L]] <- if (kinds[k] == "settings") .cd_mark(it2, "cd-box-settings") else it2
    }
    rest <- lapply(cols[!to_left], .cd_map_tags, f = .cd_kind_box)
    if (length(rest)) {
      fitted <- if (any(to_left)) .cd_refit(rest) else rest
      for (k in seq_along(rest)) note("right", kinds[!to_left][k], rest[[k]], .cd_width(rest[[k]]), .cd_width(fitted[[k]]))
      cur$right[[length(cur$right) + 1L]] <- if (is_row || length(fitted) > 1L || !is.na(.cd_width(fitted[[1]])))
        do.call(fluidRow, fitted) else fitted[[1]]
    }
  }
  secs[[length(secs) + 1L]] <- cur
  out <- lapply(secs, function(sc) {
    if (!length(sc$left)) return(tagList(sc$right))
    fluidRow(class = "cd-section",
             column(3, class = "cd-settings-col", do.call(fluidRow, sc$left)),
             column(9, class = "cd-results-col", tagList(sc$right)))
  })
  if (isTRUE(report)) return(do.call(rbind, rep_rows))
  tagList(out)
}

# The bottom-right progress message of a run, "<Page> - <Action>", as in the
# other SpatioProfiler apps (XeniumFlow): the page named as in the sidebar menu.
cd_progress_msg <- function(tab, action) {
  page <- if (tab %in% names(CD_TAB_LABELS)) unname(CD_TAB_LABELS[[tab]]) else tab
  if (identical(tolower(page), tolower(action))) page else paste(page, "-", action)
}
