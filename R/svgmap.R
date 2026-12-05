# SPDX-License-Identifier: GPL-3.0-or-later
#
# Draw a map specification as one self-contained HTML file.
#
# lfspec() describes a map as data: a centre, a zoom and the points in degrees,
# and says plainly that nothing is drawn or fetched. This draws it, in the core
# (src/svgmap.cpp) so that the command line and the other bindings reach the
# same document.
#
# Tiles are deliberately absent. A slippy map that fetched them would fail in
# exactly the setting where this is useful, and would tell the tile server which
# places the analyst is looking at.

#' A map as one self-contained HTML file
#'
#' Renders the specification from [lfspec()] as inline SVG with inline script.
#' The file opens offline, fits the points to the window, pans by dragging,
#' zooms on the wheel or with the buttons, and shows each point's coordinates
#' on hover.
#'
#' @param spec A specification from [lfspec()].
#' @param file Where to write. `NULL` returns the HTML as a character string
#'   instead, which is what the example uses.
#' @param title The page title.
#' @param radius Radius of each point in pixels.
#' @return The path written, invisibly, or the HTML when `file` is `NULL`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' s <- lfspec(spobj(data.frame(lon = c(-0.13, -0.12),
#'   lat = c(51.50, 51.51))))
#' substr(svgmap(s), 1, 15)
#' @export
svgmap <- function(spec, file = NULL, title = "Crime points",
                   radius = 4) {
  if (!is.list(spec) || is.null(spec$points)) {
    stop("`spec` must come from lfspec()", call. = FALSE)
  }
  pts <- spec$points
  if (!is.matrix(pts) || ncol(pts) != 2L) {
    stop("`spec$points` must be a two-column matrix of lon and lat",
         call. = FALSE)
  }
  if (is.null(spec$center) || is.null(spec$zoom)) {
    stop("`spec` needs a centre and a zoom", call. = FALSE)
  }
  html <- .Call(C_clab_r_svgmap, as.double(pts[, 1L]), as.double(pts[, 2L]),
                title, radius)
  if (is.null(file)) {
    return(html)
  }
  writeLines(html, file, useBytes = TRUE)
  invisible(file)
}
