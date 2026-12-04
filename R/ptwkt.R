# SPDX-License-Identifier: GPL-3.0-or-later
#
# Point geometry from coordinates.
#
# The data clients and data.crimlab.dev return tables with longitude and
# latitude columns, and so does crimedata. Those two numbers are all that stands
# between a table and geometry: this turns them into WKT, which is what svgmap()
# draws and what sf reads with st_as_sf(wkt = "geometry"), so no spatial package
# is imported, suggested or named.
#
# The formatting is in the core (src/ptwkt.cpp) because every binding needs the
# same string for the same coordinate: a Go user and an R user comparing a point
# should not be comparing two spellings of it. This file checks the arguments
# and records the crs.

#' Points from longitude and latitude
#'
#' Turns coordinate columns into WKT point geometry. Vectorised, so it goes
#' straight into a data frame:
#'
#'     d$geometry <- ptwkt(d$longitude, d$latitude)
#'
#' A row with a missing coordinate gives `NA` rather than a point at an origin
#' that does not exist. The numbers are written in plain decimal, never in
#' exponent form, at the shortest precision that reads back as the same number,
#' and each coordinate is written on its own, so a latitude of 40.8 stays 40.8
#' beside a 40.81 rather than being padded to a common width.
#'
#' @param lon Longitude, numeric.
#' @param lat Latitude, numeric, the same length as `lon`.
#' @param crs Optional EPSG code recorded as an attribute on the result.
#' @return A character vector of WKT `POINT` strings, `NA` where a coordinate
#'   is missing.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' ptwkt(c(1, 2), c(3, 4))
#' ptwkt(c(1, NA), c(3, 4))
#' @export
ptwkt <- function(lon, lat, crs = NULL) {
  if (!is.numeric(lon) || !is.numeric(lat)) {
    stop("`lon` and `lat` must be numeric", call. = FALSE)
  }
  if (length(lon) != length(lat)) {
    stop("`lon` and `lat` differ in length: ", length(lon), " and ",
         length(lat), call. = FALSE)
  }
  out <- .Call(C_clab_r_ptwkt, as.double(lon), as.double(lat))
  if (!is.null(crs)) attr(out, "crs") <- crs
  out
}
