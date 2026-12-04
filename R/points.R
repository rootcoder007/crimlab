# SPDX-License-Identifier: AGPL-3.0-or-later
#
# Point geometry from coordinates.
#
# The open-data clients and data.crimlab.dev hand back tables with longitude
# and latitude columns, and so does crimedata. Those two numbers are all that
# stands between a table and geometry: this turns them into WKT, which is what
# cl_geojson_write() and a spatial analysis both take, and which sf reads with
# st_as_sf(wkt = "geometry").
#
# Nothing here imports, suggests or names a spatial package.

#' Points from longitude and latitude
#'
#' Turns coordinate columns into WKT point geometry. Vectorised, so it goes
#' straight into a data frame:
#'
#'     d$geometry <- cl_points(d$longitude, d$latitude)
#'
#' A row with a missing coordinate gives `NA` rather than a point at an origin
#' that does not exist. The numbers are written without scientific notation and
#' without trailing zeros, which is what WKT readers expect.
#'
#' @param lon Longitude, numeric.
#' @param lat Latitude, numeric, the same length as `lon`.
#' @param crs Optional EPSG code recorded as an attribute on the result.
#' @return A character vector of WKT `POINT` strings, `NA` where a coordinate
#'   is missing.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' cl_points(c(1, 2), c(3, 4))
#' cl_points(c(1, NA), c(3, 4))
#' @export
cl_points <- function(lon, lat, crs = NULL) {
  if (!is.numeric(lon) || !is.numeric(lat)) {
    stop("`lon` and `lat` must be numeric", call. = FALSE)
  }
  if (length(lon) != length(lat)) {
    stop("`lon` and `lat` differ in length: ", length(lon), " and ",
         length(lat), call. = FALSE)
  }
  if (!length(lon)) {
    out <- character(0)
  } else {
    out <- paste0("POINT (", cl_num(lon), " ", cl_num(lat), ")")
    out[is.na(lon) | is.na(lat)] <- NA_character_
  }
  if (!is.null(crs)) attr(out, "crs") <- crs
  out
}

#' @noRd
cl_num <- function(x) {
  # element by element: format() pads a vector to a common number of
  # decimals, which would give a latitude of 40.8 as "40.80" and a trailing
  # zero that the page promises is not there
  unname(vapply(as.numeric(x), format, character(1), scientific = FALSE,
                trim = TRUE, digits = 15))
}
