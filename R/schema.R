# SPDX-License-Identifier: AGPL-3.0-or-later
#
# The one place the eleven columns of an incident table are named.
#
# An open incident table arrives with eleven columns and nothing else: an
# identifier, three counts of the calendar, one date, four descriptors of the
# offence and the two coordinates. Every model in the package wants the same
# eleven in one fixed order and one fixed type, so this is the single door
# they come in by, and cl_points() turns the coordinates into geometry on the
# way.
#
# The coupling is to the schema, not to the code that produces it: no
# package is imported or suggested, and only the eleven names are shared.

#' Put an incident table into crimlab's internal form
#'
#' Takes a table of recorded offences carrying the eleven columns that open
#' crime data tables use and returns it in the form every model in the
#' package reads: one row per offence, the date a `Date`, the three count
#' columns integers, the four descriptors text, the coordinates numbers, and
#' a WKT `POINT` from [cl_points()].
#'
#' The eleven columns are `uid`, `year`, `month`, `day`, `date_single`,
#' `offence_against`, `offence_group`, `offence_code`, `location_type`,
#' `longitude` and `latitude`, in that order. They are Matt Ashby's, from
#' the `crimedata` package (MIT licensed); crimlab takes the names and gives
#' him the credit, and nothing else: it neither imports nor suggests that
#' package, and no code here calls it.
#'
#' A column of the eleven that is absent is an error naming it, and every
#' absent column is named at once, before anything is converted: a table of
#' eight, or of eleven other columns under familiar names, is refused rather
#' than filled in with a guess. So is a column that does not hold what its
#' name says, such as a longitude of `"north"`.
#'
#' The date is `date_single` wherever that column gives one, and otherwise
#' the date the `year`, `month` and `day` columns name together; a row with
#' neither gives `NA`, not a guess at the year's first of January. Both
#' forms are in the source because a table merged from several publishers
#' has both: one agency records a single date, another only the three parts.
#'
#' @param d A data frame with the eleven columns above. Further columns are
#'   allowed and are carried through unchanged.
#' @return A data frame with one row per offence and these columns, in this
#'   order:
#'   * `uid`, character: the source's identifier of the offence.
#'   * `date`, `Date`: `date_single`, or the date `year`, `month` and `day`
#'     name, or `NA`.
#'   * `year`, `month`, `day`, integer.
#'   * `offence_against`, `offence_group`, `offence_code`, `location_type`,
#'     character.
#'   * `longitude`, `latitude`, numeric, `NA` where the source has none.
#'   * `geometry`, character: WKT `POINT` from [cl_points()], `NA` where a
#'     coordinate is missing.
#'
#'   The columns of `d` not named above follow these, unchanged.
#' @seealso [cl_points()], which the geometry column comes from.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- data.frame(
#'   uid = "a1", year = 2020L, month = 1L, day = 5L,
#'   date_single = as.Date("2020-01-05"),
#'   offence_against = "person", offence_group = "violent",
#'   offence_code = "11", location_type = "street",
#'   longitude = -73.95, latitude = 40.8
#' )
#' cl_code_schema(d)
#' @export
cl_code_schema <- function(d) {
  if (!is.data.frame(d)) {
    stop("`d` must be a data frame, not ", class(d)[1L], call. = FALSE)
  }
  need <- c("uid", "year", "month", "day", "date_single", "offence_against",
            "offence_group", "offence_code", "location_type", "longitude",
            "latitude")
  miss <- need[!need %in% names(d)]
  if (length(miss)) {
    stop("`d` is missing ", length(miss), " of the eleven columns of an ",
         "incident table: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  ds <- d$date_single
  if (is.factor(ds)) ds <- as.character(ds)
  if (!inherits(ds, "Date") && !is.character(ds)) {
    stop("column `date_single` does not hold dates", call. = FALSE)
  }
  date <- if (inherits(ds, "Date")) ds else as.Date(ds)
  year <- cl_whole(d$year, "year")
  month <- cl_whole(d$month, "month")
  day <- cl_whole(d$day, "day")
  ok <- is.na(date) & !is.na(year) & !is.na(month) & !is.na(day)
  if (any(ok)) {
    date[ok] <- as.Date(sprintf("%04d-%02d-%02d", year[ok], month[ok],
                                day[ok]))
  }
  out <- data.frame(
    uid = as.character(d$uid),
    date = date,
    year = year,
    month = month,
    day = day,
    offence_against = as.character(d$offence_against),
    offence_group = as.character(d$offence_group),
    offence_code = as.character(d$offence_code),
    location_type = as.character(d$location_type),
    longitude = cl_nums(d$longitude, "longitude"),
    latitude = cl_nums(d$latitude, "latitude"),
    stringsAsFactors = FALSE
  )
  out$geometry <- cl_points(out$longitude, out$latitude)
  extra <- setdiff(names(d), need)
  if (length(extra)) out[extra] <- d[extra]
  out
}

# A count of the calendar, or NA. A value that is not a whole number in
# range is an error naming its column rather than a silent NA.
#' @noRd
cl_whole <- function(x, what) {
  if (is.factor(x)) x <- as.character(x)
  num <- suppressWarnings(as.numeric(x))
  out <- suppressWarnings(as.integer(num))
  bad <- (!is.na(x) & is.na(num)) | (!is.na(num) & (num != trunc(num) |
                                                   is.na(out)))
  if (any(bad)) {
    stop("column `", what, "` does not hold whole numbers", call. = FALSE)
  }
  out
}

# A coordinate, or NA.
#' @noRd
cl_nums <- function(x, what) {
  if (is.factor(x)) x <- as.character(x)
  out <- suppressWarnings(as.numeric(x))
  bad <- !is.na(x) & is.na(out)
  if (any(bad)) {
    stop("column `", what, "` does not hold numbers", call. = FALSE)
  }
  out
}
