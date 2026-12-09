# SPDX-License-Identifier: GPL-3.0-or-later
#
# The one place the eleven columns of an incident table are named.
#
# An open incident table arrives with eleven columns and nothing else: an
# identifier, three counts of the calendar, one date, four descriptors of the
# offence and the two coordinates. Every model in the package wants the same
# eleven in one fixed order and one fixed type, so this is the single door
# they come in by, and ptwkt() turns the coordinates into geometry on the
# way.
#
# The schema, the coercion and the date arithmetic are in the core
# (src/crimesch.cpp) because every binding has to read the same eleven
# columns and reach the same data frame, and clab_jrun() cannot call R. This
# file checks what only R knows - that the argument is a data frame and that
# date_single holds dates - and gives the date to the core as the day number
# R's Date holds.
#
# The coupling is to the schema, not to the code that produces it: no
# package is imported or suggested, and only the eleven names are shared.

#' Put an incident table into crimlab's internal form
#'
#' Takes a table of recorded offences carrying the eleven columns that open
#' crime data tables use and returns it in the form every model in the
#' package reads: one row per offence, the date a `Date`, the three count
#' columns integers, the four descriptors text, the coordinates numbers, and
#' a WKT `POINT` from [ptwkt()].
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
#'   * `geometry`, character: WKT `POINT` from [ptwkt()], `NA` where a
#'     coordinate is missing.
#'
#'   The columns of `d` not named above follow these, unchanged.
#' @seealso [ptwkt()], which the geometry column comes from.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- data.frame(
#'   uid = "a1", year = 2020L, month = 1L, day = 5L,
#'   date_single = as.Date("2020-01-05"),
#'   offence_against = "person", offence_group = "violent",
#'   offence_code = "11", location_type = "street",
#'   longitude = -73.95, latitude = 40.8
#' )
#' crimesch(d)
#' @export
crimesch <- function(d) {
  if (!is.data.frame(d)) {
    .ckstop("crimesch", "`d` must be a data frame, not %s", class(d)[1L])
  }
  if ("date_single" %in% names(d)) {
    ds <- d$date_single
    if (is.factor(ds)) ds <- as.character(ds)
    if (!inherits(ds, "Date") && !is.character(ds)) {
      stop("column `date_single` does not hold dates", call. = FALSE)
    }
    # the core counts days from 1970-01-01, which is what a Date holds:
    # as.Date() reads the text here, so that a character date keeps R's own
    # rules and R's own message
    d$date_single <- as.numeric(if (inherits(ds, "Date")) ds else as.Date(ds))
  }
  out <- .clas("crimesch", .Call(C_clab_r_crimesch, d),
               also = c("crf", "crimlab"))
  out$date <- structure(out$date, class = "Date")
  out
}
