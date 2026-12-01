# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Traffic exposure, design volumes and collision rates of road sections
#'
#' From the annual volumes of road sections (the Ontario Ministry of
#' Transportation's provincial volumes, read by [mtord()], or any agency's
#' counts): vehicle-kilometres travelled, the design-hour and directional
#' design-hour volumes, truck volumes, seasonal ratios and, with collision
#' counts, collision rates per million vehicle-kilometres; for
#' intersections, million entering vehicles and the rate per million
#' entering vehicles.
#'
#' @section Definitions:
#' For section \eqn{i} with average annual daily traffic \eqn{A_i}
#' (two-way, 1 January to 31 December), length \eqn{L_i} km and \eqn{D_i}
#' days in the year (366 in a leap year when `year` is given, else
#' `days`):
#' \deqn{\mathrm{VKT}_i = A_i L_i D_i, \qquad \mathrm{MVKM}_i =
#'   \mathrm{VKT}_i / 10^6,}{VKT = A L D, MVKM = VKT / 1e6,}
#' as the MTO metadata defines the exposure of its collision rate
#' (collisions per MVKM). The design hour volume is \eqn{\mathrm{DHV} = K
#' A}{DHV = K A} with \eqn{K} the DHV percentage over 100 (the 30th highest
#' hourly
#' volume of the year as a share of AADT), the directional design hour
#' volume \eqn{\mathrm{DDHV} = K D A}{DDHV = K D A} with \eqn{D} the
#' design-hour directional split over 100 (the peak direction's share of
#' the design hour; MTO: "must not be applied to AADT"), the truck volume
#' \eqn{\mathrm{AADTT} = A\,T/100}{AADTT = A T / 100} with \eqn{T} the
#' truck percentage, and the seasonal ratios SADT/AADT, SAWDT/AADT and
#' WADT/AADT. With \eqn{n_i} collisions over \eqn{y} years (`yrs`), the
#' rate is \eqn{n_i / (y\,\mathrm{MVKM}_i)}{n / (y MVKM)}. For an
#' intersection with total entering vehicles per day \eqn{\mathrm{TEV}_i}{TEV_i}
#' (`tev`, in place of `aadt` and `len`), \eqn{\mathrm{MEV}_i =
#' \mathrm{TEV}_i\, y\, 365 / 10^6}{MEV = TEV y 365 / 1e6} and the rate
#' is \eqn{n_i / \mathrm{MEV}_i}{n_i / MEV_i} (Highway Safety Manual, chapter 4,
#' equations 4-2 and 4-3, where the 365 days are fixed).
#'
#' @section Assumptions:
#' AADT is an estimate: MTO counts about a third of its sections each
#' year and trends the others (`count` of [mtord()]), so exposures of
#' trended years carry that error, which no interval here includes. The
#' rate assumes collisions proportional to exposure; they are not (rates
#' fall with volume on many roads), so compare rates of sections of
#' similar volume and type, or use [ebsafe()] with a safety performance
#' function. Intervals for rates come from [grprr()] with `n` the
#' collisions and the exposure `mvkm` (times `yrs`).
#'
#' Errors: an argument not numeric or below 0 (missing values are allowed
#' and propagate, as `N/A` in the MTO file does); neither `aadt` with `len`
#' nor `tev`, or both; lengths that differ; `days` not in \[1, 366\]; `yrs`
#' not positive; `year` not whole numbers.
#'
#' @param aadt Average annual daily traffic: numbers from 0 (or `NA`).
#'   Default `NULL`: needed with `len` unless `tev` is given.
#' @param len Section length in km: numbers from 0 (default `NULL`, as
#'   `aadt`).
#' @param year `NULL` (default; `days` days in every year), or the year of
#'   each row (leap years have 366 days).
#' @param days The days of a year without `year`: one number (default 365).
#' @param dhv,dsplit,trk `NULL` (default; their columns are left out), or
#'   the DHV percentage, the design-hour
#'   directional split percentage and the truck percentage of each row.
#' @param sadt,sawdt,wadt `NULL` (default; their ratios are left out), or
#'   the seasonal volumes of each row.
#' @param n `NULL` (default; no rate), or the collisions of each row over `yrs`
#'   years.
#' @param yrs The years the collisions cover: one positive number (default 1).
#' @param tev `NULL` (default; road sections), or the total entering vehicles
#'   per day of each intersection (in place of `aadt` and `len`).
#' @return A data frame with a row per section: for sections `vkt`,
#'   `mvkm`, and with the optional inputs `dhvv`, `ddhv`, `aadtt`,
#'   `rsadt`, `rsawdt`, `rwadt`, `rate`; for intersections `mev` and
#'   `rate`.
#' @references
#'   Ontario Ministry of Transportation (2022). *Average Annual Daily
#'   Traffic (AADT): Metadata for the Provincial Volumes Report*, version 2.0.
#'
#'   American Association of State Highway and Transportation Officials
#'   (2010). *Highway Safety Manual*, 1st edition, chapter 4 (network
#'   screening). AASHTO, Washington, DC. Equations 4-2 and 4-3 (and
#'   4-8, 4-9).
#' @seealso [mtord()] to read the MTO file, [crtrt()] for critical rates,
#'   [ebsafe()], [trfgr()], [grprr()] for intervals.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' trfx(aadt = c(19800, 5200), len = c(0.23, 4.1), year = c(1988, 2024),
#'      dhv = c(10, 12), dsplit = c(70, 55), trk = c(21.8, 8), n = c(3, 4))
#' trfx(tev = 22000, n = 34, yrs = 3)
#' @export
trfx <- function(aadt = NULL, len = NULL, year = NULL, days = 365,
                 dhv = NULL, dsplit = NULL, trk = NULL, sadt = NULL,
                 sawdt = NULL, wadt = NULL, n = NULL, yrs = 1, tev = NULL) {
  fn <- "trfx"
  yrs <- .cknum(yrs, "yrs", fn, positive = TRUE)
  if (!is.null(tev)) {
    if (!is.null(aadt) || !is.null(len)) {
      .ckstop(fn, "give `tev` (intersections) or `aadt` and `len`, not both")
    }
    return(.trfint(tev, n, yrs, fn))
  }
  if (is.null(aadt) || is.null(len)) {
    .ckstop(fn, "give `aadt` and `len` (sections) or `tev` (intersections)")
  }
  aadt <- .trfnum(aadt, "aadt", fn)
  d <- data.frame(aadt = aadt)
  len <- .trflen(.trfnum(len, "len", fn), d, fn)
  days <- .cknum(days, "days", fn, min = 1, max = 366)
  dd <- if (is.null(year)) {
    rep(days, nrow(d))
  } else {
    y <- .trflen(.cknum(year, "year", fn, scalar = FALSE, whole = TRUE), d,
                 fn)
    ifelse((y %% 4 == 0 & y %% 100 != 0) | y %% 400 == 0, 366, 365)
  }
  d$len <- len
  d$days <- dd
  d$vkt <- aadt * len * dd
  d$mvkm <- d$vkt / 1e6
  .trfopt(d, list(dhv = dhv, dsplit = dsplit, trk = trk, sadt = sadt,
                  sawdt = sawdt, wadt = wadt, n = n), yrs, fn)
}

#' Intersections: million entering vehicles and the rate.
#' @noRd
.trfint <- function(tev, n, yrs, fn) {
  tev <- .trfnum(tev, "tev", fn)
  mev <- tev * yrs * 365 / 1e6
  d <- data.frame(tev = tev, mev = mev)
  if (!is.null(n)) d$rate <- .trflen(.trfnum(n, "n", fn), d, fn) / mev
  d
}

#' The columns of the optional inputs op.
#' @noRd
.trfopt <- function(d, op, yrs, fn) {
  for (k in names(op)) {
    if (!is.null(op[[k]])) op[[k]] <- .trflen(.trfnum(op[[k]], k, fn), d, fn)
  }
  if (!is.null(op$dhv)) d$dhvv <- op$dhv / 100 * d$aadt
  if (!is.null(op$dhv) && !is.null(op$dsplit)) {
    d$ddhv <- op$dhv / 100 * op$dsplit / 100 * d$aadt
  }
  if (!is.null(op$trk)) d$aadtt <- d$aadt * op$trk / 100
  if (!is.null(op$sadt)) d$rsadt <- op$sadt / d$aadt
  if (!is.null(op$sawdt)) d$rsawdt <- op$sawdt / d$aadt
  if (!is.null(op$wadt)) d$rwadt <- op$wadt / d$aadt
  if (!is.null(op$n)) d$rate <- op$n / (yrs * d$mvkm)
  d
}

#' Numbers from 0 or NA.
#' @noRd
.trfnum <- function(x, what, fn) {
  if (!(is.numeric(x) || (is.logical(x) && all(is.na(x)))) || is.factor(x) ||
        !length(x)) {
    .ckstop(fn, "`%s` must be numbers", what)
  }
  x <- as.numeric(x)
  if (any(is.infinite(x)) || any(x < 0, na.rm = TRUE)) {
    .ckstop(fn, "`%s` must be finite numbers from 0", what)
  }
  x
}

#' x of the length of the rows of d.
#' @noRd
.trflen <- function(x, d, fn) {
  if (length(x) != nrow(d)) {
    .ckstop(fn, "every argument must have one value per row, %d", nrow(d))
  }
  as.vector(x)
}
