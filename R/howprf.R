# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Demand by hour of the week
#'
#' The mean number of calls (incidents, arrests, stops) in each of the 168
#' hours of the week, Monday 00:00 first, with an exact Poisson interval,
#' each hour's share of the week and its ratio to the average hour: the
#' profile from which shifts and dispatch staffing are planned ([erlstf()],
#' [ptstaf()], [shmin()]).
#'
#' @section Setting and estimator:
#' Events at times \eqn{t_i} (seconds since 1970-01-01 00:00 UTC, as a
#' date-time carries them) with counts \eqn{w_i} (1 each by default) are
#' observed over a window \eqn{[F, E)}{[F, E)}. Local time is \eqn{t_i +
#' 3600\,z}{t_i + 3600 z} for a fixed offset of \eqn{z} hours (`tz`); hour
#' \eqn{k = \lfloor (t + 3600 z)/3600 \rfloor}{k = floor((t + 3600 z) /
#' 3600)} of the epoch falls on day \eqn{\lfloor k/24 \rfloor}{floor(k /
#' 24)}, whose weekday from Monday is \eqn{(\lfloor k/24\rfloor + 3) \bmod
#' 7}{(floor(k / 24) + 3) mod 7} (1 January 1970 was a Thursday), and its
#' hour of week is \eqn{h = 24 \cdot \text{weekday} + k \bmod 24}{h = 24
#' weekday + k mod 24}. With \eqn{x_h} the events in hour of week \eqn{h}
#' and \eqn{e_h} the number of clock hours of the window that are hour
#' \eqn{h} (its exposure: the weeks observed, which may differ by one
#' between hours when the window is not whole weeks),
#' \deqn{\hat m_h = x_h / e_h, \qquad \hat s_h = x_h / \sum_g x_g, \qquad
#'   \hat r_h = \hat m_h \Big/ \frac{\sum_g x_g}{\sum_g e_g}.}{m_h = x_h /
#'   e_h, s_h = x_h / sum x, r_h = m_h / (sum x / sum e).}
#' The interval of \eqn{\hat m_h}{m_hat_h} is Garwood's exact Poisson interval,
#' \eqn{[\tfrac{1}{2}\chi^2_{2x,\alpha/2}, \tfrac{1}{2}\chi^2_{2x+2,
#' 1-\alpha/2}] / e_h}{[qchisq(a/2, 2x)/2, qchisq(1 - a/2, 2x + 2)/2] /
#' e_h} (lower limit 0 when \eqn{x = 0}), computed as gamma quantiles; with
#' weights that are not whole numbers it is the interval of counts and
#' only approximate.
#'
#' @section Assumptions:
#' The interval takes the count of each hour of week to be Poisson given
#' its exposure, the same rate in every week of the window: a trend, a
#' holiday or a season inside the window widens the real uncertainty
#' beyond it (look at [sndcmp()] or fit [nbreg()] with week and holiday
#' terms when the window is long). The window should hold whole weeks;
#' by default it runs from the Monday 00:00 (local) before the first event
#' to the Monday 00:00 after the last, so the first and last weeks count as
#' observed in full. Daylight-saving changes are not followed (one fixed
#' offset).
#'
#' Errors: `time` not date-times or numbers; a missing time without
#' `narm`; `w` not one count from 0 per time; `tz` not one number in
#' \[-24, 24\]; `from` not before `to`, or events outside the window;
#' `level` outside (0, 1).
#'
#' @param time The times of the events: date-times (`POSIXct`) or seconds
#'   since 1970-01-01 00:00 UTC.
#' @param w `NULL`, or the count of each time: numbers from 0.
#' @param tz The offset of local time from UTC in hours: one number (-5
#'   for Eastern Standard Time). Default `0` (UTC).
#' @param from,to `NULL`, or the start and end of the window: date-times or
#'   seconds (the end excluded).
#' @inheritParams cmpreg
#' @param narm `TRUE` to drop events with a missing time (counted in
#'   `miss`); `FALSE` (the default) refuses them.
#' @return A list of class `howprf`: `tab`, a data frame of 168 rows,
#'   Monday 00:00 first: `how` (0 to 167), `day` (`"Mon"` to `"Sun"`),
#'   `hour`, `n` (\eqn{x_h}), `expo` (\eqn{e_h}, hours observed), `mean`,
#'   `lo`, `hi`, `share` and `ratio`; `tot` (events), `weeks` (\eqn{\sum
#'   e_h / 168}{sum e_h / 168}), `from`, `to` (seconds), `miss`, `level`.
#' @references
#'   Garwood, F. (1936). Fiducial limits for the Poisson distribution.
#'   *Biometrika*, 28(3-4), 437-442. \doi{10.1093/biomet/28.3-4.437}
#' @seealso [grprr()] for rates by any grouping, [erlstf()] and [ptstaf()]
#'   for the staff the profile calls for.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' t0 <- as.POSIXct("2026-01-05", tz = "UTC") # a Monday
#' tt <- t0 + sort(runif(2000, 0, 8 * 7 * 86400))
#' p <- howprf(tt)
#' head(p$tab)
#' p$weeks
#' # the busiest hours of the week
#' p$tab[order(-p$tab$mean)[1:5], c("day", "hour", "mean", "lo", "hi")]
#' @export
howprf <- function(time, w = NULL, tz = 0, from = NULL, to = NULL,
                   level = 0.95, narm = FALSE) {
  fn <- "howprf"
  v <- .howin(time, w, level, tz, narm, fn)
  s <- v$s
  w <- v$w
  off <- 3600 * v$tz
  wn <- .howwin(s, from, to, off, fn)
  f <- wn[1L]
  e <- wn[2L]
  miss <- v$miss
  x <- vapply(split(w, factor(.howidx(s, off), levels = 0:167)), sum, 0)
  # exposure: the clock hours of the window by hour of week
  k0 <- floor((f + off) / 3600)
  k1 <- ceiling((e + off) / 3600) - 1
  hk <- k0:k1
  ex <- tabulate(.howidx(hk * 3600 - off, off) + 1L, 168L)
  a <- 1 - level
  tot <- sum(x)
  m <- x / ex
  lo <- ifelse(x > 0, stats::qgamma(a / 2, x) / ex, 0)
  hi <- stats::qgamma(1 - a / 2, x + 1) / ex
  tab <- data.frame(how = 0:167,
                    day = rep(c("Mon", "Tue", "Wed", "Thu", "Fri", "Sat",
                                "Sun"), each = 24),
                    hour = rep(0:23, 7), n = unname(x), expo = ex,
                    mean = unname(m), lo = unname(lo), hi = unname(hi),
                    share = unname(x / tot),
                    ratio = unname(m / (tot / sum(ex))),
                    stringsAsFactors = FALSE)
  structure(list(tab = tab, tot = tot, weeks = sum(ex) / 168, from = f,
                 to = e, miss = miss, level = level), class = "howprf")
}

#' @export
print.howprf <- function(x, ...) {
  t <- x[["tab"]]
  cat("howprf: ", format(x[["tot"]]), " events over ",
      format(x[["weeks"]], digits = 4), " weeks\n", sep = "")
  m <- matrix(t[["mean"]], 24, dimnames = list(0:23, unique(t[["day"]])))
  print(round(m, 2))
  invisible(x)
}

#' The times (missing ones dropped with narm), weights and offset checked.
#' @noRd
.howin <- function(time, w, level, tz, narm, fn) {
  s <- .howsec(time, "time", fn)
  .eblev(level, fn)
  tz <- .cknum(tz, "tz", fn, min = -24, max = 24)
  n <- length(s)
  w <- if (is.null(w)) rep(1, n) else .cknum(w, "w", fn, scalar = FALSE,
                                              min = 0)
  if (length(w) != n) {
    .ckstop(fn, "`w` must have one count per value of `time`, %d", n)
  }
  na <- is.na(s)
  if (any(na) && !isTRUE(narm)) {
    .ckstop(fn, "`time` has %d missing values (give `narm = TRUE`)",
            sum(na))
  }
  list(s = s[!na], w = w[!na], tz = tz, miss = sum(w[na]))
}

#' The window [from, to) in seconds: by default the Mondays 00:00 (local)
#' around the events.
#' @noRd
.howwin <- function(s, from, to, off, fn) {
  if (!length(s) && (is.null(from) || is.null(to))) {
    .ckstop(fn, "there are no events: give `from` and `to`")
  }
  mon <- function(x) {
    k <- floor((x + off) / 86400)
    (k - (k + 3) %% 7) * 86400 - off
  }
  f <- if (is.null(from)) mon(min(s)) else .howsec(from, "from", fn)
  e <- if (is.null(to)) mon(max(s)) + 7 * 86400 else .howsec(to, "to", fn)
  if (length(f) != 1L || length(e) != 1L || is.na(f) || is.na(e) ||
        f >= e) {
    .ckstop(fn, "`from` must be one time before `to`")
  }
  if (length(s) && (min(s) < f || max(s) >= e)) {
    .ckstop(fn, "%d events lie outside the window [`from`, `to`)",
            sum(s < f | s >= e))
  }
  c(f, e)
}

#' Seconds since the epoch of date-times or numbers.
#' @noRd
.howsec <- function(x, what, fn) {
  if (inherits(x, "POSIXt")) return(as.numeric(as.POSIXct(x)))
  if (inherits(x, "Date")) return(as.numeric(x) * 86400)
  if (!is.numeric(x) || is.factor(x)) {
    .ckstop(fn, "`%s` must be date-times or seconds since 1970-01-01",
            what)
  }
  x <- as.numeric(x)
  if (any(is.infinite(x))) .ckstop(fn, "`%s` must be finite", what)
  x
}

#' Hour of week (Monday 00:00 = 0) of instants s (seconds UTC), local
#' offset off seconds.
#' @noRd
.howidx <- function(s, off) {
  k <- floor((s + off) / 3600)
  dd <- floor(k / 24)
  ((dd + 3) %% 7) * 24 + k %% 24
}
