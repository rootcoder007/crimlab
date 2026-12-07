# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Traffic growth per station, and forecasts of its volume
#'
#' The yearly growth of traffic at each counting station (or section), by
#' a log-linear trend with its interval and by the compound growth between
#' the first and last years, and the volume the trend projects for later
#' years with a prediction interval: exposure for enforcement plans and
#' collision rates of years not yet counted.
#'
#' @section Model:
#' For station \eqn{g} with volumes \eqn{A_{gt} > 0} in years \eqn{t}
#' (missing and zero volumes left out, and counted),
#' \deqn{\log A_{gt} = a_g + b_g t + \varepsilon_{gt}, \quad
#'   \varepsilon_{gt} \sim N(0, \sigma_g^2),}{log A = a + b t + e, e ~ N(0,
#'   s^2),}
#' fitted by least squares (\eqn{n_g} years, \eqn{\bar t}{tbar},
#' \eqn{S_{tt} = \sum (t - \bar t)^2}{Stt = sum (t - tbar)^2}, \eqn{s^2}
#' the residual variance on \eqn{n_g - 2} degrees of freedom). The yearly
#' growth is \eqn{e^{b_g} - 1}{exp(b) - 1}, with the interval
#' \eqn{e^{b_g \pm t_{n-2} s/\sqrt{S_{tt}}} - 1}{exp(b +- t s / sqrt(Stt))
#' - 1}; the compound growth between the first and last years \eqn{t_0},
#' \eqn{t_1} is \eqn{(A_{t_1}/A_{t_0})^{1/(t_1 - t_0)} - 1}{(A_1 /
#' A_0)^(1 / (t_1 - t_0)) - 1}. The forecast for a year \eqn{h} is
#' \eqn{e^{a_g + b_g h}}{exp(a + b h)}, the median of the log-normal
#' model (its mean is larger by \eqn{e^{\sigma^2/2}}{exp(s^2 / 2)}), with
#' the prediction interval \eqn{\exp(a + b h \pm t_{n-2}\, s \sqrt{1 + 1/n
#' + (h - \bar t)^2/S_{tt}})}{exp(a + b h +- t s sqrt(1 + 1/n + (h -
#' tbar)^2 / Stt))}.
#'
#' @section Assumptions:
#' Growth constant in percentage terms over the years used, independent
#' normal errors on the log scale (years trended from neighbours by the
#' publisher are not independent observations: in the MTO file, keep the
#' counted years, `count` of [mtord()]). With fewer than 3 years there is
#' no interval (`NA`); with fewer than 2, no fit.
#'
#' Errors: `aadt` not numbers from 0 (or `NA`); `year` not whole numbers
#' of the same length; `grp` not one label per row; `h` not numbers;
#' `level` outside (0, 1); a year twice for one station.
#'
#' @param aadt The volumes: numbers from 0 or `NA`.
#' @param year The year of each volume: whole numbers.
#' @param grp `NULL` (default; one station), or the station of each row: labels
#'   (the `key` of [mtord()]).
#' @param h `NULL` (default; no forecasts), or the years to forecast: numbers.
#' @inheritParams cmpreg
#' @return A list of class `trfgr`: `tab`, a data frame with a row per
#'   station (`grp`, `n`, `y0`, `y1`, `b`, `se`, `gr`, `lo`, `hi`, `cagr`,
#'   `miss`); `dat`, the data used (`grp`, `year`, `aadt`); with `h`, `fc`
#'   (`grp`, `year`, `fit`, `lo`, `hi`); `level`.
#' @seealso [mtord()], [trfx()], [trndrr()] for trend tests of counts.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' trfgr(c(19800, 20200, 22100, 23000, 23900), 1988:1992, h = 1995)
#' @export
trfgr <- function(aadt, year, grp = NULL, h = NULL, level = 0.95) {
  fn <- "trfgr"
  a <- .trfnum(aadt, "aadt", fn)
  m <- length(a)
  y <- as.vector(.cknum(year, "year", fn, scalar = FALSE, whole = TRUE))
  if (length(y) != m) {
    .ckstop(fn, "`year` must have one value per volume, %d", m)
  }
  g <- if (is.null(grp)) {
    rep("all", m)
  } else {
    l <- .eblab(grp, "grp", fn, m)
    l$lev[l$code]
  }
  if (!is.null(h)) h <- as.vector(.cknum(h, "h", fn, scalar = FALSE))
  .eblev(level, fn)
  lev <- sort(unique(g), method = "radix")
  rows <- list()
  fc <- list()
  .trfgr2(h, level, fn, a, y, g, lev, rows, fc)
}

#' @export
print.trfgr <- function(x, ...) {
  cat("trfgr: growth of", nrow(x[["tab"]]), "stations\n")
  print(format(x[["tab"]], digits = 4), row.names = FALSE)
  invisible(x)
}

#' trfgr() from here on, split off to keep it short.
#' @noRd
.trfgr2 <- function(h, level, fn, a, y, g, lev, rows, fc) {
  for (u in lev) {
    i <- which(g == u)
    if (anyDuplicated(y[i])) .ckstop(fn, "station %s has a year twice", u)
    ok <- i[!is.na(a[i]) & a[i] > 0]
    ok <- ok[order(y[ok])]
    n <- length(ok)
    r <- data.frame(grp = u, n = n, y0 = NA_real_, y1 = NA_real_,
                    b = NA_real_, se = NA_real_, gr = NA_real_, lo = NA_real_,
                    hi = NA_real_, cagr = NA_real_, miss = length(i) - n,
                    stringsAsFactors = FALSE)
    if (n >= 2) {
      f <- .trfgr1(r, a, y, ok, h, level, u)
      r <- f$r
      if (!is.null(f$fc)) fc[[u]] <- f$fc
    }
    rows[[u]] <- r
  }
  out <- list(tab = do.call(rbind, unname(rows)),
              dat = data.frame(grp = g, year = y, aadt = a,
                               stringsAsFactors = FALSE))
  if (!is.null(h)) {
    out$fc <- if (length(fc)) do.call(rbind, unname(fc)) else
      data.frame(grp = character(0), year = numeric(0), fit = numeric(0),
                 lo = numeric(0), hi = numeric(0))
  }
  out$level <- level
  structure(out, class = "trfgr")
}

#' .trfgr2() for one station of n >= 2 years: the log-linear growth, its
#' interval (n >= 3) and the forecasts at h.
#' @noRd
.trfgr1 <- function(r, a, y, ok, h, level, u) {
  n <- length(ok)
  t <- y[ok]
  z <- log(a[ok])
  tb <- mean(t)
  stt <- sum((t - tb)^2)
  b <- sum((t - tb) * (z - mean(z))) / stt
  a0 <- mean(z) - b * tb
  r$y0 <- t[1L]
  r$y1 <- t[n]
  r$b <- b
  r$gr <- exp(b) - 1
  r$cagr <- (a[ok[n]] / a[ok[1L]])^(1 / (t[n] - t[1L])) - 1
  s <- NA_real_
  q <- NA_real_
  if (n >= 3) {
    s <- sqrt(sum((z - a0 - b * t)^2) / (n - 2))
    q <- stats::qt(1 - (1 - level) / 2, n - 2)
    r$se <- s / sqrt(stt)
    r$lo <- exp(b - q * r$se) - 1
    r$hi <- exp(b + q * r$se) - 1
  }
  fc <- NULL
  if (!is.null(h)) {
    f <- a0 + b * h
    e <- q * s * sqrt(1 + 1 / n + (h - tb)^2 / stt)
    fc <- data.frame(grp = u, year = h, fit = exp(f), lo = exp(f - e),
                     hi = exp(f + e), stringsAsFactors = FALSE)
  }
  list(r = r, fc = fc)
}
