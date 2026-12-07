# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Response-time percentiles and the share within a target
#'
#' Percentiles of response times (or of any durations: call answering,
#' travel, time to clear) by group, each with a distribution-free
#' confidence interval from order statistics, and the share of responses
#' within a target time with its exact interval: "the 90th percentile of
#' priority-1 response is 7.4 minutes (6.9 to 8.1)", "82 per cent within 7
#' minutes".
#'
#' @section Setting and estimators:
#' In a group, \eqn{n} times \eqn{x_1, \dots, x_n}{x_1..x_n}, taken as a
#' sample from a distribution \eqn{F}, with order statistics \eqn{x_{(1)}
#' \le \dots \le x_{(n)}}{x_(1) <= ... <= x_(n)}. The estimate of the
#' \eqn{p} quantile \eqn{\xi_p}{xi_p} is R's `quantile()` of `type` 7 (the
#' default: \eqn{(1 - g) x_{(j)} + g\, x_{(j+1)}}{(1 - g) x_(j) + g
#' x_(j+1)} with \eqn{j + g = 1 + (n - 1)p}) or 1 (the nearest rank
#' \eqn{x_{(\lceil np \rceil)}}{x_(ceiling(n p))}, the usual "90th
#' percentile" of a dispatch report).
#'
#' @section Interval:
#' For a continuous \eqn{F}, the number \eqn{B} of observations below
#' \eqn{\xi_p}{xi_p} is binomial \eqn{(n, p)}, so \eqn{P(x_{(l)} \le \xi_p \le
#' x_{(u)}) = P(l \le B \le u - 1)}{P(x_(l) <= xi_p <= x_(u)) = P(l <= B
#' <= u - 1)}. With \eqn{l = Q_B(\alpha/2)}{l = qbinom(a/2, n, p)} and
#' \eqn{u = Q_B(1 - \alpha/2) + 1}{u = qbinom(1 - a/2, n, p) + 1} (binomial
#' quantiles),
#' \deqn{\mathrm{cover} = F_B(u - 1) - F_B(l - 1) \ge 1 - \alpha,}{cover =
#'   pbinom(u - 1) - pbinom(l - 1) >= 1 - a,}
#' the exact coverage, reported in `cover`. When \eqn{l = 0} there is no
#' lower order statistic (`lo` is `NA`, the interval is one-sided), and
#' when \eqn{u > n} no upper one (`hi` is `NA`): a sample too small for a
#' two-sided interval at that level. With ties the coverage is at least
#' `cover` (Hahn and Meeker 1991 give the construction).
#'
#' The share within the target \eqn{\tau}{tau} is \eqn{\hat\pi = k/n}{pi =
#' k / n}, \eqn{k = \#\{x_i \le \tau\}}{k = #(x_i <= tau)}, with the
#' Clopper-Pearson interval \eqn{[B(\alpha/2; k, n - k + 1), B(1 -
#' \alpha/2; k + 1, n - k)]}{[qbeta(a/2, k, n - k + 1), qbeta(1 - a/2, k +
#' 1, n - k)]} (0 and 1 at \eqn{k = 0} and \eqn{k = n}).
#'
#' @section Assumptions:
#' The times are independent draws from one distribution in each group: a
#' sample of the period, not a census that would need no interval. A
#' mixture of priorities, shifts or districts is a different distribution
#' from each of its parts: give them as groups. Times recorded in whole
#' minutes are ties (the interval stays valid, conservatively).
#'
#' Errors: `x` not numeric or below 0; a missing time without `narm`;
#' `grp` not one label per time; `p` not in (0, 1); `tgt` not one number
#' from 0; `type` not 1 or 7; `level` outside (0, 1); a group without times.
#'
#' @param x The times: numbers from 0.
#' @param p The probabilities of the percentiles: numbers in (0, 1).
#'   Default `c(0.5, 0.9)`.
#' @param tgt `NULL` (the default: no share is computed), or the target
#'   time: one number from 0.
#' @param grp `NULL` (one group), or the group of each time: labels.
#' @param type The quantile type of [stats::quantile()]: 7 or 1 (default 7).
#' @param level The level of the intervals: one number in (0, 1) (default 0.95).
#' @param narm `TRUE` to drop missing times (and their groups' labels).
#'   Default `FALSE`.
#' @return A list of class `rtpct`: `tab`, a data frame with a row per
#'   group and percentile (`grp`, `p`, `n`, `q`, `lo`, `hi`, `l` and `u`
#'   the ranks of the limits, `cover`); with `tgt`, `tgt`, a data frame
#'   with a row per group (`grp`, `n`, `k`, `share`, `lo`, `hi`); `type`,
#'   `level`, `miss` (times dropped).
#' @references
#'   Hahn, G. J. and Meeker, W. Q. (1991). *Statistical Intervals: A Guide
#'   for Practitioners*. Wiley, New York.
#'
#'   Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
#'   fiducial limits illustrated in the case of the binomial. *Biometrika*,
#'   26(4), 404-413. \doi{10.1093/biomet/26.4.404}
#' @seealso [grprr()] for shares and rates by group with comparisons,
#'   [erlq()] for the answering delays a queue produces.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' rt <- rgamma(400, shape = 4, rate = 0.6)
#' pr <- sample(c("P1", "P2"), 400, replace = TRUE)
#' rtpct(rt, p = c(0.5, 0.9), tgt = 7, grp = pr)
#' @export
rtpct <- function(x, p = c(0.5, 0.9), tgt = NULL, grp = NULL, type = 7,
                  level = 0.95, narm = FALSE) {
  fn <- "rtpct"
  x <- .cknumna(x, "x", fn)
  p <- .cknum(p, "p", fn, scalar = FALSE, min = 0, max = 1)
  if (any(p == 0 | p == 1)) .ckstop(fn, "`p` must lie in (0, 1)")
  if (!is.null(tgt)) tgt <- .cknum(tgt, "tgt", fn, min = 0)
  type <- .cknum(type, "type", fn)
  if (!type %in% c(1, 7)) .ckstop(fn, "`type` must be 1 or 7")
  .eblev(level, fn)
  n <- length(x)
  g <- if (is.null(grp)) rep("all", n) else grp
  if (length(g) != n) {
    .ckstop(fn, "`grp` must have one label per time, %d", n)
  }
  bad <- is.na(x) | is.na(g)
  if (any(bad) && !isTRUE(narm)) {
    .ckstop(fn, "%d times or groups are missing (give `narm = TRUE`)",
            sum(bad))
  }
  x <- x[!bad]
  g <- g[!bad]
  if (!length(x)) .ckstop(fn, "there are no times")
  lv <- .eblab(g, "grp", fn)[["lev"]]
  a <- 1 - level
  rows <- list()
  trow <- list()
  for (k in lv) {
    v <- sort(x[g == k])
    rows[[k]] <- .rtq(v, k, p, type, a)
    if (!is.null(tgt)) trow[[k]] <- .rtshr(v, k, tgt, a)
  }
  tab <- do.call(rbind, unname(rows))
  r <- list(tab = tab)
  if (!is.null(tgt)) {
    r$tgt <- do.call(rbind, unname(trow))
    r$time <- tgt
  }
  r$type <- type
  .rtpct2(level, bad, r)
}

#' @export
print.rtpct <- function(x, ...) {
  cat("rtpct: percentiles with distribution-free ",
      format(100 * x[["level"]]), "% intervals (type ", x[["type"]], ")\n",
      sep = "")
  print(format(x[["tab"]], digits = 4), row.names = FALSE)
  if (!is.null(x[["tgt"]])) {
    cat("within ", format(x[["time"]]), ":\n", sep = "")
    print(format(x[["tgt"]], digits = 4), row.names = FALSE)
  }
  invisible(x)
}

#' Percentiles of the sorted times v of group k with their intervals.
#' @noRd
.rtq <- function(v, k, p, type, a) {
  m <- length(v)
  q <- stats::quantile(v, p, type = type, names = FALSE)
  l <- stats::qbinom(a / 2, m, p)
  u <- stats::qbinom(1 - a / 2, m, p) + 1
  cov <- stats::pbinom(u - 1, m, p) - stats::pbinom(l - 1, m, p)
  lo <- ifelse(l >= 1, v[pmax(l, 1)], NA_real_)
  hi <- ifelse(u <= m, v[pmin(u, m)], NA_real_)
  data.frame(grp = k, p = p, n = m, q = q, lo = lo, hi = hi, l = l, u = u,
             cover = cov, stringsAsFactors = FALSE)
}

#' The share of the times v within tgt, with its Clopper-Pearson limits.
#' @noRd
.rtshr <- function(v, k, tgt, a) {
  m <- length(v)
  kk <- sum(v <= tgt)
  data.frame(
    grp = k, n = m, k = kk, share = kk / m,
    lo = if (kk == 0) 0 else stats::qbeta(a / 2, kk, m - kk + 1),
    hi = if (kk == m) 1 else stats::qbeta(1 - a / 2, kk + 1, m - kk),
    stringsAsFactors = FALSE
  )
}

#' Numbers from 0 that may be missing (NA allowed, nothing else).
#' @noRd
.cknumna <- function(x, what, fn) {
  if (!is.numeric(x) || is.factor(x)) {
    if (!(is.logical(x) && all(is.na(x)))) {
      .ckstop(fn, "`%s` must be numeric", what)
    }
  }
  x <- as.numeric(x)
  if (!length(x)) .ckstop(fn, "`%s` must have at least one value", what)
  if (any(is.infinite(x)) || any(x < 0, na.rm = TRUE)) {
    .ckstop(fn, "`%s` must be finite numbers from 0", what)
  }
  x
}

#' rtpct() from here on, split off to keep it short.
#' @noRd
.rtpct2 <- function(level, bad, r) {
  r$level <- level
  r$miss <- sum(bad)
  structure(r, class = "rtpct")
}
