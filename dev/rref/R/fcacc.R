# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Accuracy of forecasts: errors, scaled errors, intervals and quantiles
#'
#' How good a forecast of calls, incidents or traffic was once the actual
#' values are in: mean error (bias), mean absolute and root mean squared
#' error, the mean absolute percentage error, the mean absolute scaled
#' error against the seasonal naive forecast of the training series,
#' the coverage and interval score of prediction intervals, and the
#' pinball loss of quantile forecasts.
#'
#' @section Measures:
#' Actual values \eqn{y_1, \dots, y_n}{y_1..y_n}, point forecasts
#' \eqn{f_t}, errors \eqn{e_t = y_t - f_t}:
#' \deqn{\mathrm{ME} = \bar e, \quad \mathrm{MAE} = \overline{|e|}, \quad
#'   \mathrm{RMSE} = \sqrt{\overline{e^2}}, \quad \mathrm{MAPE} = 100\,
#'   \overline{|e_t / y_t|}_{y_t \ne 0},}{ME = mean(e), MAE = mean(|e|),
#'   RMSE = sqrt(mean(e^2)), MAPE = 100 mean(|e / y|) over y != 0,}
#' (MAPE leaves out the actual values of 0 and says how many, `nzero`).
#' With a training series \eqn{x_1, \dots, x_N}{x_1..x_N} (`ins`) and
#' period \eqn{m} (`per`; 1 for the naive forecast),
#' \deqn{\mathrm{MASE} = \mathrm{MAE} \Big/ \frac{1}{N - m} \sum_{t=m+1}^{N}
#'   |x_t - x_{t-m}|,}{MASE = MAE / (mean over t > m of |x_t - x_{t-m}|),}
#' below 1 when the forecast beats the in-sample seasonal naive forecast
#' (Hyndman and Koehler 2006). For intervals \eqn{[l_t, u_t]}{[l_t, u_t]}
#' of nominal level \eqn{1 - \alpha}{1 - a} (`level`), the coverage is the
#' share with \eqn{l_t \le y_t \le u_t}{l_t <= y_t <= u_t} and the interval
#' score is the mean of
#' \deqn{S_\alpha = (u - l) + \frac{2}{\alpha}(l - y) 1\{y < l\} +
#'   \frac{2}{\alpha}(y - u) 1\{y > u\},}{S = (u - l) + (2/a)(l - y) 1(y <
#'   l) + (2/a)(y - u) 1(y > u),}
#' a proper scoring rule (Gneiting and Raftery 2007), lower being better.
#' For quantile forecasts \eqn{q_{t,\tau}}{q_(t,tau)} the pinball (check) loss
#' is
#' the mean of \eqn{(y_t - q_{t,\tau})(\tau - 1\{y_t < q_{t,\tau}\})}{(y -
#' q)(tau - 1(y < q))}, the loss whose expectation the \eqn{\tau}{tau} quantile
#' minimises (Koenker and Bassett 1978).
#'
#' @section Assumptions and use:
#' Scores of one forecast origin are noisy; [fcroll()] collects them over
#' many origins and horizons. Compare methods on the same actual values.
#' No test of a difference between methods is made here.
#'
#' Errors: `y` or `f` not finite numbers or of different lengths; `ins`
#' not finite numbers longer than `per`, or a constant series at lag
#' `per` (a scale of 0); `per` not a whole number from 1; `lo` and `hi`
#' not both given, of the length of `y`, with `lo` above `hi`; `q` not a
#' matrix (or vector) of one row per value of `y` and one column per
#' `tau`; `tau` not in (0, 1); `level` outside (0, 1).
#'
#' @param y The actual values: numbers.
#' @param f The point forecasts: numbers, one per value of `y`.
#' @param ins `NULL`, or the training series of the forecast, for MASE.
#' @param per The seasonal period of the naive scale: one whole number
#'   from 1. Default `1`.
#' @param lo,hi `NULL`, or the limits of prediction intervals.
#' @param level The nominal level of the intervals. Default `0.95`.
#' @param q `NULL`, or quantile forecasts: a matrix with a row per value of
#'   `y` and a column per `tau` (a vector for one `tau`).
#' @param tau The probabilities of the columns of `q`: numbers in (0, 1),
#'   required with `q`. `NULL`, the default, is read only without `q`.
#' @return A list of class `fcacc`: `acc`, a one-row data frame (`n`,
#'   `me`, `mae`, `rmse`, `mape`, `nzero`, `mase`, `NA` without `ins`);
#'   with intervals `int`
#'   (`level`, `cover`, `width`, `score`); with quantiles `pin` (`tau`,
#'   `loss`); `scale`, the MASE denominator (`NA` without `ins`).
#' @references
#'   Hyndman, R. J. and Koehler, A. B. (2006). Another look at measures of
#'   forecast accuracy. *International Journal of Forecasting*, 22(4),
#'   679-688. \doi{10.1016/j.ijforecast.2006.03.001}
#'
#'   Gneiting, T. and Raftery, A. E. (2007). Strictly proper scoring rules,
#'   prediction, and estimation. *Journal of the American Statistical
#'   Association*, 102(477), 359-378. \doi{10.1198/016214506000001437}
#'
#'   Koenker, R. and Bassett, G. (1978). Regression quantiles.
#'   *Econometrica*, 46(1), 33-50. \doi{10.2307/1913643}
#' @seealso [fcroll()] for backtests, [hwfc()] and [sarfc()] for forecasts.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(6)
#' x <- 50 + 10 * sin(2 * pi * (1:96) / 24) + rnorm(96, 0, 3)
#' y <- x[73:96]
#' f <- x[49:72] # last day's values as the forecast
#' fcacc(y, f, ins = x[1:72], per = 24, lo = f - 6, hi = f + 6)
#' @export
fcacc <- function(y, f, ins = NULL, per = 1, lo = NULL, hi = NULL,
                  level = 0.95, q = NULL, tau = NULL) {
  fn <- "fcacc"
  y <- as.vector(.cknum(y, "y", fn, scalar = FALSE))
  f <- as.vector(.cknum(f, "f", fn, scalar = FALSE))
  n <- length(y)
  if (length(f) != n) {
    .ckstop(fn, "`f` must have one value per value of `y`, %d", n)
  }
  per <- .cknum(per, "per", fn, min = 1, whole = TRUE)
  .eblev(level, fn)
  e <- y - f
  nz <- y != 0
  sc <- if (is.null(ins)) NA_real_ else .fcscl(ins, per, fn)
  acc <- data.frame(n = n, me = mean(e), mae = mean(abs(e)),
                    rmse = sqrt(mean(e^2)),
                    mape = if (any(nz)) {
                      100 * mean(abs(e[nz] / y[nz]))
                    } else {
                      NA_real_
                    },
                    nzero = sum(!nz), mase = mean(abs(e)) / sc)
  r <- list(acc = acc)
  if (!is.null(lo) || !is.null(hi)) r$int <- .fcint(y, lo, hi, level, fn)
  if (!is.null(q)) r$pin <- .fcpin(y, q, tau, fn)
  r$scale <- sc
  structure(r, class = "fcacc")
}

#' @export
print.fcacc <- function(x, ...) {
  cat("fcacc: accuracy of", x$acc$n, "forecasts\n")
  print(format(x[["acc"]], digits = 4), row.names = FALSE)
  if (!is.null(x[["int"]])) print(format(x[["int"]], digits = 4),
                                  row.names = FALSE)
  if (!is.null(x[["pin"]])) print(format(x[["pin"]], digits = 4),
                                  row.names = FALSE)
  invisible(x)
}

#' The MASE scale of the training series.
#' @noRd
.fcscl <- function(ins, per, fn) {
  ins <- as.vector(.cknum(ins, "ins", fn, scalar = FALSE))
  if (length(ins) <= per) .ckstop(fn, "`ins` must be longer than `per`")
  m <- length(ins)
  sc <- mean(abs(ins[(per + 1):m] - ins[1:(m - per)]))
  if (sc == 0) .ckstop(fn, "`ins` does not change at lag `per`: no scale")
  sc
}

#' Coverage, width and interval score.
#' @noRd
.fcint <- function(y, lo, hi, level, fn) {
  n <- length(y)
  if (is.null(lo) || is.null(hi)) .ckstop(fn, "give both `lo` and `hi`")
  lo <- as.vector(.cknum(lo, "lo", fn, scalar = FALSE))
  hi <- as.vector(.cknum(hi, "hi", fn, scalar = FALSE))
  if (length(lo) != n || length(hi) != n) {
    .ckstop(fn, "`lo` and `hi` must have one value per value of `y`, %d",
            n)
  }
  if (any(lo > hi)) .ckstop(fn, "`lo` must not be above `hi`")
  a <- 1 - level
  s <- (hi - lo) + 2 / a * (lo - y) * (y < lo) + 2 / a * (y - hi) * (y > hi)
  data.frame(level = level, cover = mean(lo <= y & y <= hi),
             width = mean(hi - lo), score = mean(s))
}

#' Pinball loss of quantile forecasts.
#' @noRd
.fcpin <- function(y, q, tau, fn) {
  n <- length(y)
  tau <- .cknum(tau, "tau", fn, scalar = FALSE, min = 0, max = 1)
  if (any(tau == 0 | tau == 1)) .ckstop(fn, "`tau` must lie in (0, 1)")
  qm <- .cknum(q, "q", fn, scalar = FALSE)
  if (length(qm) != n * length(tau)) {
    .ckstop(fn, paste("`q` must have a row per value of `y` (%d) and a",
                      "column per `tau` (%d)"), n, length(tau))
  }
  qm <- matrix(qm, nrow = n)
  loss <- vapply(seq_along(tau), function(j) {
    d <- y - qm[, j]
    mean(d * (tau[j] - (d < 0)))
  }, 0)
  data.frame(tau = tau, loss = loss)
}
