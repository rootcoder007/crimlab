# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Rolling-origin backtest of demand forecasts
#'
#' How well simple forecasting methods would have done on a series of
#' calls, incidents or traffic counts: from each of a sequence of forecast
#' origins, forecasts 1 to `h` steps ahead are made from the data up to the
#' origin and scored against what followed, by method and horizon. The
#' methods are the benchmarks any operational forecast should beat: the
#' naive and seasonal naive forecasts, the seasonal mean, the drift and the
#' additive Holt-Winters forecast of [hwfc()].
#'
#' @section Design:
#' Series \eqn{y_1, \dots, y_n}{y_1..y_n}, period \eqn{m} (`per`). Origins
#' \eqn{T = n_0, n_0 + s, n_0 + 2s, \dots < n}{T = n0, n0 + s, ... < n}
#' (`n0`, `step`); from origin \eqn{T}, forecasts \eqn{\hat y_{T+k \mid
#' T}}{yhat(T + k | T)} for \eqn{k = 1, \dots, \min(h, n - T)}{k = 1, ...,
#' min(h, n - T)}, each from
#' \eqn{y_1, \dots, y_T}{y_1..y_T} only (Tashman 2000). The methods:
#' \describe{
#'   \item{`naive`}{\eqn{y_T}.}
#'   \item{`snaive`}{\eqn{y_{T + k - m\lceil k/m \rceil}}{y_{T + k - m
#'     ceiling(k / m)}}, the value one season back.}
#'   \item{`smean`}{the mean of \eqn{y_t}, \eqn{t \le T}{t <= T}, at the same
#'     position \eqn{t \equiv T + k \pmod m}{t = T + k mod m} of the season.}
#'   \item{`drift`}{\eqn{y_T + k (y_T - y_1)/(T - 1)}.}
#'   \item{`hw`}{[hwfc()], additive, parameters estimated afresh at each
#'     origin (needs \eqn{T \ge 2m + 2}{T >= 2m + 2}).}
#' }
#' For method \eqn{M} and horizon \eqn{k}, over the origins with an actual
#' value at \eqn{T + k}, the scores are the mean error, MAE, RMSE and the
#' mean scaled absolute error \eqn{\overline{|e| / d_T}}{mean(|e| / d_T)}
#' with \eqn{d_T} the mean absolute seasonal difference of the series up to
#' \eqn{T} (the MASE scale of [fcacc()] at each origin; \eqn{d_T = 0}
#' leaves that origin out of `mase`). `all` gives the same over all horizons.
#'
#' @section Assumptions:
#' The scores describe this series over this period; they are averages
#' over overlapping windows (errors from neighbouring origins are
#' correlated), so no standard errors are given. The Holt-Winters method
#' takes one parameter search per origin: use `step` to keep the number of
#' origins modest on long hourly series.
#'
#' Errors: `y` not finite numbers; `per`, `h`, `step` not whole numbers
#' from 1 (`per` from 2 with `"hw"`); `n0` not a whole number from 2 (from
#' \eqn{2m + 2} with `"hw"`) below \eqn{n}; `mthd` not among the methods.
#'
#' @param y The series: numbers, oldest first.
#' @param per The seasonal period: one whole number from 1.
#' @param h The largest horizon: one whole number from 1. Default `per`.
#' @param mthd The methods: any of `"naive"`, `"snaive"`, `"smean"`,
#'   `"drift"`, `"hw"`. Default all five.
#' @param n0 `NULL` (\eqn{2m + 2}, or \eqn{m + 1} without `"hw"`) or the
#'   first origin: one whole number.
#' @param step The step between origins: one whole number from 1. Default `1`.
#' @return A list of class `fcroll`: `tab`, a data frame with a row per
#'   method and horizon (`mthd`, `h`, `n` origins scored, `me`, `mae`,
#'   `rmse`, `mase`); `all`, one row per method over all horizons; `orig`,
#'   the origins; `per`.
#' @references
#'   Tashman, L. J. (2000). Out-of-sample tests of forecasting accuracy: an
#'   analysis and review. *International Journal of Forecasting*, 16(4),
#'   437-450. \doi{10.1016/S0169-2070(00)00065-0}
#'
#'   Hyndman, R. J. and Koehler, A. B. (2006). Another look at measures of
#'   forecast accuracy. *International Journal of Forecasting*, 22(4),
#'   679-688. \doi{10.1016/j.ijforecast.2006.03.001}
#' @seealso [fcacc()] for the scores of one forecast, [hwfc()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(7)
#' y <- 50 + 10 * sin(2 * pi * (1:120) / 12) + rnorm(120, 0, 3)
#' b <- fcroll(y, per = 12, h = 6, mthd = c("naive", "snaive", "smean"))
#' b$all
#' @export
fcroll <- function(y, per, h = per,
                   mthd = c("naive", "snaive", "smean", "drift", "hw"),
                   n0 = NULL, step = 1) {
  fn <- "fcroll"
  y <- as.vector(.cknum(y, "y", fn, scalar = FALSE))
  per <- .cknum(per, "per", fn, min = 1, whole = TRUE)
  h <- .cknum(h, "h", fn, min = 1, max = 2^26, whole = TRUE)
  mthd <- .fcmth(mthd, per, fn)
  orig <- .fcorig(length(y), per, n0, step, "hw" %in% mthd, fn)
  hw <- if ("hw" %in% mthd) {
    vapply(orig, function(tt) {
      kk <- seq_len(min(h, length(y) - tt))
      c(hwfc(y[seq_len(tt)], per, h = max(kk))$fc$fit[kk],
        rep(NA_real_, h - length(kk)))
    }, numeric(h))
  }
  ms <- c("naive", "snaive", "smean", "drift", "hw")
  r <- .Call(C_clab_r_svk, "fcrlk",
             list(y = y, per = per, h = h, mt = match(mthd, ms),
                  orig = orig, hw = if (!is.null(hw)) as.vector(hw)))$r
  # mean() of no errors is NaN
  r[r[, 1L] == 0, 2:4] <- NaN
  nm <- length(mthd)
  sc <- function(i, mt, k) {
    data.frame(mthd = mt, h = k,
               n = as.integer(r[i, 1L]), me = r[i, 2L], mae = r[i, 3L],
               rmse = r[i, 4L], mase = r[i, 5L], stringsAsFactors = FALSE)
  }
  structure(list(tab = sc(seq_len(nm * h), rep(mthd, each = h),
                          rep(seq_len(h), nm)),
                 all = sc(nm * h + seq_len(nm), mthd, rep(NA_real_, nm)),
                 orig = orig, per = per), class = "fcroll")
}

#' @export
print.fcroll <- function(x, ...) {
  cat("fcroll: ", length(x[["orig"]]), " origins, period ", x[["per"]],
      "\n", sep = "")
  print(format(x[["all"]], digits = 4), row.names = FALSE)
  invisible(x)
}

#' The methods asked for, in their order.
#' @noRd
.fcmth <- function(mthd, per, fn) {
  ms <- c("naive", "snaive", "smean", "drift", "hw")
  if (!is.character(mthd) || !length(mthd) || anyNA(mthd) ||
        !all(mthd %in% ms)) {
    .ckstop(fn, "`mthd` must be among %s", toString(dQuote(ms, FALSE)))
  }
  if ("hw" %in% mthd && per < 2) {
    .ckstop(fn, "`per` must be at least 2 for \"hw\"")
  }
  ms[ms %in% mthd]
}

#' The forecast origins.
#' @noRd
.fcorig <- function(n, per, n0, step, hw, fn) {
  lo <- if (hw) 2 * per + 2 else 2
  n0 <- if (is.null(n0)) {
    max(lo, if (hw) lo else per + 1)
  } else {
    .cknum(n0, "n0", fn, min = lo, whole = TRUE)
  }
  step <- .cknum(step, "step", fn, min = 1, whole = TRUE)
  if (n0 >= n) .ckstop(fn, "`n0` must be below the length of `y`, %d", n)
  seq(n0, n - 1, by = step)
}
