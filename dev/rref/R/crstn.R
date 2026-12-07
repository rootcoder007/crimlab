# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Intermittent-demand forecasts: Croston, SBA and TSB
#'
#' Forecasts of a count series with many zeros (rare offences, calls of a
#' rare type, seizures of one drug at one station) by Croston's method,
#' its Syntetos-Boylan bias correction (SBA) and the
#' Teunter-Syntetos-Babai method (TSB), which also follows a falling
#' chance of any demand.
#'
#' @section Setting and notation:
#' Counts \eqn{y_1, \dots, y_n}{y_1..y_n} from 0, at least one positive;
#' smoothing constants \eqn{\alpha}{a} (sizes, intervals) and
#' \eqn{\beta}{b} (TSB probability) in (0, 1].
#'
#' @section Estimator:
#' Croston: at a period with \eqn{y_t > 0} and \eqn{q} periods since the
#' previous positive one,
#' \deqn{z \leftarrow z + \alpha(y_t - z),\quad p \leftarrow p +
#'   \alpha(q - p);}{z <- z + a (y_t - z), p <- p + a (q - p);}
#' nothing changes at a zero. The forecast of every later period is
#' \eqn{\hat y = z/p}{yhat = z / p}; SBA multiplies it by
#' \eqn{1 - \alpha/2}{1 - a/2}, which removes most of the bias of
#' \eqn{z/p} as an estimate of \eqn{E[y]}. TSB updates at every period
#' \deqn{d \leftarrow d + \beta(\mathbf{1}[y_t > 0] - d),}{d <- d + b
#'   (1[y_t > 0] - d),}
#' \eqn{z} as Croston at positive periods, and forecasts \eqn{\hat y =
#' d z}{yhat = d z}.
#' Starting values: \eqn{z} the first positive count, \eqn{p} its period
#' number (the interval from the start), \eqn{d = 1/p}; the recursions
#' then run from the next period. The in-sample forecast of period
#' \eqn{t} uses \eqn{y_1, \dots, y_{t-1}}{y_1..y_(t-1)} (`NA` up to the
#' first positive count); `mse` is the mean squared one-step error over
#' the periods that have a forecast. Point forecasts only: no interval.
#'
#' @section Algorithm:
#' One pass, \eqn{O(n)}.
#'
#' @section Assumptions:
#' Demand sizes and intervals stationary (Croston, SBA) or with a
#' slowly changing chance of demand (TSB). Croston's forecast is biased
#' upwards; SBA is the usual correction. A series with no positive count
#' is refused (the forecast would be 0 without information).
#'
#' @section Relation to other software:
#' `type = "croston"` and `"sba"` run the recursions of
#' `tsintermittent::crost()` and `type = "tsb"` those of
#' `tsintermittent::tsb()`; their default starting values and their
#' optimised smoothing constants differ from the fixed ones here.
#'
#' @param y The counts in time order: numbers from 0, at least one above.
#' @param a The smoothing constant of sizes and intervals: one number in
#'   (0, 1] (default 0.1).
#' @param b The smoothing constant of the TSB probability: one number in
#'   (0, 1] (default `a`).
#' @param type `"croston"` (default), `"sba"` or `"tsb"`.
#' @param h The periods ahead to forecast: one whole number from 1. Default `1`.
#' @return A list of class `crstn`: `fc` the forecast of the next `h`
#'   periods (flat); `fit` the in-sample one-step forecasts; `z` the last
#'   smoothed size, `p` the last smoothed interval (Croston, SBA) or `d`
#'   the last smoothed chance of demand (TSB); `mse` (`NA` when no period
#'   has a forecast); `type`, `a`, `b`.
#' @references
#' Croston, J. D. (1972). Forecasting and stock control for intermittent
#' demands. *Operational Research Quarterly* 23(3), 289-303.
#' \doi{10.1057/jors.1972.50}
#'
#' Syntetos, A. A. and Boylan, J. E. (2005). The accuracy of intermittent
#' demand estimates. *International Journal of Forecasting* 21(2), 303-314.
#' \doi{10.1016/j.ijforecast.2004.10.001}
#'
#' Teunter, R. H., Syntetos, A. A. and Babai, M. Z. (2011). Intermittent
#' demand: linking forecasting to inventory obsolescence. *European
#' Journal of Operational Research* 214(3), 606-615.
#' \doi{10.1016/j.ejor.2011.05.018}
#' @seealso [fcacc()] and [fcroll()] to score the forecasts.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' y <- c(0, 0, 3, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 4, 0, 0, 1, 0, 0, 0)
#' crstn(y, a = 0.2, type = "sba", h = 3)
#' crstn(y, a = 0.2, b = 0.1, type = "tsb")
#' @export
crstn <- function(y, a = 0.1, b = a, type = c("croston", "sba", "tsb"),
                  h = 1) {
  fn <- "crstn"
  y <- .cknum(y, "y", fn, scalar = FALSE, min = 0)
  a <- .cknum(a, "a", fn, positive = TRUE, max = 1)
  b <- .cknum(b, "b", fn, positive = TRUE, max = 1)
  type <- .ckarg(type, c("croston", "sba", "tsb"), "type", fn)
  h <- .cknum(h, "h", fn, min = 1, whole = TRUE)
  f <- which(y > 0)
  if (!length(f)) .ckstop(fn, "`y` must have at least one count above 0")
  n <- length(y)
  k <- f[1]
  z <- y[k]
  p <- k
  d <- 1 / k
  q <- 0
  fq <- function() {
    if (type == "tsb") d * z else (if (type == "sba") 1 - a / 2 else 1) *
      z / p
  }
  fit <- rep(NA_real_, n)
  if (k < n) {
    for (t in (k + 1):n) {
      fit[t] <- fq()
      q <- q + 1
      if (type == "tsb") d <- d + b * ((y[t] > 0) - d)
      if (y[t] > 0) {
        z <- z + a * (y[t] - z)
        if (type != "tsb") p <- p + a * (q - p)
        q <- 0
      }
    }
  }
  e <- y - fit
  structure(list(fc = rep(fq(), h), fit = fit, z = z,
                 p = if (type != "tsb") p, d = if (type == "tsb") d,
                 mse = if (k < n) mean(e^2, na.rm = TRUE) else NA_real_,
                 type = type, a = a, b = b),
            class = "crstn")
}

#' @export
print.crstn <- function(x, ...) {
  cat("crstn: ", x$type, " forecast ", format(x$fc[1], digits = 4),
      " a period (", length(x$fc), " ahead); a = ", format(x$a),
      if (x$type == "tsb") paste0(", b = ", format(x$b)),
      "; in-sample mse ", format(x$mse, digits = 4), "\n", sep = "")
  invisible(x)
}
