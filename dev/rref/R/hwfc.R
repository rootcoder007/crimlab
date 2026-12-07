# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Holt-Winters forecasts of calls and incidents, with intervals
#'
#' Exponential smoothing of a seasonal count series (calls per hour with a
#' daily or weekly cycle, incidents per week with a yearly one) by the
#' additive or multiplicative Holt-Winters method, with its smoothing
#' parameters fixed or chosen to minimise the one-step squared error, and
#' forecasts with prediction intervals. The recursion, its start values
#' and the intervals are those of [stats::HoltWinters()] and its `predict`
#' method; the parameters are searched by a Nelder-Mead simplex that this
#' package runs the same way in every language.
#'
#' @section Model and recursion:
#' Series \eqn{y_1, \dots, y_n}{y_1..y_n} with period \eqn{m} (`per`).
#' Additive form, for \eqn{t > m}:
#' \deqn{\begin{aligned} \hat y_t &= \ell_{t-1} + b_{t-1} + s_{t-m},\\
#'   \ell_t &= \alpha (y_t - s_{t-m}) + (1 - \alpha)(\ell_{t-1} +
#'   b_{t-1}),\\ b_t &= \beta(\ell_t - \ell_{t-1}) + (1 - \beta) b_{t-1},\\
#'   s_t &= \gamma (y_t - \ell_t) + (1 - \gamma) s_{t-m};
#'   \end{aligned}}{yhat_t = l_{t-1} + b_{t-1} + s_{t-m}; l_t = alpha (y_t
#'   - s_{t-m}) + (1 - alpha)(l_{t-1} + b_{t-1}); b_t = beta (l_t -
#'   l_{t-1}) + (1 - beta) b_{t-1}; s_t = gamma (y_t - l_t) + (1 - gamma)
#'   s_{t-m};}
#' multiplicative form: \eqn{\hat y_t = (\ell_{t-1} + b_{t-1}) s_{t-m}}{
#' yhat_t = (l_{t-1} + b_{t-1}) s_{t-m}}, with \eqn{y_t / s_{t-m}} and
#' \eqn{y_t / \ell_t}{y_t / l_t} in place of the differences. Without a trend
#' (`trend = FALSE`) \eqn{b \equiv 0}{b = 0}. Start values as
#' [stats::HoltWinters()] takes them: the classical decomposition
#' ([stats::decompose()]) of the first two periods gives the seasonal
#' figure \eqn{s_1, \dots, s_m}{s_1..s_m} and a centred moving-average
#' trend, whose least-squares line on \eqn{1, 2, \dots}{1, 2, ...} gives
#' \eqn{\ell_m}{l_m}
#' (intercept) and \eqn{b_m} (slope); the recursion runs from \eqn{t = m +
#' 1}. The criterion is \eqn{\mathrm{SSE} = \sum_{t>m} (y_t - \hat
#' y_t)^2}{SSE = sum_{t>m} (y_t - yhat_t)^2}.
#'
#' @section Estimation:
#' Parameters given as numbers in \[0, 1\] are fixed; those left `NULL` are
#' found by minimising the SSE over \eqn{(0, 1)}{(0, 1)} on the logit scale
#' with the Nelder-Mead simplex (reflection 1, expansion 2, contraction
#' 1/2, shrink 1/2; start at \eqn{(0.3, 0.1, 0.1)}, initial steps of 1 on
#' the logit scale; stop when the SSE values of the simplex differ by less
#' than \eqn{10^{-10}} relative, or after 2,000 evaluations, `conv` then
#' `FALSE`). The SSE surface can have several minima; [stats::HoltWinters()]
#' uses L-BFGS-B from the same start and may stop at a different one.
#'
#' @section Forecasts and intervals:
#' From the last level \eqn{a}, trend \eqn{b} and seasonal values the
#' forecast \eqn{h} steps ahead is \eqn{a + h b + s_{n-m+1+(h-1) \bmod m}}{a
#' + h b + s(h)} (times the seasonal value in the multiplicative form).
#' With \eqn{\hat\sigma^2}{sigma^2} the variance (denominator \eqn{n - m -
#' 1}) of the one-step errors and \eqn{\psi_j = \alpha(1 + j\beta) +
#' \gamma(1 - \alpha) 1\{j \bmod m = 0\}}{psi_j = alpha (1 + j beta) +
#' gamma (1 - alpha) 1(j mod m = 0)}, the additive interval is
#' \deqn{\hat y_{n+h} \pm z_{(1+\mathrm{level})/2}\, \hat\sigma \sqrt{1 +
#'   \sum_{j=1}^{h-1} \psi_j^2},}{yhat +- z sigma sqrt(1 + sum_{j<h}
#'   psi_j^2),}
#' as `predict.HoltWinters()` computes it (the variance of the additive
#' model in its error-correction form). The multiplicative form has no
#' such closed form (Hyndman and Athanasopoulos: "for a few ETS models,
#' there are no known formulas for prediction intervals", and their
#' software "uses simulated future sample paths and computes prediction
#' intervals from the percentiles of these simulated future paths"): its
#' limits are the
#' \eqn{(1 \mp \mathrm{level})/2}{(1 -+ level) / 2} quantiles (type 7) of
#' `nsim` paths simulated from the fitted recursion itself, each step's
#' value \eqn{y_{n+k} = (\ell + b) s + \hat\sigma z_k}{y = (l + b) s +
#' sigma z} with \eqn{z_k} independent standard normal (drawn with R's
#' generator from `seed`, path by path), the states then updated by the
#' recursion as for data. `predict.HoltWinters()` gives an approximation
#' there whose seasonal index is off by one place (it divides by the trend
#' coefficient where the season wraps), which is not reproduced. Both
#' intervals ignore the uncertainty of the estimated parameters and start
#' values and treat the errors as normal: for small counts, prefer
#' [nbreg()] or [sarfc()].
#'
#' @section Assumptions:
#' The smoothing recursion is taken as the model: one-step errors
#' independent, normal, with constant variance (additive form) and the
#' season of fixed length `per`. Counts of a few events an hour are not
#' normal; the intervals then misstate their level. Estimated parameters
#' and start values are treated as known.
#'
#' Errors: `nsim` not a whole number from 10 to 1e6; `seed` not a whole
#' number; `y` not finite numbers, or (multiplicative) with a 0; `per` not
#' a whole number from 2; fewer than \eqn{2m + 2} values; `h` not a whole
#' number from 1; `alpha` not in (0, 1], `beta`, `gamma` not in \[0, 1\];
#' `level` outside (0, 1).
#'
#' @inheritParams fcroll
#' @param per The period of the season (24 for hours in a day, 168 for
#'   hours in a week, 52 for weeks in a year): one whole number from 2.
#' @param type `"additive"` (the default) or `"multiplicative"`.
#' @param h The steps to forecast: one whole number from 1, for `hwfc()`.
#'   Default `per`.
#' @param alpha,beta,gamma `NULL` (estimated) or the smoothing parameter
#'   of the level, trend and season: one number in \[0, 1\] (`alpha` above 0).
#' @param trend `TRUE` (the default) for a trend term, `FALSE` without.
#' @param level The level of the prediction intervals. Default `0.95`.
#' @param nsim The simulated paths of the multiplicative intervals: one
#'   whole number from 10 to 1e6. Default `2000`.
#' @param seed The seed of those paths: one whole number (R's generator;
#'   the caller's random stream is left as it was). Default `42`.
#' @return A list of class `hwfc`: `fc`, a data frame (`h`, `fit`, `lo`,
#'   `hi`); `y`, the series; `fit` and `res`, the one-step forecasts and
#'   errors for \eqn{t =
#'   m + 1, \dots, n}{t = m + 1, ..., n}; `coef` (`a`, `b`, then the seasonal
#'   values `s1` to
#'   `sm`);
#'   `par` (`alpha`, `beta`, `gamma`); `sse`; `sigma2`; `conv`; `type`,
#'   `per`, `level`.
#' @references
#'   Winters, P. R. (1960). Forecasting sales by exponentially weighted
#'   moving averages. *Management Science*, 6(3), 324-342.
#'   \doi{10.1287/mnsc.6.3.324}
#'
#'   Hyndman, R. J. and Athanasopoulos, G. *Forecasting: Principles and
#'   Practice*, 3rd edition. OTexts. <https://otexts.com/fpp3/>, section
#'   "Forecasting with ETS models".
#'
#'   Holt, C. C. (2004). Forecasting seasonals and trends by exponentially
#'   weighted moving averages. *International Journal of Forecasting*,
#'   20(1), 5-10. \doi{10.1016/j.ijforecast.2003.09.015}
#' @seealso [fcacc()] to score forecasts, [fcroll()] to backtest them,
#'   [sarfc()] for seasonal ARIMA, [howprf()] for the weekly profile.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' hr <- 1:(24 * 21)
#' y <- 30 + 12 * sin(2 * pi * hr / 24) + rnorm(length(hr), 0, 3)
#' f <- hwfc(y, per = 24, h = 24)
#' f$par
#' head(f$fc)
#' @export
hwfc <- function(y, per, type = c("additive", "multiplicative"), h = per,
                 alpha = NULL, beta = NULL, gamma = NULL, trend = TRUE,
                 level = 0.95, nsim = 2000, seed = 42) {
  fn <- "hwfc"
  y <- as.vector(.cknum(y, "y", fn, scalar = FALSE))
  per <- .cknum(per, "per", fn, min = 2, whole = TRUE)
  type <- .ckmarg("type", fn)
  h <- .cknum(h, "h", fn, min = 1, whole = TRUE)
  fx <- .hwpar(list(alpha = alpha, beta = beta, gamma = gamma), trend, fn)
  .eblev(level, fn)
  nsim <- .cknum(nsim, "nsim", fn, min = 10, max = 1e6, whole = TRUE)
  seed <- .ckseed(seed, "seed", fn)
  if (length(y) < 2 * per + 2) {
    .ckstop(fn, "`y` must have at least 2 `per` + 2 = %d values", 2 * per + 2)
  }
  mult <- type == "multiplicative"
  if (mult && any(y == 0)) {
    .ckstop(fn, "`y` must have no 0 for the multiplicative form")
  }
  st <- .hwstart(y, per, mult)
  e <- .hwest(y, per, fx, st, mult, trend)
  p <- e$p
  conv <- e$conv
  r <- .hwrun(y, per, p, st, mult, trend)
  fc <- .hwpred(r, p, per, h, mult, trend, level, nsim, seed)
  structure(list(fc = fc, y = y, fit = r$fit, res = r$res,
                 coef = c(a = r$a, b = r$b,
                          stats::setNames(r$s, paste0("s", seq_len(per)))),
                 par = c(alpha = p[1L], beta = p[2L], gamma = p[3L]),
                 sse = r$sse, sigma2 = stats::var(r$res), conv = conv,
                 type = type, per = per, level = level), class = "hwfc")
}

#' @export
print.hwfc <- function(x, ...) {
  cat("hwfc: ", x[["type"]], " Holt-Winters, period ", x[["per"]],
      "; alpha ", format(x$par[[1L]], digits = 4), ", beta ",
      format(x$par[[2L]], digits = 4), ", gamma ",
      format(x$par[[3L]], digits = 4), "; SSE ", format(x[["sse"]],
                                                         digits = 6),
      if (!x[["conv"]]) " (the search did not converge)", "\n", sep = "")
  print(utils::head(x[["fc"]], 10L), row.names = FALSE)
  invisible(x)
}

#' The fixed smoothing parameters checked; trend = FALSE fixes beta at 0.
#' @noRd
.hwpar <- function(fx, trend, fn) {
  for (k in names(fx)) {
    if (!is.null(fx[[k]])) fx[[k]] <- .cknum(fx[[k]], k, fn, min = 0, max = 1)
  }
  if (!is.null(fx$alpha) && fx$alpha == 0) {
    .ckstop(fn, "`alpha` must be above 0")
  }
  if (!is.logical(trend) || length(trend) != 1L || is.na(trend)) {
    .ckstop(fn, "`trend` must be TRUE or FALSE")
  }
  if (!trend) fx$beta <- 0
  fx
}

#' The parameters: fixed ones as given, the others by Nelder-Mead.
#' @noRd
.hwest <- function(y, per, fx, st, mult, trend) {
  free <- vapply(fx, is.null, NA)
  dflt <- c(alpha = 0.3, beta = 0.1, gamma = 0.1)
  p <- vapply(names(dflt), function(k) {
    if (is.null(fx[[k]])) dflt[[k]] else fx[[k]]
  }, 0)
  p <- unname(p)
  if (!any(free)) return(list(p = p, conv = TRUE))
  obj <- function(z) {
    q <- p
    q[free] <- 1 / (1 + exp(-z))
    .hwrun(y, per, q, st, mult, trend)$sse
  }
  o <- .nmin(obj, log(p[free] / (1 - p[free])))
  p[free] <- 1 / (1 + exp(-o$par))
  list(p = p, conv = o$conv)
}

#' Start values of stats::HoltWinters(): decomposition of the first two
#' periods; the level and trend from the line through the moving average.
#' @noRd
.hwstart <- function(y, f, mult) {
  x <- y[seq_len(2 * f)]
  w <- if (f %% 2 == 0) c(0.5, rep(1, f - 1), 0.5) / f else rep(1, f) / f
  nf <- length(w)
  o <- nf %/% 2
  l <- length(x)
  tr <- rep(NA_real_, l)
  for (i in seq_len(l)) {
    j <- i + o - (seq_len(nf) - 1)
    if (all(j >= 1 & j <= l)) tr[i] <- sum(w * x[j])
  }
  se <- if (mult) x / tr else x - tr
  fig <- vapply(seq_len(f), function(i) mean(se[c(i, i + f)], na.rm = TRUE),
                0)
  fig <- if (mult) fig / mean(fig) else fig - mean(fig)
  d <- tr[!is.na(tr)]
  k <- seq_along(d)
  b <- sum((k - mean(k)) * (d - mean(d))) / sum((k - mean(k))^2)
  list(l = mean(d) - b * mean(k), b = b, s = fig)
}

#' The recursion of stats' C_HoltWinters from t = f + 1: one-step
#' forecasts, errors, SSE and the final level, trend and seasons.
#' @noRd
.hwrun <- function(y, f, p, st, mult, trend) {
  n <- length(y)
  a <- p[1L]
  bt <- p[2L]
  g <- p[3L]
  lv <- st$l
  b <- if (trend) st$b else 0
  s <- st$s
  fit <- numeric(n - f)
  for (t in (f + 1):n) {
    sm <- s[t - f]
    xh <- if (mult) (lv + b) * sm else lv + b + sm
    fit[t - f] <- xh
    l1 <- if (mult) a * (y[t] / sm) + (1 - a) * (lv + b) else
      a * (y[t] - sm) + (1 - a) * (lv + b)
    if (trend) b <- bt * (l1 - lv) + (1 - bt) * b
    s[t] <- if (mult) g * (y[t] / l1) + (1 - g) * sm else
      g * (y[t] - l1) + (1 - g) * sm
    lv <- l1
  }
  res <- y[(f + 1):n] - fit
  list(fit = fit, res = res, sse = sum(res^2), a = lv, b = b,
       s = s[(n - f + 1):n])
}

#' Forecasts and intervals as predict.HoltWinters().
#' @noRd
.hwpred <- function(r, p, f, h, mult, trend, level, nsim = 2000,
                    seed = 42) {
  hh <- seq_len(h)
  sv <- r$s[(hh - 1) %% f + 1]
  fit <- r$a + if (trend) hh * r$b else 0
  fit <- if (mult) fit * sv else fit + sv
  s2 <- stats::var(r$res)
  if (mult) {
    q <- .clseed(seed, .hwsim(r, p, f, h, trend, sqrt(s2), nsim, level))
    return(data.frame(h = hh, fit = fit, lo = q[1L, ], hi = q[2L, ]))
  }
  psi <- function(j) {
    p[1L] * (1 + j * p[2L]) + (j %% f == 0) * p[3L] * (1 - p[1L])
  }
  v <- vapply(hh, function(k) {
    s2 * (1 + if (k > 1) sum(psi(seq_len(k - 1))^2) else 0)
  }, 0)
  z <- stats::qnorm((1 + level) / 2)
  data.frame(h = hh, fit = fit, lo = fit - z * sqrt(v), hi = fit + z * sqrt(v))
}

#' Limits of the multiplicative form from nsim simulated paths of the
#' fitted recursion with normal one-step errors of sd sg: quantiles (type
#' 7) at (1 - level) / 2 and (1 + level) / 2 for each step; normals drawn
#' path by path, step by step.
#' @noRd
.hwsim <- function(r, p, f, h, trend, sg, nsim, level) {
  z <- matrix(stats::rnorm(nsim * h), nsim, h, byrow = TRUE)
  y <- matrix(0, nsim, h)
  for (j in seq_len(nsim)) {
    lv <- r$a
    b <- r$b
    s <- r$s
    for (k in seq_len(h)) {
      i <- (k - 1) %% f + 1
      sm <- s[i]
      yy <- (lv + b) * sm + sg * z[j, k]
      y[j, k] <- yy
      l1 <- p[1L] * (yy / sm) + (1 - p[1L]) * (lv + b)
      if (trend) b <- p[2L] * (l1 - lv) + (1 - p[2L]) * b
      s[i] <- p[3L] * (yy / l1) + (1 - p[3L]) * sm
      lv <- l1
    }
  }
  a <- (1 - level) / 2
  apply(y, 2, stats::quantile, probs = c(a, 1 - a), type = 7, names = FALSE)
}

#' Nelder-Mead minimisation of f from z0 (unit steps), deterministic.
#' @noRd
.nmin <- function(f, z0, tol = 1e-10, maxf = 2000) {
  k <- length(z0)
  sx <- matrix(z0, k + 1L, k, byrow = TRUE)
  for (i in seq_len(k)) sx[i + 1L, i] <- sx[i + 1L, i] + 1
  fv <- apply(sx, 1, f)
  ne <- k + 1
  repeat {
    o <- order(fv)
    sx <- sx[o, , drop = FALSE]
    fv <- fv[o]
    if (abs(fv[k + 1L] - fv[1L]) <= tol * (abs(fv[1L]) + tol)) {
      return(list(par = sx[1L, ], val = fv[1L], conv = TRUE))
    }
    if (ne >= maxf) return(list(par = sx[1L, ], val = fv[1L], conv = FALSE))
    cen <- colMeans(sx[seq_len(k), , drop = FALSE])
    xr <- cen + (cen - sx[k + 1L, ])
    fr <- f(xr)
    ne <- ne + 1
    if (fr < fv[1L]) {
      xe <- cen + 2 * (cen - sx[k + 1L, ])
      fe <- f(xe)
      ne <- ne + 1
      if (fe < fr) {
        sx[k + 1L, ] <- xe
        fv[k + 1L] <- fe
      } else {
        sx[k + 1L, ] <- xr
        fv[k + 1L] <- fr
      }
    } else if (fr < fv[k]) {
      sx[k + 1L, ] <- xr
      fv[k + 1L] <- fr
    } else {
      xc <- if (fr < fv[k + 1L]) cen + 0.5 * (xr - cen) else
        cen + 0.5 * (sx[k + 1L, ] - cen)
      fc <- f(xc)
      ne <- ne + 1
      if (fc < min(fr, fv[k + 1L])) {
        sx[k + 1L, ] <- xc
        fv[k + 1L] <- fc
      } else {
        for (i in 2:(k + 1L)) {
          sx[i, ] <- sx[1L, ] + 0.5 * (sx[i, ] - sx[1L, ])
          fv[i] <- f(sx[i, ])
        }
        ne <- ne + k
      }
    }
  }
}
