# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Exponential smoothing state-space models with automatic selection
#'
#' Fits the innovations state-space forms of exponential smoothing,
#' ETS(error, trend, season) with additive or multiplicative errors, no,
#' additive or damped trend and no, additive or multiplicative season, by
#' maximum likelihood, and picks the model with the least information
#' criterion, as in the automatic procedure of Hyndman and Khandakar
#' (2008); forecasts with simulated prediction intervals.
#'
#' @section Setting and notation:
#' Series \eqn{y_1, \dots, y_n}{y_1..y_n}, season length \eqn{m};
#' states level \eqn{\ell_t}{l_t}, trend \eqn{b_t}, seasonal
#' \eqn{s_t}; smoothing parameters \eqn{\alpha, \beta, \gamma}{alpha,
#' beta, gamma}, damping \eqn{\phi}{phi} (1 without damping). Write
#' \eqn{B = \ell_{t-1} + \phi b_{t-1}}{B = l_(t-1) + phi b_(t-1)}
#' (\eqn{\ell_{t-1}}{l_(t-1)} without trend), \eqn{S = s_{t-m}}{S =
#' s_(t-m)}.
#'
#' @section Estimator:
#' One-step forecast \eqn{\mu_t = B}{mu_t = B}, \eqn{B + S} or \eqn{BS}
#' (no, additive, multiplicative season). Additive error:
#' \eqn{\varepsilon_t = y_t - \mu_t}{e_t = y_t - mu_t}; multiplicative:
#' \eqn{\varepsilon_t = (y_t - \mu_t)/\mu_t}{e_t = (y_t - mu_t) / mu_t}.
#' With \eqn{r_t = 1}{r_t = 1} (additive error) or \eqn{\mu_t}{mu_t}
#' (multiplicative error) and, for the level, \eqn{q_t = 1}, \eqn{1} or
#' \eqn{1/S} (season none, additive, multiplicative) under an additive
#' error and \eqn{B}, \eqn{B + S}, \eqn{B} under a multiplicative one,
#' the updates are (Hyndman et al. 2008, Table 2.3)
#' \deqn{\ell_t = B + \alpha q_t \varepsilon_t,\quad b_t = \phi b_{t-1} +
#'   \beta q_t \varepsilon_t,}{l_t = B + alpha q_t e_t, b_t = phi b_(t-1) +
#'   beta q_t e_t,}
#' and \eqn{s_t = S + \gamma\varepsilon_t}{s_t = S + gamma e_t} (A,
#' additive season), \eqn{S + \gamma\varepsilon_t/B}{S + gamma e_t / B}
#' (A, multiplicative season), \eqn{S + \gamma(B + S)\varepsilon_t}{S +
#' gamma (B + S) e_t} (M, additive season), \eqn{S(1 +
#' \gamma\varepsilon_t)}{S (1 + gamma e_t)} (M, multiplicative season).
#' The Gaussian log-likelihood with \eqn{\hat\sigma^2 = \sum
#' \varepsilon_t^2/n}{s2 = sum e_t^2 / n} profiled out is
#' \deqn{-2\ell = n\log(2\pi\hat\sigma^2) + n + 2\sum_t \log|r_t|,}{-2 loglik
#'   = n log(2 pi s2) + n + 2 sum log |r_t|,}
#' maximised over the smoothing parameters, \eqn{\phi}{phi} and the
#' starting level and trend; with \eqn{k} the number of those, plus
#' \eqn{m - 1} for the seasonal starts and one for \eqn{\sigma^2}{sigma^2},
#' \eqn{AIC = -2\ell + 2k}{AIC = -2 loglik + 2 k},
#' \eqn{AICc = AIC + 2k(k+1)/(n-k-1)}{AICc = AIC + 2 k (k + 1) / (n - k -
#' 1)}, \eqn{BIC = -2\ell + k\log n}{BIC = -2 loglik + k log(n)}.
#'
#' @section Algorithm:
#' Starting states: with a season, the classical decomposition of the
#' first two seasons that `hwfc()` uses (the seasonal starts are kept
#' fixed, normalised to sum 0 or average 1); without, the level and trend
#' of a least-squares line through the first \eqn{\min(10, n)}{min(10,
#' n)} values (the level their mean without a trend). The smoothing
#' parameters are mapped to the usual region
#' \eqn{0 < \alpha < 1}{0 < alpha < 1}, \eqn{0 < \beta < \alpha}{0 < beta
#' < alpha}, \eqn{0 < \gamma < 1 - \alpha}{0 < gamma < 1 - alpha},
#' \eqn{0.8 \le \phi \le 0.98}{0.8 <= phi <= 0.98} by logistic
#' transforms and, with the starting level and trend, optimised by the
#' Nelder-Mead search of `hwfc()` (deterministic, tolerance
#' \eqn{10^{-10}}, at most 2000 evaluations). A model whose recursion
#' gives a non-positive \eqn{\mu_t}{mu_t} or level under a multiplicative
#' component scores \eqn{+\infty}{Inf}. Candidates: every combination of
#' error A/M, trend N/A/Ad and season N/A/M (season only when \eqn{m > 1}
#' and \eqn{n \ge 2m}{n >= 2 m}), less the additive-error
#' multiplicative-season models (numerically unstable, as Hyndman and
#' Khandakar exclude them) and, for series with a value \eqn{\le 0}{<= 0},
#' every multiplicative one. Forecasts: the mean path with
#' \eqn{\varepsilon = 0}{e = 0} (the exact mean for additive models, the
#' usual point forecast otherwise) and intervals from `nsim` simulated
#' paths with normal innovations of variance \eqn{\hat\sigma^2}{s2}
#' drawn from the package generator ([cunif()], from `seed`).
#'
#' @section Assumptions:
#' Independent Gaussian innovations of constant variance (relative to the
#' level for multiplicative errors); a stable season of known length.
#' The information criteria compare models fitted to the same data; the
#' choice is a point estimate and its uncertainty is not in the intervals.
#'
#' @section Relation to other software:
#' The model family, recursions, likelihood and selection of
#' `forecast::ets()`; `forecast::ets()` also optimises the seasonal
#' starts and uses its own starting heuristics, so its estimates and
#' sometimes its choice can differ. The Holt-Winters model fitted by
#' least squares is `hwfc()`.
#'
#' @param y The series, oldest first: finite numbers, at least 4.
#' @param per The season length: one whole number from 1 (1: no season).
#'   Default `1`.
#' @param model `"ZZZ"` (default: choose every letter) or three letters,
#'   each of error `A`/`M`/`Z`, trend `N`/`A`/`Z` and season `N`/`A`/`M`/`Z`
#'   (`Z` chooses).
#' @param damped `NULL` (both), `TRUE` or `FALSE`: whether the trend is
#'   damped (only with a trend).
#' @param ic `"aicc"` (default), `"aic"` or `"bic"`.
#' @param h The steps to forecast: one whole number from 1. Default `10`.
#' @param level The level of the prediction intervals: one number in (0,
#'   1). Default `0.95`.
#' @param nsim The simulated paths for the intervals: one whole number
#'   from 10. Default `1000`.
#' @param seed `NULL` (drawn) or the seed of the simulated paths.
#' @return A list of class `etsfit`: `model` the chosen name (as
#'   `"ETS(A,Ad,N)"`); `par` (`alpha`, `beta`, `gamma`, `phi`, `NA` where
#'   absent); `init` (`l`, `b`, then the seasonal starts); `fit`, `res`
#'   the one-step forecasts and innovations; `sigma2`; `loglik`, `aic`,
#'   `aicc`, `bic`, `k`; `tab` the criteria of every candidate fitted;
#'   `fc`, a data frame (`h`, `mean`, `lo`, `hi`); `y`, `per`, `level`,
#'   `seed`, `ic`.
#' @references
#' Hyndman, R. J. and Khandakar, Y. (2008). Automatic time series
#' forecasting: the forecast package for R. *Journal of Statistical
#' Software* 27(3), 1-22. \doi{10.18637/jss.v027.i03}
#'
#' Hyndman, R. J., Koehler, A. B., Ord, J. K. and Snyder, R. D. (2008).
#' *Forecasting with Exponential Smoothing: The State Space Approach*.
#' Springer, Berlin. Chapter 2 (Table 2.3) and Chapter 5.
#' \doi{10.1007/978-3-540-71918-2}
#'
#' Hyndman, R. J., Koehler, A. B., Snyder, R. D. and Grose, S. (2002). A
#' state space framework for automatic forecasting using exponential
#' smoothing methods. *International Journal of Forecasting* 18(3),
#' 439-454. \doi{10.1016/S0169-2070(01)00110-8}
#' @seealso [hwfc()], [fcacc()], [fcroll()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' y <- 50 + 0.4 * (1:72) + 8 * sin(2 * pi * (1:72) / 12) + rnorm(72, 0, 2)
#' e <- etsfit(y, per = 12, h = 12, nsim = 200, seed = 1)
#' e
#' plot(e)
#' @export
etsfit <- function(y, per = 1, model = "ZZZ", damped = NULL,
                   ic = c("aicc", "aic", "bic"), h = 10, level = 0.95,
                   nsim = 1000, seed = NULL) {
  fn <- "etsfit"
  y <- .cknum(y, "y", fn, scalar = FALSE)
  .etsfit2(y, per, model, damped, ic, h, level, nsim, seed, fn)
}

#' @export
print.etsfit <- function(x, ...) {
  cat("etsfit: ", x$model, " chosen by ", x$ic, " among ", nrow(x$tab),
      " models; sigma2 = ", format(x$sigma2, digits = 4), "\n", sep = "")
  p <- x$par[!is.na(x$par)]
  cat(paste(names(p), format(p, digits = 4), sep = " = ",
            collapse = ", "), "\n")
  print(format(utils::head(x$fc, 6L), digits = 4), row.names = FALSE)
  invisible(x)
}

#' @rdname etsfit
#' @param pal A palette name for the colours, for `plot.etsfit()`.
#'   `NULL` (the default) is the session palette.
#' @param ... Graphical parameters passed to `plot()`, for `plot.etsfit()`.
#' @param x An `etsfit` result.
#' @param main The title (default the model name).
#' @param col Three colours: data, fit and forecast.
#'   `NULL` (the default) takes them from `pal`.
#' @details `plot()` draws the series with the one-step fit and the
#'   forecasts with their interval shaded; it returns the forecasts.
#' @export
plot.etsfit <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "etsfit", c("fc", "y"))
  fn <- "etsfit"
  f <- x[["fc"]]
  n <- length(x$y)
  cl <- .pcols(3L, col, pal, fn)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  tf <- n + f$h
  graphics::plot(c(1, max(tf)), range(x$y, f$lo, f$hi, na.rm = TRUE),
                 type = "n", xlab = "Time", ylab = "Value", ...)
  graphics::polygon(c(tf, rev(tf)), c(f$lo, rev(f$hi)), border = NA,
                    col = grDevices::adjustcolor(cl[3], alpha.f = 0.25))
  graphics::lines(seq_len(n), x$y, col = cl[1])
  graphics::lines(seq_len(n), x$fit, col = cl[2], lty = 2)
  graphics::lines(tf, f$mean, col = cl[3], lwd = 2)
  graphics::title(main = .pmain(main, x$model, fn), font.main = 2,
                  cex.main = 1.05)
  invisible(f)
}

#' etsfit() from here on, split off to keep it short.
#' @noRd
.etsfit2 <- function(y, per, model, damped, ic, h, level, nsim, seed, fn) {
  n <- length(y)
  if (n < 4L) .ckstop(fn, "`y` must have at least 4 values")
  per <- .cknum(per, "per", fn, min = 1, whole = TRUE)
  ok <- is.character(model) && length(model) == 1L && nchar(model) == 3L
  ch <- if (ok) {
    strsplit(toupper(model), "", fixed = TRUE)[[1]]
  } else {
    character(3)
  }
  if (!ok || !ch[1] %in% c("A", "M", "Z") || !ch[2] %in% c("N", "A", "Z") ||
      !ch[3] %in% c("N", "A", "M", "Z")) {
    .ckstop(fn, paste("`model` must be three letters: error A, M or Z;",
                      "trend N, A or Z; season N, A, M or Z"))
  }
  if (!is.null(damped)) damped <- .ckflag(damped, "damped", fn)
  ic <- .ckarg(ic, c("aicc", "aic", "bic"), "ic", fn)
  h <- .cknum(h, "h", fn, min = 1, whole = TRUE)
  level <- .cknum(level, "level", fn, positive = TRUE, max = 1)
  if (level >= 1) .ckstop(fn, "`level` must be below 1")
  nsim <- .cknum(nsim, "nsim", fn, min = 10, whole = TRUE)
  seed <- .xpseed(seed, fn)
  cand <- .etscand(ch, damped, per, n, all(y > 0))
  if (!nrow(cand)) {
    .ckstop(fn, paste("no model fits: a multiplicative part needs `y` > 0",
                      "and a season needs `per` > 1 and 2 * `per` values"))
  }
  fits <- lapply(seq_len(nrow(cand)), function(i) {
    .etsfit1(y, per, cand$e[i], cand$t[i], cand$d[i], cand$s[i])
  })
  tab <- data.frame(model = vapply(fits, `[[`, "", "model"),
                    loglik = vapply(fits, `[[`, 0, "loglik"),
                    aic = vapply(fits, `[[`, 0, "aic"),
                    aicc = vapply(fits, `[[`, 0, "aicc"),
                    bic = vapply(fits, `[[`, 0, "bic"),
                    stringsAsFactors = FALSE)
  if (!any(is.finite(tab[[ic]]))) {
    .ckstop(fn, "no candidate model could be fitted to `y`")
  }
  b <- fits[[which.min(tab[[ic]])]]
  b$fc <- .etsfc(b, h, level, nsim, seed)
  b$tab <- tab
  b$y <- y
  b$per <- per
  b$level <- level
  b$seed <- seed
  b$ic <- ic
  structure(b, class = "etsfit")
}

#' The candidate models: a data frame of error, trend, damped, season.
#' @noRd
.etscand <- function(ch, damped, per, n, pos) {
  es <- if (ch[1] == "Z") c("A", "M") else ch[1]
  tr <- data.frame(t = c("N", "A", "A"), d = c(FALSE, FALSE, TRUE),
                   stringsAsFactors = FALSE)
  if (ch[2] != "Z") tr <- tr[tr$t == ch[2], , drop = FALSE]
  if (!is.null(damped)) {
    tr <- tr[if (damped) tr$d else !tr$d, , drop = FALSE]
  }
  canseas <- per > 1 && n >= 2 * per
  ss <- if (ch[3] == "Z") c("N", if (canseas) c("A", "M")) else
    if (ch[3] == "N" || canseas) ch[3] else character(0)
  g <- expand.grid(e = es, k = seq_len(nrow(tr)), s = ss,
                   stringsAsFactors = FALSE)
  g <- data.frame(e = g$e, t = tr$t[g$k], d = tr$d[g$k], s = g$s,
                  stringsAsFactors = FALSE)
  keep <- !(g$e == "A" & g$s == "M") &
    (pos | (g$e != "M" & g$s != "M"))
  g[keep, , drop = FALSE]
}

#' The ETS recursion from time 0 states: fit, innovations, -2 loglik.
#' p = c(alpha, beta, gamma, phi); s0 the m seasonal starts.
#' @noRd
.etsrun <- function(y, m, e, t, s, p, l0, b0, s0) {
  n <- length(y)
  a <- p[1]
  bt <- p[2]
  g <- p[3]
  ph <- if (t == "N") 0 else p[4]
  l <- l0
  b <- if (t == "N") 0 else b0
  sv <- s0
  fit <- res <- numeric(n)
  lr <- 0
  for (i in seq_len(n)) {
    j <- (i - 1) %% m + 1
    bb <- l + ph * b
    sm <- if (s == "N") 0 else sv[j]
    mu <- if (s == "M") bb * sm else bb + sm
    mul <- e == "M" || s == "M"
    if (!is.finite(mu) || (mul && (mu <= 0 || bb <= 0))) {
      return(list(m2l = Inf))
    }
    ep <- if (e == "A") y[i] - mu else (y[i] - mu) / mu
    # .etscand() never pairs additive errors with a multiplicative season
    q <- if (e == "A") 1 else
      (if (s == "A") bb + sm else bb)
    fit[i] <- mu
    res[i] <- ep
    if (e == "M") lr <- lr + log(abs(mu))
    l <- bb + a * q * ep
    if (t != "N") b <- ph * b + bt * q * ep
    if (s == "A") sv[j] <- sm + g * (if (e == "A") ep else (bb + sm) * ep)
    if (s == "M") {
      sv[j] <- sm * (1 + g * ep)
    }
  }
  s2 <- max(sum(res^2) / n, 1e-300)
  list(m2l = n * log(2 * pi * s2) + n + 2 * lr, fit = fit, res = res,
       s2 = s2, l = l, b = b, s = sv)
}

#' Fit one ETS model by maximum likelihood.
#' @noRd
.etsfit1 <- function(y, m, e, t, d, s) {
  n <- length(y)
  mm <- if (s == "N") 1 else m
  st <- .etsini(y, m, t, s)
  l0 <- st$l
  b0 <- st$b
  s0 <- st$s
  unp <- function(z) .etsunp(z, t, s, d, sc)
  # note: the starting states enter the search scaled by sc
  sc <- max(abs(y)) + 1
  z0 <- c(stats::qlogis(0.2), if (t != "N") stats::qlogis(0.25),
          if (s != "N") stats::qlogis(0.1), if (d) 0, l0 / sc,
          if (t != "N") b0 / sc)
  obj <- function(z) {
    u <- unp(z)
    .etsrun(y, mm, e, t, s, u$p, u$l0, u$b0, s0)$m2l
  }
  o <- .nmin(obj, z0)
  z <- o$par
  nz <- length(z)
  u <- unp(z)
  r <- .etsrun(y, mm, e, t, s, u$p, u$l0, u$b0, s0)
  k <- nz + (if (s != "N") m - 1 else 0) + 1
  nm <- sprintf("ETS(%s,%s%s,%s)", e, t, if (d) "d" else "", s)
  m2l <- r$m2l
  aic <- m2l + 2 * k
  list(model = nm, e = e, t = t, d = d, s = s, m = mm,
       par = stats::setNames(u$p, c("alpha", "beta", "gamma", "phi")),
       init = c(l = u$l0, b = if (t != "N") u$b0 else NA_real_,
                if (s != "N") stats::setNames(s0, paste0("s", seq_len(m)))),
       fit = r$fit, res = r$res, sigma2 = r$s2, loglik = -m2l / 2,
       aic = aic, aicc = if (n - k - 1 > 0) aic + 2 * k * (k + 1) /
         (n - k - 1) else Inf,
       bic = m2l + k * log(n), k = k, conv = o$conv,
       last = list(l = r$l, b = r$b, s = r$s))
}

#' One step of the recursion from states st with innovation ep: list of
#' the value and the new states.
#' @noRd
.etsstep <- function(f, st, j, ep) {
  ph <- if (f$t == "N") 0 else f$par[["phi"]]
  bb <- st$l + ph * st$b
  sm <- if (f$s == "N") 0 else st$s[j]
  mu <- if (f$s == "M") bb * sm else bb + sm
  yv <- if (f$e == "A") mu + ep else mu * (1 + ep)
  q <- if (f$e == "A") 1 else
    (if (f$s == "A") bb + sm else bb)
  st$l <- bb + f$par[["alpha"]] * q * ep
  if (f$t != "N") st$b <- ph * st$b + f$par[["beta"]] * q * ep
  g <- f$par[["gamma"]]
  if (f$s == "A") st$s[j] <- sm + g * (if (f$e == "A") ep else (bb + sm) * ep)
  if (f$s == "M") {
    st$s[j] <- sm * (1 + g * ep)
  }
  list(y = yv, st = st)
}

#' Mean forecasts and simulated intervals.
#' @noRd
.etsfc <- function(f, h, level, nsim, seed) {
  n <- length(f$fit)
  js <- (n + seq_len(h) - 1) %% f$m + 1
  st <- f$last
  mn <- numeric(h)
  for (i in seq_len(h)) {
    r <- .etsstep(f, st, js[i], 0)
    mn[i] <- r$y
    st <- r$st
  }
  u <- cunif(nsim * h, seed)
  z <- stats::qnorm(u) * sqrt(f$sigma2)
  sim <- matrix(NA_real_, nsim, h)
  for (k in seq_len(nsim)) {
    st <- f$last
    for (i in seq_len(h)) {
      r <- .etsstep(f, st, js[i], z[(k - 1) * h + i])
      sim[k, i] <- r$y
      st <- r$st
    }
  }
  a <- (1 - level) / 2
  q <- apply(sim, 2, stats::quantile, probs = c(a, 1 - a), type = 7,
             names = FALSE, na.rm = TRUE)
  data.frame(h = seq_len(h), mean = mn, lo = q[1, ], hi = q[2, ])
}

#' The starting states of .etsfit1(): by .hwstart() with a season, else a
#' line through the first ten values (their mean without a trend).
#' @noRd
.etsini <- function(y, m, t, s) {
  if (s != "N") {
    return(.hwstart(y, m, s == "M"))
  }
  k <- seq_len(min(10L, length(y)))
  cf <- stats::coef(stats::lm.fit(cbind(1, k), y[k]))
  list(l = if (t == "N") mean(y[k]) else cf[[1]], b = cf[[2]], s = 0)
}

#' The parameters of .etsfit1() from the search's free values z: alpha,
#' then beta, gamma and phi as the model has them, then the starting
#' level and trend (scaled by sc).
#' @noRd
.etsunp <- function(z, t, s, d, sc) {
  lg <- function(v) 1 / (1 + exp(-v))
  a <- lg(z[1])
  ib <- 1 + (t != "N")
  ig <- ib + (s != "N")
  ip <- ig + d
  bt <- if (t != "N") a * lg(z[ib]) else NA_real_
  g <- if (s != "N") (1 - a) * lg(z[ig]) else NA_real_
  ph <- if (d) {
    0.8 + 0.18 * lg(z[ip])
  } else if (t != "N") {
    1
  } else {
    NA_real_
  }
  i <- ip + 1
  list(p = c(a, bt, g, ph), l0 = z[i] * sc,
       b0 = if (t != "N") z[i + 1] * sc else 0)
}
