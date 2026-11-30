# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

#' Generalised Pareto and extreme-value fits with return levels
#'
#' Maximum likelihood fit of the generalised Pareto distribution (GPD) to
#' the excesses of a series over a threshold (peaks over threshold), or of
#' the generalised extreme-value distribution (GEV) to block maxima, with
#' standard errors and return levels: the extreme-value models used for
#' traffic conflicts (the shortest times to collision, as negated values),
#' the largest daily counts of calls or collisions, or response delays.
#'
#' @section Models:
#' GPD (Coles 2001, section 4.3, eq. 4.10): \eqn{k} excesses \eqn{y_i =
#' x_i - u} of the \eqn{x_i > u}, scale \eqn{\sigma > 0}{sigma > 0}, shape
#' \eqn{\xi}{xi},
#' \deqn{\ell(\sigma,\xi) = -k\log\sigma - (1 + 1/\xi)\sum_i \log(1 + \xi
#'   y_i/\sigma),}{l = -k log(sigma) - (1 + 1 / xi) sum log(1 + xi y /
#'   sigma),}
#' with \eqn{1 + \xi y_i/\sigma > 0}{1 + xi y_i/sigma > 0}; at \eqn{\xi = 0}{xi
#' = 0} the exponential
#' \eqn{-k\log\sigma - \sum y_i/\sigma}{-k logsigma - sum y_i/sigma}. GEV
#' (Coles 2001, section 3.3.2,
#' eq. 3.7, 3.9): \eqn{m} maxima, \eqn{z_i = (x_i - \mu)/\sigma}{z_i = (x_i -
#' mu)/sigma},
#' \deqn{\ell = -m\log\sigma - (1 + 1/\xi)\sum_i\log(1 + \xi z_i) -
#'   \sum_i (1 + \xi z_i)^{-1/\xi},}{l = -m log(sigma) - (1 + 1 / xi) sum
#'   log(1 + xi z) - sum (1 + xi z)^(-1 / xi),}
#' and at \eqn{\xi = 0}{xi = 0} the Gumbel \eqn{-m\log\sigma - \sum z_i - \sum
#' e^{-z_i}}{-m logsigma - sum z_i - sum e^(-z_i)}. The code uses the \eqn{\xi
#' = 0}{xi = 0} forms when
#' \eqn{|\xi| < 10^{-6}}{|xi| < 10^(-6)}.
#'
#' @section Return levels and variances:
#' GEV: the level exceeded with probability \eqn{p = 1/T} per block,
#' \eqn{z_p = \mu - \frac{\sigma}{\xi}[1 - y_p^{-\xi}]}{z_p = mu - (sigma) /
#' (xi)[1 - y_p^(-xi)]}, \eqn{y_p =
#' -\log(1 - p)}{y_p = -log(1 - p)} (\eqn{\mu - \sigma\log y_p}{mu - sigma log
#' y_p} at \eqn{\xi = 0}{xi = 0}; eq. 3.10).
#' GPD: the level exceeded once in \eqn{T} observations, \eqn{x_T = u +
#' \frac{\sigma}{\xi}[(T\zeta_u)^\xi - 1]}{x_T = u + (sigma) /
#' (xi)[(Tzeta_u)^xi - 1]} with \eqn{\zeta_u = k/n}{zeta_u = k/n}
#' (eq. 4.13; \eqn{u + \sigma\log(T\zeta_u)}{u + sigma log(Tzeta_u)} at
#' \eqn{\xi = 0}{xi = 0}, eq.
#' 4.14), with \eqn{\mathrm{Var}(\hat\zeta_u) = \hat\zeta_u(1 -
#' \hat\zeta_u)/n}{Var(zeta_hat_u) = zeta_hat_u(1 - zeta_hat_u)/n} added as an
#' independent component (section 4.3.3).
#' Variances: the inverse of
#' the observed information, a central-difference Hessian of
#' \eqn{-\ell}{-l} at the estimate (steps \eqn{10^{-4}\max(1,
#' |\theta_j|)}{10^(-4)max(1, |theta_j|)}),
#' on the scale \eqn{(\mu, \sigma, \xi)}{(mu, sigma, xi)}; return-level
#' standard errors by
#' the delta method \eqn{\mathrm{Var}(\hat z) \approx \nabla z^\top V
#' \nabla z}{Var(z) = grad' V grad} (eq. 3.11 and 4.15) with the analytic
#' gradient printed there; at \eqn{\xi = 0}{xi = 0} its \eqn{\xi}{xi} component
#' is
#' the limit \eqn{\sigma(\log y_p)^2/2}{sigma log(yp)^2 / 2} (GEV) or
#' \eqn{\sigma\log^2(T\zeta_u)/2}{sigma log(T zeta)^2 / 2} (GPD), not
#' zero, so \eqn{\mathrm{Var}(\hat\xi)}{Var(xi_hat)} still enters. Intervals are
#' estimate
#' \eqn{\pm z_{1-\alpha/2}}{+/- z_1-alpha/2} SE (normal; profile-likelihood
#' intervals,
#' better for return levels, are not computed).
#'
#' @section Algorithm:
#' Nelder-Mead on \eqn{(\log\sigma, \xi)}{(logsigma, xi)} or \eqn{(\mu,
#' \log\sigma, \xi)}{(mu, logsigma, xi)}
#' (coefficients 1, 2, 0.5, 0.5; initial steps 0.1), from \eqn{\sigma_0 =
#' \bar y}{sigma_0 = ybar}, \eqn{\xi_0 = 0.1}{xi_0 = 0.1} (GPD) or the Gumbel
#' moment estimates and
#' \eqn{\xi_0 = 0.1}{xi_0 = 0.1} (GEV), stopping when the simplex's function
#' values
#' agree to \eqn{10^{-12}(1 + |\ell|)}{10^(-12)(1 + |l|)} or after 4000
#' iterations (`conv`
#' is then `FALSE`); infeasible points have \eqn{-\ell = \infty}{-l = Inf}. The
#' same
#' algorithm runs in every language.
#'
#' @section Assumptions:
#' Independent, identically distributed exceedances (decluster dependent
#' peaks first) or block maxima of long enough blocks; the threshold high
#' enough that the GPD holds (check the stability of \eqn{\xi}{xi} over
#' thresholds). Coles (2001, section 3.3.1) reports from Smith (1985): for
#' \eqn{\xi > -0.5}{xi > -0.5} the maximum likelihood estimators are regular
#' (the
#' usual asymptotic normality); for \eqn{-1 < \xi < -0.5}{-1 < xi < -0.5} they
#' are
#' obtainable but not asymptotically standard; for \eqn{\xi < -1}{xi < -1} they
#' are unlikely to be obtainable. The statement is made for the GEV; the
#' GPD has the same kind of finite upper end point \eqn{u - \sigma/\xi}{u -
#' sigma/xi}
#' when \eqn{\xi < 0}{xi < 0}. The standard errors and intervals returned are
#' not valid when \eqn{\hat\xi \le -0.5}{xi_hat <= -0.5}; such fits are not
#' refused.
#' Fewer than 5 excesses or maxima are refused.
#'
#' @param x The series (GPD) or the block maxima (GEV).
#' @param u The threshold (GPD).
#' @param type `"gpd"` or `"gev"`.
#' @param rp Return periods: observations (GPD) or blocks (GEV).
#' @param level The level of the intervals.
#' @return A list of class `gpdfit`: `par` (a data frame of `est`, `se`,
#'   `lo`, `hi` by parameter), `cov`, `loglik`, `rl` (return levels with
#'   `se`, `lo`, `hi`), `n`, `k` (excesses), `zeta`, `u`, `type`, `conv`,
#'   `iter`, `y` (the excesses or maxima), `level`.
#' @references
#'   Coles, S. (2001). *An Introduction to Statistical Modeling of Extreme
#'   Values*. Springer, London. ISBN 978-1-84996-874-4 (eBook ISBN
#'   978-1-4471-3675-0), doi:10.1007/978-1-4471-3675-0. Chapter 3,
#'   sections 3.3.1 to 3.3.3 (equations 3.7 to 3.11), pp. 54-56; chapter
#'   4, sections 4.3.2 and 4.3.3 (equations 4.10 to 4.15), pp. 80-82.
#'
#'   Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
#'   Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
#'   Section 11.6 (extreme value theory of traffic conflicts).
#'
#'   Smith, R. L. (1985). Maximum likelihood estimation in a class of
#'   nonregular cases. *Biometrika*, 72(1), 67-90.
#'   doi:10.1093/biomet/72.1.67. (The regularity conditions on \eqn{\xi}{xi},
#'   as reported by Coles 2001, section 3.3.1.)
#' @seealso [ttcpet()], [hilltl()].
#' @examples
#' set.seed(3)
#' x <- rexp(500, 0.5)
#' gpdfit(x, u = 3, rp = c(100, 1000))
#' gpdfit(apply(matrix(rnorm(3000), 100), 1, max), type = "gev", rp = 100)
#' @export
gpdfit <- function(x, u = NULL, type = c("gpd", "gev"), rp = c(10, 100),
                   level = 0.95) {
  fn <- "gpdfit"
  type <- match.arg(type)
  x <- as.vector(.cknum(x, "x", fn, scalar = FALSE))
  rp <- as.vector(.cknum(rp, "rp", fn, scalar = FALSE, positive = TRUE))
  .eblev(level, fn)
  n <- length(x)
  if (type == "gpd") {
    if (is.null(u)) .ckstop(fn, "`u` is needed with type gpd")
    .cknum(u, "u", fn)
    y <- x[x > u] - u
    k <- length(y)
    if (k < 5L) .ckstop(fn, "fewer than 5 values above `u`")
    if (any(rp * k / n <= 1)) {
      .ckstop(fn, "`rp` must exceed the mean spacing of excesses, %g",
              n / k)
    }
    f <- function(t) .gpnl(y, exp(t[1]), t[2])
    o <- .gpnm(f, c(log(mean(y)), 0.1))
    est <- c(sigma = exp(o$par[1]), xi = o$par[2])
    g <- function(p) .gpnl(y, p[1], p[2])
  } else {
    y <- x
    k <- n
    if (n < 5L) .ckstop(fn, "fewer than 5 maxima")
    if (any(rp <= 1)) .ckstop(fn, "`rp` must be above 1 block")
    s0 <- sqrt(6 * stats::var(y)) / pi
    if (!(s0 > 0)) .ckstop(fn, "`x` is constant")
    f <- function(t) .gvnl(y, t[1], exp(t[2]), t[3])
    o <- .gpnm(f, c(mean(y) - 0.57722 * s0, log(s0), 0.1))
    est <- c(mu = o$par[1], sigma = exp(o$par[2]), xi = o$par[3])
    g <- function(p) .gvnl(y, p[1], p[2], p[3])
  }
  h <- .gphess(g, est)
  v <- tryCatch(solve(h), error = function(e) NULL)
  if (is.null(v) || any(diag(v) <= 0)) {
    .ckstop(fn, "the information matrix is not positive definite at the fit")
  }
  dimnames(v) <- list(names(est), names(est))
  z <- stats::qnorm(1 - (1 - level) / 2)
  se <- sqrt(diag(v))
  par <- data.frame(est = est, se = se, lo = est - z * se, hi = est + z * se)
  zeta <- k / n
  rl <- .gprl(est, v, rp, type, u, zeta, n)
  rl$lo <- rl$est - z * rl$se
  rl$hi <- rl$est + z * rl$se
  structure(list(par = par, cov = v, loglik = -o$value, rl = rl, n = n,
                 k = k, zeta = zeta, u = u, type = type, conv = o$conv,
                 iter = o$iter, y = y, level = level), class = "gpdfit")
}

#' Negative log-likelihoods (Inf outside the support).
#' @noRd
.gpnl <- function(y, s, xi) {
  if (!(s > 0)) return(Inf)
  if (abs(xi) < 1e-6) return(length(y) * log(s) + sum(y) / s)
  w <- 1 + xi * y / s
  if (any(w <= 0)) return(Inf)
  length(y) * log(s) + (1 + 1 / xi) * sum(log(w))
}

.gvnl <- function(y, mu, s, xi) {
  if (!(s > 0)) return(Inf)
  z <- (y - mu) / s
  if (abs(xi) < 1e-6) return(length(y) * log(s) + sum(z) + sum(exp(-z)))
  w <- 1 + xi * z
  if (any(w <= 0)) return(Inf)
  length(y) * log(s) + (1 + 1 / xi) * sum(log(w)) + sum(w^(-1 / xi))
}

#' Nelder-Mead (deterministic; mirrored in cli/jrsf.inc).
#' @noRd
.gpnm <- function(f, x0, maxit = 4000L) {
  p <- length(x0)
  xs <- rbind(x0, t(x0 + diag(0.1, p)))
  fv <- apply(xs, 1, f)
  it <- 0L
  conv <- FALSE
  while (it < maxit) {
    o <- order(fv)
    xs <- xs[o, , drop = FALSE]
    fv <- fv[o]
    if (is.finite(fv[p + 1]) &&
          fv[p + 1] - fv[1] <= 1e-12 * (1 + abs(fv[1]))) {
      conv <- TRUE
      break
    }
    it <- it + 1L
    c0 <- colMeans(xs[1:p, , drop = FALSE])
    xr <- c0 + (c0 - xs[p + 1, ])
    fr <- f(xr)
    if (fr < fv[1]) {
      xe <- c0 + 2 * (xr - c0)
      fe <- f(xe)
      if (fe < fr) {
        xs[p + 1, ] <- xe
        fv[p + 1] <- fe
      } else {
        xs[p + 1, ] <- xr
        fv[p + 1] <- fr
      }
    } else if (fr < fv[p]) {
      xs[p + 1, ] <- xr
      fv[p + 1] <- fr
    } else {
      xc <- if (fr < fv[p + 1]) c0 + 0.5 * (xr - c0) else
        c0 + 0.5 * (xs[p + 1, ] - c0)
      fc <- f(xc)
      if (fc < min(fr, fv[p + 1])) {
        xs[p + 1, ] <- xc
        fv[p + 1] <- fc
      } else {
        for (j in 2:(p + 1)) {
          xs[j, ] <- xs[1, ] + 0.5 * (xs[j, ] - xs[1, ])
          fv[j] <- f(xs[j, ])
        }
      }
    }
  }
  list(par = unname(xs[1, ]), value = unname(fv[1]), conv = conv, iter = it)
}

#' Central-difference Hessian of g at p.
#' @noRd
.gphess <- function(g, p) {
  q <- length(p)
  e <- 1e-4 * pmax(1, abs(p))
  h <- matrix(0, q, q)
  for (i in seq_len(q)) {
    for (j in i:q) {
      a <- function(si, sj) {
        z <- p
        z[i] <- z[i] + si * e[i]
        z[j] <- z[j] + sj * e[j]
        g(z)
      }
      h[i, j] <- h[j, i] <- if (i == j) {
        (g(replace(p, i, p[i] + e[i])) - 2 * g(p) +
           g(replace(p, i, p[i] - e[i]))) / e[i]^2
      } else {
        (a(1, 1) - a(1, -1) - a(-1, 1) + a(-1, -1)) / (4 * e[i] * e[j])
      }
    }
  }
  h
}

#' Return levels with delta-method standard errors.
#' @noRd
.gprl <- function(est, v, rp, type, u, zeta, n) {
  xi <- est[["xi"]]
  s <- est[["sigma"]]
  sm <- abs(xi) < 1e-6
  if (type == "gev") {
    yp <- -log(1 - 1 / rp)
    r <- if (sm) est[["mu"]] - s * log(yp) else
      est[["mu"]] - s / xi * (1 - yp^(-xi))
    se <- vapply(seq_along(rp), function(j) {
      gr <- if (sm) c(1, -log(yp[j]), s * log(yp[j])^2 / 2) else
        c(1, -(1 - yp[j]^(-xi)) / xi,
          s / xi^2 * (1 - yp[j]^(-xi)) - s / xi * yp[j]^(-xi) * log(yp[j]))
      sqrt(drop(t(gr) %*% v %*% gr))
    }, 1)
  } else {
    m <- rp * zeta
    r <- if (sm) u + s * log(m) else u + s / xi * (m^xi - 1)
    vz <- zeta * (1 - zeta) / n
    vv <- rbind(c(vz, 0, 0), cbind(0, v))
    se <- vapply(seq_along(rp), function(j) {
      gr <- if (sm) c(s / zeta, log(m[j]), s * log(m[j])^2 / 2) else
        c(s * rp[j]^xi * zeta^(xi - 1), (m[j]^xi - 1) / xi,
          -s / xi^2 * (m[j]^xi - 1) + s / xi * m[j]^xi * log(m[j]))
      sqrt(drop(t(gr) %*% vv %*% gr))
    }, 1)
  }
  data.frame(rp = rp, est = r, se = se)
}

#' @export
print.gpdfit <- function(x, ...) {
  cat("gpdfit:", toupper(x$type), "fit to", x$k, "values",
      if (x$type == "gpd") paste0("above u = ", format(x$u)) else "",
      "; log-likelihood", format(x$loglik, digits = 6), "\n")
  print(format(x$par, digits = 4))
  cat("return levels:\n")
  print(format(x$rl, digits = 4), row.names = FALSE)
  if (!x$conv) cat("note: the optimiser did not converge\n")
  invisible(x)
}

#' @export
plot.gpdfit <- function(x, ...) {
  .pck(x, "gpdfit", "y")
  y <- sort(x$y)
  m <- length(y)
  p <- (seq_len(m) - 0.5) / m
  e <- x$par$est
  q <- if (x$type == "gpd") {
    if (abs(e[2]) < 1e-6) -e[1] * log(1 - p) else
      e[1] / e[2] * ((1 - p)^(-e[2]) - 1)
  } else {
    if (abs(e[3]) < 1e-6) e[1] - e[2] * log(-log(p)) else
      e[1] - e[2] / e[3] * (1 - (-log(p))^(-e[3]))
  }
  graphics::plot(q, y, xlab = "model quantile", ylab = "empirical", ...)
  graphics::abline(0, 1)
  invisible(x)
}
