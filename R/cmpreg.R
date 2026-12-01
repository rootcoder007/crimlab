# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Conway-Maxwell-Poisson regression of counts
#'
#' Maximum likelihood fit of the Conway-Maxwell-Poisson (COM-Poisson)
#' generalised linear model in the mean-centred parameterisation of
#' Guikema and Coffelt (2008), with covariates on the centring parameter
#' and, optionally, on the shape: a count model for crash or call counts
#' that are under- as well as over-dispersed (Lord, Qin and Geedipally
#' 2021, section 3.6.1).
#'
#' @section Notation and model:
#' Units \eqn{i = 1, \dots, n}{i = 1, ..., n}, counts \eqn{y_i}, covariates
#' \eqn{x_i}
#' (`x`) and \eqn{z_i} (`z`), each with an intercept added, exposure
#' \eqn{E_i}. Lord et al. (2021, eq. 3.9a-3.9d):
#' \deqn{P(y_i = y) = \frac{1}{Z(\mu_i, \nu_i)}\Big(\frac{\mu_i^y}{y!}
#'   \Big)^{\nu_i},\quad Z(\mu, \nu) = \sum_{m=0}^\infty \Big(
#'   \frac{\mu^m}{m!}\Big)^{\nu},}{P(y) = (mu^y / y!)^nu / Z(mu, nu), Z =
#'   sum_m (mu^m / m!)^nu,}
#' \eqn{\log\mu_i = \log E_i + x_i^\top\beta}{log mu = log E + x'b},
#' \eqn{\log\nu_i = z_i^\top\gamma}{log nu = z'g}. \eqn{\nu = 1}{nu = 1} is the
#' Poisson; \eqn{\nu < 1}{nu < 1} over-dispersion, \eqn{\nu > 1}{nu > 1}
#' under-dispersion. In the original form (eq. 3.7a) \eqn{\lambda =
#' \mu^\nu}{lambda = mu^nu}
#' and \eqn{Z = \sum_m \lambda^m/(m!)^\nu}{Z = sum_m lambda^m/(m!)^nu}: the
#' printed eq. 3.7b (with
#' \eqn{\lambda^\nu}{lambda^nu} in the numerator) and the sentence that
#' \eqn{\nu < 0}{nu < 0}
#' gives over-dispersion do not match Shmueli et al. (2005), whose form
#' (\eqn{\nu \ge 0}{nu >= 0}, over-dispersion for \eqn{\nu < 1}{nu < 1}) is
#' used here.
#' \eqn{\mu}{mu} is a centring parameter, close to the mean, not the mean
#' (eq. 3.8a: \eqn{E(y) \approx \mu + 1/(2\nu) - 1/2}{E(y) ~ mu + 1/(2nu) -
#' 1/2}); `mean` and `var`
#' give the exact moments of the fitted distribution.
#'
#' @section Estimator and variance:
#' \eqn{(\hat\beta, \hat\gamma)}{(beta_hat, gamma_hat)} maximise \eqn{\ell =
#' \sum_i [\nu_i(y_i
#' \log\mu_i - \log y_i!) - \log Z(\mu_i, \nu_i)]}{l = sum_i [nu_i(y_i logmu_i
#' - log y_i!) - log Z(mu_i, nu_i)]}. With \eqn{T_i = y_i
#' \log\mu_i - \log y_i!}{T = y log mu - log y!} and expectations under
#' the fitted distribution of unit \eqn{i}, the score is
#' \deqn{\frac{\partial\ell_i}{\partial\log\mu_i} = \nu_i(y_i -
#'   E[Y_i]),\quad \frac{\partial\ell_i}{\partial\log\nu_i} = \nu_i(T_i -
#'   E[T(Y_i)]).}{d l / d log mu = nu (y - E Y), d l / d log nu = nu (T -
#'   E T(Y)).}
#' The covariance is the inverse of a central-difference Hessian of this
#' score (steps \eqn{10^{-5}\max(1, |\vartheta_j|)}{10^(-5)max(1,
#' |vartheta_j|)}, symmetrised); Wald
#' intervals, estimate \eqn{\pm z_{1-\alpha/2}}{+- z} SE. AIC \eqn{= -2\ell
#' + 2q}{= -2 l + 2q}.
#'
#' @section Algorithm:
#' \eqn{\log Z}{log Z} is summed in the log domain over \eqn{m = 0, \dots,
#' K-1}{m = 0, ..., K-1}
#' for every unit, \eqn{K = 64 \cdot 2^j}{K = 64 * 2^j} the smallest such that
#' every
#' unit has \eqn{K - 1 > \mu_i}{K - 1 > mu_i} and its last term below
#' \eqn{e^{-40}} of
#' its largest; the terms then decrease with ratios below \eqn{r =
#' (\mu_i/K)^{\nu_i}}{r = (mu_i/K)^(nu_i)}, so the omitted tail is below
#' \eqn{e^{-40}/(1 - r)}
#' of the largest term. More than 131072 terms is refused.
#' The quasi-Newton minimiser of the C++ core (BFGS on the inverse
#' Hessian with a backtracking line search; R and the command line run
#' the same compiled fit, so they agree to rounding), until the largest
#' score element is below \eqn{10^{-8}(1 + |\ell|)}{1e-8 (1 + |l|)} or
#' `maxit` steps, from \eqn{\beta = (\log\bar y -
#' \overline{\log E}, 0, \dots)}{b = (log mean(y) - mean(log E), 0,
#' ...)}, \eqn{\gamma = 0}{gamma = 0} (the Poisson). `conv` is `FALSE` when the
#' steps
#' ran out; `iter` counts the steps.
#'
#' @section Assumptions:
#' Independent counts given the covariates. A very small \eqn{\nu}{nu} with a
#' large \eqn{\mu}{mu} needs many terms of \eqn{Z}: such fits are refused
#' rather than truncated. Lord et al. (2021) note the model's use for
#' under-dispersed crash data (their exercise 3.3, data not printed).
#'
#' Errors: `y` not whole numbers from 0 or all 0; `x`, `z` not finite
#' numeric columns, one row per count, or a column of either that is
#' constant or a combination of the others; `expo` not positive; `level`
#' outside (0, 1); a normalising sum needing more than 131072 terms; an
#' information matrix that is not positive definite at the fit.
#'
#' @param y The counts: whole numbers from 0, not all 0.
#' @param x `NULL` (an intercept only) or the covariates of \eqn{\mu}{mu}: a
#'   numeric vector, matrix or data frame, one row per count.
#' @param z `NULL` (an intercept only, one shape) or the covariates of
#'   \eqn{\nu}{nu}, as `x`.
#' @param expo `NULL` (every exposure 1) or positive exposures; their
#'   logarithm is the offset of \eqn{\log\mu}{logmu}.
#' @param level The level of the intervals. Default `0.95`.
#' @param maxit The most BFGS steps: a whole number from 1. Default `500`.
#' @return A list of class `cmpreg`: `coef` (`part` `"mu"` or `"nu"`,
#'   `term`, `est`, `se`, `z`, `p`, `lo`, `hi`), `nu` (the fitted
#'   \eqn{\nu_i}{nu_i}), `mean` and `var` (exact fitted moments per unit),
#'   `cov`, `loglik`, `aic`, `npar`, `n`, `conv`, `iter`, `level`.
#' @references
#'   Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
#'   Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
#'   Section 3.6.1, eq. 3.7-3.9, pp. 72-73.
#'
#'   Shmueli, G., Minka, T. P., Kadane, J. B., Borle, S. and Boatwright, P.
#'   (2005). A useful distribution for fitting discrete data: revival of
#'   the Conway-Maxwell-Poisson distribution. *Journal of the Royal
#'   Statistical Society C*, 54(1), 127-142.
#'   doi:10.1111/j.1467-9876.2005.00474.x.
#'
#'   Guikema, S. D. and Coffelt, J. P. (2008). A flexible count data
#'   regression model for risk analysis. *Risk Analysis*, 28(1), 213-223.
#'   doi:10.1111/j.1539-6924.2008.01014.x.
#'
#'   Lord, D., Guikema, S. D. and Geedipally, S. R. (2008). Application of
#'   the Conway-Maxwell-Poisson generalized linear model for analyzing
#'   motor vehicle crashes. *Accident Analysis and Prevention*, 40(3),
#'   1123-1134. doi:10.1016/j.aap.2007.12.003.
#' @seealso [zicnt()], [nbreg()], [nbmix()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' x <- runif(200)
#' y <- rbinom(200, 8, plogis(-1 + x))  # under-dispersed counts
#' cmpreg(y, x)
#' @export
cmpreg <- function(y, x = NULL, z = NULL, expo = NULL, level = 0.95,
                   maxit = 500) {
  fn <- "cmpreg"
  y <- .esvec(y, "y", NULL, fn)
  if (any(y < 0 | y != floor(y))) {
    .ckstop(fn, "`y` must be whole numbers from 0")
  }
  if (!any(y > 0)) .ckstop(fn, "`y` has no events: every count is 0")
  n <- length(y)
  xm <- cbind(1, if (is.null(x)) matrix(0, n, 0L) else .esxm(x, n, fn, "x"))
  zm <- cbind(1, if (is.null(z)) matrix(0, n, 0L) else .zixm(z, n, fn))
  off <- if (is.null(expo)) rep(0, n) else log(.esexpo(expo, y, fn))
  lv <- .eslev(level, fn)
  if (!.esok(maxit, 1, Inf, whole = TRUE)) {
    .ckstop(fn, "`maxit` must be one whole number from 1")
  }
  px <- ncol(xm)
  pz <- ncol(zm)
  # a column constant or a combination of the others is not identified
  # (the information is then singular only up to rounding)
  colnames(xm) <- .zinm(x, px, "x")
  .mdlrk(xm, fn)
  colnames(zm) <- .zinm(z, pz, "z")
  .mdlrk(zm, fn)
  o <- .Call(C_clab_r_svk, "rscm", list(
    y = y, x = xm, z = zm, off = off, maxit = min(maxit, 2147483647)
  ))
  if (o$st == 2L) {
    .ckstop(fn, "the normalising sum needs more than 131072 terms")
  }
  if (o$st != 0L) {
    .ckstop(fn, "the information matrix is not positive definite at the fit")
  }
  v <- o$cov
  est <- o$par
  se <- sqrt(diag(v))
  zq <- stats::qnorm(1 - (1 - lv) / 2)
  cf <- data.frame(
    part = rep(c("mu", "nu"), c(px, pz)),
    term = c(.zinm(x, px, "x"), .zinm(z, pz, "z")),
    est = est, se = se, z = est / se, p = 2 * stats::pnorm(-abs(est / se)),
    lo = est - zq * se, hi = est + zq * se
  )
  ll <- -o$value
  q <- length(est)
  structure(list(
    coef = cf, nu = o$nu, mean = o$mean, var = o$var, cov = v, loglik = ll,
    aic = -2 * ll + 2 * q, npar = q, n = n,
    conv = o$conv, iter = o$iter, level = lv
  ), class = "cmpreg")
}

#' @export
print.cmpreg <- function(x, ...) {
  cat("cmpreg: Conway-Maxwell-Poisson fit to", x$n,
      "counts; log-likelihood", format(x$loglik, digits = 6), "AIC",
      format(x$aic, digits = 6), "\n")
  print(format(x$coef, digits = 4), row.names = FALSE)
  cat("nu (shape) from", format(min(x$nu), digits = 4), "to",
      format(max(x$nu), digits = 4), "(1 = Poisson, < 1 over-dispersed)\n")
  if (!x$conv) cat("note: the optimiser did not converge\n")
  invisible(x)
}
