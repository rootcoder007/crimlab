# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

#' Zero-inflated and hurdle Poisson and negative binomial regression
#'
#' Maximum likelihood fit of a count regression with an extra process for
#' the zeros: zero-inflated (a share of the units can only give 0) or
#' hurdle (every zero from one binary process, the positive counts from a
#' zero-truncated count model), with a Poisson or negative binomial (NB2)
#' count part: the models Lord, Qin and Geedipally (2021) list for crash
#' counts with many zeros, and use with the cautions below.
#'
#' @section Notation and models:
#' Units \eqn{i = 1, \dots, n}{i = 1, ..., n}, counts \eqn{y_i}, count
#' covariates
#' \eqn{x_i} (`x`, an intercept added), zero covariates \eqn{z_i} (`z`, an
#' intercept added; intercept only by default), exposure \eqn{E_i}
#' (`expo`, 1 by default). Count part: \eqn{\log\mu_i = \log E_i +
#' x_i^\top\beta}{log mu = log E + x'b}, with \eqn{f(y; \mu)}{f(y; mu)} the
#' Poisson
#' \eqn{e^{-\mu}\mu^y/y!}{e^(-mu)mu^y/y!} or the NB2 \eqn{\frac{\Gamma(y +
#' \theta)}{
#' \Gamma(\theta) y!}\big(\frac{\theta}{\theta + \mu}\big)^\theta
#' \big(\frac{\mu}{\theta + \mu}\big)^y}{Gamma(y + theta) / (Gamma(theta)
#' y!) (theta / (theta + mu))^theta (mu / (theta + mu))^y} (Lord et al.
#' 2021, eq. 3.6, with \eqn{\theta = 1/\alpha}{theta = 1 / alpha}, variance
#' \eqn{\mu + \mu^2/\theta}{mu + mu^2 / theta}), \eqn{f_0 = f(0; \mu)}{f_0 =
#' f(0; mu)}.
#' Zero part: \eqn{\pi_i = \mathrm{logit}^{-1}(z_i^\top\gamma)}{pi =
#' plogis(z'g)}.
#'
#' Zero-inflated (`type = "zi"`; Lambert 1992): \eqn{\pi_i}{pi_i} is the
#' probability of the zero state,
#' \deqn{P(y_i = 0) = \pi_i + (1 - \pi_i) f_0,\quad P(y_i = y) = (1 -
#'   \pi_i) f(y; \mu_i),\ y > 0;}{P(0) = pi + (1 - pi) f0, P(y) = (1 - pi)
#'   f(y), y > 0;}
#' mean \eqn{(1 - \pi_i)\mu_i}{(1 - pi_i)mu_i}.
#' Hurdle (`type = "hurdle"`; Mullahy 1986): \eqn{\pi_i}{pi_i} is the
#' probability of a positive count,
#' \deqn{P(y_i = 0) = 1 - \pi_i,\quad P(y_i = y) = \pi_i \frac{f(y;
#'   \mu_i)}{1 - f_0},\ y > 0;}{P(0) = 1 - pi, P(y) = pi f(y) / (1 - f0),
#'   y > 0;}
#' mean \eqn{\pi_i\mu_i/(1 - f_0)}{pi_imu_i/(1 - f_0)}. These are the
#' parameterisations of
#' `pscl::zeroinfl()` and `pscl::hurdle()` (binomial logit zero part), so
#' the coefficients compare directly.
#'
#' @section Estimator and variance:
#' \eqn{\hat\vartheta = (\hat\beta, \hat\gamma, \log\hat\theta)}{theta =
#' (b, g, log theta)} maximises \eqn{\ell = \sum_i \log P(y_i)}{l = sum_i log
#' P(y_i)}. The
#' score is analytic: with \eqn{\eta_i = \log\mu_i}{eta_i = logmu_i},
#' \eqn{\partial\log f(y)
#' /\partial\eta = y - \mu}{d log f(y) /deta = y - mu} (Poisson) or
#' \eqn{\theta(y - \mu)/(\theta +
#' \mu)}{theta(y - mu)/(theta + mu)} (NB2), \eqn{\partial\log
#' f(y)/\partial\log\theta = \theta[\psi(y +
#' \theta) - \psi(\theta) + \log\frac{\theta}{\theta + \mu} + \frac{\mu -
#' y}{\theta + \mu}]}{d log f / d log theta = theta (digamma(y + theta) -
#' digamma(theta) + log(theta / (theta + mu)) + (mu - y) / (theta + mu))},
#' and the chain rule through the two formulas above. The covariance is
#' the inverse of the observed information, a Hessian by central
#' differences of the analytic score (steps \eqn{10^{-5}\max(1,
#' |\vartheta_j|)}{10^(-5)max(1, |vartheta_j|)}, symmetrised); intervals are
#' Wald, estimate \eqn{\pm
#' z_{1-\alpha/2}}{+- z} SE; \eqn{\theta}{theta}'s on the log scale,
#' transformed.
#' `p0` is the fitted \eqn{P(y_i = 0)}, `mu` the fitted mean; `zeros`
#' compares \eqn{\sum_i P(y_i = 0)}{sum_i P(y_i = 0)} with the zeros observed.
#' AIC \eqn{= -2
#' \ell + 2q}{= -2 l + 2 q} with \eqn{q} parameters.
#'
#' @section Algorithm:
#' BFGS (`stats::optim()`, relative tolerance \eqn{10^{-12}}, at most
#' `maxit` steps) from \eqn{\beta = (\log\bar y, 0, \dots)}{b = (log
#' mean(y), 0, ...)} (less the mean log exposure), \eqn{\gamma = 0}{gamma = 0},
#' \eqn{\log\theta = 0}{logtheta = 0}; the C++ mirror uses the package's BFGS
#' with the
#' same start and score, so the two agree to the optimiser's tolerance
#' (about \eqn{10^{-6}}), not to rounding. `conv` is `FALSE` when the steps
#' ran out. Cost \eqn{O(n q)} per evaluation. Points with \eqn{|\log
#' \theta| \ge 230}{|log theta| >= 230} are outside the domain. For \eqn{\theta
#' > 10^3
#' \max(y_i, 1)}{theta > 10^3 max(y_i, 1)} the differences \eqn{\log\Gamma(y +
#' \theta) -
#' \log\Gamma(\theta)}{logGamma(y + theta) - logGamma(theta)} and \eqn{\psi(y +
#' \theta) - \psi(\theta)}{psi(y + theta) - psi(theta)} are
#' taken from \eqn{\sum_{j<y}\log(\theta + j)}{sum_j<y log(theta + j)} and
#' \eqn{\sum_{j<y}
#' 1/(\theta + j)}{sum_j<y 1/(theta + j)} expanded in \eqn{j/\theta}{j/theta}
#' to \eqn{\theta^{-3}}{theta^(-3)}
#' (error below \eqn{y(y/\theta)^4}{y(y/theta)^4}), as the direct differences
#' lose
#' their digits there.
#'
#' @section Assumptions and cautions:
#' Independent units given the covariates; the count model right for the
#' units not in the zero state. Lord et al. (2021, section 3.11) warn that
#' a zero state, a long-term mean of exactly 0 at a road site with
#' traffic, is not credible for crash data, and that a better fit of a ZI
#' or hurdle model is not by itself a reason to use it; excess zeros from
#' short periods or low exposure are better handled by the exposure and an
#' overdispersed model ([nbreg()]). No Vuong test is computed (its use for
#' choosing these models has been criticised; Wilson 2015). A zero part
#' whose fitted \eqn{\pi}{pi} runs to 0 or 1 (perfect separation) gives huge
#' standard errors: read `conv` and the `se`.
#'
#' Errors: `y` not whole numbers from 0 or with no zeros and no positive
#' counts; `x`, `z` not finite numeric columns, one row per count; `expo`
#' not positive; `level` outside (0, 1); an information matrix that is not
#' positive definite at the fit.
#'
#' @param y The counts: whole numbers from 0, with zeros and positive
#'   counts both present.
#' @param x `NULL` (an intercept only) or the covariates of the count
#'   part: a numeric vector, matrix or data frame, one row per count; an
#'   intercept is always added.
#' @param z `NULL` (an intercept only) or the covariates of the zero part,
#'   as `x`.
#' @param expo `NULL` or the exposure of each count (vehicle-kilometres,
#'   years): positive numbers; its logarithm is the offset of the count
#'   part.
#' @param dist `"poisson"` or `"negbin"` (NB2).
#' @param type `"zi"` (zero-inflated) or `"hurdle"`.
#' @param level The level of the intervals.
#' @param maxit The most BFGS steps: a whole number from 1.
#' @return A list of class `zicnt`: `coef`, a data frame with a row per
#'   coefficient (`part` `"count"` or `"zero"`, `term`, `est`, `se`, `z`,
#'   `p`, `lo`, `hi`); `theta`, `setheta`, `thlo`, `thhi` (NB2; `NA` for
#'   Poisson) and `alpha` \eqn{= 1/\theta}{= 1/theta}; `cov`, the covariance of
#'   \eqn{(\beta, \gamma, \log\theta)}{(beta, gamma, logtheta)}; `loglik`,
#'   `aic`, `npar`; `p0` and
#'   `mu`, fitted zero probabilities and means per unit; `zeros`, observed
#'   and expected numbers of zeros; `n`, `dist`, `type`, `conv`, `iter`,
#'   `level`.
#' @references
#'   Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
#'   Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
#'   Sections 3.5.2 (eq. 3.6), 3.7.1 and 3.11, pp. 65-66, 75-76, 94-95.
#'
#'   Lambert, D. (1992). Zero-inflated Poisson regression, with an
#'   application to defects in manufacturing. *Technometrics*, 34(1),
#'   1-14. doi:10.2307/1269547.
#'
#'   Mullahy, J. (1986). Specification and testing of some modified count
#'   data models. *Journal of Econometrics*, 33(3), 341-365.
#'   doi:10.1016/0304-4076(86)90002-3.
#'
#'   Wilson, P. (2015). The misuse of the Vuong test for non-nested models
#'   to test for zero-inflation. *Economics Letters*, 127, 51-53.
#'   doi:10.1016/j.econlet.2014.12.029.
#' @seealso [nbreg()], [cntreg()], [cmpreg()], [nbmix()].
#' @examples
#' set.seed(1)
#' n <- 300
#' x <- runif(n)
#' y <- ifelse(runif(n) < 0.3, 0, rpois(n, exp(0.5 + x)))
#' zicnt(y, x)
#' zicnt(y, x, dist = "negbin", type = "hurdle")$coef
#' @export
zicnt <- function(y, x = NULL, z = NULL, expo = NULL,
                  dist = c("poisson", "negbin"), type = c("zi", "hurdle"),
                  level = 0.95, maxit = 500) {
  fn <- "zicnt"
  dist <- match.arg(dist)
  type <- match.arg(type)
  y <- .esvec(y, "y", NULL, fn)
  if (any(y < 0 | y != floor(y))) {
    .ckstop(fn, "`y` must be whole numbers from 0")
  }
  if (!any(y == 0) || !any(y > 0)) {
    .ckstop(fn, "`y` needs zeros and positive counts")
  }
  n <- length(y)
  xm <- cbind(1, if (is.null(x)) matrix(0, n, 0L) else .esxm(x, n, fn, "x"))
  zm <- cbind(1, if (is.null(z)) matrix(0, n, 0L) else .zixm(z, n, fn))
  off <- if (is.null(expo)) rep(0, n) else log(.esexpo(expo, y, fn))
  lv <- .eslev(level, fn)
  if (!.esok(maxit, 1, Inf, whole = TRUE)) {
    .ckstop(fn, "`maxit` must be one whole number from 1")
  }
  nb <- dist == "negbin"
  px <- ncol(xm)
  pz <- ncol(zm)
  q <- px + pz + nb
  th0 <- c(log(mean(y)) - mean(off), rep(0, q - 1L))
  f <- function(t) -.zill(t, y, xm, zm, off, nb, type)$l
  g <- function(t) -.zill(t, y, xm, zm, off, nb, type)$g
  o <- stats::optim(th0, f, g, method = "BFGS",
                    control = list(reltol = 1e-12, maxit = maxit))
  v <- .rshcov(o$par, g)
  if (is.null(v)) {
    .ckstop(fn, "the information matrix is not positive definite at the fit")
  }
  .ziout(o, v, y, xm, zm, off, nb, type, lv, x, z, dist)
}

#' The zero-part covariates, as .esxm() reads `x`.
#' @noRd
.zixm <- function(z, n, fn) {
  m <- .esmat(z)
  if (!is.matrix(m) || !is.numeric(m) || nrow(m) != n ||
        !all(is.finite(m))) {
    .ckstop(
      fn, "`z` must be numeric columns of finite values, one row per unit"
    )
  }
  storage.mode(m) <- "double"
  m
}

#' Term names: the intercept and the columns of m (pre1, pre2, ... when
#' unnamed); p counts the intercept.
#' @noRd
.zinm <- function(m, p, pre) {
  cn <- if (is.null(m)) NULL else colnames(.esmat(m))
  if (is.null(cn) || any(cn == "")) {
    cn <- if (p > 1L) paste0(pre, seq_len(p - 1L)) else character()
  }
  c("(Intercept)", cn)
}

#' Count-part pieces: log f(y), log f(0) and their derivatives in eta =
#' log mu and log theta.
#' @noRd
.zicp <- function(y, eta, th) {
  mu <- exp(eta)
  if (is.null(th)) {
    return(list(lf = y * eta - mu - lgamma(y + 1), lf0 = -mu, d = y - mu,
                d0 = -mu, dt = 0, dt0 = 0, mu = mu))
  }
  # note: lgamma(y + th) - lgamma(th) and digamma(y + th) - digamma(th)
  # lose all precision for a huge theta; above 1e3 max(y, 1) they are
  # (unit by unit)
  # taken from sum_{j < y} log(th + j) and 1 / (th + j) expanded in j / th
  # (terms to 1 / th^3; error below y (y / th)^4)
  lr <- -log1p(mu / th)
  s1 <- y * (y - 1) / 2
  s2 <- (y - 1) * y * (2 * y - 1) / 6
  s3 <- s1^2
  big <- th > 1e3 * pmax(y, 1)
  sl <- y * log(th) + s1 / th - s2 / (2 * th^2) + s3 / (3 * th^3)
  si <- y / th - s1 / th^2 + s2 / th^3 - s3 / th^4
  sm <- !big
  if (any(sm)) {
    sl[sm] <- lgamma(y[sm] + th) - lgamma(th)
    si[sm] <- digamma(y[sm] + th) - digamma(th)
  }
  list(lf = sl - lgamma(y + 1) + th * lr + y * (eta - log(th + mu)),
       lf0 = th * lr, d = th * (y - mu) / (th + mu),
       d0 = -th * mu / (th + mu),
       dt = th * (si + lr + (mu - y) / (th + mu)),
       dt0 = th * (lr + mu / (th + mu)), mu = mu)
}

#' Log-likelihood `l` and score `g` at t = (b, g, log theta).
#' @noRd
.zill <- function(t, y, xm, zm, off, nb, type) {
  px <- ncol(xm)
  pz <- ncol(zm)
  eta <- off + drop(xm %*% t[seq_len(px)])
  ze <- drop(zm %*% t[px + seq_len(pz)])
  if (nb && !(abs(t[px + pz + 1L]) < 230)) {
    return(list(l = -Inf, g = rep(NaN, length(t))))
  }
  cp <- .zicp(y, eta, if (nb) exp(t[px + pz + 1L]))
  pi <- stats::plogis(ze)
  lq <- stats::plogis(ze, lower.tail = FALSE, log.p = TRUE)
  p <- y > 0
  f0 <- exp(cp$lf0)
  if (type == "zi") {
    p0 <- pi + (1 - pi) * f0
    l <- ifelse(p, lq + cp$lf, log(p0))
    dz <- ifelse(p, -pi, pi * (1 - pi) * (1 - f0) / p0)
    de <- ifelse(p, cp$d, (1 - pi) * f0 * cp$d0 / p0)
    dt <- ifelse(p, cp$dt, (1 - pi) * f0 * cp$dt0 / p0)
  } else {
    r <- 1 / expm1(-cp$lf0)
    l <- ifelse(p, stats::plogis(ze, log.p = TRUE) + cp$lf -
                  log(-expm1(cp$lf0)), lq)
    dz <- p - pi
    de <- ifelse(p, cp$d + r * cp$d0, 0)
    dt <- ifelse(p, cp$dt + r * cp$dt0, 0)
  }
  gr <- c(drop(crossprod(xm, de)), drop(crossprod(zm, dz)))
  if (nb) gr <- c(gr, sum(dt))
  if (any(!is.finite(l)) || any(!is.finite(gr))) {
    return(list(l = -Inf, g = rep(NaN, length(t))))
  }
  list(l = sum(l), g = gr)
}

#' The inverse of a central-difference Hessian of the score g (of the
#' negative log-likelihood) at p; NULL when not positive definite.
#' @noRd
.rshcov <- function(p, g) {
  q <- length(p)
  h <- matrix(0, q, q)
  for (j in seq_len(q)) {
    e <- 1e-5 * max(1, abs(p[j]))
    h[, j] <- (g(replace(p, j, p[j] + e)) - g(replace(p, j, p[j] - e))) /
      (2 * e)
  }
  h <- (h + t(h)) / 2
  r <- tryCatch(chol(h), error = function(e) NULL)
  if (is.null(r) || any(!is.finite(h))) return(NULL)
  chol2inv(r)
}

#' The result list of zicnt().
#' @noRd
.ziout <- function(o, v, y, xm, zm, off, nb, type, lv, x, z, dist) {
  px <- ncol(xm)
  pz <- ncol(zm)
  est <- o$par
  se <- sqrt(diag(v))
  k <- px + pz
  zq <- stats::qnorm(1 - (1 - lv) / 2)
  zs <- est[seq_len(k)] / se[seq_len(k)]
  cf <- data.frame(
    part = rep(c("count", "zero"), c(px, pz)),
    term = c(.zinm(x, px, "x"), .zinm(z, pz, "z")),
    est = est[seq_len(k)], se = se[seq_len(k)], z = zs,
    p = 2 * stats::pnorm(-abs(zs)),
    lo = est[seq_len(k)] - zq * se[seq_len(k)],
    hi = est[seq_len(k)] + zq * se[seq_len(k)]
  )
  th <- if (nb) exp(est[k + 1L]) else NA_real_
  eta <- off + drop(xm %*% est[seq_len(px)])
  pi <- stats::plogis(drop(zm %*% est[px + seq_len(pz)]))
  cp <- .zicp(y, eta, if (nb) th)
  f0 <- exp(cp$lf0)
  if (type == "zi") {
    p0 <- pi + (1 - pi) * f0
    mu <- (1 - pi) * cp$mu
  } else {
    p0 <- 1 - pi
    mu <- pi * cp$mu / -expm1(cp$lf0)
  }
  ll <- -o$value
  q <- length(est)
  structure(list(
    coef = cf, theta = th,
    setheta = if (nb) th * se[q] else NA_real_,
    thlo = if (nb) exp(est[q] - zq * se[q]) else NA_real_,
    thhi = if (nb) exp(est[q] + zq * se[q]) else NA_real_,
    alpha = 1 / th, cov = v, loglik = ll, aic = -2 * ll + 2 * q,
    npar = q, p0 = p0, mu = mu,
    zeros = c(obs = sum(y == 0), exp = sum(p0)), n = length(y),
    dist = dist, type = type, conv = o$convergence == 0L,
    iter = unname(o$counts[2L]), level = lv
  ), class = "zicnt")
}

#' @export
print.zicnt <- function(x, ...) {
  cat("zicnt:", if (x$type == "zi") "zero-inflated" else "hurdle",
      x$dist, "fit to", x$n, "counts; log-likelihood",
      format(x$loglik, digits = 6), "AIC", format(x$aic, digits = 6), "\n")
  print(format(x$coef, digits = 4), row.names = FALSE)
  if (x$dist == "negbin") {
    cat("theta", format(x$theta, digits = 4), "(alpha",
        format(x$alpha, digits = 4), ")\n")
  }
  cat("zeros: observed", x$zeros[[1]], "expected",
      format(x$zeros[[2]], digits = 5), "\n")
  if (!x$conv) cat("note: the optimiser did not converge\n")
  invisible(x)
}
