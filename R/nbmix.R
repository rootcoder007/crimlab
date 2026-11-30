# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

#' Finite mixture of negative binomial regressions
#'
#' Maximum likelihood fit of the finite mixture negative binomial model
#' (FMNB-K) of Park and Lord (2009): the counts of each unit come from one
#' of \eqn{K} unobserved subpopulations, each a negative binomial (NB2)
#' regression with its own coefficients and dispersion; the weights,
#' component coefficients, dispersions and each unit's posterior
#' component probabilities are returned (Lord, Qin and Geedipally 2021,
#' section 3.7.1).
#'
#' @section Notation and model:
#' Units \eqn{i}, counts \eqn{y_i}, covariates \eqn{x_i} (intercept added),
#' exposure \eqn{E_i}; components \eqn{k = 1, \dots, K}{k = 1, ..., K} with
#' \eqn{\mu_{ki} = E_i\exp(x_i^\top\beta_k)}{mu_ki = E_i exp(x_i^(')beta_k)},
#' inverse dispersion
#' \eqn{\theta_k}{theta_k} (\eqn{\alpha_k = 1/\theta_k}{alpha_k = 1/theta_k})
#' and weights \eqn{w_k > 0},
#' \eqn{\sum_k w_k = 1}{sum_k w_k = 1}. Lord et al. (2021, eq. 3.10-3.12):
#' \deqn{P(y_i) = \sum_{k=1}^K w_k\,\frac{\Gamma(y_i + \theta_k)}{
#'   \Gamma(y_i + 1)\Gamma(\theta_k)}\Big(\frac{\mu_{ki}}{\mu_{ki} +
#'   \theta_k}\Big)^{y_i}\Big(\frac{\theta_k}{\mu_{ki} +
#'   \theta_k}\Big)^{\theta_k},}{P(y) = sum_k w_k NB(y; mu_k, theta_k),}
#' \deqn{E(y_i) = \sum_k w_k\mu_{ki},\quad \mathrm{Var}(y_i) = E(y_i) +
#'   \sum_k w_k\mu_{ki}^2(1 + 1/\theta_k) - E(y_i)^2.}{E = sum w mu, Var =
#'   E + sum w mu^2 (1 + 1 / theta) - E^2.}
#' The weights are \eqn{w_k = e^{a_k}/\sum_l e^{a_l}}{w = softmax(a)},
#' \eqn{a_1 = 0}. Components are returned in increasing order of their
#' intercepts (labels are otherwise arbitrary).
#'
#' @section Estimator and variance:
#' \eqn{\vartheta = (\beta_1, \dots, \beta_K, \log\theta_1, \dots,
#' \log\theta_K, a_2, \dots, a_K)}{vartheta = (beta_1, ..., beta_K, logtheta_1,
#' ..., logtheta_K, a_2, ..., a_K)} maximises \eqn{\ell = \sum_i \log
#' P(y_i)}{l = sum_i log P(y_i)}. With posterior probabilities \eqn{\tau_{ik} =
#' w_k
#' f_k(y_i)/P(y_i)}{tau_ik = w_k f_k(y_i)/P(y_i)}, the score is
#' \eqn{\sum_i\tau_{ik}x_i\theta_k(y_i -
#' \mu_{ki})/(\theta_k + \mu_{ki})}{sum_itau_ikx_itheta_k(y_i - mu_ki)/(theta_k
#' + mu_ki)} for \eqn{\beta_k}{beta_k}, \eqn{\sum_i
#' \tau_{ik}\,\partial\log f_k/\partial\log\theta_k}{sum_i tau_ik d log f_k/d
#' logtheta_k} for
#' \eqn{\log\theta_k}{logtheta_k} (the NB2 derivative given in [zicnt()]) and
#' \eqn{\sum_i(\tau_{ik} - w_k)}{sum_i(tau_ik - w_k)} for \eqn{a_k}.
#' Covariance: the inverse of
#' a central-difference Hessian of the score (steps \eqn{10^{-5}\max(1,
#' |\vartheta_j|)}{10^(-5)max(1, |vartheta_j|)}); standard errors of \eqn{w_k}
#' by the delta method
#' through the softmax, of \eqn{\theta_k}{theta_k} as \eqn{\theta_k\,
#' \mathrm{se}(\log\theta_k)}{theta_k se(logtheta_k)}; Wald intervals, for
#' \eqn{\theta_k}{theta_k} on
#' the log scale and for \eqn{w_k} on the logit scale (\eqn{\mathrm{se} =
#' \mathrm{se}(w_k)/(w_k(1 - w_k))}{se = se(w_k)/(w_k(1 - w_k))}), transformed
#' back. AIC
#' \eqn{= -2\ell + 2q}{= -2 l + 2q}, BIC \eqn{= -2\ell + q\log n}{= -2 l + q
#' log n}.
#'
#' @section Algorithm:
#' BFGS (`stats::optim()`, relative tolerance \eqn{10^{-12}}, at most
#' `maxit` steps) from `nstart` starts, the best log-likelihood kept.
#' Start 1: units ranked by \eqn{y_i/E_i} (ties in input order) and cut
#' into \eqn{K} groups of equal size; \eqn{\beta_k}{beta_k}'s intercept the log
#' of
#' group \eqn{k}'s rate \eqn{\sum y/\sum E}{sum y/sum E} (floored at 0.1),
#' slopes 0,
#' \eqn{\theta_k = 1}{theta_k = 1}, equal weights. Starts 2 to `nstart`: the
#' same
#' intercepts plus standard normal draws and weight logits \eqn{a_k} of
#' half a standard normal draw, from R's generator after
#' `set.seed(seed)` (the C++ mirror draws the same numbers with the
#' package generator). The mixture likelihood has local maxima: `starts`
#' shows the log-likelihood each start reached, and the print method how
#' many came within 0.01 of the best; few such starts mean an unstable
#' fit (raise `nstart`, reconsider \eqn{K}). The component labels are
#' resolved by ordering the components by intercept. Lord et al. (2021)
#' give the model, not an estimation algorithm (Park and Lord 2009 fit it
#' by Gibbs sampling); EM would reach the same maxima. The C++ mirror
#' uses the package BFGS: agreement to the optimiser's tolerance. `conv`
#' is `FALSE` when the steps of the best start ran out \eqn{\theta_k <
#' 10^{-100}}{theta_k < 10^(-100)} is outside the domain; large
#' \eqn{\theta_k}{theta_k} are computed as
#' in [zicnt()].
#'
#' @section Assumptions:
#' Independent units; a fixed, known \eqn{K} (choose it by BIC); each
#' component identified (enough units in each). Components whose weight
#' runs to 0 give huge standard errors or a refused information matrix;
#' a fit where \eqn{\mu_{ki} / \theta_k < 10^{-4}}{mu_ki / theta_k < 1e-4}
#' for every unit (the Poisson boundary, no overdispersion left in that
#' component) is refused. Lord
#' et al. (2021) note that a zero-inflated model is the special case with
#' a component of mean 0.
#'
#' Errors: `y` not whole numbers from 0 or all 0; `x` not finite numeric
#' columns, one row per count; `k` not a whole number from 2 to n / 5;
#' `expo` not positive; `level` outside (0, 1); an information matrix
#' that is not positive definite at the fit.
#'
#' @param y The counts: whole numbers from 0, not all 0.
#' @param x `NULL` (intercepts only) or the covariates: a numeric vector,
#'   matrix or data frame, one row per count; an intercept is added.
#' @param k The number of components \eqn{K}: a whole number from 2.
#' @param expo `NULL` or positive exposures (offset \eqn{\log E_i}{log E_i}).
#' @param nstart The number of starts: a whole number from 1 (the
#'   quantile start alone) to 1000.
#' @param seed The seed of the random starts: a whole number from 0 to
#'   \eqn{2^{31} - 1}; the caller's random-number state is left as it was.
#' @param level The level of the intervals.
#' @param maxit The most BFGS steps: a whole number from 1.
#' @return A list of class `nbmix`: `coef` (`comp`, `term`, `est`, `se`,
#'   `z`, `p`, `lo`, `hi`), `w` (`comp`, `est`, `se`, `lo`, `hi`),
#'   `theta` (`comp`, `est`, `se`, `lo`, `hi`), `post` (an n by K matrix of
#'   \eqn{\tau_{ik}}{tau_ik}), `mean` and `var` (eq. 3.11-3.12 per unit), `cov`
#'   (of \eqn{\vartheta}{vartheta}), `loglik`, `aic`, `bic`, `npar`, `n`, `k`,
#'   `conv`, `iter`, `level`; `starts`, the maximised log-likelihood of
#'   each start (`NA` for a start where the likelihood is not finite).
#' @references
#'   Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
#'   Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
#'   Section 3.7.1, eq. 3.10-3.12, pp. 75-76.
#'
#'   Park, B.-J. and Lord, D. (2009). Application of finite mixture models
#'   for vehicle crash data analysis. *Accident Analysis and Prevention*,
#'   41(4), 683-691. doi:10.1016/j.aap.2009.03.007.
#' @seealso [zicnt()], [cmpreg()], [nbreg()].
#' @examples
#' set.seed(5)
#' x <- runif(400)
#' g <- runif(400) < 0.4
#' y <- rnbinom(400, mu = ifelse(g, exp(3 + x), exp(0.2 + x)), size = 3)
#' r <- nbmix(y, x)
#' r$w
#' r$coef
#' @export
nbmix <- function(y, x = NULL, k = 2, expo = NULL, nstart = 10,
                  seed = 1, level = 0.95, maxit = 1000) {
  fn <- "nbmix"
  y <- .esvec(y, "y", NULL, fn)
  if (any(y < 0 | y != floor(y))) {
    .ckstop(fn, "`y` must be whole numbers from 0")
  }
  if (!any(y > 0)) .ckstop(fn, "`y` has no events: every count is 0")
  n <- length(y)
  xm <- cbind(1, if (is.null(x)) matrix(0, n, 0L) else .esxm(x, n, fn, "x"))
  if (!.esok(k, 2, n / 5, whole = TRUE)) {
    .ckstop(fn, "`k` must be one whole number from 2 to n / 5")
  }
  ex <- if (is.null(expo)) rep(1, n) else .esexpo(expo, y, fn)
  off <- log(ex)
  if (!.esok(nstart, 1, 1000, whole = TRUE)) {
    .ckstop(fn, "`nstart` must be one whole number from 1 to 1000")
  }
  if (!.esok(seed, 0, 2^31 - 1, whole = TRUE)) {
    .ckstop(fn, "`seed` must be one whole number from 0 to 2^31 - 1")
  }
  lv <- .eslev(level, fn)
  if (!.esok(maxit, 1, Inf, whole = TRUE)) {
    .ckstop(fn, "`maxit` must be one whole number from 1")
  }
  p <- ncol(xm)
  gq <- ceiling(rank(y / ex, ties.method = "first") * k / n)
  b0 <- vapply(seq_len(k), function(j) {
    log(max(0.1, sum(y[gq == j]) / sum(ex[gq == j])))
  }, 0)
  # starts: the quantile start, then nstart - 1 random perturbations of it
  # (k normals for the intercepts, k - 1 for the weights' logits, drawn in
  # that order start by start after set.seed(seed))
  z <- .clseed(as.integer(seed), stats::rnorm((nstart - 1L) * (2L * k - 1L)))
  ev <- function(t) .nmll(t, y, xm, off, k)
  ls <- rep(NA_real_, nstart)
  o <- NULL
  for (s in seq_len(nstart)) {
    bs <- b0
    as <- rep(0, k - 1L)
    if (s > 1L) {
      zs <- z[(s - 2L) * (2L * k - 1L) + seq_len(2L * k - 1L)]
      bs <- b0 + zs[seq_len(k)]
      as <- 0.5 * zs[k + seq_len(k - 1L)]
    }
    th0 <- c(as.vector(rbind(bs, matrix(0, p - 1L, k))), rep(0, k), as)
    if (!is.finite(ev(th0)$l)) next
    os <- stats::optim(th0, function(t) -ev(t)$l, function(t) -ev(t)$g,
                       method = "BFGS",
                       control = list(reltol = 1e-12, maxit = maxit))
    ls[s] <- -os$value
    if (is.null(o) || -os$value > -o$value) o <- os
  }
  if (is.null(o)) .ckstop(fn, "no start gives a finite likelihood")
  # the Poisson boundary: a component whose extra variance mu / theta is
  # below 1e-4 of its mean for every unit has no overdispersion left, and
  # its log(theta) is not identified (the optimisers wander along a flat
  # likelihood)
  e0 <- ev(o$par)
  if (any(apply(e0$mu, 2L, max) / e0$th < 1e-4)) {
    .ckstop(fn, paste("a component reaches the Poisson boundary (mu / theta",
                      "< 1e-4): its counts show no overdispersion; fit",
                      "fewer components or a Poisson model for it"))
  }
  v <- .rshcov(o$par, function(t) -ev(t)$g)
  if (is.null(v)) {
    .ckstop(fn, "the information matrix is not positive definite at the fit")
  }
  r <- .nmout(o, v, ev, y, xm, x, k, lv, n)
  r$starts <- ls
  r
}

#' Log-likelihood `l`, score `g`, posteriors, means and weights at t.
#' @noRd
.nmll <- function(t, y, xm, off, k) {
  p <- ncol(xm)
  n <- length(y)
  b <- matrix(t[seq_len(p * k)], p)
  th <- exp(t[p * k + seq_len(k)])
  if (any(!is.finite(th) | th < 1e-100)) {
    return(list(l = -Inf, g = rep(NaN, length(t))))
  }
  a <- c(0, t[p * k + k + seq_len(k - 1L)])
  w <- exp(a - max(a))
  w <- w / sum(w)
  lf <- mu <- de <- dt <- matrix(0, n, k)
  for (j in seq_len(k)) {
    cp <- .zicp(y, off + drop(xm %*% b[, j]), th[j])
    lf[, j] <- log(w[j]) + cp$lf
    mu[, j] <- cp$mu
    de[, j] <- cp$d
    dt[, j] <- cp$dt
  }
  m <- apply(lf, 1, max)
  s <- rowSums(exp(lf - m))
  tau <- exp(lf - m) / s
  gb <- crossprod(xm, tau * de)
  g <- c(as.vector(gb), colSums(tau * dt), colSums(tau)[-1L] - n * w[-1L])
  l <- sum(m + log(s))
  if (!is.finite(l) || any(!is.finite(g))) {
    return(list(l = -Inf, g = rep(NaN, length(t))))
  }
  list(l = l, g = g, tau = tau, mu = mu, w = w, th = th)
}

#' The result list of nbmix(): components in increasing order of their
#' intercepts, the covariance carried through the relabelling.
#' @noRd
.nmout <- function(o, v, ev, y, xm, x, k, lv, n) {
  p <- ncol(xm)
  q <- length(o$par)
  pm <- order(o$par[(seq_len(k) - 1L) * p + 1L])
  ia <- function(j) if (j == 1L) NA else p * k + k + j - 1L
  jm <- matrix(0, q, q)
  for (j in seq_len(k)) {
    jm[(j - 1L) * p + seq_len(p), (pm[j] - 1L) * p + seq_len(p)] <- diag(p)
    jm[p * k + j, p * k + pm[j]] <- 1
    if (j > 1L) {
      if (!is.na(ia(pm[j]))) jm[ia(j), ia(pm[j])] <- 1
      if (!is.na(ia(pm[1L]))) jm[ia(j), ia(pm[1L])] <- -1
    }
  }
  tt <- drop(jm %*% o$par)
  v <- jm %*% v %*% t(jm)
  e <- ev(tt)
  zq <- stats::qnorm(1 - (1 - lv) / 2)
  se <- sqrt(diag(v))
  ib <- seq_len(p * k)
  cf <- data.frame(
    comp = rep(seq_len(k), each = p), term = rep(.zinm(x, p, "x"), k),
    est = tt[ib], se = se[ib], z = tt[ib] / se[ib],
    p = 2 * stats::pnorm(-abs(tt[ib] / se[ib])),
    lo = tt[ib] - zq * se[ib], hi = tt[ib] + zq * se[ib]
  )
  it <- p * k + seq_len(k)
  th <- data.frame(comp = seq_len(k), est = e$th, se = e$th * se[it],
                   lo = exp(tt[it] - zq * se[it]),
                   hi = exp(tt[it] + zq * se[it]))
  w <- e$w
  ja <- p * k + k + seq_len(k - 1L)
  gw <- (diag(w) - outer(w, w))[, -1L, drop = FALSE]
  sw <- sqrt(diag(gw %*% v[ja, ja, drop = FALSE] %*% t(gw)))
  sl <- sw / (w * (1 - w))
  wt <- data.frame(comp = seq_len(k), est = w, se = sw,
                   lo = stats::plogis(stats::qlogis(w) - zq * sl),
                   hi = stats::plogis(stats::qlogis(w) + zq * sl))
  m1 <- drop(e$mu %*% w)
  ll <- e$l
  structure(list(
    coef = cf, w = wt, theta = th, post = e$tau, mean = m1,
    var = m1 + drop(e$mu^2 %*% (w * (1 + 1 / e$th))) - m1^2, cov = v,
    loglik = ll, aic = -2 * ll + 2 * q, bic = -2 * ll + q * log(n),
    npar = q, n = n, k = k, conv = o$convergence == 0L,
    iter = unname(o$counts[2L]), level = lv
  ), class = "nbmix")
}

#' @export
print.nbmix <- function(x, ...) {
  cat("nbmix: mixture of", x$k, "negative binomial regressions,", x$n,
      "counts; log-likelihood", format(x$loglik, digits = 6), "AIC",
      format(x$aic, digits = 6), "BIC", format(x$bic, digits = 6), "\n")
  cat("weights:\n")
  print(format(x$w, digits = 4), row.names = FALSE)
  cat("theta (inverse dispersion):\n")
  print(format(x$theta, digits = 4), row.names = FALSE)
  print(format(x$coef, digits = 4), row.names = FALSE)
  st <- x$starts[is.finite(x$starts)]
  cat("starts:", length(x$starts), "; within 0.01 of the best:",
      sum(st > x$loglik - 0.01), "; log-likelihoods from",
      format(min(st), digits = 6), "to", format(max(st), digits = 6), "\n")
  if (!x$conv) cat("note: the optimiser did not converge\n")
  invisible(x)
}
