# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

#' Mixed (random-parameters) logit for an unordered outcome
#'
#' Maximum simulated likelihood fit of the mixed logit with unit
#' covariates and category-specific coefficients, some of them random
#' across units (normal or lognormal), the integral over their
#' distribution simulated with Halton draws: the random-parameters model
#' Lord, Qin and Geedipally (2021, section 4.4.3) use for crash severity
#' when a covariate's effect varies from crash to crash.
#'
#' @section Notation and model:
#' Units \eqn{i = 1, \dots, n}{i = 1, ..., n}, outcome \eqn{y_i} among
#' categories
#' \eqn{1, \dots, J}{1, ..., J} (the levels of `y`; `ref` has all coefficients
#' 0),
#' covariates \eqn{x_i} (intercept first). For category \eqn{j \ne ref}{j !=
#' ref}
#' and term \eqn{c}: a fixed coefficient \eqn{\beta_{jc}}{beta_jc}, or, for a
#' term
#' in `rand`, a random one, independent across units, terms and
#' categories: normal \eqn{\beta_{ijc} = \mu_{jc} +
#' \sigma_{jc}z_{ijc}}{beta_ijc = mu_jc + sigma_jcz_ijc} or
#' lognormal \eqn{\beta_{ijc} = \exp(\mu_{jc} + \sigma_{jc}z_{ijc})}{beta_ijc =
#' exp(mu_jc + sigma_jcz_ijc)}
#' (positive; give the covariate the sign the effect should have), with
#' \eqn{z \sim N(0, 1)}{z ~ N(0, 1)}. Lord et al. (2021, eq. 4.9):
#' \deqn{P_{ij} = \int \frac{e^{x_i^\top\beta_j}}{\sum_{l=1}^J
#'   e^{x_i^\top\beta_l}} f(\beta \mid \phi)\,d\beta,}{P_ij = integral of
#'   exp(x_i' b_j) / sum_l exp(x_i' b_l) f(b | phi) db,}
#' simulated as \eqn{\check P_{ij} = R^{-1}\sum_{r=1}^R L_{ijr}}{check P_ij =
#' R^(-1)sum_r=1^R L_ijr}, \eqn{L_{ijr}}
#' the logit probability at the draw \eqn{\beta^{(r)}_i}{beta^((r))_i}.
#'
#' @section Estimator and variance:
#' \eqn{\vartheta}{vartheta} (the fixed coefficients and the
#' \eqn{\mu_{jc}}{mu_jc}, category
#' by category, then the \eqn{\sigma_{jc}}{sigma_jc}) maximises the simulated
#' log-likelihood \eqn{\check\ell = \sum_i\log\check P_{iy_i}}{check l = sum_i
#' logcheck P_iy_i} (McFadden
#' and Train 2000). Its score is exact for \eqn{\check\ell}{check l}:
#' \deqn{\frac{\partial\check\ell}{\partial\vartheta} = \sum_i
#'   \frac{1}{R\check P_{iy_i}}\sum_r L_{iy_ir}\sum_{j}(1(j = y_i) -
#'   L_{ijr})\frac{\partial V_{ijr}}{\partial\vartheta},}{d l / d theta =
#'   sum_i 1 / (R P_i) sum_r L_iyr sum_j (1(j = y) - L_ijr) d V_ijr / d
#'   theta,}
#' \eqn{V_{ijr} = x_i^\top\beta^{(r)}_{ij}}{V_ijr = x_i^(')beta^((r))_ij}, with
#' \eqn{\partial V/\partial
#' \mu_{jc} = x_{ic}}{d V/d mu_jc = x_ic}, \eqn{\partial V/\partial\sigma_{jc}
#' = x_{ic}z}{d V/dsigma_jc = x_icz} (normal)
#' and both multiplied by \eqn{\beta_{ijc}}{beta_ijc} (lognormal). The
#' covariance is
#' the inverse of a central-difference Hessian of this score (steps
#' \eqn{10^{-5}\max(1, |\vartheta_j|)}{10^(-5)max(1, |vartheta_j|)}),
#' conditional on the draws (the
#' simulation noise is not included); Wald intervals. \eqn{\sigma}{sigma} and
#' \eqn{-\sigma}{-sigma} give the same model (not quite the same simulated
#' likelihood, the draws not being symmetric): `sd` rows report
#' \eqn{\hat\sigma}{sigma_hat} as estimated, `dstat` uses
#' \eqn{|\hat\sigma|}{|sigma_hat|}.
#' `dstat` gives the mean and standard deviation of each random
#' coefficient: \eqn{\mu, |\sigma|}{mu, |sigma|} (normal) and \eqn{e^{\mu +
#' \sigma^2/2}}{e^(mu + sigma^2/2)}, \eqn{e^{\mu +
#' \sigma^2/2}\sqrt{e^{\sigma^2} - 1}}{e^(mu + sigma^2/2)sqrt(e^(sigma^2) - 1)}
#' (lognormal), and the share of units with a positive coefficient
#' (normal: \eqn{\Phi(\mu/|\sigma|)}{Phi(mu/|sigma|)}).
#'
#' @section Algorithm:
#' Halton draws (Bhat 2001): dimension \eqn{d} (the random coefficients in
#' the order of \eqn{\vartheta}{vartheta}) uses the radical-inverse sequence in
#' the
#' \eqn{d}-th prime base, its first 10 elements discarded, unit \eqn{i}
#' taking the elements \eqn{(i - 1)R + 1, \dots, iR}{(i - 1)R + 1, ..., iR} of
#' what remains;
#' \eqn{z = \Phi^{-1}(u)}{z = Phi^(-1)(u)}. The draws are fixed for the whole
#' fit. BFGS
#' (`stats::optim()`, relative tolerance \eqn{10^{-12}}, at most `maxit`
#' steps): the multinomial logit first (`llmnl`), then the mixed model
#' from its estimate with every \eqn{\sigma = 0.1}{sigma = 0.1} (at \eqn{\sigma
#' = 0}{sigma = 0}
#' the score in \eqn{\sigma}{sigma} vanishes by symmetry). Cost \eqn{O(nRJp)}
#' per
#' evaluation. The C++ mirror uses the same draws and the package BFGS:
#' agreement to the optimiser's tolerance. `conv` is `FALSE` when the steps
#' ran out.
#'
#' @section Assumptions:
#' Independent units; the distributions and which coefficients are random
#' chosen in advance; random coefficients independent of each other and
#' of the covariates. The estimator is consistent as \eqn{R} grows faster
#' than \eqn{\sqrt n}{sqrt(n)}; with few draws it is biased: compare fits with
#' larger `ndraw`. A \eqn{\sigma}{sigma} near 0 makes the likelihood flat in its
#' sign and the information near singular (refused when not positive
#' definite); a likelihood-ratio test of \eqn{\sigma = 0}{sigma = 0} lies on the
#' boundary and is not computed.
#'
#' Errors: `y` with missing values or fewer than 3 categories; `rand` not
#' names of columns of `x` (or `"(Intercept)"`); `dist` not `"n"` or
#' `"ln"` for each; `ref` not a category; `x` not finite numeric columns;
#' `ndraw` not a whole number from 10 to 10000; `level` outside (0, 1); an
#' information matrix that is not positive definite at the fit.
#'
#' @param y The outcome: a factor, or text or numbers taken as categories
#'   (sorted), no missing values, 3 categories or more.
#' @param x The unit covariates: a numeric vector, matrix or data frame,
#'   one row per unit; an intercept is added.
#' @param rand The terms with random coefficients (in every category but
#'   the reference): names of columns of `x` (`"x1"`, ... when unnamed) or
#'   `"(Intercept)"`.
#' @param dist The distribution of each `rand` term: `"n"` (normal) or
#'   `"ln"` (lognormal), recycled.
#' @param ref The reference category: a label or a position.
#' @param ndraw The Halton draws per unit \eqn{R}: a whole number from 10
#'   to 10000.
#' @param level The level of the intervals.
#' @param maxit The most BFGS steps of each fit: a whole number from 1.
#' @return A list of class `mxlgt`: `coef` (`cat`, `term`, `type`
#'   `"fixed"`, `"mean"` or `"sd"`, `dist`, `est`, `se`, `z`, `p`, `lo`,
#'   `hi`; for lognormal terms `mean` and `sd` are \eqn{\mu, \sigma}{mu, sigma}
#'   of
#'   \eqn{\log\beta}{logbeta}), `dstat` (`cat`, `term`, `dist`, `mean`, `sd`,
#'   `pos`), `loglik` (simulated), `llmnl`, `aic`, `npar`, `prob` (an n by
#'   J matrix of simulated \eqn{\check P_{ij}}{check P_ij}), `cov`, `ndraw`,
#'   `n`,
#'   `conv`, `iter`, `level`.
#' @references
#'   Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
#'   Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
#'   Section 4.4.3, eq. 4.9, pp. 116-117.
#'
#'   McFadden, D. and Train, K. (2000). Mixed MNL models for discrete
#'   response. *Journal of Applied Econometrics*, 15(5), 447-470.
#'   doi:10.1002/1099-1255(200009/10)15:5<447::AID-JAE570>3.0.CO;2-1.
#'
#'   Bhat, C. R. (2001). Quasi-random maximum simulated likelihood
#'   estimation of the mixed multinomial logit model. *Transportation
#'   Research Part B*, 35(7), 677-693. doi:10.1016/S0191-2615(00)00014-X.
#'
#'   Milton, J. C., Shankar, V. N. and Mannering, F. L. (2008). Highway
#'   accident severities and the mixed logit model: an exploratory
#'   empirical analysis. *Accident Analysis and Prevention*, 40(1),
#'   260-266. doi:10.1016/j.aap.2007.06.006.
#'
#'   Train, K. E. (2009). *Discrete Choice Methods with Simulation*, 2nd
#'   ed. Cambridge University Press. Chapters 6 and 9 (mixed logit,
#'   Halton draws).
#' @seealso [mnlogt()], [nstlgt()].
#' @examples
#' set.seed(2)
#' n <- 400
#' x <- data.frame(spd = rnorm(n), dark = rbinom(n, 1, 0.3))
#' y <- sample(c("PDO", "inj", "KA"), n, TRUE)
#' mxlgt(y, x, rand = "spd", ndraw = 50)$coef
#' @export
mxlgt <- function(y, x, rand, dist = "n", ref = NULL, ndraw = 100,
                  level = 0.95, maxit = 1000) {
  fn <- "mxlgt"
  if (anyNA(y) || !length(y)) .ckstop(fn, "`y` must have no missing values")
  f <- factor(y)
  lv <- levels(f)
  jj <- length(lv)
  if (jj < 3L) .ckstop(fn, "`y` needs 3 categories or more")
  n <- length(f)
  xm <- cbind(1, .esxm(x, n, fn, "x"))
  p <- ncol(xm)
  tn <- .zinm(x, p, "x")
  rc <- match(as.character(rand), tn)
  if (!length(rc) || anyNA(rc) || anyDuplicated(rc)) {
    .ckstop(fn, "`rand` must name columns of `x`")
  }
  if (!is.character(dist) || !length(dist) || !all(dist %in% c("n", "ln"))) {
    .ckstop(fn, "`dist` must be \"n\" or \"ln\" for each `rand` term")
  }
  ds <- rep_len(dist, length(rc))[order(rc)]
  rc <- sort(rc)
  r <- .nlref(ref, lv, fn)
  if (!.esok(ndraw, 10, 10000, whole = TRUE)) {
    .ckstop(fn, "`ndraw` must be one whole number from 10 to 10000")
  }
  lvl <- .eslev(level, fn)
  if (!.esok(maxit, 1, Inf, whole = TRUE)) {
    .ckstop(fn, "`maxit` must be one whole number from 1")
  }
  nj <- setdiff(seq_len(jj), r)
  nd <- (jj - 1L) * length(rc)
  st <- list(yi = as.integer(f), xm = xm, nj = nj, jj = jj, rc = rc,
             ln = ds == "ln", z = .mxdraw(n, ndraw, nd), nd = nd)
  qb <- (jj - 1L) * p
  e0 <- function(t) .nlll(t, list(yi = st$yi, xm = xm, r = r,
                                   id = seq_len(jj), m = jj), 0L)
  o0 <- stats::optim(rep(0, qb), function(t) -e0(t)$l, function(t) -e0(t)$g,
                     method = "BFGS",
                     control = list(reltol = 1e-12, maxit = maxit))
  ev <- function(t) .mxll(t, st)
  o <- stats::optim(c(o0$par, rep(0.1, nd)), function(t) -ev(t)$l,
                    function(t) -ev(t)$g, method = "BFGS",
                    control = list(reltol = 1e-12, maxit = maxit))
  v <- .rshcov(o$par, function(t) -ev(t)$g)
  if (is.null(v)) {
    .ckstop(fn, "the information matrix is not positive definite at the fit")
  }
  .mxout(o, v, ev(o$par), -o0$value, st, lv, tn, ds, lvl, ndraw)
}

#' Halton normals: a list of nd matrices n by R; dimension d in the d-th
#' prime base, elements 11 to 10 + n R, unit i the rows' block i.
#' @noRd
.mxdraw <- function(n, rr, nd) {
  pr <- integer(0)
  k <- 2L
  while (length(pr) < nd) {
    if (all(k %% pr != 0L)) pr <- c(pr, k)
    k <- k + 1L
  }
  lapply(seq_len(nd), function(d) {
    u <- .mxhal(10 + seq_len(n * rr), pr[d])
    matrix(stats::qnorm(u), n, rr, byrow = TRUE)
  })
}

#' The radical inverse of the whole numbers k in base b.
#' @noRd
.mxhal <- function(k, b) {
  h <- numeric(length(k))
  f <- 1 / b
  while (any(k > 0)) {
    h <- h + f * (k %% b)
    k <- k %/% b
    f <- f / b
  }
  h
}

#' Simulated log-likelihood `l`, score `g` and probabilities at t.
#' @noRd
.mxll <- function(t, st) {
  xm <- st$xm
  n <- nrow(xm)
  p <- ncol(xm)
  jj <- st$jj
  nr <- length(st$rc)
  rr <- ncol(st$z[[1L]])
  q <- length(t)
  bad <- list(l = -Inf, g = rep(NaN, q))
  s <- numeric(n)
  pr <- matrix(0, n, jj)
  a <- matrix(0, n, q)
  iy <- cbind(seq_len(n), st$yi)
  for (k in seq_len(rr)) {
    vv <- matrix(0, n, jj)
    dm <- ds <- vector("list", jj)
    for (a1 in seq_along(st$nj)) {
      j <- st$nj[a1]
      b <- t[(a1 - 1L) * p + seq_len(p)]
      bm <- matrix(b, n, p, byrow = TRUE)
      dm[[j]] <- xm
      ds[[j]] <- matrix(0, n, nr)
      for (h in seq_len(nr)) {
        c1 <- st$rc[h]
        d <- (a1 - 1L) * nr + h
        zz <- st$z[[d]][, k]
        sg <- t[(jj - 1L) * p + d]
        bi <- b[c1] + sg * zz
        if (st$ln[h]) bi <- exp(bi)
        bm[, c1] <- bi
        dm[[j]][, c1] <- xm[, c1] * if (st$ln[h]) bi else 1
        ds[[j]][, h] <- dm[[j]][, c1] * zz
      }
      vv[, j] <- rowSums(xm * bm)
    }
    mx <- apply(vv, 1L, max)
    ev <- exp(vv - mx)
    lk <- ev / rowSums(ev)
    ly <- lk[iy]
    s <- s + ly
    pr <- pr + lk
    w <- -lk * ly
    w[iy] <- w[iy] + ly
    for (a1 in seq_along(st$nj)) {
      j <- st$nj[a1]
      a[, (a1 - 1L) * p + seq_len(p)] <- a[, (a1 - 1L) * p + seq_len(p)] +
        w[, j] * dm[[j]]
      if (nr) {
        id <- (jj - 1L) * p + (a1 - 1L) * nr + seq_len(nr)
        a[, id] <- a[, id] + w[, j] * ds[[j]]
      }
    }
  }
  l <- sum(log(s / rr))
  g <- colSums(a / s)
  if (!is.finite(l) || any(!is.finite(g))) return(bad)
  list(l = l, g = g, prob = pr / rr)
}

#' The result list of mxlgt().
#' @noRd
.mxout <- function(o, v, e, llm, st, lv, tn, ds, lvl, rr) {
  p <- ncol(st$xm)
  jj <- st$jj
  nr <- length(st$rc)
  est <- o$par
  se <- sqrt(diag(v))
  qb <- (jj - 1L) * p
  ii <- seq_len(qb + (jj - 1L) * nr)
  isd <- ii > qb
  ty <- rep("fixed", qb)
  dd <- rep("", qb)
  for (a1 in seq_len(jj - 1L)) {
    ty[(a1 - 1L) * p + st$rc] <- "mean"
    dd[(a1 - 1L) * p + st$rc] <- ds
  }
  ncat <- lv[st$nj]
  zq <- stats::qnorm(1 - (1 - lvl) / 2)
  cf <- data.frame(
    cat = c(rep(ncat, each = p), rep(ncat, each = nr)),
    term = c(rep(tn, jj - 1L), rep(tn[st$rc], jj - 1L)),
    type = c(ty, rep("sd", (jj - 1L) * nr)),
    dist = c(dd, rep(ds, jj - 1L)),
    est = est, se = se, z = est / se, p = 2 * stats::pnorm(-abs(est / se)),
    lo = est - zq * se, hi = est + zq * se
  )
  mu <- est[cf$type == "mean"]
  sg <- abs(est[isd])
  ln <- rep(ds, jj - 1L) == "ln"
  em <- exp(mu + sg^2 / 2)
  dst <- data.frame(
    cat = rep(ncat, each = nr), term = rep(tn[st$rc], jj - 1L),
    dist = rep(ds, jj - 1L),
    mean = ifelse(ln, em, mu), sd = ifelse(ln, em * sqrt(expm1(sg^2)), sg),
    pos = ifelse(ln, 1, stats::pnorm(mu / sg))
  )
  pr <- e$prob
  colnames(pr) <- lv
  ll <- -o$value
  q <- length(est)
  structure(list(
    coef = cf, dstat = dst, loglik = ll, llmnl = llm, aic = -2 * ll + 2 * q,
    npar = q, prob = pr, cov = v, ndraw = rr, n = nrow(st$xm),
    conv = o$convergence == 0L, iter = unname(o$counts[2L]), level = lvl
  ), class = "mxlgt")
}

#' @export
print.mxlgt <- function(x, ...) {
  cat("mxlgt: mixed logit,", x$n, "units,", x$ndraw,
      "Halton draws; simulated log-likelihood",
      format(x$loglik, digits = 6), "(multinomial logit",
      format(x$llmnl, digits = 6), ")\n")
  print(format(x$coef, digits = 4), row.names = FALSE)
  cat("random coefficients:\n")
  print(format(x$dstat, digits = 4), row.names = FALSE)
  if (!x$conv) cat("note: the optimiser did not converge\n")
  invisible(x)
}
