# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

#' Nested logit for an unordered outcome (crash severity)
#'
#' Full-information maximum likelihood fit of the nested logit model with
#' unit covariates and category-specific coefficients: the categories (the
#' severity levels of a crash, say) are grouped into nests whose members
#' share unobserved factors, which relaxes, between nests, the
#' independence of irrelevant alternatives of the multinomial logit
#' ([mnlogt()]) (Lord, Qin and Geedipally 2021, section 4.4.2). Reported
#' are the coefficients, each nest's parameter with its test against 1 and
#' the check \eqn{0 < \lambda \le 1}{0 < lambda <= 1}, the likelihood-ratio
#' test against the
#' multinomial logit, and the fitted probabilities.
#'
#' @section Notation and model:
#' Units \eqn{i = 1, \dots, n}{i = 1, ..., n}, outcome \eqn{y_i} among
#' categories
#' \eqn{1, \dots, J}{1, ..., J} (the levels of `y`; the reference `ref` has
#' \eqn{\beta_{ref} = 0}{beta_ref = 0}), covariates \eqn{x_i} with an intercept,
#' \eqn{V_{ij} = x_i^\top\beta_j}{V_ij = x_i^(')beta_j}, nests \eqn{B_1, \dots,
#' B_M}{B_1, ..., B_M}
#' partitioning the categories (`nest`; a category named in no nest is a
#' nest of its own, with \eqn{\lambda = 1}{lambda = 1}, where
#' \eqn{\lambda}{lambda} is not
#' identified), nest parameters \eqn{\lambda_m > 0}{lambda_m > 0}. With
#' \eqn{S_{im} =
#' \sum_{l \in B_m} e^{V_{il}/\lambda_m}}{S_im = sum_(l in B_m)
#' e^(V_il/lambda_m)} and the inclusive value (logsum)
#' \eqn{I_{im} = \log S_{im}}{I_im = log S_im},
#' \deqn{P_{ij} = P_i(B_m)\,P_i(j \mid B_m),\quad P_i(j \mid B_m) =
#'   \frac{e^{V_{ij}/\lambda_m}}{S_{im}},\quad P_i(B_m) =
#'   \frac{e^{\lambda_m I_{im}}}{\sum_{h=1}^M e^{\lambda_h I_{ih}}},\
#'   j \in B_m.}{P_ij = P(B_m) P(j | B_m), P(j | B_m) = exp(V_ij /
#'   lambda_m) / S_m, P(B_m) = exp(lambda_m I_m) / sum_h exp(lambda_h
#'   I_h).}
#' This is Lord et al. (2021, eq. 4.8a-4.8c) with the lower-level
#' coefficients written as \eqn{\beta_{j \mid m} = \beta_j/\lambda_m}{beta_(j |
#' m) = beta_j/lambda_m} and
#' the nest terms absorbed in the \eqn{\beta_j}{beta_j} (the same model and
#' likelihood; it is the form `mlogit::mlogit(nests =)` fits, which Lord
#' et al. use in their exercise 4.2). All \eqn{\lambda_m = 1}{lambda_m = 1} is
#' the
#' multinomial logit; \eqn{\lambda_m < 1}{lambda_m < 1} means correlated
#' unobserved
#' factors within nest \eqn{m}. Consistency with utility maximisation
#' needs \eqn{0 < \lambda_m \le 1}{0 < lambda_m <= 1} (Lord et al. 2021,
#' section 4.4.2, after
#' McFadden 1981): the estimate is not constrained, and `lambda$rum` is
#' `FALSE` for an estimate above 1. With `common = TRUE` one
#' \eqn{\lambda}{lambda}
#' is shared by every nest of two or more categories.
#'
#' @section Estimator and variance:
#' \eqn{\vartheta = (\beta_j\ (j \ne ref), \log\lambda_m)}{vartheta = (beta_j
#' (j != ref), loglambda_m)} maximises
#' \eqn{\ell = \sum_i\log P_{iy_i}}{l = sum_i log P_iy_i} (full information;
#' the sequential
#' estimator understates the standard errors, Lord et al. 2021). For
#' \eqn{y_i = k \in B_m}{y_i = k in B_m} and \eqn{j \in B_l}{j in B_l}, with
#' \eqn{\bar V_{ih} =
#' \sum_{l \in B_h} P_i(l \mid B_h)V_{il}}{Vbar_ih = sum_(l in B_h) P_i(l |
#' B_h)V_il},
#' \deqn{\frac{\partial\log P_{ik}}{\partial V_{ij}} = \frac{1(j =
#'   k)}{\lambda_m} + 1(l = m)\frac{\lambda_m - 1}{\lambda_m}P_i(j \mid
#'   B_m) - P_{ij},}{d log P_ik / d V_ij = 1(j = k) / lambda_m + 1(l = m)
#'   (lambda_m - 1) / lambda_m P(j | B_m) - P_ij,}
#' \deqn{\frac{\partial\log P_{ik}}{\partial\lambda_h} = 1(h =
#'   m)\Big[I_{im} - \frac{V_{ik} + (\lambda_m - 1)\bar V_{im}}{
#'   \lambda_m^2}\Big] - P_i(B_h)\Big(I_{ih} - \frac{\bar V_{ih}}{
#'   \lambda_h}\Big)}{d log P_ik / d lambda_h = 1(h = m) (I_m - (V_ik +
#'   (lambda_m - 1) Vbar_m) / lambda_m^2) - P(B_h) (I_h - Vbar_h /
#'   lambda_h)}
#' (derived from the formulas above), and \eqn{\partial/\partial\log
#' \lambda = \lambda\,\partial/\partial\lambda}{d/d log lambda = lambda
#' d/dlambda}. The covariance is the
#' inverse of a central-difference Hessian of this score (steps
#' \eqn{10^{-5}\max(1, |\vartheta_j|)}{10^(-5)max(1, |vartheta_j|)});
#' \eqn{\mathrm{se}(\hat\lambda) =
#' \hat\lambda\,\mathrm{se}(\log\hat\lambda)}{se(lambda_hat) = lambda_hat
#' se(loglambda_hat)}; Wald intervals (for
#' \eqn{\lambda}{lambda} on the log scale). `lambda$t` \eqn{= (\hat\lambda -
#' 1)/\mathrm{se}(\hat\lambda)}{= (lambda_hat - 1)/se(lambda_hat)} and
#' `lambda$p` \eqn{= \Phi(t)}{= Phi(t)}, the
#' one-sided test of \eqn{\lambda = 1}{lambda = 1} against \eqn{\lambda <
#' 1}{lambda < 1} (Lord et
#' al. 2021, section 4.4.2). `lr` \eqn{= 2(\ell_{NL} - \ell_{MNL})}{= 2(l_NL -
#' l_MNL)} with
#' the multinomial logit fitted by the same code (every \eqn{\lambda =
#' 1}{lambda = 1}), referred to \eqn{\chi^2}{chi^2} on `df` = the number of
#' \eqn{\lambda}{lambda}s.
#'
#' @section Algorithm:
#' BFGS (`stats::optim()`, relative tolerance \eqn{10^{-12}}, at most
#' `maxit` steps): the multinomial logit from \eqn{\beta = 0}{beta = 0}, then
#' the
#' nested model from its estimate and \eqn{\lambda = 1}{lambda = 1}. Inclusive
#' values
#' and \eqn{\log\sum_h e^{\lambda_h I_{ih}}}{log sum_h e^(lambda_h I_ih)} as
#' log-sum-exp. The C++
#' mirror uses the package BFGS from the same starts: agreement to the
#' optimiser's tolerance. `conv` is `FALSE` when the steps ran out.
#'
#' @section Assumptions:
#' Independent units; the nesting structure fixed in advance (it is not
#' searched); the independence of irrelevant alternatives still holds
#' within each nest. A nest of all categories does not identify its
#' \eqn{\lambda}{lambda} and is refused; with only one-category nests the fit is
#' the multinomial logit (`lr` is then `NA`). A \eqn{\lambda}{lambda} running
#' to 0
#' or a category with no units makes the information singular: refused.
#'
#' Errors: `y` with missing values, fewer than 3 categories or a category
#' with no units; `nest` not a list of category labels, each named at
#' most once; `ref` not a category; `x` not finite numeric columns, one
#' row per unit; `level` outside (0, 1); an information matrix that is not
#' positive definite at the fit.
#'
#' @param y The outcome: a factor, or text or numbers taken as categories
#'   (sorted), no missing values, 3 categories or more.
#' @param x `NULL` (intercepts only) or the unit covariates: a numeric
#'   vector, matrix or data frame, one row per unit; an intercept is
#'   added.
#' @param nest The nests: a list of category labels (names are the nest
#'   names), e.g. `list(noinj = c("PDO", "C"), inj = c("B", "A", "K"))`.
#' @param ref The reference category: a label or a position; the first
#'   level by default.
#' @param common `TRUE` for one \eqn{\lambda}{lambda} shared by all nests of two
#'   or more categories.
#' @param level The level of the intervals.
#' @param maxit The most BFGS steps of each fit: a whole number from 1.
#' @return A list of class `nstlgt`: `coef` (`cat`, `term`, `est`, `se`,
#'   `z`, `p`, `lo`, `hi`), `lambda` (`nest`, `est`, `se`, `lo`, `hi`, `t`,
#'   `p`, `rum`), `lr`, `df`, `plr`, `llmnl`, `loglik`, `aic`, `npar`,
#'   `prob` (an n by J matrix of \eqn{P_{ij}}, columns the categories),
#'   `nests` (the nest of each category), `cov`, `n`, `conv`, `iter`,
#'   `level`.
#' @references
#'   Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
#'   Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
#'   Section 4.4.2, eq. 4.8a-4.8c, pp. 111-114.
#'
#'   McFadden, D. (1981). Econometric models of probabilistic choice. In
#'   Manski, C. and McFadden, D. (eds.), *Structural Analysis of Discrete
#'   Data with Econometric Applications*. MIT Press, Cambridge, MA,
#'   pp. 198-272.
#'
#'   Train, K. E. (2009). *Discrete Choice Methods with Simulation*, 2nd
#'   ed. Cambridge University Press. Chapter 4 (nested logit).
#' @seealso [mnlogt()], [mxlgt()].
#' @examples
#' set.seed(1)
#' x <- runif(500)
#' y <- sample(c("PDO", "C", "B", "AK"), 500, TRUE)
#' r <- nstlgt(y, x, nest = list(minor = c("PDO", "C")), ref = "PDO")
#' r$lambda
#' @export
nstlgt <- function(y, x = NULL, nest, ref = NULL, common = FALSE,
                   level = 0.95, maxit = 1000) {
  fn <- "nstlgt"
  if (anyNA(y) || !length(y)) .ckstop(fn, "`y` must have no missing values")
  f <- factor(y)
  lv <- levels(f)
  jj <- length(lv)
  if (jj < 3L) .ckstop(fn, "`y` needs 3 categories or more")
  if (any(tabulate(f, jj) == 0L)) {
    .ckstop(fn, "every category of `y` needs units")
  }
  n <- length(f)
  yi <- as.integer(f)
  xm <- cbind(1, if (is.null(x)) matrix(0, n, 0L) else .esxm(x, n, fn, "x"))
  r <- .nlref(ref, lv, fn)
  nm <- .nlnest(nest, lv, fn)
  if (!is.logical(common) || length(common) != 1L || is.na(common)) {
    .ckstop(fn, "`common` must be TRUE or FALSE")
  }
  lvl <- .eslev(level, fn)
  if (!.esok(maxit, 1, Inf, whole = TRUE)) {
    .ckstop(fn, "`maxit` must be one whole number from 1")
  }
  sz <- tabulate(nm$id, nm$m)
  free <- which(sz > 1L)
  lid <- if (common) rep(1L, length(free)) else seq_along(free)
  nl <- if (length(free)) max(lid) else 0L
  p <- ncol(xm)
  st <- list(yi = yi, xm = xm, r = r, id = nm$id, m = nm$m, free = free,
             lid = lid)
  ev0 <- function(t) .nlll(t, st, 0L)
  qb <- (jj - 1L) * p
  o0 <- stats::optim(rep(0, qb), function(t) -ev0(t)$l,
                     function(t) -ev0(t)$g, method = "BFGS",
                     control = list(reltol = 1e-12, maxit = maxit))
  ev <- function(t) .nlll(t, st, nl)
  o <- if (nl) {
    stats::optim(c(o0$par, rep(0, nl)), function(t) -ev(t)$l,
                 function(t) -ev(t)$g, method = "BFGS",
                 control = list(reltol = 1e-12, maxit = maxit))
  } else {
    o0
  }
  v <- .rshcov(o$par, function(t) -ev(t)$g)
  if (is.null(v)) {
    .ckstop(fn, "the information matrix is not positive definite at the fit")
  }
  .nlout(o, v, ev(o$par), -o0$value, st, lv, nm, x, nl, lvl)
}

#' The reference category: its position among lv.
#' @noRd
.nlref <- function(ref, lv, fn) {
  if (is.null(ref)) return(1L)
  r <- if (is.numeric(ref) && length(ref) == 1L && ref == floor(ref) &&
             ref >= 1 && ref <= length(lv)) {
    as.integer(ref)
  } else {
    match(as.character(ref), lv)
  }
  if (length(r) != 1L || is.na(r)) .ckstop(fn, "`ref` must be a category")
  r
}

#' Nest index of each category (id) and the number of nests (m): the
#' nests of `nest` in order, then one per unnamed category; names nm.
#' @noRd
.nlnest <- function(nest, lv, fn) {
  if (!is.list(nest) || !length(nest)) {
    .ckstop(fn, "`nest` must be a list of category labels")
  }
  id <- rep(NA_integer_, length(lv))
  for (h in seq_along(nest)) {
    k <- match(as.character(nest[[h]]), lv)
    if (!length(k) || anyNA(k) || any(!is.na(id[k])) || anyDuplicated(k)) {
      .ckstop(fn, "`nest` must name categories of `y`, each at most once")
    }
    id[k] <- h
  }
  nn <- names(nest)
  if (is.null(nn)) nn <- rep("", length(nest))
  nn[nn == ""] <- paste0("nest", seq_along(nest))[nn == ""]
  m <- length(nest)
  for (k in which(is.na(id))) {
    m <- m + 1L
    id[k] <- m
    nn <- c(nn, lv[k])
  }
  if (m == 1L) {
    .ckstop(fn, "a nest of every category does not identify its lambda")
  }
  list(id = id, m = m, names = nn)
}

#' Log-likelihood `l`, score `g` and probabilities at t = (b, log
#' lambda); nl = 0: every lambda 1 (the multinomial logit), t = b.
#' @noRd
.nlll <- function(t, st, nl) {
  xm <- st$xm
  p <- ncol(xm)
  n <- nrow(xm)
  jj <- length(st$id)
  nj <- setdiff(seq_len(jj), st$r)
  b <- matrix(0, p, jj)
  b[, nj] <- t[seq_len(p * (jj - 1L))]
  vv <- xm %*% b
  lam <- rep(1, st$m)
  if (nl) lam[st$free] <- exp(t[p * (jj - 1L) + st$lid])
  if (any(!is.finite(lam)) || any(lam < 1e-8)) {
    return(list(l = -Inf, g = rep(NaN, length(t))))
  }
  la <- lam[st$id]
  u <- sweep(vv, 2L, la, "/")
  ii <- vb <- matrix(0, n, st$m)
  q <- u
  for (h in seq_len(st$m)) {
    k <- which(st$id == h)
    um <- apply(u[, k, drop = FALSE], 1L, max)
    ii[, h] <- um + log(rowSums(exp(u[, k, drop = FALSE] - um)))
    q[, k] <- exp(u[, k, drop = FALSE] - ii[, h])
    vb[, h] <- rowSums(q[, k, drop = FALSE] * vv[, k, drop = FALSE])
  }
  lq <- sweep(ii, 2L, lam, "*")
  lm <- apply(lq, 1L, max)
  ld <- lm + log(rowSums(exp(lq - lm)))
  pb <- exp(lq - ld)
  pr <- q * pb[, st$id, drop = FALSE]
  ix <- cbind(seq_len(n), st$yi)
  my <- st$id[st$yi]
  im <- cbind(seq_len(n), my)
  lmy <- lam[my]
  l <- sum(u[ix] - ii[im] + lq[im] - ld)
  dv <- -pr
  dv[ix] <- dv[ix] + 1 / lmy
  same <- outer(my, st$id, "==")
  dv <- dv + same * ((lmy - 1) / lmy) * q
  g <- as.vector(crossprod(xm, dv[, nj, drop = FALSE]))
  if (nl) {
    dl <- -pb * (ii - sweep(vb, 2L, lam, "/"))
    dl[im] <- dl[im] + ii[im] - (vv[ix] + (lmy - 1) * vb[im]) / lmy^2
    gl <- colSums(dl)[st$free] * lam[st$free]
    g <- c(g, as.vector(tapply(gl, st$lid, sum)))
  }
  if (!is.finite(l) || any(!is.finite(g))) {
    return(list(l = -Inf, g = rep(NaN, length(t))))
  }
  list(l = l, g = g, prob = pr, lam = lam)
}

#' The result list of nstlgt().
#' @noRd
.nlout <- function(o, v, e, llm, st, lv, nm, x, nl, lvl) {
  p <- ncol(st$xm)
  jj <- length(lv)
  nj <- setdiff(seq_len(jj), st$r)
  est <- o$par
  se <- sqrt(diag(v))
  zq <- stats::qnorm(1 - (1 - lvl) / 2)
  ib <- seq_len(p * (jj - 1L))
  cf <- data.frame(
    cat = rep(lv[nj], each = p), term = rep(.zinm(x, p, "x"), jj - 1L),
    est = est[ib], se = se[ib], z = est[ib] / se[ib],
    p = 2 * stats::pnorm(-abs(est[ib] / se[ib])),
    lo = est[ib] - zq * se[ib], hi = est[ib] + zq * se[ib]
  )
  il <- p * (jj - 1L) + seq_len(nl)
  lam <- exp(est[il])
  sl <- lam * se[il]
  lnm <- if (nl && length(unique(st$lid)) < length(st$free)) {
    "common"
  } else {
    nm$names[st$free]
  }
  tl <- (lam - 1) / sl
  lt <- data.frame(nest = lnm, est = lam, se = sl,
                   lo = exp(est[il] - zq * se[il]),
                   hi = exp(est[il] + zq * se[il]),
                   t = tl, p = stats::pnorm(tl), rum = lam <= 1)
  ll <- -o$value
  q <- length(est)
  pr <- e$prob
  colnames(pr) <- lv
  lr <- if (nl) 2 * (ll - llm) else NA_real_
  structure(list(
    coef = cf, lambda = lt, lr = lr, df = nl,
    plr = if (nl) stats::pchisq(max(lr, 0), nl, lower.tail = FALSE) else
      NA_real_,
    llmnl = llm, loglik = ll, aic = -2 * ll + 2 * q, npar = q, prob = pr,
    nests = stats::setNames(nm$names[nm$id], lv), cov = v,
    n = nrow(st$xm), conv = o$convergence == 0L,
    iter = unname(o$counts[2L]), level = lvl
  ), class = "nstlgt")
}

#' @export
print.nstlgt <- function(x, ...) {
  cat("nstlgt: nested logit,", x$n, "units; log-likelihood",
      format(x$loglik, digits = 6), "(multinomial logit",
      format(x$llmnl, digits = 6), ")\n")
  print(format(x$coef, digits = 4), row.names = FALSE)
  if (nrow(x$lambda)) {
    cat("nest parameters (test of lambda = 1 against < 1):\n")
    print(format(x$lambda, digits = 4), row.names = FALSE)
    cat("LR test of the multinomial logit:", format(x$lr, digits = 4),
        "on", x$df, "df, p", format(x$plr, digits = 4), "\n")
    if (!all(x$lambda$rum)) {
      cat("note: lambda above 1 is not consistent with utility",
          "maximisation\n")
    }
  }
  if (!x$conv) cat("note: the optimiser did not converge\n")
  invisible(x)
}
