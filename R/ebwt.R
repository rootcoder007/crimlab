# Entropy balancing weights for the controls (Hainmueller 2012). The
# command line and the other languages compute the same in C++
# (cli/jw6b.inc).

#' Entropy balancing weights
#'
#' Weights for the control units that make their weighted means (and,
#' with `mom`, their second and third moments) of the covariates `x`
#' exactly equal to those of the treated, as close as possible to base
#' weights `q` (uniform by default) in the Kullback-Leibler sense: a
#' reweighting of a comparison group (non-arrested, untreated beats,
#' other courts) to look like the treated group, with balance holding by
#' construction rather than by checking a propensity model. With `y`, the
#' effect on the treated, the treated mean less the weighted control
#' mean. [cbatt()] (`est = "ebal"`) gives the same estimate with
#' first moments and a bootstrap standard error; this function gives the
#' weights themselves, higher moments, base weights and the balance
#' table, for use in any weighted analysis.
#'
#' @section Notation and problem:
#' Treated units \eqn{T} (\eqn{n_1} of them, `d = 1`) and controls \eqn{C}
#' (`d = 0`); \eqn{c(x_i) \in R^K}{c(x_i)} the balance functions: the
#' columns of `x`, with their squares for `mom = 2` and also their cubes
#' for `mom = 3`; \eqn{m = n_1^{-1} \sum_{i \in T} c(x_i)}{m = mean over T
#' of c(x)} the treated moments; \eqn{q_i > 0} the base weights of the
#' controls, normalised to sum to 1. The weights solve
#' \deqn{\min_{w} \sum_{i \in C} w_i \log\frac{w_i}{q_i} \quad
#'   \text{subject to} \quad \sum_{i \in C} w_i c(x_i) = m, \quad \sum_{i
#'   \in C} w_i = 1, \quad w_i \ge 0,}{min sum_C w log(w / q) subject to
#'   sum_C w c(x) = m, sum_C w = 1, w >= 0,}
#' whose solution is \eqn{w_i = q_i \exp(\lambda^\top (c(x_i) - m)) /
#' \sum_{j \in C} q_j \exp(\lambda^\top (c(x_j) - m))}{w_i = q_i exp(l'(c_i
#' - m)) / sum_C q exp(l'(c - m))} with \eqn{\lambda}{l} minimising the
#' convex dual \eqn{L(\lambda) = \log \sum_{i \in C} q_i \exp(\lambda^\top
#' (c(x_i) - m))}{L(l) = log sum_C q exp(l'(c - m))} (Hainmueller 2012,
#' eq. 3-5).
#'
#' @section Algorithm:
#' Each balance function is centred at \eqn{m_k} and divided by its
#' standard deviation \eqn{s_k} over all units (a constant column is
#' refused). Newton's method from \eqn{\lambda = 0}{l = 0}: the gradient
#' \eqn{g = \sum_C w_i G_i}{g = sum_C w G} is the imbalance of the
#' standardised moments, the Hessian \eqn{H = \sum_C w_i G_i G_i^\top - g
#' g^\top}{H = sum_C w G G' - g g'}, the step \eqn{\Delta = -H^{-1} g}{D =
#' -H^-1 g} (Cholesky; a singular \eqn{H} names the balance function collinear
#' with those before it), halved until \eqn{L(\lambda + t\Delta) \le L(\lambda)
#' + 10^{-4} t g^\top \Delta}{L(l + t D) <= L(l) + 1e-4 t g'D} (at most 60
#' halvings), the log-sum-exp formed about its largest term. It stops when
#' \eqn{\max_k |g_k| <}{max |g_k| <} `tol` (the imbalance in standard
#' deviations); after `maxit` steps without that, the treated moments lie
#' outside (or on the edge of) what weights on the controls can reach, and
#' the data are refused. Each step costs \eqn{O(n_0 K^2)}{O(n0 K^2)}.
#' `lam` is reported on the scale of the original balance functions,
#' \eqn{\lambda_k / s_k}{l_k / s_k}.
#'
#' @section Effect on the treated:
#' With `y`, \eqn{\widehat{ATT} = n_1^{-1} \sum_T y_i - \sum_C w_i
#' y_i}{ATT = mean_T y - sum_C w y}. It is consistent for the ATT under
#' unconfoundedness and overlap when the control outcome is linear in the
#' balance functions or the propensity is logistic in them (Zhao and
#' Percival 2017, double robustness). No standard error is given here:
#' use [cbatt()] for a bootstrap one, or the weights in a weighted
#' regression.
#'
#' @section Output weights:
#' `w` has one value per unit: 1 for each treated unit and \eqn{n_1 w_i}{n1
#' w_i} for each control, so that the control weights sum to \eqn{n_1}
#' (the convention of the 'ebal' package). Missing values are refused.
#'
#' Errors: `d` not 0 and 1 with both arms; `x` not a finite numeric matrix
#' with one row per unit; a constant or collinear balance function; `mom`
#' not 1, 2 or 3; `q` not positive, one per unit; `y` not finite numbers
#' one per unit; `tol` not positive; `maxit` not a whole number from 1; the
#' treated moments out of reach.
#'
#' @param d The treatment: 0 and 1 (or `FALSE` and `TRUE`).
#' @param x The covariates: a numeric matrix, data frame or vector, one
#'   row per unit.
#' @param mom The moments balanced: 1 (means, the default), 2 (and the
#'   squares) or 3 (and the cubes).
#' @param q `NULL` (uniform), or base weights: positive numbers, one per
#'   unit (those of the treated are not used).
#' @param y `NULL`, or the outcome, one per unit, for the effect on the
#'   treated.
#' @param tol The largest imbalance allowed, in standard deviations.
#' @param maxit The most Newton steps.
#' @return An object of class `ebwt`, a list: `w` (one per unit); `lam`,
#'   the multipliers named by balance function; `bal`, a data frame
#'   (`var`, `m1` the treated mean, `m0` the control mean, `m0w` the
#'   weighted control mean); `att` (`NA` without `y`); `iter`, the steps
#'   taken; `maxg`, the final largest imbalance (standardised).
#' @references
#'   Hainmueller, J. (2012). Entropy balancing for causal effects: a
#'   multivariate reweighting method to produce balanced samples in
#'   observational studies. *Political Analysis*, 20(1), 25-46.
#'   \doi{10.1093/pan/mpr025}
#'
#'   Zhao, Q. and Percival, D. (2017). Entropy balancing is doubly robust.
#'   *Journal of Causal Inference*, 5(1), 20160010.
#'   \doi{10.1515/jci-2016-0010}
#'
#'   Zubizarreta, J. R., Stuart, E. A., Small, D. S. and Rosenbaum, P. R.
#'   (eds.) (2023). *Handbook of Matching and Weighting Adjustments for
#'   Causal Inference*. Chapman and Hall/CRC. Chapter 16, Balancing
#'   weights for causal inference, pp. 293 ff. ISBN 978-0-367-60952-8.
#' @seealso [cbatt()] for the effect with a standard error, [smdbal()]
#'   for balance with the weights (`smdbal(x, d, w = e$w)`), [gform()].
#' @examples
#' set.seed(1)
#' x <- cbind(age = rnorm(300, 30, 8), prior = rpois(300, 2))
#' d <- rbinom(300, 1, plogis(-1 + 0.05 * (x[, 1] - 30) + 0.3 * x[, 2]))
#' y <- 2 * d + 0.1 * x[, 1] + x[, 2] + rnorm(300)
#' e <- ebwt(d, x, mom = 2, y = y)
#' e$bal
#' e$att
#' try(ebwt(d, cbind(x, again = x[, 1])))
#' @export
ebwt <- function(d, x, mom = 1, q = NULL, y = NULL, tol = 1e-8,
                 maxit = 200) {
  fn <- "ebwt"
  mom <- .cknum(mom, "mom", fn, min = 1, max = 3, whole = TRUE)
  tol <- .cknum(tol, "tol", fn, positive = TRUE)
  maxit <- .cknum(maxit, "maxit", fn, min = 1, whole = TRUE)
  dat <- .gfdat(if (is.null(y)) rep(0, length(d)) else y, d, x, "gauss",
                "gest", fn)
  d <- dat$d
  n <- length(d)
  if (!is.null(q)) {
    q <- .cknum(q, "q", fn, scalar = FALSE, positive = TRUE)
    if (length(q) != n) .ckstop(fn, "`q` must have one value per unit, %d", n)
  } else {
    q <- rep(1, n)
  }
  cx <- dat$x
  nm <- colnames(cx)
  if (mom >= 2) {
    cx <- cbind(cx, dat$x^2)
    nm <- c(nm, paste0(colnames(dat$x), "^2"))
  }
  if (mom >= 3) {
    cx <- cbind(cx, dat$x^3)
    nm <- c(nm, paste0(colnames(dat$x), "^3"))
  }
  colnames(cx) <- nm
  t1 <- d == 1
  m <- colMeans(cx[t1, , drop = FALSE])
  s <- apply(cx, 2L, stats::sd)
  if (any(s == 0)) {
    .ckstop(fn, "the balance function `%s` is constant", nm[s == 0][1L])
  }
  g <- sweep(sweep(cx[!t1, , drop = FALSE], 2L, m), 2L, s, "/")
  qc <- q[!t1] / sum(q[!t1])
  f <- .ebnewt(g, qc, tol, maxit, nm, fn)
  n1 <- sum(t1)
  w <- rep(1, n)
  w[!t1] <- n1 * f$w
  .ebwt2(y, dat, cx, nm, t1, m, s, f, w)
}

#' ebwt() from here on, split off to keep it short.
#' @noRd
.ebwt2 <- function(y, dat, cx, nm, t1, m, s, f, w) {
  m0w <- colSums(cx[!t1, , drop = FALSE] * f$w)
  att <- if (is.null(y)) NA_real_ else mean(dat$y[t1]) - sum(f$w * dat$y[!t1])
  lam <- f$lam / s
  names(lam) <- nm
  structure(list(w = w, lam = lam,
                 bal = data.frame(var = nm, m1 = unname(m),
                                  m0 = unname(colMeans(cx[!t1, ,
                                                          drop = FALSE])),
                                  m0w = unname(m0w),
                                  stringsAsFactors = FALSE),
                 att = att, iter = f$iter, maxg = f$maxg), class = "ebwt")
}

#' @export
print.ebwt <- function(x, ...) {
  cat("ebwt: entropy balancing, ", nrow(x$bal), " balance functions, ",
      x$iter, " steps, largest imbalance ", format(x$maxg, digits = 3),
      "\n", sep = "")
  print(x$bal, row.names = FALSE)
  if (!is.na(x$att)) cat("effect on the treated:", format(x$att), "\n")
  invisible(x)
}

#' the dual L, the weights and the gradient at l
#' @noRd
.ebdual <- function(g, qc, l) {
  e <- c(g %*% l)
  mx <- max(e)
  a <- qc * exp(e - mx)
  sa <- sum(a)
  w <- a / sa
  list(L = mx + log(sa), w = w, g = colSums(g * w))
}

#' Newton's method on the dual, with backtracking
#' @noRd
.ebnewt <- function(g, qc, tol, maxit, nm, fn) {
  l <- numeric(ncol(g))
  cur <- .ebdual(g, qc, l)
  for (it in seq_len(maxit + 1L) - 1L) {
    mg <- max(abs(cur$g))
    if (mg < tol) return(list(lam = l, w = cur$w, iter = it, maxg = mg))
    if (it == maxit) break
    h <- crossprod(g * cur$w, g) - tcrossprod(cur$g)
    # at the start a singular h is collinearity; later, weights piling up
    # on few controls (the moments out of reach)
    l0 <- .gfchol(h, nm, it == 0L, fn)
    if (is.null(l0)) break
    st <- -c(backsolve(t(l0), forwardsolve(l0, cur$g)))
    sl <- sum(cur$g * st)
    t <- 1
    for (k in seq_len(61L)) {
      nx <- .ebdual(g, qc, l + t * st)
      if (is.finite(nx$L) && nx$L <= cur$L + 1e-4 * t * sl) break
      t <- t / 2
    }
    l <- l + t * st
    cur <- nx
  }
  .ckstop(fn, paste("the treated moments cannot be met by weights on the",
                    "controls (no convergence in `maxit` steps)"))
}
