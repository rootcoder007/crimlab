#' Regression with design-based standard errors
#'
#' Linear, logistic and Poisson regression on a weighted, stratified,
#' clustered sample: the coefficients solve the weighted estimating
#' equations and their standard errors respect the design, by
#' linearisation over strata and first-stage units or from replicate
#' weights; with Wald tests of each term.
#'
#' With \eqn{x_i} the row of respondent \eqn{i} in the design matrix (an
#' intercept, the numeric columns of `x`, and an indicator for each level
#' but the first of a factor, text or logical column), \eqn{w_i} the
#' weight and \eqn{\mu_i = g^{-1}(x_i'\beta + o_i)}{mu_i = ginv(x_i' beta +
#' o_i)} (\eqn{g} the identity, the logit or the logarithm; \eqn{o_i =
#' \log}{o_i = log} `expo`, 0 without), \eqn{\hat\beta}{beta} solves
#' \deqn{\sum_i w_i x_i (y_i - \mu_i(\beta)) = 0}{sum_i w_i x_i (y_i -
#'   mu_i(beta)) = 0}
#' (the census equations of Binder 1983), by Newton's method with the
#' step halved while the weighted log-likelihood falls. Its variance is
#' the sandwich
#' \deqn{\widehat V(\hat\beta) = A^{-1} B A^{-1}, \qquad A = \sum_i w_i
#'   v_i x_i x_i',}{V = A^-1 B A^-1, A = sum_i w_i v_i x_i x_i',}
#' with \eqn{v_i = 1}, \eqn{\mu_i (1 - \mu_i)}{mu_i (1 - mu_i)} or
#' \eqn{\mu_i}{mu_i}, and \eqn{B} the design variance of the total of the
#' scores \eqn{u_i = w_i x_i (y_i - \mu_i)}{u_i = w_i x_i (y_i - mu_i)}:
#' \deqn{B = \sum_h (1 - f_h) \frac{n_h}{n_h - 1} \sum_{j = 1}^{n_h}
#'   (U_{hj} - \bar U_h)(U_{hj} - \bar U_h)',}{B = sum_h (1 - f_h) n_h /
#'   (n_h - 1) sum_j (U_hj - Ubar_h)(U_hj - Ubar_h)',}
#' \eqn{U_{hj}}{U_hj} the sum of the \eqn{u_i} of first-stage unit \eqn{j}
#' of stratum \eqn{h}, as in [svymx()] (first-stage units drawn with
#' replacement; \eqn{f_h = n_h / N_h} with `fpc`). These are the
#' estimates of `survey::svyglm()` (Lumley 2004). Without `strata` and
#' `psu` each respondent is a unit: the heteroskedasticity-robust
#' variance with the factor \eqn{n / (n - 1)}.
#'
#' A stratum with one first-stage unit has no variance of its own:
#' `lonely = "fail"` refuses it; `"certainty"` gives it none (the unit
#' taken as sampled with certainty); `"adjust"` centres its total at the
#' mean of all the units' totals,
#' \eqn{(U_{h1} - \bar U)(U_{h1} - \bar U)'}{(U_h1 - Ubar)(U_h1 -
#' Ubar)'}, a conservative choice. These are the 'survey' package's
#' `survey.lonely.psu` options of the same names. They arise when the
#' file is a subset of the sample (victims only, say); with the whole
#' file at hand, run the subset as rows of weight 0 instead, which keeps
#' every unit.
#'
#' With `rep`, the replicate weights of [svyrep()], or `type = "jkn"` and
#' no `rep` (the stratified jackknife built from `strata` and `psu`), the
#' model is fitted again with each replicate and
#' \deqn{\widehat V(\hat\beta) = c \sum_r s_r (\hat\beta_r - \hat\beta)
#'   (\hat\beta_r - \hat\beta)',}{V = c sum_r s_r (beta_r - beta)(beta_r -
#'   beta)',}
#' \eqn{c} and \eqn{s_r} as in [svyrep()], whose arguments `type`, `mean`
#' (12 for mean bootstrap weights of 12 samples each), `fay`, `scale`,
#' `rscales`, `ctr`, `id` and `key` pass through `...`. A replicate
#' whose fit fails (no convergence, or a singular \eqn{A}) is left out and
#' counted in `rdrop`.
#'
#' Each coefficient has \eqn{t = \hat\beta_k / \mathrm{se}_k}{t = beta_k /
#' se_k} on \eqn{d} degrees of freedom: first-stage units less strata, or
#' the replicates used less 1, or `df`. (The 'survey' package refers the
#' same \eqn{t} to \eqn{d - p + 1} for \eqn{p} coefficients.) The test of
#' a term with \eqn{q} coefficients \eqn{\hat\beta_T}{beta_T} is Wald's,
#' \deqn{W = \hat\beta_T' \widehat V_T^{-1} \hat\beta_T, \qquad F =
#'   \frac{d - q + 1}{d q} W \sim F_{q, d - q + 1},}{W = beta_T' V_T^-1
#'   beta_T, F = (d - q + 1) / (d q) W ~ F(q, d - q + 1),}
#' with the adjustment for the degrees of freedom of the design (Korn and
#' Graubard 1990); `p` is `NA` when \eqn{d < q}.
#'
#' A weight of 0 leaves a respondent out of the fit and keeps its
#' first-stage unit in the variance; so does `narm = TRUE` for a row
#' with a missing `y`, `x` or `expo` (counted in `nna`), which is the
#' estimate for the domain of complete rows. Without it missing values
#' are refused. `w`, `strata`, `psu`, `fpc` and `rep` must be complete.
#'
#' A logistic fit whose fitted probabilities reach 0 or 1 without
#' converging (separation: a predictor splits the outcomes) is refused
#' with its iteration count; any other fit that has not converged after
#' `maxit` iterations is returned with a warning and `conv = FALSE`.
#'
#' Errors: `y` not numeric, not 0 and 1 for `"binomial"`, or negative for
#' `"poisson"`; `x` not a data frame or numeric matrix with one row per
#' value; `w` not finite numbers from 0, or all 0; `expo` not positive, or
#' given with another family than `"poisson"`; columns of `x` that are
#' linearly dependent; fewer complete rows than coefficients; a stratum
#' with one first-stage unit under `lonely = "fail"`; `lonely` or `fpc`
#' with replicates; `fpc` not constant within a stratum or below
#' the units sampled; `rep` or its options as [svyrep()] refuses them;
#' separation; `df` below 1; `level` outside 0 to 1.
#'
#' @param y The outcome: numbers, one per respondent (0 or 1 for
#'   `"binomial"`, from 0 for `"poisson"`).
#' @param x `NULL` (an intercept alone) or the predictors: a data frame
#'   or a numeric matrix, one row per respondent. Factor, text and logical
#'   columns enter as indicators of each level but the first.
#' @param w `NULL` or the sampling weights: finite numbers from 0.
#' @param strata `NULL` or the stratum of each respondent: labels.
#' @param psu `NULL` (each respondent its own) or the first-stage unit of
#'   each respondent: labels.
#' @param fpc `NULL` or the number of first-stage units in the population
#'   of each respondent's stratum (constant within strata).
#' @param rep `NULL` or the replicate weights, as in [svyrep()].
#' @param fam `"gaussian"` (linear), `"binomial"` (logistic) or
#'   `"poisson"` (log-linear).
#' @param lonely What a stratum with one first-stage unit does to the
#'   variance by linearisation: `"fail"`, `"certainty"` or `"adjust"`.
#' @param expo For `"poisson"`: `NULL` or the exposure of each
#'   respondent, positive numbers; its logarithm is the offset.
#' @param df `NULL` or the degrees of freedom of the tests and intervals:
#'   one number from 1.
#' @param level The confidence level of the intervals: one number strictly
#'   between 0 and 1.
#' @param tol The convergence tolerance on the coefficients: one positive
#'   number.
#' @param maxit The most iterations: one whole number from 1.
#' @param narm `TRUE` to leave out the rows with a missing `y`, `x` or
#'   `expo`.
#' @param ... With `rep` (or for `type = "jkn"`): `type`, `mean`, `fay`,
#'   `scale`, `rscales`, `ctr`, `id` and `key` of [svyrep()].
#' @return An object of class `svyreg`, a list: `coef`, one row per
#'   coefficient (`term`, `est`, `se`, `t`, `p`, `lo`, `hi`, and `or`, the
#'   odds ratio, for `"binomial"` or `irr`, the rate ratio, for
#'   `"poisson"`); `vcov`, the variance matrix of the coefficients;
#'   `wald`, one row per column of `x` (`term`, `q` its coefficients,
#'   `chi2` Wald's \eqn{W}, `f`, `df2`, `p`; `NULL` without `x`); `n`,
#'   the respondents in the fit; `df`; `conv`, whether the fit converged;
#'   `iter`, its iterations; `fam`; `var`, `"taylor"` or the replicate
#'   `type`; `rdrop`, the replicates left out (0 by linearisation); `nna`,
#'   the rows left out as missing; and `level`.
#' @references
#'   Binder, D. A. (1983). On the variances of asymptotically normal
#'   estimators from complex surveys. *International Statistical Review*,
#'   51(3), 279-292. \doi{10.2307/1402588}
#'
#'   Lumley, T. (2004). Analysis of complex survey samples. *Journal of
#'   Statistical Software*, 9(8), 1-19. \doi{10.18637/jss.v009.i08}
#'
#'   Korn, E. L. and Graubard, B. I. (1990). Simultaneous testing of
#'   regression coefficients with complex survey data: use of Bonferroni
#'   t statistics. *The American Statistician*, 44(4), 270-276.
#'   \doi{10.1080/00031305.1990.10475737}
#' @seealso [svymx()] for means and totals under the same design,
#'   [svyrep()] for the replicate weights, [cntreg()] and [lgtreg()] for
#'   samples without a design.
#' @examples
#' set.seed(1)
#' n <- 240
#' d <- data.frame(region = rep(c("north", "south"), each = n / 2),
#'                 block = rep(1:24, each = 10),
#'                 age = round(runif(n, 18, 80)),
#'                 sex = sample(c("f", "m"), n, TRUE),
#'                 w = runif(n, 50, 150))
#' d$victim <- rbinom(n, 1, plogis(-0.5 - 0.02 * (d$age - 40)))
#' svyreg(d$victim, d[c("age", "sex")], d$w, d$region, d$block,
#'        fam = "binomial")
#' # the same by the stratified jackknife
#' svyreg(d$victim, d[c("age", "sex")], d$w, d$region, d$block,
#'        fam = "binomial", type = "jkn")$coef
#' try(svyreg(d$victim, d["age"], d$w, d$region, d$region))
#' @export
svyreg <- function(
  y,
  x = NULL,
  w = NULL,
  strata = NULL,
  psu = NULL,
  fpc = NULL,
  rep = NULL,
  fam = c("gaussian", "binomial", "poisson"),
  lonely = c("fail", "certainty", "adjust"),
  expo = NULL,
  df = NULL,
  level = 0.95,
  tol = 1e-10,
  maxit = 50,
  narm = FALSE,
  ...
) {
  fn <- "svyreg"
  fam <- .ckmarg("fam", fn)
  lonely <- .ckmarg("lonely", fn)
  level <- .xpopen(level, "level", fn)
  df <- .srdf(df, fn)
  tol <- .cknum(tol, "tol", fn, positive = TRUE)
  maxit <- .cknum(maxit, "maxit", fn, min = 1, whole = TRUE)
  ro <- .srdots(list(...), fn)
  d <- .sgdat(y, x, w, expo, fam, narm, fn)
  n <- length(d[["w"]])
  jk <- is.null(rep) && identical(ro[["type"]], "jkn")
  des <- if (is.null(rep) && !jk) .sgdsg(n, strata, psu, fpc, fn, lonely)
  o <- if (!is.null(rep) || jk) {
    .sgrdes(rep, d[["w"]], strata, psu, fpc, lonely, ro, fn)
  }
  u <- d[["use"]]
  ft <- .srfit(d[["X"]], d[["y"]], d[["w"]][u], d[["off"]], fam, tol, maxit)
  .sgconv(ft, fam, maxit, fn)
  v <- if (is.null(o)) {
    .sgtay(ft, d, des, fam)
  } else {
    .sgrep(ft, d, o, fam, tol, maxit)
  }
  .sgout(ft, v, d, df, level, fam, if (is.null(o)) "taylor" else o[["type"]])
}

#' @export
print.svyreg <- function(x, ...) {
  cat("svyreg: ", x[["fam"]], ", ", x[["n"]], " respondents, ", x[["df"]],
      " degrees of freedom (", x[["var"]], ")",
      if (!x[["conv"]]) "; not converged", "\n", sep = "")
  print(x[["coef"]], row.names = FALSE, digits = 4)
  if (!is.null(x[["wald"]])) print(x[["wald"]], row.names = FALSE, digits = 4)
  invisible(x)
}

#' The replicate design of svyreg() and svystd(), which take neither
#' `fpc` nor a `lonely` other than "fail" with replicates.
#' @noRd
.sgrdes <- function(rep, w, strata, psu, fpc, lonely, ro, fn) {
  if (!is.null(fpc)) .ckstop(fn, "`fpc` is not used with replicates")
  if (lonely != "fail") {
    .ckstop(fn, "`lonely` is for the variance by linearisation: %s",
            "it is not used with replicates")
  }
  do.call(.srdes, c(list(rep, w, strata, psu, fn), ro))
}

#' The replicate options given through `...`: named, and known.
#' @noRd
.srdots <- function(a, fn) {
  ok <- c("type", "mean", "fay", "scale", "rscales", "ctr", "id", "key")
  nm <- names(a)
  if (length(a) && (is.null(nm) || !all(nm %in% ok))) {
    .ckstop(fn, "`...` takes the replicate options %s only",
            toString(sprintf("`%s`", ok)))
  }
  a
}

#' The data of svyreg(): the design matrix X, y and the offset of the
#' rows in the fit (use: complete, with a positive weight), the weights
#' of every row, asg (the column of x behind each column of X) and the
#' names of the terms.
#' @noRd
.sgdat <- function(y, x, w, expo, fam, narm, fn) {
  narm <- .ckflag(narm, "narm", fn)
  if (!is.numeric(y) || !length(y) || !is.null(dim(y))) {
    .ckstop(fn, "`y` must be a numeric vector with one value at least")
  }
  n <- length(y)
  y <- as.numeric(y)
  w <- if (is.null(w)) rep(1, n) else .cknum(w, "w", fn, FALSE, min = 0)
  if (length(w) != n) .ckstop(fn, "`w` must have one weight per value of `y`")
  if (is.matrix(x) && is.numeric(x)) x <- as.data.frame(x)
  if (!is.null(x) && (!is.data.frame(x) || nrow(x) != n || !ncol(x))) {
    .ckstop(fn, "`x` must be a data frame or numeric matrix, %s",
            "one row per value of `y`")
  }
  .sgexpo(expo, n, fam, fn)
  keep <- .srkeep(list(y = y, expo = expo), n, narm, fn) &
    .sgxok(x, n, narm, fn)
  use <- keep & w > 0
  if (!any(use)) .ckstop(fn, "no complete row with a positive weight is left")
  .sgfam(y[use], fam, fn)
  X <- .sgx(x, use, fn)
  list(X = X[["X"]], asg = X[["asg"]], tm = X[["tm"]], y = y[use], w = w,
       off = if (is.null(expo)) rep(0, sum(use)) else log(expo[use]),
       use = use, nna = n - sum(keep))
}

#' The exposure checked: for "poisson", numbers, positive.
#' @noRd
.sgexpo <- function(expo, n, fam, fn) {
  if (is.null(expo)) {
    return(invisible(NULL))
  }
  if (fam != "poisson") .ckstop(fn, "`expo` is for `fam = \"poisson\"`")
  if (!is.numeric(expo) || length(expo) != n) {
    .ckstop(fn, "`expo` must be numeric, one value per value of `y`")
  }
  if (any(expo <= 0, na.rm = TRUE)) .ckstop(fn, "`expo` must be positive")
  invisible(NULL)
}

#' The rows of x that are complete (all of them without x), or the
#' refusal of fn without narm.
#' @noRd
.sgxok <- function(x, n, narm, fn) {
  if (is.null(x)) {
    return(rep(TRUE, n))
  }
  bad <- Reduce(`|`, lapply(x, function(v) {
    if (is.numeric(v)) !is.finite(v) else is.na(v)
  }))
  if (any(bad) && !narm) {
    .ckstop(fn, "`x` has missing or infinite values: %s",
            "`narm = TRUE` drops their rows")
  }
  !bad
}

#' The outcome fits its family, or the refusal of fn.
#' @noRd
.sgfam <- function(y, fam, fn) {
  if (fam == "binomial" && !all(y %in% c(0, 1))) {
    .ckstop(fn, "`fam = \"binomial\"` needs `y` of 0 and 1")
  }
  if (fam == "poisson" && any(y < 0)) {
    .ckstop(fn, "`fam = \"poisson\"` needs `y` from 0")
  }
  invisible(NULL)
}

#' The design matrix of the rows use of x (.dsgn(): an intercept, and
#' indicators of the levels present in those rows), without columns that
#' are 0 throughout.
#' @noRd
.sgx <- function(x, use, fn) {
  if (is.null(x)) {
    X <- matrix(1, sum(use), 1L, dimnames = list(NULL, "(Intercept)"))
    return(list(X = X, asg = 0L, tm = character()))
  }
  x <- x[use, , drop = FALSE]
  x[] <- lapply(x, function(v) if (is.factor(v)) droplevels(v) else v)
  X <- .dsgn(x, fn)
  asg <- attr(X, "assign")
  k <- colSums(abs(X)) > 0 | asg == 0L
  if (sum(use) < sum(k)) {
    .ckstop(fn, "%d complete rows cannot give %d coefficients", sum(use),
            sum(k))
  }
  tm <- names(x)
  tm[!nzchar(tm)] <- paste0("x", which(!nzchar(tm)))
  list(X = X[, k, drop = FALSE], asg = asg[k], tm = tm)
}

#' The design of svyreg() and svystd() for linearisation: the units of
#' .srpsu() with the factor (1 - f_h) n_h / (n_h - 1) of each stratum and
#' the degrees of freedom; fpc checked in the words of svymx().
#' @noRd
.sgdsg <- function(n, strata, psu, fpc, fn, lonely = "fail") {
  u <- .srpsu(n, strata, psu, fn, lonely)
  nh <- u[["nh"]]
  f <- rep(0, length(nh))
  if (!is.null(fpc)) {
    fpc <- .cknum(fpc, "fpc", fn, scalar = FALSE, positive = TRUE)
    if (length(fpc) != n) {
      .ckstop(fn, "`fpc` must have one value per value of `y`")
    }
    lo <- tapply(fpc, u[["st"]], min)
    if (any(lo != tapply(fpc, u[["st"]], max))) {
      .ckstop(fn, "`fpc` must be constant within each stratum")
    }
    if (any(lo < nh)) {
      .ckstop(fn, "`fpc` must be at least the first-stage units %s",
              "sampled in its stratum")
    }
    f <- nh / as.vector(lo)
  }
  u[["fac"]] <- (1 - f) * ifelse(nh > 1, nh / (nh - 1), 1)
  u[["adj"]] <- lonely == "adjust"
  u[["df"]] <- as.numeric(length(u[["h"]]) - length(nh))
  u
}

#' The design variance of the totals of the columns of U (one row per
#' respondent) under the design des of .sgdsg(): a matrix.
#' @noRd
.sgvar <- function(U, des) {
  h <- des[["h"]]
  Up <- rowsum(U, des[["pi"]], reorder = TRUE)
  Uh <- rowsum(Up, h, reorder = TRUE)
  ce <- Uh[h, , drop = FALSE] / des[["nh"]][h]
  lone <- which(des[["nh"]][h] == 1)
  if (isTRUE(des[["adj"]]) && length(lone)) {
    # a stratum of one unit: centred at the mean of all the units' totals
    ce[lone, ] <- rep(colSums(Up) / nrow(Up), each = length(lone))
  }
  crossprod((Up - ce) * sqrt(des[["fac"]][h]))
}

#' The lower Cholesky factor of A, or NULL when A is not positive
#' definite to a relative 1e-10 of its diagonal.
#' @noRd
.srchol <- function(A) {
  p <- nrow(A)
  L <- matrix(0, p, p)
  for (j in seq_len(p)) {
    k <- seq_len(j - 1L)
    s <- A[j, j] - sum(L[j, k]^2)
    if (!is.finite(s) || s <= 1e-10 * abs(A[j, j])) {
      return(NULL)
    }
    L[j, j] <- sqrt(s)
    for (i in seq_len(p - j) + j) {
      L[i, j] <- (A[i, j] - sum(L[i, k] * L[j, k])) / L[j, j]
    }
  }
  L
}

#' The inverse of the positive definite A, or NULL (.srchol()).
#' @noRd
.srinv <- function(A) {
  L <- .srchol(A)
  if (is.null(L)) {
    return(NULL)
  }
  Li <- backsolve(L, diag(nrow(A)), upper.tri = FALSE)
  crossprod(Li)
}

#' The mean and the variance function at the linear predictor eta.
#' @noRd
.srmu <- function(eta, fam) {
  switch(
    fam,
    gaussian = list(mu = eta, v = rep(1, length(eta))),
    binomial = {
      mu <- 1 / (1 + exp(-eta))
      list(mu = mu, v = mu * (1 - mu))
    },
    poisson = list(mu = exp(eta), v = exp(eta))
  )
}

#' The weighted log-likelihood (its kernel) at eta.
#' @noRd
.srll <- function(y, eta, w, fam) {
  switch(
    fam,
    gaussian = -sum(w * (y - eta)^2) / 2,
    binomial = sum(w * (y * eta - ifelse(eta > 0, eta + log1p(exp(-eta)),
                                         log1p(exp(eta))))),
    poisson = sum(w * (y * eta - exp(eta)))
  )
}

#' The weighted fit of y on X (offset off) by Newton's method from b (0,
#' with the Poisson intercept at the log of the weighted rate), the step
#' halved while the log-likelihood falls: b, conv, iter, Ai (the inverse
#' of A at b; NULL when A is singular) and mu.
#' @noRd
.srfit <- function(X, y, w, off, fam, tol, maxit, b = NULL) {
  if (is.null(b)) {
    b <- rep(0, ncol(X))
    r <- sum(w * y) / sum(w * exp(off))
    if (fam == "poisson" && is.finite(r) && r > 0) b[[1L]] <- log(r)
  }
  l0 <- .srll(y, drop(X %*% b) + off, w, fam)
  conv <- FALSE
  it <- 0L
  Ai <- NULL
  while (it < maxit && !conv) {
    it <- it + 1L
    m <- .srmu(drop(X %*% b) + off, fam)
    Ai <- .srinv(crossprod(X, X * (w * m[["v"]])))
    if (is.null(Ai)) break
    s <- drop(Ai %*% crossprod(X, w * (y - m[["mu"]])))
    repeat {
      bn <- b + s
      ln <- .srll(y, drop(X %*% bn) + off, w, fam)
      if ((is.finite(ln) && ln >= l0 - 1e-10 * (abs(l0) + 1)) ||
            max(abs(s)) < 1e-14) {
        break
      }
      s <- s / 2
    }
    conv <- is.finite(ln) && max(abs(bn - b)) <= tol * (1 + max(abs(bn)))
    b <- bn
    l0 <- ln
  }
  m <- .srmu(drop(X %*% b) + off, fam)
  if (!is.null(Ai)) Ai <- .srinv(crossprod(X, X * (w * m[["v"]])))
  list(b = b, conv = conv && !is.null(Ai), iter = it, Ai = Ai,
       mu = m[["mu"]])
}

#' The refusals and the warning of a fit that did not converge.
#' @noRd
.sgconv <- function(ft, fam, maxit, fn) {
  if (ft[["conv"]]) {
    return(invisible(NULL))
  }
  mu <- ft[["mu"]]
  if (fam == "binomial" && any(mu < 1e-6 | mu > 1 - 1e-6)) {
    .ckstop(fn, "fitted probabilities reached 0 or 1 after %d %s",
            ft[["iter"]],
            "iterations: a predictor separates the outcomes")
  }
  if (is.null(ft[["Ai"]])) {
    .ckstop(fn, "the columns of `x` are linearly dependent %s",
            "(with the intercept, given the weights)")
  }
  warning(fn, ": the fit did not converge in ", maxit, " iterations.",
          call. = FALSE)
}

#' The sandwich variance by linearisation and its degrees of freedom.
#' @noRd
.sgtay <- function(ft, d, des, fam) {
  u <- d[["use"]]
  U <- matrix(0, length(u), ncol(d[["X"]]))
  U[u, ] <- d[["X"]] * (d[["w"]][u] * (d[["y"]] - ft[["mu"]]))
  Ai <- ft[["Ai"]]
  list(v = Ai %*% .sgvar(U, des) %*% Ai, df = des[["df"]], rdrop = 0L)
}

#' The replicate variance: the model fitted with each column of the
#' replicate weights, from the full-sample coefficients.
#' @noRd
.sgrep <- function(ft, d, o, fam, tol, maxit) {
  u <- d[["use"]]
  W <- o[["W"]][u, , drop = FALSE]
  B <- matrix(NA_real_, ncol(W), length(ft[["b"]]))
  for (r in seq_len(ncol(W))) {
    f <- .srfit(d[["X"]], d[["y"]], W[, r], d[["off"]], fam, tol, maxit,
                ft[["b"]])
    if (f[["conv"]]) B[r, ] <- f[["b"]]
  }
  v <- .srvar(B, ft[["b"]], o)
  list(v = v[["v"]], rdrop = ncol(W) - v[["r"]],
       df = if (is.null(o[["dfd"]])) v[["r"]] - 1 else o[["dfd"]])
}

#' The result of svyreg().
#' @noRd
.sgout <- function(ft, v, d, df, level, fam, how) {
  if (is.null(df)) df <- v[["df"]]
  if (!is.na(df) && df < 1) df <- NA_real_
  b <- ft[["b"]]
  V <- v[["v"]]
  nm <- colnames(d[["X"]])
  dimnames(V) <- list(nm, nm)
  se <- sqrt(diag(V))
  tq <- suppressWarnings(stats::qt(0.5 + level / 2, df))
  cf <- data.frame(term = nm, est = b, se = se, t = b / se,
                   p = suppressWarnings(2 * stats::pt(-abs(b / se), df)),
                   lo = b - tq * se, hi = b + tq * se,
                   stringsAsFactors = FALSE)
  if (fam != "gaussian") {
    cf[[if (fam == "binomial") "or" else "irr"]] <- exp(b)
  }
  out <- list(coef = cf, vcov = V, wald = .sgwald(b, V, d, df),
              n = length(d[["y"]]), df = df, conv = ft[["conv"]],
              iter = ft[["iter"]], fam = fam, var = how,
              rdrop = v[["rdrop"]], nna = d[["nna"]], level = level)
  class(out) <- "svyreg"
  out
}

#' Wald's test of each term (column of x) on the design's degrees of
#' freedom df.
#' @noRd
.sgwald <- function(b, V, d, df) {
  tm <- d[["tm"]]
  if (!length(tm)) {
    return(NULL)
  }
  r <- lapply(seq_along(tm), function(j) {
    k <- which(d[["asg"]] == j)
    q <- length(k)
    Vi <- if (q && !anyNA(V[k, k])) .srinv(V[k, k, drop = FALSE])
    w <- if (is.null(Vi)) NA_real_ else drop(b[k] %*% Vi %*% b[k])
    d2 <- df - q + 1
    f <- if (is.na(d2) || d2 < 1) NA_real_ else d2 / (df * q) * w
    c(q, w, f, d2, if (is.na(f)) {
      NA_real_
    } else {
      stats::pf(f, q, d2, lower.tail = FALSE)
    })
  })
  r <- do.call(rbind, r)
  data.frame(term = tm, q = r[, 1L], chi2 = r[, 2L], f = r[, 3L],
             df2 = r[, 4L], p = r[, 5L], stringsAsFactors = FALSE)
}
