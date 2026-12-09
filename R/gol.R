#' The generalised ordered logit
#'
#' An ordered outcome (a risk level, a charge's seriousness, a sentence
#' band) regressed on covariates without forcing each covariate to act the
#' same way at every cut of the scale. For an outcome with levels
#' `1, ..., M`, each threshold `j < M` has its own intercept and slopes,
#' `P(y > j) = F(a_j + x b_j)` with `F` the logistic distribution function
#' (Peterson and Harrell 1990; Williams 2006, the parameterisation of
#' 'gologit2'); a covariate named in `par` keeps one slope for all the
#' thresholds, as in the proportional-odds model, so that `par = x` is that
#' model. O'Connell and Laniyonu (2025) fit Bayesian ordinal models whose
#' effects vary by threshold to the low, medium and high risk scores of
#' people in Canadian federal prisons, and find the disadvantage of Black
#' and Indigenous men in the offender security level larger at the
#' low-to-medium threshold than at the medium-to-high one; a
#' proportional-odds model would give a single effect for both. `gologt()`
#' fits these models by maximum likelihood (the cumulative one, or with
#' `fam = "acat"` the adjacent-category one), not their Bayesian model, so
#' its estimates are not expected to match theirs.
#'
#' The parameters are estimated by maximum likelihood (quasi-Newton steps
#' with the analytic gradient, in the compiled core), with standard errors
#' from the inverse of the Hessian. A free covariate's slopes may cross,
#' so that a category's fitted probability is negative for some `x`; the
#' fit refuses such points within the data. `wald` tests, for each free
#' covariate, that its slopes are equal at every threshold (the test
#' 'gologit2' uses to choose the parallel ones), and `lr` is the
#' likelihood-ratio test of the fit against the proportional-odds model.
#'
#' In symbols, with \eqn{F(u) = 1 / (1 + e^{-u})}{F(u) = 1 / (1 +
#' exp(-u))} and \eqn{\eta_j = \alpha_j + x^\top \beta_j}{eta_j = a_j +
#' x'b_j} for \eqn{j = 1, \dots, M - 1}{j = 1, ..., M - 1},
#' \deqn{P(y = 1) = 1 - F(\eta_1), \quad P(y = j) = F(\eta_{j-1}) -
#' F(\eta_j), \quad P(y = M) = F(\eta_{M-1}),}{P(y = 1) = 1 - F(eta_1),
#' P(y = j) = F(eta_(j-1)) - F(eta_j), P(y = M) = F(eta_(M-1)),}
#' with \eqn{\beta_{jk} = \beta_k}{b_jk = b_k} for every \eqn{j} when
#' covariate \eqn{k} is in `par`. A positive slope raises the chance of
#' being above cut \eqn{j}; \eqn{e^{\beta_{jk}}}{exp(b_jk)} is the odds
#' ratio for \eqn{y > j} per unit of covariate \eqn{k}. For a free
#' covariate, the Wald statistic is
#' \deqn{W = (R\hat\beta_k)^\top (R \hat V_k R^\top)^{-1} (R\hat\beta_k)}{W
#' = (R b_k)' (R V_k R')^(-1) (R b_k)}
#' with \eqn{\hat\beta_k}{b_k} its \eqn{M - 1} slopes, \eqn{\hat V_k}{V_k}
#' their covariance and \eqn{R} the \eqn{M - 2} successive differences,
#' referred to \eqn{\chi^2_{M-2}}{chi^2(M - 2)}; the likelihood-ratio
#' statistic is \eqn{2(\ell - \ell_0)}{2 (l - l0)}, \eqn{\ell_0}{l0} the
#' log likelihood with every covariate parallel, on \eqn{(M - 2)} times
#' the number of free covariates degrees of freedom. Intervals are
#' \eqn{\hat\theta \pm z_{(1 + c)/2}\,\mathrm{se}}{est +/- z se} at level
#' \eqn{c}, and `p` is two-sided from the normal; `aic` is
#' \eqn{-2\ell + 2q}{-2 l + 2 q}, \eqn{q} the number of parameters.
#'
#' With `fam = "acat"` the model is the adjacent-category logit instead
#' (Agresti 2010): each pair of neighbouring levels has its own
#' log odds,
#' \deqn{\log\frac{P(y = j + 1)}{P(y = j)} = \alpha_j + x^\top\beta_j,
#' \quad j = 1, \dots, M - 1,}{log(P(y = j + 1) / P(y = j)) = a_j + x'b_j,
#' j = 1, ..., M - 1,}
#' so that, with \eqn{S_1 = 0}{S_1 = 0} and \eqn{S_m = \sum_{j < m}
#' (\alpha_j + x^\top\beta_j)}{S_m = sum over j < m of (a_j + x'b_j)},
#' \eqn{P(y = m) = e^{S_m} / \sum_l e^{S_l}}{P(y = m) = exp(S_m) / sum_l
#' exp(S_l)}. Here \eqn{e^{\beta_{jk}}}{exp(b_jk)} is the odds ratio of
#' level \eqn{j + 1} against level \eqn{j} per unit of covariate
#' \eqn{k}, and \eqn{-\alpha_j}{-a_j} is the threshold \eqn{\tau_j}{tau_j}
#' of the form \eqn{x^\top\beta_j - \tau_j}{x'b_j - tau_j}. The
#' probabilities are positive for every \eqn{x}, so slopes that differ by
#' threshold never cross, and the likelihood is concave; with every slope
#' free the model is the baseline-category (multinomial) logit
#' reparameterised, its coefficients of level \eqn{m} the sums of the
#' \eqn{\alpha_j}{a_j} and \eqn{\beta_j}{b_j} below it. `par` holds a
#' slope equal across the pairs, `wald` and `lr` test the same equality,
#' and the covariance is the inverse of the analytic Hessian. The two
#' families are different models: their coefficients are on different
#' scales and are not to be compared with each other. Use `"acat"` when a
#' study reports adjacent-category effects, as the figures of O'Connell and
#' Laniyonu (2025) appear to, or when a free cumulative fit crosses.
#' [acatlg()] fits the same adjacent-category model, with the same
#' estimates and standard errors.
#'
#' A slope that differs between cuts describes the data; it does not by
#' itself show that a tool treats people unfairly, and a difference by
#' group may reflect variables the model leaves out.
#'
#' Errors: fewer than three levels, or a level of `lev` absent; columns
#' missing or not numeric or logical; `par` not among `x`; `level` not
#' strictly between 0 and 1; fitted probabilities that are negative at
#' points of the data (crossing slopes).
#'
#' @inheritParams cemtch
#' @inheritParams spcure
#' @section Setting and notation:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} with outcome \eqn{y_i \in \{1,
#' \dots, M\}}{y_i in {1, ..., M}} (the levels of `lev`, lowest first) and
#' covariates \eqn{x_i \in \mathbb{R}^p}{x_i} (`x`); thresholds \eqn{j = 1,
#' \dots, M - 1}{j = 1, ..., M - 1} with intercepts \eqn{\alpha_j}{a_j}
#' and slopes \eqn{\beta_j}{b_j}; \eqn{\ell}{l} the log likelihood
#' \eqn{\sum_i \log P(y = y_i \mid x_i)}{sum_i log P(y = y_i | x_i)},
#' \eqn{\hat V}{V} the inverse of the Hessian of \eqn{-\ell}{-l} at the
#' estimate, \eqn{q} the parameters.
#'
#' @section Assumptions:
#' Independent rows; the logistic link with the stated pattern of free and
#' parallel slopes; the standard errors and tests are large-sample (Wald
#' and likelihood ratio), poor with sparse outcome levels. Under
#' `"cum"` with free slopes the model is valid only where the fitted
#' probabilities are positive, which is checked at the data and nowhere else.
#'
#' @param y The name of the ordered outcome column: an ordered factor or a
#'   factor (its levels in order), numbers (in increasing order) or text
#'   (with `lev`).
#' @param x The names of the covariate columns: numeric or logical, at
#'   least one.
#' @param par `NULL`, or the names of covariates in `x` held parallel (one
#'   slope for every threshold).
#' @param lev `NULL`, or the levels of the outcome from lowest to highest,
#'   each present in the data; needed for text.
#' @param fam `"cum"`, the cumulative logit, or `"acat"`, the
#'   adjacent-category logit. Default `"cum"`.
#' @return An object of class `gologt`, a list: `coef`, one row per
#'   parameter (`term`, `thr` the threshold, as `"low|med"`, or `"all"` for
#'   a parallel slope; `est`, `se`, `z`, `p`, `lo`, `hi`); `wald`, one row
#'   per covariate (`term`, `stat`, `df`, `p`; `NA` for a parallel one);
#'   `lr`, the test against proportional odds (`stat`, `df`, `p`; `NA` when
#'   every slope is parallel); `fit` (`loglik`, `aic`, `iter`, `conv`, 1
#'   when converged); `vcov`; `lev`; `n`; and, for `fam = "acat"` only,
#'   `fam`, `"acat"` (the cumulative fit has no `fam` element).
#' @references
#'   Peterson, B. and Harrell, F. E. (1990). Partial proportional odds
#'   models for ordinal response variables. *Journal of the Royal
#'   Statistical Society Series C*, 39(2), 205-217. \doi{10.2307/2347760}
#'
#'   Williams, R. (2006). Generalized ordered logit/partial proportional
#'   odds models for ordinal dependent variables. *The Stata Journal*,
#'   6(1), 58-82. \doi{10.1177/1536867X0600600104}
#'
#'   O'Connell, S. and Laniyonu, A. (2025). Race, gender, and risk
#'   assessments in Canadian federal prison. *Race and Justice*, 15(3),
#'   428-453. \doi{10.1177/21533687231153993}
#'
#'   Agresti, A. (2010). *Analysis of Ordinal Categorical Data*, 2nd ed.
#'   Wiley. \doi{10.1002/9780470594001}
#' @seealso [gocoef()] for the slopes by threshold.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(7)
#' n <- 400
#' d <- data.frame(race = rbinom(n, 1, 0.4), age = rnorm(n))
#' e1 <- 0.5 + 0.8 * d$race - 0.5 * d$age
#' e2 <- -1 + 0.1 * d$race - 0.5 * d$age
#' u <- runif(n)
#' d$risk <- factor(1 + (u < plogis(e1)) + (u < plogis(e2)), 1:3,
#'                  c("low", "med", "high"))
#' r <- gologt(d, "risk", c("race", "age"), par = "age")
#' r
#' # the adjacent-category logit
#' gologt(d, "risk", c("race", "age"), par = "age", fam = "acat")
#' try(gologt(d, "risk", "race", fam = "probit"))
#' @export
gologt <- function(data, y, x, par = NULL, lev = NULL, level = 0.95,
                   maxit = 500, fam = c("cum", "acat")) {
  f <- "gologt"
  fam <- .ckmarg("fam", f)
  dd <- .axdat(data, f)
  .axcols(dd, y, "y", f, n = 1L)
  .axcols(dd, x, "x", f)
  xm <- .axmat(dd, x, f)
  # the thresholds are the intercepts: a covariate constant or a
  # combination of the others is not identified
  .mdlrk(xm, f, ext = TRUE)
  .gopar(par, x, f)
  lv <- .golev(dd[[y]], lev, y, f)
  yc <- match(as.character(dd[[y]]), as.character(lv)) - 1L
  level <- .cknum(level, "level", f)
  if (level <= 0 || level >= 1) {
    .ckstop(f, "`level` must be strictly between 0 and 1")
  }
  maxit <- .cknum(maxit, "maxit", f, min = 1, max = .Machine$integer.max,
                  whole = TRUE)
  M <- length(lv)
  pv <- as.integer(x %in% par)
  k <- .Call(C_clab_r_gologt, yc, M, xm, pv, min(maxit, 2147483647), level,
             as.integer(fam == "acat"))
  tt <- .goterm(x, pv, lv)
  term <- tt$term
  thr <- tt$thr
  cf <- k$coef
  nm <- paste(term, thr, sep = ":")
  v <- k$vcov
  dimnames(v) <- list(nm, nm)
  fit <- k$fit
  n <- length(yc)
  out <- list(coef = data.frame(term = term, thr = thr, est = cf[, 1L],
                           se = cf[, 2L], z = cf[, 3L], p = cf[, 4L],
                           lo = cf[, 5L], hi = cf[, 6L]),
         wald = data.frame(term = x, stat = k$wald[1L, ], df = k$wald[2L, ],
                           p = k$wald[3L, ]),
         lr = c(stat = k$lr[1L], df = k$lr[2L], p = k$lr[3L]),
         fit = c(loglik = fit[1L], aic = -2 * fit[1L] + 2 * nrow(cf),
                 iter = fit[2L], conv = fit[3L]),
         vcov = v, lev = as.character(lv), n = n)
  if (fam == "acat") out$fam <- "acat"
  # a fit whose covariance cannot be had is said so, never NaN in silence
  if (anyNA(out$coef$se)) {
    warning(f, ": the Hessian is singular to working precision (covariates ",
            "nearly collinear): no standard errors (NaN).", call. = FALSE)
  }
  structure(out, class = "gologt")
}

#' @rdname gologt
#' @inheritParams cemtch
#' @export
print.gologt <- function(x, ...) {
  .golprt(x, "gologt")
  invisible(x)
}

#' The slopes of a generalised ordered logit by threshold
#'
#' The coefficients of [gologt()] laid out as a table: one row per
#' threshold of the outcome, one column per term, so that a covariate's
#' slopes can be read across the cuts of the scale (a parallel covariate
#' repeats its one slope), with their standard errors and, for the free
#' covariates, the Wald test that the slopes are equal. For a fit with
#' `fam = "acat"` the rows are the pairs of neighbouring levels and the
#' slopes the log odds ratios of each level against the one below.
#'
#' @details
#' No new estimate is computed. With the fit of [gologt()], thresholds
#' \eqn{j = 1, \dots, M - 1}{j = 1, ..., M - 1} (rows, named by the two
#' levels they separate) and terms \eqn{k} (columns: the intercept
#' \eqn{\alpha_j}{alpha_j} and the covariates), the tables are
#' \deqn{\mathrm{est}_{jk} = \hat\beta_{jk}, \qquad \mathrm{se}_{jk} =
#' \sqrt{\hat V(\hat\beta_{jk})},}{est_jk = b_jk, se_jk = sqrt(Var(b_jk)),}
#' read from the fit's `coef`; a parallel covariate (in `par`) has one
#' estimate \eqn{\hat\beta_k}{b_k} and one standard error, repeated on
#' every row, so equal entries in a column are one parameter and are not
#' independent estimates. `wald` is the subset of the fit's `wald` for
#' the terms asked for: the statistic \eqn{W} on \eqn{M - 2} degrees of
#' freedom of [gologt()] (`NA` for a parallel covariate). No intervals or
#' tests of single slopes are added; take them from the fit's `coef`.
#'
#' @section Setting and notation:
#' As in [gologt()]: thresholds \eqn{j}, terms \eqn{k}, estimates
#' \eqn{\hat\beta_{jk}}{b_jk} and their covariance \eqn{\hat V}{V}.
#'
#' @section Algorithm:
#' A rearrangement of the fit's `coef` table into matrices; nothing is
#' estimated.
#'
#' @section Assumptions:
#' Those of the [gologt()] fit it reads.
#'
#' @references
#'   Williams, R. (2006). Generalized ordered logit/partial proportional
#'   odds models for ordinal dependent variables. *The Stata Journal*,
#'   6(1), 58-82. \doi{10.1177/1536867X0600600104}
#'
#' @param object A result of [gologt()].
#' @param v `NULL` for every term, or the names of terms: `"(Intercept)"`
#'   and the covariates.
#' @return A list: `est` and `se`, matrices with one row per threshold
#'   (named as `"low|med"`) and one column per term of `v`; `wald`, the rows
#'   of the fit's Wald tests for the covariates of `v`.
#' @seealso [gologt()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(8)
#' n <- 300
#' d <- data.frame(race = rbinom(n, 1, 0.4), age = rnorm(n))
#' u <- runif(n)
#' d$risk <- 1 + (u < plogis(0.5 + 0.8 * d$race)) +
#'   (u < plogis(-1 + 0.1 * d$race - 0.3 * d$age))
#' gocoef(gologt(d, "risk", c("race", "age")), "race")
#' @export
gocoef <- function(object, v = NULL) {
  f <- "gocoef"
  if (!inherits(object, "gologt")) {
    .ckstop(f, "`object` must be a result of gologt()")
  }
  cf <- object[["coef"]]
  tm <- unique(cf[["term"]])
  if (is.null(v)) v <- tm
  if (!is.character(v) || !length(v) || anyNA(v) || !all(v %in% tm)) {
    .ckstop(f, "`v` must name terms of the fit: %s", toString(tm))
  }
  lb <- cf[["thr"]][cf[["term"]] == "(Intercept)"]
  tab <- function(col) {
    m <- vapply(v, function(t) {
      r <- cf[[col]][cf[["term"]] == t]
      if (length(r) == 1L) rep(r, length(lb)) else r
    }, numeric(length(lb)))
    matrix(m, length(lb), dimnames = list(lb, v))
  }
  w <- object[["wald"]]
  w <- w[w[["term"]] %in% v, , drop = FALSE]
  rownames(w) <- NULL
  list(est = tab("est"), se = tab("se"), wald = w)
}

# The printed form of a gologt() or acatlg() result, under the name fn.
.golprt <- function(x, fn) {
  f <- x[["fit"]]
  ac <- identical(x[["fam"]], "acat")
  cat(fn, ": ", if (ac) "adjacent-category" else "generalised ordered",
      " logit, ", x[["n"]], " rows, ",
      length(x[["lev"]]), " levels; log-likelihood ",
      format(signif(f[["loglik"]], 6)),
      if (f[["conv"]] != 1) " (not converged)", "\n", sep = "")
  print(x[["coef"]], row.names = FALSE)
  l <- x[["lr"]]
  if (!is.na(l[["stat"]])) {
    cat(if (ac) "against parallel slopes" else "against proportional odds",
        ": LR ", format(signif(l[["stat"]], 4)),
        " on ", l[["df"]], " df, p ", format(signif(l[["p"]], 3)), "\n",
        sep = "")
  }
  invisible(x)
}

#' The levels of the ordered outcome v, lowest first: lev, the levels of a
#' factor, or the sorted values of numbers; each present, at least three.
#' @noRd
.golev <- function(v, lev, y, f) {
  if (!is.null(lev)) {
    if (!(is.character(lev) || is.numeric(lev)) || anyNA(lev) ||
          anyDuplicated(lev)) {
      .ckstop(f, "`lev` must be distinct levels with no missing values")
    }
    lv <- lev
  } else if (is.factor(v)) {
    lv <- levels(v)
  } else if (is.numeric(v) || is.logical(v)) {
    lv <- sort(unique(as.numeric(v)))
  } else {
    .ckstop(f, "`lev` must give the order of the levels of column `%s`, text",
            y)
  }
  s <- as.character(v)
  l <- as.character(lv)
  if (!all(s %in% l)) {
    .ckstop(f, "column `%s` has values not in its levels: %s", y,
            toString(utils::head(unique(s[!s %in% l]), 5L)))
  }
  if (!all(l %in% s)) {
    .ckstop(f, "column `%s` has no rows at level(s) %s", y,
            toString(l[!l %in% s]))
  }
  if (length(lv) < 3L) {
    .ckstop(f, "column `%s` must have at least three levels", y)
  }
  lv
}

#' The term and threshold label of each parameter: the M - 1 intercepts,
#' then each covariate's one slope (thr "all", when pv is 1) or M - 1.
#' @noRd
.goterm <- function(x, pv, lv) {
  M <- length(lv)
  lb <- paste(lv[-M], lv[-1L], sep = "|")
  term <- c(rep("(Intercept)", M - 1L),
            unlist(lapply(seq_along(x), function(j) {
              rep(x[j], if (pv[j] == 1L) 1L else M - 1L)
            })))
  thr <- c(lb, unlist(lapply(pv, function(v) if (v == 1L) "all" else lb)))
  list(term = term, thr = thr)
}

#' The parallel terms: NULL, or columns of x, each once.
#' @noRd
.gopar <- function(par, x, f) {
  if (!is.null(par) && (!is.character(par) || anyNA(par) ||
                          !all(par %in% x) || anyDuplicated(par))) {
    .ckstop(f, "`par` must name columns of `x`, each once")
  }
}
