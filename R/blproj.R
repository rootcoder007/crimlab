#' Best linear projection of the conditional average treatment effect
#'
#' Summarises how the effect of a 0/1 treatment varies with chosen
#' covariates by the least-squares regression of the doubly robust (AIPW)
#' effect scores on them (Semenova and Chernozhukov 2021), with
#' heteroskedasticity-robust (HC3) standard errors: the
#' `best_linear_projection()` of 'grf'.
#'
#' The coefficients describe the best linear approximation to the
#' effect function, not the effect function itself, and are not partial
#' causal effects of the covariates: a covariate's coefficient changes
#' with the other covariates chosen. The function does not fit the
#' nuisances (pass cross-fitted `m1`, `m0`, `ps`, as from [dmlx()], or the
#' scores) and does not select covariates.
#'
#' @section Setting and notation:
#' Rows \eqn{i = 1, \dots, n}{i = 1..n} are independent draws with
#' covariates \eqn{X_i}, treatment \eqn{D_i \in \{0, 1\}}{D_i in {0, 1}},
#' potential outcomes \eqn{Y_i(0), Y_i(1)} and \eqn{Y_i = Y_i(D_i)}
#' (SUTVA). The conditional average treatment effect is \eqn{\tau(x) =
#' E[Y_i(1) - Y_i(0) \mid X_i = x]}{tau(x) = E[Y_i(1) - Y_i(0) | X_i =
#' x]}. With \eqn{A_i = (1, a_{i1}, \dots, a_{ik})^\top}{A_i = (1, a_i1,
#' ..., a_ik)'} the constant and the chosen covariates `x` (functions of
#' \eqn{X_i}), the estimand is
#' \deqn{\beta^* = \operatorname{arg\,min}_\beta E[\{\tau(X_i) -
#'   A_i^\top \beta\}^2] = E[A_i A_i^\top]^{-1} E[A_i \tau(X_i)].}{beta* =
#'   argmin_b E[(tau(X_i) - A_i' b)^2] = E[A_i A_i']^-1 E[A_i tau(X_i)].}
#'
#' @section Estimator:
#' The effect score is \eqn{\hat\Gamma_i = \Gamma_{i1} - \Gamma_{i0}}{G_i
#' = G_i1 - G_i0}, the AIPW scores of [polval()]:
#' \deqn{\hat\Gamma_i = \hat m_1(X_i) - \hat m_0(X_i) + \frac{D_i \{Y_i -
#'   \hat m_1(X_i)\}}{\hat e(X_i)} - \frac{(1 - D_i) \{Y_i - \hat
#'   m_0(X_i)\}}{1 - \hat e(X_i)},}{G_i = m_1(X_i) - m_0(X_i) + D_i (Y_i -
#'   m_1(X_i)) / e(X_i) - (1 - D_i) (Y_i - m_0(X_i)) / (1 - e(X_i)),}
#' whose expectation given \eqn{X_i} is \eqn{\tau(X_i)}{tau(X_i)} when
#' the treatment is unconfounded given \eqn{X_i}, the propensity is
#' strictly between 0 and 1 (overlap) and either nuisance is correct.
#' With \eqn{A} the \eqn{n \times (k + 1)}{n x (k + 1)} matrix of rows
#' \eqn{A_i^\top}{A_i'},
#' \deqn{\hat\beta = (A^\top A)^{-1} A^\top \hat\Gamma,}{b = (A'A)^-1 A'
#'   G,}
#' computed by a QR decomposition.
#'
#' @section Variance, intervals and tests:
#' With residuals \eqn{u_i = \hat\Gamma_i - A_i^\top \hat\beta}{u_i = G_i
#' - A_i' b} and leverages \eqn{h_i = A_i^\top (A^\top A)^{-1} A_i}{h_i =
#' A_i' (A'A)^-1 A_i}, the HC3 covariance (MacKinnon and White 1985) is
#' \deqn{\hat V = (A^\top A)^{-1} \left\{\sum_i \frac{u_i^2}{(1 - h_i)^2}
#'   A_i A_i^\top\right\} (A^\top A)^{-1}.}{V = (A'A)^-1 (sum_i u_i^2 / (1
#'   - h_i)^2 A_i A_i') (A'A)^-1.}
#' Standard errors are the roots of its diagonal; `t` is the estimate
#' over its standard error, `p` its two-sided p-value against Student's
#' t with \eqn{n - k - 1} degrees of freedom for the hypothesis that the
#' coefficient is 0, and the interval is \eqn{\hat\beta_j \pm t_{n - k -
#' 1, 1 - (1 - level)/2}\, \widehat{se}_j}{b_j +- qt(1 - (1 - level) / 2,
#' n - k - 1) se_j}: the reference distribution 'grf' uses; it is
#' asymptotic, and the errors in the nuisances are ignored (valid when
#' they are cross-fitted and converge fast enough: Semenova and
#' Chernozhukov 2021).
#'
#' @section Assumptions:
#' Unconfoundedness, \eqn{\{Y_i(0), Y_i(1)\} \perp D_i \mid X_i}{(Y_i(0),
#' Y_i(1)) independent of D_i given X_i}; overlap, \eqn{0 < e(X_i) <
#' 1}{0 < e(X_i) < 1} (scores with \eqn{\hat e}{e} near 0 or 1 have large
#' variance and dominate the fit); independent rows; nuisances
#' cross-fitted, with the product of their errors of order
#' \eqn{o(n^{-1/2})}{o(n^-1/2)}. Under these \eqn{\hat\beta}{b} is
#' consistent for \eqn{\beta^*}{beta*} and asymptotically normal; when
#' they fail, the coefficients describe the scores, not the effect. The
#' projection is linear in the chosen covariates whatever the true shape
#' of \eqn{\tau}{tau}.
#'
#' @section Relation to 'grf':
#' On the scores of a causal forest (`grf::get_scores()`) the estimates,
#' standard errors and p-values equal those of
#' `grf::best_linear_projection()` with its default HC3 (without clusters,
#' sample weights or a target sample, which this function does not take).
#'
#' @section Edge cases:
#' Missing values are refused. A constant or collinear column is refused
#' by name, as is a row with leverage 1 (HC3 divides by \eqn{1 - h_i}).
#' At least \eqn{k + 2} rows are needed.
#'
#' @param x The chosen covariates: a numeric matrix or a data frame of
#'   numeric columns, one row per observation; column names label the
#'   coefficients. `NULL` for the constant alone (the average effect).
#' @inheritParams polval
#' @inheritParams ctrhon
#' @param m1 The predicted outcome of each row if treated.
#' @param m0 The predicted outcome of each row if untreated.
#' @param ps The probability of treatment of each row (one number for a
#'   trial), above 0 and below 1.
#' @param score `NULL` (the scores are formed from `y`, `d`, `m1`, `m0`
#'   and `ps`), or the doubly robust scores: a matrix of two
#'   columns (untreated, treated), the vector of their differences, or the
#'   result of [dmlx()] with `arm = TRUE` (its `score`).
#' @return An object of class `blproj`, a list: `coef`, a data frame
#'   with a row per coefficient (`term`, `"(Intercept)"` first) and `est`,
#'   `se`, `t`, `p`, `lo`, `hi`; `vcov`, the HC3 covariance matrix; `n`,
#'   the rows; `df`, the residual degrees of freedom; `level`.
#' @references
#'   Semenova, V. and Chernozhukov, V. (2021). Debiased machine learning
#'   of conditional average treatment effects and other causal functions.
#'   *The Econometrics Journal*, 24(2), 264-289.
#'   \doi{10.1093/ectj/utaa027}
#'
#'   MacKinnon, J. G. and White, H. (1985). Some heteroskedasticity-
#'   consistent covariance matrix estimators with improved finite sample
#'   properties. *Journal of Econometrics*, 29(3), 305-325.
#'   \doi{10.1016/0304-4076(85)90158-7}
#' @seealso [cateq()] and [catcal()] for other summaries of the same
#'   scores, [cfrst()] for the effects themselves, [polval()] for the scores.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' n <- 500
#' x <- matrix(rnorm(n * 2), n, dimnames = list(NULL, c("age", "prior")))
#' d <- rbinom(n, 1, 0.5)
#' y <- x[, 2] + d * (1 + 0.5 * x[, 1]) + rnorm(n)
#' blproj(x, y, d, m1 = x[, 2] + 1 + 0.5 * x[, 1], m0 = x[, 2], ps = 0.5)
#' @export
blproj <- function(x = NULL, y = NULL, d = NULL, m1 = NULL, m0 = NULL,
                   ps = NULL, score = NULL, level = 0.95) {
  fn <- "blproj"
  lv <- .pqlv(level, fn)
  g <- .pqdf(fn, y, d, m1, m0, ps, score)
  n <- length(g)
  a <- matrix(1, n, 1L, dimnames = list(NULL, "(Intercept)"))
  if (!is.null(x)) a <- cbind(a, .pqx(fn, x, n))
  f <- .pqols(fn, a, g)
  tv <- f$coef / f$se
  q <- stats::qt(1 - (1 - lv) / 2, f$df)
  cf <- data.frame(term = colnames(a), est = as.vector(f$coef), se = f$se,
                   t = as.vector(tv),
                   p = as.vector(2 * stats::pt(-abs(tv), f$df)),
                   lo = as.vector(f$coef - q * f$se),
                   hi = as.vector(f$coef + q * f$se),
                   stringsAsFactors = FALSE, row.names = NULL)
  structure(list(coef = cf, vcov = f$vcov, n = n, df = f$df, level = lv),
            class = "blproj")
}

#' @rdname blproj
#' @export
print.blproj <- function(x, ...) {
  cat("blproj: best linear projection of the effect, ", x[["n"]],
      " rows, HC3 standard errors\n", sep = "")
  print(x[["coef"]], row.names = FALSE, digits = 4)
  invisible(x)
}

# The effect score of each row, G1 - G0, from the nuisances, a two-column
# score matrix or a vector of effect scores.
.pqdf <- function(fn, y, d, m1, m0, ps, score) {
  score <- .pqdml(fn, score)
  if (!is.null(score) && !is.matrix(score)) {
    return(as.vector(.cknum(score, "score", fn, scalar = FALSE)))
  }
  g <- .pqsc(fn, y, d, m1, m0, ps, score)
  if (ncol(g) != 2L) {
    .ckstop(fn, "`score` must have two columns (untreated, treated) %s",
            "or be a vector of effect scores")
  }
  g[, 2L] - g[, 1L]
}

# A numeric design from a matrix or data frame of numeric columns, with
# column names; n rows.
.pqx <- function(fn, x, n, what = "x") {
  if (is.data.frame(x)) {
    ok <- vapply(x, function(v) is.numeric(v) || is.logical(v), NA)
    if (!all(ok)) {
      .ckstop(fn, "column `%s` of `%s` is not numeric: code it as numbers",
              names(x)[!ok][1L], what)
    }
    x <- as.matrix(x)
  }
  nm <- colnames(x)
  if (is.null(dim(x)) && is.atomic(x)) x <- matrix(x, ncol = 1L)
  if (is.logical(x)) x <- x + 0
  x <- .cknum(x, what, fn, scalar = FALSE)
  if (!is.na(n) && nrow(x) != n) {
    .ckstop(fn, "`%s` must have one row per observation, %d", what, n)
  }
  if (is.null(nm)) nm <- paste0(what, seq_len(ncol(x)))
  colnames(x) <- nm
  x
}

# Least squares with the HC3 covariance; refuses a rank-deficient design
# by the name of the first redundant column and a leverage of 1.
.pqols <- function(fn, x, y) {
  n <- nrow(x)
  p <- ncol(x)
  if (n <= p) {
    .ckstop(fn, "%d rows cannot fit %d coefficients: more rows are needed",
            n, p)
  }
  q <- qr(x, tol = 1e-10)
  if (q$rank < p) {
    .ckstop(fn, "column `%s` is constant or a combination of the others",
            colnames(x)[q$pivot[q$rank + 1L]])
  }
  b <- qr.coef(q, y)
  u <- y - as.vector(x %*% b)
  h <- rowSums(qr.Q(q)^2)
  if (any(h > 1 - 1e-10)) {
    .ckstop(fn, "row %d alone determines a coefficient (leverage 1): %s",
            which.max(h), "HC3 is not defined")
  }
  xi <- chol2inv(qr.R(q))
  xw <- x * (u / (1 - h))
  v <- xi %*% crossprod(xw) %*% xi
  dimnames(v) <- list(colnames(x), colnames(x))
  list(coef = b, vcov = v, se = sqrt(diag(v)), res = u, h = h, df = n - p)
}
