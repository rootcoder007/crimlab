# adlas(): the adaptive lasso and the lasso with penalty factors.

#' Adaptive lasso and lasso with penalty factors
#'
#' The lasso path of a numeric response with a weight on the penalty of
#' each coefficient: the adaptive lasso of Zou (2006), whose weights come
#' from initial estimates so that large effects are shrunk less, or any
#' penalty factors (0 to keep a predictor unpenalised, for instance prior
#' record in a model that must keep it). Berk (2016, ch. 2 and its
#' penalised fits) treats the lasso as a selection device whose
#' coefficients are not to be read as effects; the weights make its
#' selection consistent under conditions Zou gives.
#'
#' @section Estimator:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n}, predictors \eqn{x_i \in R^p}{x_i
#' in R^p} on their own
#' scales (not standardised), response \eqn{y_i}. For each \eqn{\lambda}{lambda}
#' of a decreasing path,
#' \deqn{(\hat a_0, \hat b) = \arg\min_{a_0, b} \frac{1}{2n} \sum_i (y_i -
#'   a_0 - x_i' b)^2 + \lambda \sum_j w_j |b_j|,}{(a0, b) = argmin (1/2n)
#'   sum_i (y_i - a0 - x_i'b)^2 + lambda sum_j w_j |b_j|,}
#' with \eqn{w_j} = `pf` when given, else \eqn{w_j = |\tilde b_j|^{-\gamma}}{w_j
#' = |b~_j|^-gamma}, \eqn{\tilde b}{b~} = `init` or, by default, the
#' least-squares coefficients (Zou 2006). \eqn{w_j = 0}: \eqn{b_j} is not
#' penalised; \eqn{\tilde b_j = 0}{b~_j = 0} (\eqn{w_j = \infty}{w_j =
#' Inf}): \eqn{b_j = 0}. The solution satisfies, with \eqn{r = y - \hat
#' a_0 - X \hat b}{r = y - a0 - X b}, \eqn{x_j' r / n = \lambda w_j
#' \operatorname{sign}(\hat b_j)}{x_j'r / n = lambda w_j sign(b_j)} when
#' \eqn{\hat b_j \ne 0}{b_j != 0} and \eqn{|x_j' r| / n \le \lambda
#' w_j}{|x_j'r| / n <= lambda w_j} otherwise (tested).
#'
#' @section Assumptions:
#' Zou (2006, Section 2, p. 1419) assumes \eqn{y_i = x_i'\beta^* +
#' \epsilon_i}{y_i = x_i' beta* + e_i} with iid errors of mean 0 and
#' variance \eqn{\sigma^2}{sigma^2}, and \eqn{X'X/n \to C}{X'X / n -> C}
#' positive definite; \eqn{\tilde b}{b~} root-\eqn{n} consistent (the
#' least-squares default is) and \eqn{\gamma > 0}{gamma > 0}. His Theorem
#' 2 (p. 1420), in his scale \eqn{\lambda_n = 2n\lambda}{lambda_n = 2 n
#' lambda}: if \eqn{\lambda_n/\sqrt n \to 0}{lambda_n / sqrt(n) -> 0} and
#' \eqn{\lambda_n n^{(\gamma - 1)/2} \to \infty}{lambda_n n^((gamma -
#' 1)/2) -> Inf}, the set of nonzero coefficients is selected with
#' probability tending to 1 and the nonzero coefficients are
#' \eqn{\sqrt n}{sqrt(n)}-asymptotically normal with covariance
#' \eqn{\sigma^2 C_{11}^{-1}}{sigma^2 C11^-1}, as if the true model were
#' known. Both are limits as \eqn{n} grows with \eqn{p} fixed; a
#' \eqn{\lambda}{lambda} chosen by cross-validation on one sample is not
#' shown to satisfy them.
#'
#' @section Algorithm:
#' Cyclical coordinate descent on centred columns (Friedman, Hastie and
#' Tibshirani 2010): \eqn{b_j \leftarrow S(g_j + s_j b_j, \lambda w_j) /
#' s_j}{b_j <- S(g_j + s_j b_j, lambda w_j) / s_j}, \eqn{g_j} the inner
#' product of the centred column with the residual over \eqn{n}, \eqn{s_j}
#' its mean square, \eqn{S(u, t) = \operatorname{sign}(u)(|u| -
#' t)_+}{S(u, t) = sign(u) max(|u| - t, 0)}; passes until no move
#' \eqn{s_j \Delta_j^2}{s_j d_j^2} reaches `tol` (at most `maxit` passes
#' in all, else `conv` is `FALSE`), warm starts along the path. Without
#' `lambda` the path has `nlam` values from \eqn{\lambda_{max} = \max_j
#' |x_j' (y - \bar y)| / (n w_j)}{lambda_max = max_j |x_j'(y - ybar)| / (n
#' w_j)} (which zeroes every penalised coefficient when none is
#' unpenalised) down to `lmr` times it, evenly on the log scale. With
#' `fold` \eqn{K \ge 2}{K >= 2} the rows are dealt into folds (position
#' \eqn{q} of `sample.int(n)` after `set.seed(seed)` goes to fold \eqn{q
#' \bmod K}{q mod K}); `cvm` is the mean over folds of the held-out mean
#' squared error at each \eqn{\lambda}{lambda}, `cvse` their standard
#' deviation over \eqn{\sqrt K}{sqrt(K)}; `best` the index of the
#' minimum and of the largest \eqn{\lambda}{lambda} within one standard
#' error of it. The weights are computed once on all rows (not within
#' folds), as Zou's procedure is usually run: the cross-validated error
#' is then somewhat optimistic.
#'
#' @section Relation to glmnet and what is not done:
#' `glmnet::glmnet(x, y, penalty.factor = w, standardize = FALSE)` solves
#' the same problem with its \eqn{\lambda}{lambda} equal to
#' \eqn{\lambda \sum_j w_j / p}{lambda sum_j w_j / p} here (glmnet
#' rescales the factors to sum to \eqn{p}); tested to \eqn{10^{-6}}.
#' Gaussian loss only; no standard errors (Berk: none are valid after the
#' lasso selects, see [ssinf()]); no group or fused penalties; columns
#' are not scaled (scale them first for a scale-free lasso, or use [enpath()]).
#'
#' @param x The predictors: a numeric matrix or data frame, no missing
#'   values. For `print()`, `coef()`, `predict()` and `plot()`, an `adlas`
#'   object (`object` for `coef()` and `predict()`).
#' @param y The response: one number per row of `x`.
#' @param gamma The power \eqn{\gamma}{gamma} of the adaptive weights:
#'   one number from 0 (0: the plain lasso on these scales). Default `1`.
#' @param init `NULL` (least squares), or initial estimates, one per column.
#' @param pf `NULL` (the adaptive weights), or penalty factors, one per
#'   column, from 0 (used instead of the adaptive weights).
#' @param lambda `NULL` (a path of `nlam` values from
#'   \eqn{\lambda_{max}}{lambda_max}, see Algorithm), or a decreasing path of
#'   penalties from 0.
#' @param nlam,lmr The length of a path chosen here and the ratio of its
#'   last to its first value (above 0). Defaults `nlam = 100`, `lmr = 0.001`.
#' @param fold 0, or the folds of cross-validation: from 2 to \eqn{n}.
#'   Default `10`.
#' @param seed The seed of the folds: one whole number from 0. Default `1`.
#' @param tol,maxit The convergence threshold and the most passes.
#'   Defaults `tol = 1e-10`, `maxit = 1e5`.
#' @param object An `adlas` object.
#' @param s The penalty for `coef()` and `predict()`: `"min"` or `"1se"`
#'   (with cross-validation), or the index of a `lambda` of the path.
#'   Default `"min"`.
#' @param newx Rows at which to predict, with the columns of `x`.
#' @param ... Not used.
#' @return An object of class `adlas`, a list: `lambda`, `a0`, `beta`
#'   (\eqn{p} by `length(lambda)`), `df` (non-zero coefficients),
#'   `cvm`, `cvse`, `best` (empty without folds), `w` (the weights;
#'   `Inf` for a column kept at 0), `init`, `conv`. `coef()` returns the
#'   intercept and coefficients at `s`, `predict()` the fitted values at
#'   `newx`; `print()` and `plot()` (the coefficient paths against
#'   \eqn{\log\lambda}{log lambda}) return their argument invisibly.
#' @references
#'   Zou, H. (2006). The adaptive lasso and its oracle properties.
#'   *Journal of the American Statistical Association*, 101(476),
#'   1418-1429. \doi{10.1198/016214506000000735}
#'
#'   Friedman, J., Hastie, T. and Tibshirani, R. (2010). Regularization
#'   paths for generalized linear models via coordinate descent. *Journal
#'   of Statistical Software*, 33(1), 1-22. \doi{10.18637/jss.v033.i01}
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
#'   \doi{10.1007/978-3-319-44048-4}
#' @seealso [enpath()], [ssinf()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(5)
#' x <- matrix(rnorm(400), 100, dimnames = list(NULL, paste0("v", 1:4)))
#' y <- 1 + 2 * x[, 1] - x[, 3] + rnorm(100)
#' f <- adlas(x, y, fold = 5)
#' coef(f, "1se")
#' plot(f)
#' @export
adlas <- function(x, y, gamma = 1, init = NULL, pf = NULL, lambda = NULL,
                  nlam = 100, lmr = 1e-3, fold = 10, seed = 1, tol = 1e-10,
                  maxit = 1e5) {
  fn <- "adlas"
  x <- as.matrix(if (is.data.frame(x)) as.matrix(x) else x)
  if (!is.numeric(x)) .ckstop(fn, "`x` must be numeric")
  r <- .sv(fn, list(x = x, y = y, gamma = gamma, init = init, pf = pf,
                    lambda = lambda, nlam = nlam, lmr = lmr, fold = fold,
                    seed = seed, tol = tol, maxit = maxit))
  if (!r$conv) {
    warning("adlas: no convergence in ", maxit, " passes", call. = FALSE)
  }
  nm <- colnames(x)
  if (is.null(nm)) nm <- paste0("x", seq_len(ncol(x)))
  r$beta <- matrix(r$beta, ncol(x), dimnames = list(nm, NULL))
  names(r$w) <- nm
  class(r) <- fn
  r
}

#' @rdname adlas
#' @export
coef.adlas <- function(object, s = "min", ...) {
  k <- .adls(object, s, "coef.adlas")
  c("(Intercept)" = object$a0[k], object$beta[, k])
}

#' @rdname adlas
#' @export
predict.adlas <- function(object, newx, s = "min", ...) {
  k <- .adls(object, s, "predict.adlas")
  newx <- as.matrix(newx)
  if (ncol(newx) != nrow(object$beta)) {
    .ckstop("predict.adlas", "`newx` must have the %d columns of `x`",
            nrow(object$beta))
  }
  drop(object$a0[k] + newx %*% object$beta[, k])
}

#' @rdname adlas
#' @export
print.adlas <- function(x, ...) {
  cat("Adaptive lasso path: ", length(x$lambda), " penalties, ",
      max(x$df), " columns at most", sep = "")
  if (length(x$best)) {
    cat("; CV minimum at lambda ", format(x$lambda[x$best[1L]], digits = 4),
        " (", x$df[x$best[1L]], " columns)", sep = "")
  }
  cat("\n")
  invisible(x)
}

#' @rdname adlas
#' @export
plot.adlas <- function(x, ...) {
  .pck(x, "adlas", c("lambda", "beta"))
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  ll <- log(pmax(x$lambda, .Machine$double.xmin))
  cl <- .pcols(nrow(x$beta))
  .pfrm(range(ll), range(x$beta), "Adaptive lasso path", "log(lambda)",
        "coefficient")
  for (j in seq_len(nrow(x$beta))) {
    graphics::lines(ll, x$beta[j, ], col = cl[j], lwd = 1.5)
  }
  graphics::abline(h = 0, lty = 3)
  if (length(x$best)) graphics::abline(v = ll[x$best], lty = 2)
  invisible(x)
}

#' the column of the path that `s` names
#' @noRd
.adls <- function(object, s, fn) {
  if (is.character(s)) {
    s <- match.arg(s, c("min", "1se"))
    if (!length(object$best)) .ckstop(fn, "`s` = \"%s\" needs `fold`", s)
    return(object$best[if (s == "min") 1L else 2L])
  }
  .cknum(s, "s", fn, min = 1, max = length(object$lambda), whole = TRUE)
}
