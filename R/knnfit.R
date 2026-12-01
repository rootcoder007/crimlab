#' k-nearest-neighbour classification and regression
#'
#' Forecasts each row from the `k` rows of `x` nearest to it: the vote
#' shares of the classes among them, or their mean outcome. The rows of
#' `x` themselves are forecast leaving each row out of its own
#' neighbourhood. A baseline for forests and boosting (James et al. 2021,
#' chs. 2 and 4).
#'
#' @param x The predictors: a numeric matrix (or a data frame of numeric
#'   columns), at least two rows, no missing values.
#' @param y The outcome: numbers (regression) or classes (a factor, text
#'   or logical values).
#' @param k The number of neighbours: one whole number from 1 to the rows
#'   of `x` less one. Default `5`.
#' @param scale `TRUE` to standardise each column by the mean and standard
#'   deviation of `x` before the distances (a constant column is left out).
#'   Default `TRUE`.
#' @param newx `NULL` (the default) for no forecasts, or rows to forecast:
#'   a matrix with the columns of `x`.
#' @param task `NULL` (the default) to take classes for a factor, text or
#'   logical `y` and numbers otherwise; `"class"` to take a numeric `y` as
#'   class labels (as the command line and Python do by default for codes);
#'   or `"numeric"` (which needs a numeric `y`).
#' @param object A `knnfit` object.
#' @inheritParams cnfprd
#' @inheritParams adlas
#' @section Estimator:
#' With \eqn{d(u, v) = \lVert u - v \rVert_2}{d(u, v) = ||u - v||} on the
#' (standardised) columns and \eqn{N_k(u)} the rows of `x` whose distance
#' to \eqn{u} is at most the \eqn{k}-th smallest distance (so every row
#' tied with the \eqn{k}-th is included, as `class::knn(use.all = TRUE)`),
#' the forecast is
#' \deqn{\hat P(Y = c \mid u) = \frac{1}{|N_k(u)|} \sum_{i \in N_k(u)}
#' 1\{y_i = c\}}{P(Y = c | u) = (1 / |N_k(u)|) sum_(i in N_k(u)) 1(y_i
#' = c)}
#' for classes (the class of largest share, the first in level order
#' among ties: `class::knn()` breaks them at random) and
#' \eqn{|N_k(u)|^{-1} \sum_{i \in N_k(u)} y_i}{mean of y_i over N_k(u)}
#' for numbers. For a row of `x`, the row itself is left out of the
#' candidates (leave-one-out forecasts).
#' @section Algorithm, assumptions and what is not done:
#' All distances are computed: \eqn{O(n m p)}{O(n m p)} time for \eqn{m}
#' rows forecast, one row at a time. Squared distances within
#' \eqn{10^{-12}}{1e-12} (relative, for squares above 1) of the
#' \eqn{k}-th count as tied.
#' The method assumes the outcome changes smoothly with the predictors on
#' the scale used; with many columns the nearest rows are not near (the
#' curse of dimensionality, Hastie et al. 2009, ch. 2). No weighting
#' of neighbours by distance, no categorical predictors, no search tree.
#' @return An object of class `knnfit`, a list: `task` (`"class"` or
#'   `"numeric"`), `k`; for classes `prob` (leave-one-out vote shares of
#'   the rows of `x`) and `class`, and `conf`, the table of classes and
#'   forecasts; for numbers `fit` and `mse`, the leave-one-out mean
#'   squared error; with `newx`, `pprob` and `pred` (or `pred` alone);
#'   `x`, `y`, `ctr`, `scl` (`Inf` for a column left out), `lev`; and
#'   `mdl`, the kept model (format
#'   "crimlab model", kind "knnfit": `k`, `K` (0 for numbers), `ctr`,
#'   `scl` (0 for a column left out), `x`, `y` (class codes from 0),
#'   `lev`), from which `predict()`, [lrprd()], the command line and
#'   Python forecast by the same kernel. `predict()`
#'   returns the forecasts at `newx` (a list of `class` and `prob` for
#'   classes); `print()` returns the object invisibly.
#' @references
#'   James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An
#'   Introduction to Statistical Learning with Applications in R*, 2nd ed.
#'   Springer, New York, sec. 2.2.3, 3.5 and 4.7.6.
#'   \doi{10.1007/978-1-0716-1418-1}
#'
#'   Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of
#'   Statistical Learning*, 2nd ed. Springer, New York, ch. 2, pp. 9-41,
#'   and ch. 13, pp. 459-483. \doi{10.1007/978-0-387-84858-7}
#'
#'   Cover, T. M. and Hart, P. E. (1967). Nearest neighbor pattern
#'   classification. *IEEE Transactions on Information Theory*, 13(1),
#'   21-27. \doi{10.1109/TIT.1967.1053964}
#' @seealso [ldafit()], [nbfit()], [rfcls()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(a = runif(200), b = runif(200))
#' y <- factor(ifelse(x[, 1] > x[, 2], "yes", "no"))
#' f <- knnfit(x, y, k = 7)
#' f
#' predict(f, cbind(a = c(0.9, 0.1), b = 0.5))$prob
#' @export
knnfit <- function(x, y, k = 5, scale = TRUE, newx = NULL, task = NULL) {
  fn <- "knnfit"
  xi <- .lrnx(x, fn, cat = FALSE)
  X <- xi$x
  n <- nrow(X)
  k <- .cknum(k, "k", fn, min = 1, max = n - 1, whole = TRUE)
  scale <- .ckflag(scale, "scale", fn)
  yy <- .knnfity(y, n, task, fn)
  num <- yy$num
  y <- yy$y
  yk <- yy$yk
  lev <- yy$lev
  nx <- if (!is.null(newx)) .lrnnew(newx, xi, fn)
  r <- .l2k(fn, list(x = X, y = yk, task = if (num) "numeric" else "class",
                     k = k, scale = scale, newx = nx))
  o <- list(task = if (num) "numeric" else "class", k = k, x = X, y = y,
            ctr = r$ctr, scl = ifelse(r$scl > 0, r$scl, Inf), lev = lev,
            xi = xi)
  if (num) {
    o$fit <- r$fit
    o$mse <- r$mse
  } else {
    o$prob <- .l2pm(r$prob, lev)
    o$class <- .l2fac(r$class, lev)
    o$conf <- table(actual = factor(lev[y], lev), forecast = o$class)
  }
  if (!is.null(nx)) {
    if (num) {
      o$pred <- r$pred
    } else {
      o$pprob <- .l2pm(r$pprob, lev)
      o$pred <- .l2fac(r$pred, lev)
    }
  }
  .knnfit2(xi, lev, r, o)
}

#' @rdname knnfit
#' @export
predict.knnfit <- function(object, newx, ...) {
  Z <- .lrnnew(newx, object$xi, "predict.knnfit")
  r <- .l2k("knnfit", list(mdl = object$mdl, newx = Z))
  if (!length(object$lev)) {
    return(r$pred)
  }
  list(class = .l2fac(r$class, object$lev),
       prob = .l2pm(r$prob, object$lev))
}


#' @rdname knnfit
#' @export
print.knnfit <- function(x, digits = 4L, ...) {
  cat("Nearest neighbours: k =", x$k, "of", nrow(x$x), "rows\n")
  if (x$task == "numeric") {
    cat("Leave-one-out mean squared error:", format(x$mse, digits = digits),
        "\n")
  } else {
    cat("Leave-one-out error:",
        format(1 - sum(diag(x$conf)) / sum(x$conf), digits = digits), "\n")
    print(x$conf)
  }
  invisible(x)
}

#' knnfit(): the outcome read as classes or numbers by `task`.
#' @noRd
.knnfity <- function(y, n, task, fn) {
  if (!is.null(task) && !identical(task, "class") &&
        !identical(task, "numeric")) {
    .ckstop(fn, "`task` must be \"class\" or \"numeric\"")
  }
  num <- is.numeric(y) && !is.factor(y)
  if (identical(task, "numeric") && !num) {
    .ckstop(fn, "`y` must be numbers for `task` \"numeric\"")
  }
  if (identical(task, "class")) num <- FALSE
  if (num) {
    y <- as.numeric(.cknum(y, "y", fn, scalar = FALSE))
    if (length(y) != n) {
      .ckstop(fn, "`y` must have one value per row of `x`, %d", n)
    }
    return(list(num = TRUE, y = y, yk = y, lev = character(0)))
  }
  cl <- .lrncls(y, n, fn)
  list(num = FALSE, y = cl$k + 1L, yk = cl$k, lev = cl$lev)
}

#' knnfit() from here on, split off to keep it short.
#' @noRd
.knnfit2 <- function(xi, lev, r, o) {
  o$mdl <- .l2nm(r$mdl, xi$nm, lev)
  class(o) <- "knnfit"
  o
}
