# svmfit(): the support vector machine with the radial kernel.

#' Support vector machine with the radial kernel
#'
#' Fits a support vector machine for two classes with the radial (Gaussian)
#' kernel by C-classification (Cortes and Vapnik 1995), with a bound for
#' each class (`cw`) or row (`w`) so that the two kinds of error can cost
#' differently, as Zeng, Ustun and Rudin (2017) fit it among their
#' learners. The result keeps its support vectors: `predict()` forecasts
#' new rows.
#'
#' @section Notation, model and estimator:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} have predictors \eqn{x_i \in
#' R^p}{x_i in R^p} and a class
#' coded \eqn{y_i = +1} (the second class of `y`) or \eqn{-1} (the first).
#' With the kernel \eqn{K(u, v) = \exp(-\gamma \lVert u - v \rVert^2)}{K(u,
#' v) = exp(-gamma |u - v|^2)} and the bounds \eqn{C_i = cost \cdot
#' cw_{c(i)} \cdot w_i}{C_i = cost cw_c(i) w_i}, the coefficients solve the
#' dual problem
#' \deqn{\min_\alpha \frac12 \sum_{i,j} \alpha_i \alpha_j y_i y_j K(x_i,
#'   x_j) - \sum_i \alpha_i \quad \text{subject to} \quad 0 \le \alpha_i \le
#'   C_i, \quad \sum_i y_i \alpha_i = 0,}{min_a (1/2) sum_ij a_i a_j y_i y_j
#'   K(x_i, x_j) - sum_i a_i subject to 0 <= a_i <= C_i, sum_i y_i a_i =
#'   0,}
#' the dual of minimising \eqn{\frac12 \lVert f \rVert^2_K + \sum_i C_i
#' \max(0, 1 - y_i f(x_i))}{(1/2) |f|_K^2 + sum_i C_i max(0, 1 - y_i
#' f(x_i))} (the hinge loss). The decision value is
#' \deqn{f(x) = \sum_i y_i \alpha_i K(x_i, x) - \rho,}{f(x) = sum_i y_i a_i
#'   K(x_i, x) - rho,}
#' and the forecast is the second class when \eqn{f(x) > 0}. With
#' \eqn{G_i = y_i \sum_j y_j \alpha_j K(x_i, x_j) - 1}{G_i = y_i sum_j y_j
#' a_j K(x_i, x_j) - 1}, \eqn{\rho}{rho} is the mean of \eqn{y_i G_i} over
#' the rows with \eqn{0 < \alpha_i < C_i}{0 < a_i < C_i}, or, when there
#' is none, the middle of the interval the other rows allow. `obj` is the
#' dual objective at the solution.
#'
#' @section Algorithm:
#' Sequential minimal optimisation: from \eqn{\alpha = 0}{a = 0}, each
#' iteration picks \eqn{i}, the row of largest \eqn{-y_i G_i} among those
#' whose \eqn{\alpha_i}{a_i} may move up in \eqn{y_i \alpha_i}{y_i a_i},
#' and \eqn{j}, among those that may move down with \eqn{b_{ij} = -y_i G_i
#' + y_j G_j > 0}{b_ij = -y_i G_i + y_j G_j > 0}, the row minimising
#' \eqn{-b_{ij}^2 / (2 - 2K(x_i, x_j))}{-b_ij^2 / (2 - 2 K(x_i, x_j))}
#' (the second-order choice of Fan, Chen and Lin 2005); the two
#' coefficients are moved to the optimum of the problem in them alone,
#' clipped to the box. It stops when \eqn{\max_{up} -y_i G_i + \max_{low}
#' y_j G_j < eps}{max_up (-y_i G_i) + max_low (y_j G_j) < eps}, the
#' criterion of LIBSVM, or after `maxit` iterations (with a warning).
#' Kernel values are recomputed when needed: each iteration costs
#' \eqn{O(n p)}. One thread; nothing random.
#'
#' @section Costs, assumptions and what is not done:
#' A larger bound for a class makes its errors dearer in the hinge loss:
#' `cw = c(none = 1, fail = 5)` is the usual way to make a missed failure
#' five times as costly. The decision value is not a probability (no
#' Platt scaling here) and its size is not a measure of risk. The
#' columns are not scaled: put them on comparable scales first when they
#' are not (the kernel uses squared distances). Two classes only;
#' numeric columns only; no regression or one-class machines, no other
#' kernels, no kernel cache (memory O(n p), time grows with
#' \eqn{n^2}{n^2} and more).
#'
#' @section Relation to e1071:
#' `e1071::svm(x, y, scale = FALSE, kernel = "radial", gamma =, cost =,
#' class.weights = cw, tolerance = eps)` solves the same problem (LIBSVM);
#' the decision values, `rho` and the support vectors agree to about the
#' tolerance (tested at `eps = 1e-8`: \eqn{10^{-6}}). 'e1071' scales the
#' columns by default; here they are used as given.
#'
#' @inheritParams mlpfit
#' @param x The predictors: a numeric matrix (or a data frame of numeric
#'   columns), at least two rows, no missing values. For `print()`, an
#'   `svmfit` object.
#' @param y The class of each row, two classes: a factor (its levels in
#'   order), or text, logical or numeric values (sorted).
#' @param cost The bound \eqn{C}: one positive number. Default `1`.
#' @param gamma The kernel's \eqn{\gamma}{gamma}: `NULL` for \eqn{1/p}, or
#'   one positive number.
#' @param cw `NULL` for 1, or one positive weight per class (named by the
#'   classes or in their order), multiplying the bound of its rows.
#' @param w `NULL`, or one weight per row, none negative, multiplying the
#'   bound of the row; rows of weight 0 are left out.
#' @param eps The stopping tolerance: one positive number. Default `0.001`.
#' @param maxit The most iterations: one whole number. Default `1e6`.
#' @param object An `svmfit` object.
#' @param type For `predict()`: `"class"` (a factor) or `"dec"`, the
#'   decision values.
#' @return An object of class `svmfit`, a list: `dec`, \eqn{f(x_i)};
#'   `class`, the forecasts at `x`; `conf`, their table against `y` (on
#'   the rows fitted: optimistic); `pred`, the forecasts at `newx`; `sv`,
#'   the rows of `x` that are support vectors; `coef`, \eqn{y_i
#'   \alpha_i}{y_i a_i} at them; `rho`; `obj`; `iter`; `conv`; `cost`,
#'   `gamma`, `cw`, `lev`; `xi` and `mdl`, what `predict()` reads: the
#'   support vectors in the portable form of [lrprd()] (which forecasts
#'   from it here and outside R).
#'   `predict()` returns the forecasts or decision values at `newx`;
#'   `print()` returns the object invisibly.
#' @references
#'   Cortes, C. and Vapnik, V. (1995). Support-vector networks. *Machine
#'   Learning*, 20(3), 273-297. \doi{10.1007/BF00994018}
#'
#'   Fan, R.-E., Chen, P.-H. and Lin, C.-J. (2005). Working set selection
#'   using second order information for training support vector machines.
#'   *Journal of Machine Learning Research*, 6, 1889-1918.
#'
#'   Chang, C.-C. and Lin, C.-J. (2011). LIBSVM: a library for support
#'   vector machines. *ACM Transactions on Intelligent Systems and
#'   Technology*, 2(3), 27. \doi{10.1145/1961189.1961199}
#'
#'   Zeng, J., Ustun, B. and Rudin, C. (2017). Interpretable classification
#'   models for recidivism prediction. *Journal of the Royal Statistical
#'   Society: Series A*, 180(3), 689-722. \doi{10.1111/rssa.12227}
#' @seealso [rfcls()], [sgbst()], [mlpfit()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(a = rnorm(200), b = rnorm(200))
#' y <- factor(ifelse(x[, 1]^2 + x[, 2]^2 > 1.4, "fail", "none"),
#'             levels = c("none", "fail"))
#' f <- svmfit(x, y, cost = 2, cw = c(none = 1, fail = 3))
#' f
#' predict(f, cbind(a = c(0, 2), b = c(0, 0)))
#' @export
svmfit <- function(x, y, cost = 1, gamma = NULL, cw = NULL, w = NULL,
                   eps = 0.001, maxit = 1e6, newx = NULL) {
  fn <- "svmfit"
  xi <- .lrnx(x, fn, cat = FALSE)
  x <- xi$x
  n <- nrow(x)
  cl <- .lrncls(y, n, fn)
  if (length(cl$lev) != 2L) .ckstop(fn, "`y` must have two classes")
  cost <- .cknum(cost, "cost", fn, positive = TRUE)
  gamma <- if (is.null(gamma)) {
    1 / ncol(x)
  } else {
    .cknum(gamma, "gamma", fn, positive = TRUE)
  }
  cw <- if (is.null(cw)) c(1, 1) else .lrnbylev(cw, cl$lev, "cw", fn)
  if (any(cw <= 0)) .ckstop(fn, "`cw` must be positive")
  w <- .lrnw(w, n, fn)
  eps <- .cknum(eps, "eps", fn, positive = TRUE)
  maxit <- .cknum(maxit, "maxit", fn, min = 1, max = .Machine$integer.max,
                  whole = TRUE)
  newx <- if (is.null(newx)) x else .lrnnew(newx, xi, fn)
  ok <- w > 0
  if (length(unique(cl$k[ok])) < 2L) {
    .ckstop(fn, "both classes of `y` need a row of positive weight")
  }
  yy <- 2L * cl$k - 1L
  xo <- x[ok, , drop = FALSE]
  r <- .Call(C_clab_r_svmfit, xo, yy[ok], cost * cw[cl$k + 1L][ok] * w[ok],
             gamma, eps, as.integer(maxit))
  if (!r$conv) {
    warning("svmfit: no convergence in ", as.integer(maxit),
            " iterations", call. = FALSE)
  }
  m <- c(.lrhead("svmfit", xi$nm),
         list(lev = cl$lev, gamma = gamma, rho = r$rho, coef = r$coef,
              x = xo[r$sv, , drop = FALSE]))
  o <- list(dec = NULL, class = NULL, pred = NULL, sv = which(ok)[r$sv],
            coef = r$coef, rho = r$rho, obj = r$obj, iter = r$iter,
            conv = r$conv, cost = cost, gamma = gamma,
            cw = stats::setNames(cw, cl$lev),
            lev = cl$lev, xi = xi[-1L], mdl = m)
  class(o) <- "svmfit"
  o$dec <- .svmdec(o, x)
  o$class <- factor(cl$lev[(o$dec > 0) + 1L], levels = cl$lev)
  o$conf <- table(actual = factor(cl$lev[cl$k + 1L], levels = cl$lev),
                  forecast = o$class)
  o$pred <- factor(cl$lev[(.svmdec(o, newx) > 0) + 1L], levels = cl$lev)
  o
}

#' @rdname svmfit
#' @export
predict.svmfit <- function(object, newx, type = c("class", "dec"), ...) {
  fn <- "predict.svmfit"
  type <- .ckmarg("type", fn)
  d <- .svmdec(object, .lrnnew(newx, object$xi, fn))
  if (type == "dec") {
    return(d)
  }
  factor(object$lev[(d > 0) + 1L], levels = object$lev)
}

#' @rdname svmfit
#' @export
print.svmfit <- function(x, digits = 4L, ...) {
  cat("Support vector machine, radial kernel: cost ", format(x$cost),
      ", gamma ", format(x$gamma, digits = digits), ", ", length(x$sv),
      " support vectors\n", sep = "")
  print(x$conf)
  invisible(x)
}

#' The decision values of an svmfit object at the coded rows `z`.
#' @noRd
.svmdec <- function(object, z) {
  m <- object$mdl
  .Call(C_clab_r_svmp, m$x, seq_len(nrow(m$x)), m$coef, m$rho, m$gamma, z)
}
