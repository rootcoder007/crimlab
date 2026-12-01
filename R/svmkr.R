#' Support vector machines with a choice of kernel and several classes
#'
#' C-classification (Cortes and Vapnik 1995) with the linear,
#' polynomial, radial or sigmoid kernel, for two or more classes (one
#' machine per pair of classes and a vote, as LIBSVM does). It extends
#' [svmfit()], which is compiled but has the radial kernel and two
#' classes only (James et al. 2021, ch. 9; Hastie et al. 2009, ch. 12).
#'
#' @param x The predictors: a numeric matrix (or data frame of numeric
#'   columns), no missing values.
#' @param y The classes: a factor, text, logical or numeric values.
#' @param kernel `"radial"`, `"linear"`, `"polynomial"` or `"sigmoid"`
#'   (default `"radial"`).
#' @inheritParams svmfit
#' @param gamma,coef0,degree The kernel's parameters: `gamma` `NULL` for
#'   \eqn{1/p}, `coef0` a number, `degree` a whole number from 1 (default
#'   3).
#' @param eps The tolerance of the optimality conditions (default 0.001).
#' @param maxit The most iterations of each machine (default 1e5).
#' @param newx `NULL` (the default: no `pred`), or rows to forecast.
#' @param object A `svmkr` object (for `predict()`; `x` of `print()` and
#'   `plot()` is one too).
#' @param type For `predict()`: `"class"` or `"dec"` (the decision values,
#'   one column per pair). Default `"class"`.
#' @param ... Ignored.
#' @section Kernels and estimator:
#' \eqn{K(u, v)} is \eqn{u^\top v}{u'v} (linear), \eqn{(\gamma u^\top v +
#' c_0)^d}{(gamma u'v + coef0)^degree} (polynomial), \eqn{\exp(-\gamma
#' \lVert u - v \rVert^2)}{exp(-gamma ||u - v||^2)} (radial) or
#' \eqn{\tanh(\gamma u^\top v + c_0)}{tanh(gamma u'v + coef0)} (sigmoid,
#' not positive semi-definite for every parameter). For a pair of
#' classes, coded \eqn{y_i = +1} (the later class) and \eqn{-1}, the
#' coefficients solve
#' \deqn{\min_\alpha \tfrac12 \sum_{i,j} \alpha_i \alpha_j y_i y_j
#' K(x_i, x_j) - \sum_i \alpha_i, \quad 0 \le \alpha_i \le C, \ \sum_i
#' y_i \alpha_i = 0}{min (1/2) sum_ij a_i a_j y_i y_j K(x_i, x_j) - sum_i
#' a_i, 0 <= a_i <= C, sum_i y_i a_i = 0}
#' and the decision value is \eqn{f(x) = \sum_i \alpha_i y_i K(x_i, x) -
#' \rho}{f(x) = sum_i a_i y_i K(x_i, x) - rho}: positive for the later
#' class. Each row's class is that of most pairwise wins, the first in
#' level order among ties (LIBSVM's rule).
#' @section Algorithm, assumptions and what is not done:
#' Sequential minimal optimisation with the second-order working-set
#' selection of Fan, Chen and Lin (2005): the pair \eqn{(i, j)} of
#' largest violation and largest second-order decrease is updated in
#' closed form, a non-positive curvature replaced by \eqn{10^{-12}}{1e-12},
#' until the maximal violation is below `eps`; \eqn{\rho}{rho} is the mean
#' of \eqn{y_i \nabla_i}{y_i grad_i} over the free coefficients (the
#' midpoint of the bounds when none is free). The machines are fitted in
#' the compiled core (the solver of [svmfit()], kernel columns computed when
#' needed: \eqn{O(np)}{O(n p)} work per iteration, no kernel matrix held),
#' so R, the command line and Python give the same machines. No
#' probabilities (Platt scaling: use [rcalib()] on
#' the decision values), no class weights, no regression (SVR), no
#' scaling of `x`: standardise it first. With `kernel = "radial"` and two
#' classes it solves the problem [svmfit()] solves.
#' @return An object of class `svmkr`, a list: `class` (forecasts at the
#'   rows of `x`), `conf`, `pairs` (a data frame of the pairs of classes
#'   and, for each, `nsv`, `rho`, `iter` and `conv`), `mdl` (per pair the
#'   support vectors and their \eqn{\alpha_i y_i}{a_i y_i}), `kernel`,
#'   `cost`, `gamma`, `coef0`, `degree`, `lev`, `nsv`, `svrow`, `ay`,
#'   `rho`, `iter`, `conv` (per pair the support vectors' count and rows,
#'   their \eqn{\alpha_i y_i}{a_i y_i}, as the command line gives them),
#'   `port` (the kept model,
#'   "crimlab model" kind `"svmkr"`, for [lrmdl()] and [lrprd()]); with
#'   `newx`, `pred`.
#'   `predict()` returns the classes or decision values at `newx`;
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
#'   James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An
#'   Introduction to Statistical Learning with Applications in R*, 2nd ed.
#'   Springer, New York, ch. 9. \doi{10.1007/978-1-0716-1418-1}
#' @seealso [svmfit()], [rcalib()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(a = rnorm(120), b = rnorm(120))
#' y <- ifelse(x[, 1] > 0, "east", "west")
#' y[x[, 1]^2 + x[, 2]^2 > 1.5] <- "far"
#' y <- factor(y)
#' f <- svmkr(x, y, "polynomial", degree = 2, cost = 5)
#' f$conf
#' @export
svmkr <- function(x, y, kernel = c("radial", "linear", "polynomial",
                                   "sigmoid"),
                  cost = 1, gamma = NULL, coef0 = 0, degree = 3,
                  eps = 0.001, maxit = 1e5, newx = NULL) {
  fn <- "svmkr"
  kernel <- .ckmarg("kernel", fn)
  xi <- .lrnx(x, fn, cat = FALSE)
  X <- xi$x
  cl <- .lrncls(y, nrow(X), fn)
  kp <- list(kernel = kernel,
             gamma = if (is.null(gamma)) 1 / ncol(X) else
               .cknum(gamma, "gamma", fn, positive = TRUE),
             coef0 = .cknum(coef0, "coef0", fn),
             degree = .cknum(degree, "degree", fn, min = 1, whole = TRUE))
  cost <- .cknum(cost, "cost", fn, positive = TRUE)
  eps <- .cknum(eps, "eps", fn, positive = TRUE)
  maxit <- .cknum(maxit, "maxit", fn, min = 1, whole = TRUE)
  nx <- if (!is.null(newx)) .lrnnew(newx, xi, fn)
  r <- .Call(C_clab_r_svk, fn, c(list(x = X, y = cl$lev[cl$k + 1L]), kp,
                                 list(cost = cost, eps = eps, maxit = maxit,
                                      lev = cl$lev, nm = xi$nm, newx = nx)))
  K <- length(cl$lev)
  pr <- utils::combn(K, 2L)
  at <- c(0L, cumsum(r$nsv))
  mdl <- lapply(seq_len(ncol(pr)), function(q) {
    s <- at[q] + seq_len(r$nsv[q])
    list(sv = X[r$svrow[s], , drop = FALSE], ay = r$ay[s], rho = r$rho[q],
         iter = r$iter[q], conv = r$conv[q])
  })
  if (!all(r$conv)) {
    warning("svmkr: a machine did not converge in ", maxit, " iterations",
            call. = FALSE)
  }
  # the kernel's parts as the command line gives them, then R's own
  o <- c(kp, list(cost = cost, lev = cl$lev), r[c("nsv", "svrow", "ay", "rho",
                                                  "iter", "conv")],
         list(pr = pr, mdl = mdl, xi = xi, port = r$port))
  o$pairs <- data.frame(first = cl$lev[pr[1L, ]], second = cl$lev[pr[2L, ]],
                        nsv = as.numeric(r$nsv), rho = r$rho,
                        iter = as.numeric(r$iter), conv = r$conv)
  class(o) <- "svmkr"
  o$class <- factor(r$class, cl$lev)
  o$conf <- table(actual = factor(cl$lev[cl$k + 1L], cl$lev),
                  forecast = o$class)
  if (!is.null(nx)) o$pred <- factor(r$pred, cl$lev)
  o
}

#' @rdname svmkr
#' @export
predict.svmkr <- function(object, newx, type = c("class", "dec"), ...) {
  fn <- "predict.svmkr"
  type <- .ckmarg("type", fn)
  D <- .lr2p(object$port, .lrnnew(newx, object$xi, fn), type)
  if (type == "dec") {
    D <- matrix(D, ncol = ncol(object$pr))
    colnames(D) <- paste(object$lev[object$pr[2L, ]],
                         object$lev[object$pr[1L, ]], sep = ":")
  }
  D
}

#' @rdname svmkr
#' @export
print.svmkr <- function(x, ...) {
  cat("Support vector machines, ", x$kernel, " kernel, cost ", format(x$cost),
      ": ", nrow(x$pairs), " pair(s) of classes\n", sep = "")
  print(x$pairs, row.names = FALSE)
  invisible(x)
}
