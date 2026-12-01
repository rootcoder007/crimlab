# svrfit(): epsilon support vector regression.

#' Support vector regression
#'
#' Fits a numeric response by \eqn{\epsilon}{epsilon}-insensitive support
#' vector regression (Berk 2016, ch. 7): errors smaller than
#' \eqn{\epsilon}{epsilon} cost nothing, larger ones cost linearly, and
#' the fit is a kernel expansion over the rows whose residuals reach the
#' edge of the tube (the support vectors). A robust alternative to least
#' squares for counts of calls, days in custody, response times.
#'
#' @section Model and estimator:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n}, \eqn{x_i \in R^p}{x_i in R^p},
#' \eqn{y_i}; kernel
#' \eqn{K}: radial \eqn{\exp(-\gamma \lVert u - v \rVert^2)}{exp(-gamma |u
#' - v|^2)}, linear \eqn{u'v}, polynomial \eqn{(\gamma u'v + c_0)^d}{(gamma
#' u'v + c0)^d}. The primal problem (Vapnik 1995; Smola and Schoelkopf
#' 2004) is \eqn{\min \frac12 \lVert w \rVert^2 + C \sum_i |y_i -
#' f(x_i)|_\epsilon}{min
#' |w|^2 / 2 + C sum_i |y_i - f(x_i)|_eps} with \eqn{|r|_\epsilon =
#' \max(0, |r| - \epsilon)}{|r|_eps = max(0, |r| - eps)}; its dual is
#' \deqn{\min_{\alpha, \alpha^*} \frac12 (\alpha - \alpha^*)' K (\alpha -
#'   \alpha^*) + \epsilon \sum_i (\alpha_i + \alpha_i^*) - \sum_i y_i
#'   (\alpha_i - \alpha_i^*)}{min 1/2 (a - a*)' K (a - a*) + eps sum (a_i +
#'   a*_i) - sum y_i (a_i - a*_i)}
#' subject to \eqn{0 \le \alpha_i, \alpha_i^* \le C}{0 <= a_i, a*_i <= C},
#' \eqn{\sum_i (\alpha_i - \alpha_i^*) = 0}{sum (a_i - a*_i) = 0}, and
#' \eqn{\hat f(x) = \sum_i (\alpha_i - \alpha_i^*) K(x_i, x) + b}{f(x) =
#' sum_i (a_i - a*_i) K(x_i, x) + b}.
#'
#' @section Algorithm:
#' The dual in \eqn{2n} variables with labels \eqn{\pm 1}{+1, -1}, as
#' LIBSVM writes it (Chang and Lin 2011), solved by sequential minimal
#' optimisation: the pair of maximal violation with the second-order
#' choice of Fan, Chen and Lin (2005), moved to its optimum in the box;
#' stop when the violation \eqn{m(\alpha) - M(\alpha) <}{m(a) - M(a) <}
#' `eps` (LIBSVM's criterion) or after `maxit` iterations (`conv` is then
#' `FALSE`, with a warning). \eqn{b = -\rho}{b = -rho}, \eqn{\rho}{rho} the
#' mean of \eqn{y_t G_t} over free variables (LIBSVM's rule otherwise).
#' Kernel columns are recomputed: \eqn{O(n p)} per iteration, no cache.
#' Nothing random.
#'
#' @section Relation to e1071 and what is not done:
#' `e1071::svm(x, y, type = "eps-regression", scale = FALSE, kernel =,
#' gamma =, cost =, epsilon =, tolerance = eps)` solves the same problem;
#' fitted values, \eqn{b} and the support vectors agree to about `eps`
#' (tested at \eqn{10^{-8}}). Columns are not scaled here (e1071 scales by
#' default). No \eqn{\nu}{nu}-regression, no intervals, no tuning of
#' \eqn{C}, \eqn{\epsilon}{eps}, \eqn{\gamma}{gamma} (use [tvtspl()]
#' evaluation data).
#'
#' @param x The predictors: a numeric matrix or data frame, no missing
#'   values. For `print()`, an `svrfit` object.
#' @inheritParams adlas
#' @param kern `"radial"`, `"linear"` or `"polynomial"` (default `"radial"`).
#' @inheritParams svmfit
#' @param epsilon The half width of the insensitive tube: one number from
#'   0 (default 0.1).
#' @param gamma `NULL` (\eqn{1/p}) or one positive number.
#' @param coef0,degree \eqn{c_0} and \eqn{d} of the polynomial kernel
#'   (`degree` default 3).
#' @param maxit The most iterations, for `svrfit()` (default 1e6).
#' @param newx `NULL` (the default: `pred` is `NULL`), or rows at which to
#'   predict, for `svrfit()`.
#' @param object An `svrfit` object.
#' @return An object of class `svrfit`, a list: `fit`, `pred` (or
#'   `NULL`), `coef` (\eqn{\alpha_i - \alpha_i^*}{a_i - a*_i}, one per
#'   row), `sv` (the rows with a non-zero coefficient), `b`, `obj` (the
#'   dual objective), `iter`, `conv`, and the settings and data
#'   `predict()` reads. `predict()` returns \eqn{\hat f}{f} at `newx`.
#' @references
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 7, pp. 291-310.
#'   \doi{10.1007/978-3-319-44048-4}
#'
#'   Smola, A. J. and Schoelkopf, B. (2004). A tutorial on support vector
#'   regression. *Statistics and Computing*, 14(3), 199-222.
#'   \doi{10.1023/B:STCO.0000035301.49549.88}
#'
#'   Fan, R.-E., Chen, P.-H. and Lin, C.-J. (2005). Working set selection
#'   using second order information for training support vector machines.
#'   *Journal of Machine Learning Research*, 6, 1889-1918.
#'
#'   Chang, C.-C. and Lin, C.-J. (2011). LIBSVM: a library for support
#'   vector machines. *ACM Transactions on Intelligent Systems and
#'   Technology*, 2(3), 27. \doi{10.1145/1961189.1961199}
#' @seealso [svmfit()], [svmkr()], [krrfit()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(a = runif(80), b = runif(80))
#' y <- sin(4 * x[, 1]) + x[, 2] + rnorm(80, sd = 0.1)
#' f <- svrfit(x, y, cost = 2, gamma = 0.5)
#' f
#' predict(f, rbind(c(0.2, 0.5), c(0.8, 0.5)))
#' @export
svrfit <- function(x, y, kern = c("radial", "linear", "polynomial"),
                   cost = 1, epsilon = 0.1, gamma = NULL, coef0 = 0,
                   degree = 3, eps = 0.001, maxit = 1e6, newx = NULL) {
  fn <- "svrfit"
  x <- as.matrix(if (is.data.frame(x)) as.matrix(x) else x)
  if (!is.numeric(x)) .ckstop(fn, "`x` must be numeric")
  kern <- .ckmarg("kern", fn)
  if (is.null(gamma)) gamma <- 1 / ncol(x)
  if (!is.null(newx)) {
    # note: the shape as given: the kernel refuses a wrong column count
    newx <- as.matrix(newx)
    newx <- matrix(as.numeric(newx), nrow(newx))
  }
  r <- .sv(fn, list(x = x, y = y, kern = kern, cost = cost,
                    epsilon = epsilon, gamma = gamma, coef0 = coef0,
                    degree = degree, eps = eps, maxit = maxit, newx = newx))
  if (!r$conv) {
    warning("svrfit: no convergence in ", maxit, " iterations", call. = FALSE)
  }
  r$pred <- if (!is.null(newx)) r$pred
  r <- c(r, list(kern = kern, cost = cost, epsilon = epsilon, gamma = gamma,
                 coef0 = coef0, degree = degree, x = x))
  class(r) <- fn
  r
}

#' @rdname svrfit
#' @export
predict.svrfit <- function(object, newx, ...) {
  z <- matrix(as.numeric(as.matrix(newx)), ncol = ncol(object$x))
  s <- object$sv
  xs <- object$x[s, , drop = FALSE]
  K <- switch(object$kern,
    radial = vapply(seq_len(nrow(xs)), function(q) {
      exp(-object$gamma * colSums((t(z) - xs[q, ])^2))
    }, numeric(nrow(z))),
    linear = z %*% t(xs),
    polynomial = (object$gamma * z %*% t(xs) + object$coef0)^object$degree)
  drop(K %*% object$coef[s]) + object$b
}

#' @rdname svrfit
#' @export
print.svrfit <- function(x, ...) {
  cat("Support vector regression, ", x$kern, " kernel: cost ",
      format(x$cost), ", epsilon ", format(x$epsilon), ", ",
      length(x$sv), " support vectors\n", sep = "")
  invisible(x)
}
