# krrfit(): kernelised regression (kernel ridge regression).

#' Kernelised regression with radial and ANOVA kernels
#'
#' Fits \eqn{y} as a smooth function of several predictors by kernel
#' ridge regression (Berk 2016, ch. 2): the predictors are mapped by a
#' kernel into a space of many (for the radial kernel, infinitely many)
#' functions, and a ridge penalty keeps the fit from interpolating. The
#' ANOVA kernel favours sums of low-order interactions, the radial kernel
#' allows any smooth surface; the linear kernel gives ridge regression.
#'
#' @section Model and estimator:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n}, predictors \eqn{x_i \in R^p}{x_i
#' in R^p}, response
#' \eqn{y_i}; kernel \eqn{k}: radial \eqn{k(u, v) = \exp(-\sigma \lVert u
#' - v \rVert^2)}{k(u, v) = exp(-sigma |u - v|^2)}; ANOVA \eqn{k(u, v) =
#' (\sum_{j=1}^p \exp(-\sigma (u_j - v_j)^2))^D}{k(u, v) = (sum_j
#' exp(-sigma (u_j - v_j)^2))^D} (\eqn{D} = `degree`, as
#' `kernlab::anovadot`); linear \eqn{k(u, v) = u'v}. With \eqn{K_{ij} =
#' k(x_i, x_j)}{K_ij = k(x_i, x_j)}, the estimate is
#' \eqn{\hat f(x) = b + \sum_i \alpha_i k(x, x_i)}{f(x) = b + sum_i
#' alpha_i k(x, x_i)}, the minimiser of
#' \deqn{\lVert y - K\alpha - b 1 \rVert^2 + \lambda \alpha' K \alpha,}{|y -
#'   K alpha - b 1|^2 + lambda alpha' K alpha,}
#' the penalty being the squared norm of the kernel part in the
#' reproducing-kernel Hilbert space of \eqn{k} (Wahba 1990, ch. 1;
#' Hastie, Tibshirani and Friedman 2009, ch. 5); the intercept is not
#' penalised. It solves \eqn{(K + \lambda I)\alpha + b 1 = y}{(K + lambda
#' I) alpha + b 1 = y}, \eqn{1'\alpha = 0}{1' alpha = 0}. The fitted
#' values are \eqn{\hat y = H y}{yhat = H y} with \eqn{df = tr H = n -
#' \lambda \, tr (Q_2' K Q_2 + \lambda I)^{-1}}{df = tr H = n - lambda tr
#' (Q2' K Q2 + lambda I)^-1}, \eqn{Q_2}{Q2} an orthonormal basis of the
#' vectors orthogonal to \eqn{1}.
#'
#' @section Algorithm:
#' As [tpsreg()] (with \eqn{T = 1}): Householder reduction of \eqn{T},
#' one tridiagonal reduction of \eqn{Q_2' K Q_2}{Q2' K Q2}
#' (\eqn{O(n^3)}), then \eqn{O(n)} per \eqn{\lambda}{lambda}. `lambda`
#' given: that value; `df` given: bisection on \eqn{\log\lambda}{log
#' lambda}; neither: GCV \eqn{n\,RSS/(n - df)^2}{n RSS / (n - df)^2} on a
#' grid refined by golden section. At most 3000 rows.
#'
#' @section Assumptions and what is not done:
#' \eqn{\sigma}{sigma} is not tuned (default \eqn{1/p}); columns enter
#' on their scales (standardise them first unless comparable). The fit
#' is a description of \eqn{E[Y \mid X]}{E[Y | X]}; Berk stresses that
#' with \eqn{\lambda}{lambda} chosen on the same data the fit is
#' optimistic and should be judged on test data ([tvtspl()]). No
#' standard errors; no classification (see [svmkr()]); no missing values.
#' With the linear kernel the fit equals ridge regression of \eqn{y} on
#' the centred columns with penalty \eqn{\lambda}{lambda} (tested).
#'
#' @param x The predictors: a numeric matrix or data frame, no missing
#'   values. For `print()` and `predict()`, a `krrfit` object.
#' @inheritParams adlas
#' @param kern The kernel: `"radial"`, `"anova"` or `"linear"`.
#'   Default `"radial"`.
#' @param sigma `NULL` (the default, \eqn{1/p}), or the kernel's
#'   \eqn{\sigma}{sigma}: one positive number.
#' @param degree The ANOVA kernel's \eqn{D}: one whole number from 1.
#'   Default `1`.
#' @param lambda `NULL` (the default), or the penalty: one positive
#'   number. With `lambda` and `df` both `NULL`, \eqn{\lambda}{lambda} is
#'   chosen by GCV.
#' @param df `NULL` (the default), or the degrees of freedom to fit,
#'   above 1 and below \eqn{n} (instead of `lambda`).
#' @param newx `NULL` (the default) for no predictions, or rows at which
#'   to predict, with the columns of
#'   `x`.
#' @param object A `krrfit` object.
#' @return An object of class `krrfit`, a list: `fit`, `pred` (at
#'   `newx`, or `NULL`), `alpha`, `b`, `lambda`, `df`, `rss`, `sigma`
#'   (\eqn{\sqrt{RSS/(n - df)}}{sqrt(RSS/(n - df))}), `gcv`, `grid` (the GCV
#'   grid, or `NULL`),
#'   `kern`, `ksig` (the kernel's \eqn{\sigma}{sigma}), `degree`, `x`, `y`.
#'   `predict()` returns \eqn{\hat f}{f} at `newx`; `print()` its
#'   argument invisibly.
#' @references
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
#'   \doi{10.1007/978-3-319-44048-4}
#'
#'   Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of
#'   Statistical Learning*, 2nd ed. Springer, New York, ch. 5.
#'   \doi{10.1007/978-0-387-84858-7}
#'
#'   Wahba, G. (1990). *Spline Models for Observational Data*. SIAM,
#'   Philadelphia. \doi{10.1137/1.9781611970128}
#'
#'   Karatzoglou, A., Smola, A., Hornik, K. and Zeileis, A. (2004).
#'   kernlab: an S4 package for kernel methods in R. *Journal of
#'   Statistical Software*, 11(9), 1-20. \doi{10.18637/jss.v011.i09}
#' @seealso [tpsreg()], [svmkr()], [enpath()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(3)
#' x <- cbind(age = runif(120, 15, 60), prior = rpois(120, 3))
#' y <- sin(x[, 1] / 8) + 0.3 * x[, 2] + rnorm(120, sd = 0.3)
#' z <- scale(x)
#' f <- krrfit(z, y, "anova", degree = 2)
#' f
#' predict(f, z[1:3, ])
#' @export
krrfit <- function(x, y, kern = c("radial", "anova", "linear"),
                   sigma = NULL, degree = 1, lambda = NULL, df = NULL,
                   newx = NULL) {
  fn <- "krrfit"
  x <- if (is.data.frame(x)) as.matrix(x) else x
  if (!is.numeric(x)) .ckstop(fn, "`x` must be numeric")
  x <- as.matrix(x)
  kern <- .ckmarg("kern", fn)
  if (is.null(sigma)) sigma <- 1 / ncol(x)
  if (!is.null(lambda) && !is.null(df)) {
    .ckstop(fn, "give `lambda` or `df`, not both")
  }
  if (!is.null(newx)) {
    # note: the shape as given: the kernel refuses a wrong column count
    newx <- as.matrix(newx)
    newx <- matrix(as.numeric(newx), nrow(newx))
  }
  r <- .sv(fn, list(x = x, y = y, kern = kern, sigma = sigma,
                    degree = degree, lambda = lambda, df = df, newx = newx))
  o <- list(fit = r$fit, pred = if (!is.null(newx)) r$pred,
            alpha = r$alpha, b = r$b, lambda = r$lambda, df = r$df,
            rss = r$rss, sigma = sqrt(r$rss / (length(y) - r$df)),
            gcv = r$gcv,
            grid = if (is.null(lambda) && is.null(df)) {
              data.frame(lambda = r$grid$lambda, df = r$grid$df,
                         gcv = r$grid$gcv)
            },
            kern = kern, ksig = sigma, degree = degree, x = x, y = y)
  class(o) <- fn
  o
}

#' @rdname krrfit
#' @export
predict.krrfit <- function(object, newx, ...) {
  krrfit(object$x, object$y, object$kern, object$ksig, object$degree,
         lambda = object$lambda, newx = newx)$pred
}

#' @rdname krrfit
#' @export
print.krrfit <- function(x, ...) {
  cat("Kernel ridge regression, ", x$kern, " kernel: df ",
      format(x$df, digits = 4), ", lambda ", format(x$lambda, digits = 4),
      ", sigma ", format(x$sigma, digits = 4), "\n", sep = "")
  invisible(x)
}
