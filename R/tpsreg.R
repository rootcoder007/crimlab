# tpsreg(): the thin-plate smoothing spline of two predictors.

#' Thin-plate spline regression surface of two predictors
#'
#' Smooths a response over two predictors at once (Berk 2016, ch.
#' 2): a surface, not a sum of two curves, so the effect of one
#' predictor may change with the other (offending over age and prior
#' record; calls for service over the coordinates of a beat). The
#' thin-plate smoothing spline is the two-dimensional analogue of the
#' cubic smoothing spline of [splfit()] (`type = "ss"`).
#'
#' @section Model and estimator:
#' Points \eqn{t_i = (x_{i1}, x_{i2})}, \eqn{i = 1, \dots, n}{i = 1, ..., n},
#' response
#' \eqn{y_i}. The estimate minimises
#' \deqn{\sum_i (y_i - f(t_i))^2 + \lambda J(f), \quad J(f) = \iint
#'   f_{11}^2 + 2 f_{12}^2 + f_{22}^2 \, dt_1 \, dt_2,}{sum_i (y_i -
#'   f(t_i))^2 + lambda J(f), J(f) = int int (f_11^2 + 2 f_12^2 +
#'   f_22^2),}
#' and is (Wahba 1990, ch. 2; Green and Silverman 1994,
#' sec. 7.3)
#' \deqn{\hat f(t) = a_0 + a_1 t_1 + a_2 t_2 + \sum_i \delta_i \eta(\lVert t -
#'   t_i \rVert), \quad \eta(r) = \frac{r^2 \log r}{8 \pi},}{f(t) = a0 +
#'   a1 t1 + a2 t2 + sum_i delta_i eta(|t - t_i|), eta(r) = r^2 log(r) /
#'   (8 pi),}
#' with \eqn{(E + \lambda I)\delta + T a = y}{(E + lambda I) delta + T a
#' = y}, \eqn{T'\delta = 0}{T' delta = 0}, \eqn{E_{ij} = \eta(\lVert t_i
#' - t_j \rVert)}{E_ij = eta(|t_i - t_j|)}, \eqn{T = [1, t_1, t_2]}; then
#' \eqn{J(\hat f) = \delta' E \delta}{J(f) = delta' E delta}. A plane is
#' not penalised: as \eqn{\lambda \to \infty}{lambda -> Inf} the fit goes
#' to the least-squares plane, as \eqn{\lambda \to 0}{lambda -> 0} to the
#' interpolating spline.
#'
#' @section Degrees of freedom, GCV, algorithm:
#' With \eqn{T = Q[R; 0]} (Householder), \eqn{Q = [Q_1, Q_2]} and \eqn{B =
#' Q_2' E Q_2} (positive definite for distinct points not on a line),
#' \eqn{\delta = Q_2 (B + \lambda I)^{-1} Q_2' y}{delta = Q2 (B + lambda
#' I)^-1 Q2' y}, \eqn{\hat y = y - \lambda \delta}{yhat = y - lambda
#' delta}, \eqn{a = R^{-1} Q_1' (\hat y - E \delta)}{a = R^-1 Q1' (yhat -
#' E delta)} and
#' \deqn{df = tr H = n - \lambda \, tr (B + \lambda I)^{-1}.}{df = tr H =
#'   n - lambda tr (B + lambda I)^-1.}
#' \eqn{B} is reduced once to tridiagonal form by Householder reflections
#' (\eqn{O(n^3)}); each \eqn{\lambda}{lambda} then costs \eqn{O(n)}: an
#' \eqn{LDL'} solve and the diagonal of the inverse by the recursion of
#' Takahashi. `lambda` given: that value; `df` given: bisection on
#' \eqn{\log \lambda}{log lambda}; neither: GCV, \eqn{n\,RSS/(n -
#' df)^2}{n RSS / (n - df)^2} (Craven and Wahba 1978), on the grid
#' \eqn{\lambda = \bar b \, 10^t}{lambda = mean(diag B) 10^t}, \eqn{t =
#' -10, -9.75, \dots, 2}{t = -10, -9.75, ..., 2}, refined by golden section to
#' \eqn{10^{-6}} in
#' \eqn{t}. Memory \eqn{O(n^2)}: at most 3000 points.
#'
#' @section Assumptions and what is not done:
#' The two predictors enter on their own scales and the penalty is
#' rotation invariant: put them on comparable scales unless they are
#' coordinates. No standard errors (\eqn{\hat\sigma^2 = RSS/(n -
#' df)}{sigma_hat^2 = RSS/(n - df)} is
#' returned as `sigma`); no more than two predictors (see [gamfit()] for
#' additive smooths of many); duplicated points are allowed only with
#' \eqn{\lambda > 0}{lambda > 0}; no weights, no missing values.
#' `fields::Tps()` and `mgcv::gam(y ~ s(x1, x2, bs = "tp", k = n))` fit
#' the same family (their \eqn{\lambda}{lambda} scales differ).
#'
#' @param x The two predictors: a numeric matrix or data frame with two
#'   columns, no missing values. For `print()` and `plot()`, a `tpsreg`
#'   object.
#' @inheritParams adlas
#' @param lambda `NULL` (default; chosen by `df` or by GCV), or the
#'   smoothing parameter: one positive number.
#' @param df `NULL` (default), or the degrees of freedom to fit, above 3 and
#'   below \eqn{n} (instead of `lambda`).
#' @param newx `NULL` (default; `pred` is `NULL`), or points at which to
#'   evaluate the surface: a matrix with two columns.
#' @param ngrid For `plot()`: the grid points on each axis (default 40).
#' @param main,pal For `plot()`: title and palette; `NULL` (default) gives
#'   the title `"Thin-plate spline"` and the palette `"sequential"`.
#' @return An object of class `tpsreg`, a list: `fit`, \eqn{\hat
#'   f(t_i)}{f_hat(t_i)};
#'   `pred` (at `newx`, or `NULL`); `delta` and `a`; `lambda`; `df`;
#'   `rss`; `sigma`; `gcv`; `grid`, the GCV grid (a data frame, or `NULL`
#'   when `lambda` or `df` was given); `x`, `y`. `print()` and `plot()`
#'   (the surface on a grid, shaded with contours, and the points) return
#'   their argument invisibly.
#' @references
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
#'   \doi{10.1007/978-3-319-44048-4}
#'
#'   Wahba, G. (1990). *Spline Models for Observational Data*. SIAM,
#'   Philadelphia. \doi{10.1137/1.9781611970128}
#'
#'   Green, P. J. and Silverman, B. W. (1994). *Nonparametric Regression
#'   and Generalized Linear Models*. Chapman and Hall, London, ch. 7.
#'   \doi{10.1007/978-1-4899-4473-3}
#'
#'   Craven, P. and Wahba, G. (1978). Smoothing noisy data with spline
#'   functions. *Numerische Mathematik*, 31(4), 377-403.
#'   \doi{10.1007/BF01404567}
#' @seealso [splfit()], [gamfit()], [rspfit()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' x <- cbind(age = runif(150, 15, 60), prior = runif(150, 0, 10))
#' y <- exp(-(x[, 1] - 20)^2 / 200) * x[, 2] / 3 + rnorm(150, sd = 0.3)
#' s <- tpsreg(x, y)
#' s
#' plot(s)
#' @export
tpsreg <- function(x, y, lambda = NULL, df = NULL, newx = NULL) {
  fn <- "tpsreg"
  x <- if (is.data.frame(x)) as.matrix(x) else x
  if (!is.null(lambda) && !is.null(df)) {
    .ckstop(fn, "give `lambda` or `df`, not both")
  }
  if (!is.null(newx) && !is.matrix(newx)) newx <- matrix(newx, ncol = 2L)
  r <- .sv(fn, list(x = x, y = y, lambda = lambda, df = df, newx = newx))
  o <- list(fit = r$fit, pred = if (!is.null(newx)) r$pred,
            delta = r$delta, a = r$a, lambda = r$lambda, df = r$df,
            rss = r$rss, sigma = sqrt(r$rss / (length(y) - r$df)),
            gcv = r$gcv,
            grid = if (is.null(lambda) && is.null(df)) {
              data.frame(lambda = r$grid$lambda, df = r$grid$df,
                         gcv = r$grid$gcv)
            },
            x = x, y = y)
  class(o) <- fn
  o
}

#' @rdname tpsreg
#' @export
print.tpsreg <- function(x, ...) {
  cat("Thin-plate spline: ", length(x$y), " points, df ",
      format(x$df, digits = 4), ", lambda ", format(x$lambda, digits = 4),
      ", sigma ", format(x$sigma, digits = 4), "\n", sep = "")
  invisible(x)
}

#' @rdname tpsreg
#' @export
plot.tpsreg <- function(x, ngrid = 40, main = NULL, pal = NULL, ...) {
  .pck(x, "tpsreg", c("x", "y", "lambda"))
  g1 <- seq(min(x$x[, 1]), max(x$x[, 1]), length.out = ngrid)
  g2 <- seq(min(x$x[, 2]), max(x$x[, 2]), length.out = ngrid)
  p <- tpsreg(x$x, x$y, lambda = x$lambda, newx = as.matrix(expand.grid(g1,
                                                                       g2)))
  nm <- colnames(x$x)
  if (is.null(nm)) nm <- c("x1", "x2")
  .psurf(g1, g2, matrix(p$pred, ngrid), .pmain(main, "Thin-plate spline"),
         nm[1], nm[2], pal)
  graphics::points(x$x[, 1], x$x[, 2], pch = 20, cex = 0.5)
  invisible(x)
}
