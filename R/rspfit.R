# rspfit(): regression splines of several predictors.

#' Regression splines of several predictors
#'
#' Fits \eqn{y} by least squares on an additive regression spline of one
#' or more predictors: piecewise linear (`deg = 1`) or cubic (`deg = 3`)
#' in each column, with knots at given values or at quantiles (Berk 2016,
#' ch. 2). The curve of each predictor bends only at its
#' knots; the fitted values come with their classical standard errors and
#' intervals.
#'
#' @section Model and estimator:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n}, predictors \eqn{x_{ij}}, \eqn{j =
#' 1, \dots,
#' p}{j = 1, ..., p}, with minimum \eqn{a_j} and range \eqn{s_j}; scaled values
#' \eqn{z_{ij} = (x_{ij} - a_j)/s_j}{z_ij = (x_ij - a_j)/s_j} and knots
#' \eqn{\kappa_{j1} < \dots < \kappa_{jK_j}}{kappa_j1 < ... < kappa_jK_j}
#' strictly inside the range (default: the quantiles \eqn{q/(k+1)},
#' \eqn{q = 1, \dots, k}{q = 1, ..., k}, type 7). The model is
#' \deqn{E[y_i] = \beta_0 + \sum_{j=1}^p \Big( \sum_{d=1}^{D} \beta_{jd}
#'   z_{ij}^d + \sum_{l=1}^{K_j} \theta_{jl} \big( (x_{ij} -
#'   \kappa_{jl})/s_j \big)_+^D \Big),}{E[y_i] = b0 + sum_j ( sum_{d=1..D}
#'   b_jd z_ij^d + sum_l theta_jl ((x_ij - kappa_jl)/s_j)_+^D ),}
#' with \eqn{D} = `deg` and \eqn{(u)_+ = \max(u, 0)}{(u)_+ = max(u, 0)}:
#' the truncated-power basis, continuous with \eqn{D - 1} continuous
#' derivatives at each knot. The coefficients are those of this scaled
#' basis (`coef`, in the order intercept, then for each column its powers
#' and its knots); the fitted values do not depend on the scaling. With
#' the basis matrix \eqn{X} (\eqn{q} columns),
#' \eqn{\hat\beta = (X'X)^{-1}X'y}{beta = (X'X)^-1 X'y} by Householder
#' QR, \eqn{\hat\sigma^2 = RSS/(n - q)}{sigma^2 = RSS/(n - q)},
#' \eqn{\widehat{Var}(\hat\beta) = \hat\sigma^2 (X'X)^{-1}}{Var(beta) =
#' sigma^2 (X'X)^-1}, and at a point with basis row \eqn{b} the fit
#' \eqn{b'\hat\beta}{b' beta} has standard error \eqn{\hat\sigma
#' \sqrt{b'(X'X)^{-1}b}}{sigma sqrt(b' (X'X)^-1 b)} and the interval
#' \eqn{b'\hat\beta \pm t_{n-q, (1+level)/2} \cdot se}{b' beta +/-
#' t_{n-q,(1+level)/2} se}.
#'
#' @section Assumptions and what is not done:
#' The intervals assume the additive spline is the true mean function
#' with independent errors of constant variance: Berk (2016, ch. 2)
#' stresses that with knots chosen by looking at the data they are too
#' narrow and that the fit is then a description, not a model (see
#' [ssinf()] for inference after selection by sample splitting). No
#' interactions between predictors (see [tpsreg()] for a surface in two
#' predictors); outside the range of a column the polynomial pieces are
#' extrapolated, unlike the natural spline of [splfit()]. No missing
#' values, no weights; knot choice is not automatic beyond quantiles.
#'
#' @param x The predictors: a numeric vector or matrix (or data frame of
#'   numeric columns), no missing values, no constant column. For
#'   `print()` and `plot()`, an `rspfit` object.
#' @inheritParams adlas
#' @param deg The degree: 1 (piecewise linear) or 3 (cubic). Default 1.
#' @param k The number of knots of each column at its quantiles, from 0
#'   (a global polynomial), when `knots` is `NULL` (default 3).
#' @param knots `NULL` (the default) for `k` knots at the quantiles of
#'   each column, or a list of one vector of knots per column (a vector
#'   for one predictor).
#' @param newx `NULL` (the default; `pred` is then `NULL`), or points at
#'   which to predict, with the columns of `x`.
#' @param level The level of the intervals, between 0 and 1 (default 0.95).
#' @param main,col,pal For `plot()`: title, colour of the fit, palette.
#' @return An object of class `rspfit`, a list: `coef` and `se`;
#'   `fit`, a data frame (`fit`, `se`, `lo`, `hi`) for the rows; `pred`,
#'   the same at `newx` (or `NULL`); `sigma`; `df`, \eqn{n - q}; `rss`;
#'   `knots`, a list per column; `shift` and `scale`, \eqn{a_j} and
#'   \eqn{s_j}; `deg`, `level`, `x`, `y`. `print()` and `plot()` (the
#'   data and the fit, one predictor) return their argument invisibly.
#' @references
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
#'   \doi{10.1007/978-3-319-44048-4}
#'
#'   Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of
#'   Statistical Learning*, 2nd ed. Springer, New York, ch. 5.
#'   \doi{10.1007/978-0-387-84858-7}
#' @seealso [splfit()] (natural, P- and smoothing splines of one
#'   predictor), [gamfit()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' age <- runif(200, 15, 60)
#' prior <- rpois(200, 3)
#' y <- pmax(30 - age, 0) / 5 + 0.4 * prior + rnorm(200)
#' f <- rspfit(cbind(age, prior), y, deg = 1, knots = list(c(25, 35), 3))
#' f
#' g <- rspfit(age, y, deg = 3, k = 3)
#' plot(g)
#' @export
rspfit <- function(x, y, deg = 1, k = 3, knots = NULL, newx = NULL,
                   level = 0.95) {
  fn <- "rspfit"
  x <- if (is.data.frame(x)) as.matrix(x) else x
  if (!is.numeric(x)) .ckstop(fn, "`x` must be numeric")
  if (!is.null(newx) && !is.matrix(newx)) {
    newx <- matrix(newx, ncol = NCOL(x))
  }
  if (!is.null(knots) && !is.list(knots)) knots <- list(knots)
  r <- .sv(fn, list(x = x, y = y, deg = deg, k = k, knots = knots,
                    newx = newx, level = level))
  tq <- stats::qt((1 + level) / 2, r$df)
  ci <- function(f, s) {
    data.frame(fit = f, se = s, lo = f - tq * s, hi = f + tq * s)
  }
  o <- list(coef = r$coef, se = r$se, fit = ci(r$fit, r$sefit),
            pred = if (!is.null(newx)) ci(r$pred, r$sepred),
            sigma = r$sigma, df = r$df, rss = r$rss, knots = r$knots,
            shift = r$shift, scale = r$scale, deg = deg, level = level,
            x = x, y = y)
  class(o) <- fn
  o
}

#' @rdname rspfit
#' @export
print.rspfit <- function(x, ...) {
  cat("Regression spline, degree ", x$deg, ", knots per column: ",
      toString(lengths(x$knots)), "; sigma ",
      format(x$sigma, digits = 4), " on ", x$df, " df\n", sep = "")
  invisible(x)
}

#' @rdname rspfit
#' @export
plot.rspfit <- function(x, main = NULL, col = NULL, pal = NULL, ...) {
  .pck(x, "rspfit", c("fit", "x", "y"))
  if (NCOL(x$x) != 1L) .ckstop("plot", "one predictor only")
  cl <- .pcols(1L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  v <- as.vector(x$x)
  o <- order(v)
  f <- x$fit[o, ]
  .pfrm(range(v), .prange(x$y, f$lo, f$hi),
        .pmain(main, "Regression spline"), "x", "y")
  graphics::points(v, x$y, col = "grey50")
  graphics::lines(v[o], f$lo, lty = 2, col = cl)
  graphics::lines(v[o], f$hi, lty = 2, col = cl)
  graphics::lines(v[o], f$fit, lwd = 2, col = cl)
  graphics::abline(v = x$knots[[1L]], lty = 3)
  invisible(x)
}
