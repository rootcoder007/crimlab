# mlpfit(): the perceptron of one hidden layer.

#' Perceptron of one hidden layer
#'
#' Fits a feed-forward neural network with one hidden layer of logistic
#' units (Ripley 1996), for a numeric outcome (linear output, squared
#' error) or two classes (logistic output, entropy), with weight decay and
#' case weights, by the BFGS method of R's `optim()`. Berk (2019, sec.
#' 5.7) finds no advantage of such networks over forests for risk
#' forecasts; they are here for comparison. `predict()` forecasts new
#' rows.
#'
#' @section Notation and model:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} have predictors \eqn{x_i \in
#' R^p}{x_i in R^p}, an
#' outcome \eqn{y_i} (0/1 for two classes: 1 the second class) and a
#' weight \eqn{w_i \ge 0}{w_i >= 0}. With \eqn{h} hidden units
#' (`size`) and \eqn{\sigma(a) = 1 / (1 + e^{-a})}{s(a) = 1 / (1 +
#' exp(-a))},
#' \deqn{z_u(x) = \sigma\Big(b_u + \sum_{j=1}^p a_{uj} x_j\Big), \qquad
#'   \eta(x) = c_0 + \sum_{u=1}^h c_u z_u(x),}{z_u(x) = s(b_u + sum_j a_uj
#'   x_j), eta(x) = c_0 + sum_u c_u z_u(x),}
#' and the output is \eqn{\hat f(x) = \eta(x)}{f(x) = eta(x)}
#' (`"gaussian"`) or \eqn{\sigma(\eta(x))}{s(eta(x))} (`"binomial"`, an
#' estimate of \eqn{P(y = 1 \mid x)}{P(y = 1 | x)}). The weights
#' \eqn{\theta}{theta}, \eqn{h(p + 2) + 1} of them, are stored as 'nnet'
#' stores them: \eqn{b_1, a_{11}, \dots, a_{1p}, b_2, \dots, a_{hp}, c_0,
#' c_1, \dots, c_h}{b_1, a_11..a_1p, b_2, ..., a_hp, c_0, c_1..c_h}.
#'
#' @section Estimator and algorithm:
#' \eqn{\hat\theta}{theta^} is a local minimum, reached from the starting
#' weights, of
#' \deqn{E(\theta) = \sum_i w_i \{y_i - \hat f(x_i)\}^2 + \lambda \lVert
#'   \theta \rVert^2 \quad \text{or} \quad E(\theta) = -\sum_i w_i \{y_i
#'   \log \hat f(x_i) + (1 - y_i) \log(1 - \hat f(x_i))\} + \lambda \lVert
#'   \theta \rVert^2,}{E = sum_i w_i (y_i - f(x_i))^2 + lambda |theta|^2,
#'   or E = -sum_i w_i (y_i log f(x_i) + (1 - y_i) log(1 - f(x_i))) +
#'   lambda |theta|^2,}
#' \eqn{\lambda}{lambda} the `decay` (every weight, biases included). The
#' gradient is computed exactly by back-propagation and \eqn{E} minimised
#' by the variable-metric method of `optim(method = "BFGS")` (Nash 1990,
#' the `vmmin` routine, ported line by line): line searches by step
#' halving to a fifth with acceptance at \eqn{10^{-4}} of the predicted
#' decrease, the inverse Hessian reset to the identity when an update
#' fails. It stops when \eqn{E \le}{E <=} `abstol`, when the change of
#' \eqn{E} is at most `reltol` \eqn{(|E| + }`reltol`\eqn{)}{(|E| +
#' reltol)}, or after `maxit` iterations (`conv = FALSE`, with a
#' warning). The starting weights are `wts`, or uniform on
#' \eqn{[-rang, rang]} from the package's generator seeded by `seed`.
#'
#' @section Assumptions and what is not done:
#' \eqn{E} has many local minima: different starts give different
#' networks, and the result is the minimum reached, not the global one;
#' try several seeds and compare `value`. The columns are not scaled: put
#' them on comparable scales first. No standard errors (the weights are
#' not identified: hidden units can be permuted), no softmax for more
#' than two classes, no skip-layer connections, no multiple layers.
#'
#' @section Relation to nnet:
#' `nnet::nnet(x, y, size, Wts = wts, decay, linout = TRUE)` (or `entropy
#' = TRUE` for 0/1 `y`), `weights = w`, `maxit`, `abstol`, `reltol`
#' gives the same weights and objective to about \eqn{10^{-11}} (tested):
#' the same objective, gradient and minimiser. The default starts differ
#' ('nnet' draws them with R's generator and `rang = 0.7`).
#'
#' @param x The predictors: a numeric matrix (or a data frame of numeric
#'   columns), no missing values.
#' @param y The outcome: numbers for `"gaussian"`; two classes for
#'   `"binomial"` (a factor, its second level the class 1; or values,
#'   sorted).
#' @param size The hidden units \eqn{h}: one whole number from 1 to 1000.
#'   Default `2`.
#' @param fam `"gaussian"` or `"binomial"`. Default `"gaussian"`.
#' @param decay The decay \eqn{\lambda \ge 0}{lambda >= 0}. Default `0`.
#' @param w `NULL` for 1, or one weight per row, none negative.
#' @param wts `NULL` (the default) for uniform starting weights drawn with
#'   `rang` and `seed`, or the \eqn{h(p + 2) + 1} starting weights.
#' @param rang The half-width of the uniform starting weights. Default `0.7`.
#' @param maxit The most iterations of BFGS: one whole number (0: none).
#'   Default `100`.
#' @param abstol,reltol The stopping tolerances, as in `optim()`.
#'   Defaults `abstol = 1e-04`, `reltol = 1e-08`.
#' @param newx The rows to forecast in `pred`: `NULL` for the rows of `x`,
#'   or a matrix with the columns of `x`.
#' @param seed The seed of the starting weights: one whole number from 0
#'   to 4294967295. Default `1`.
#' @param object An `mlpfit` object.
#' @param type For `predict()`: `"response"` (\eqn{\hat f}{f}) or
#'   `"class"` (two classes: the second when \eqn{\hat f > 1/2}{f > 1/2}).
#' @param digits The significant digits printed. Default `4`.
#' @inheritParams ctrhon
#' @return An object of class `mlpfit`, a list: `fit`, \eqn{\hat
#'   f(x_i)}{f(x_i)}; `pred`, \eqn{\hat f}{f} at `newx`; `wts`, the
#'   weights; `value`, \eqn{E(\hat\theta)}{E(theta^)}; `iter`; `conv`;
#'   `size`, `fam`, `decay`, `lev` (the two classes or `NULL`), `xi` and
#'   `mdl`, the network in the portable form of [lrprd()] (which
#'   forecasts from it here and outside R).
#'   `predict()` returns the forecasts at `newx`; `print()` returns the
#'   object invisibly.
#' @references
#'   Ripley, B. D. (1996). *Pattern Recognition and Neural Networks*.
#'   Cambridge University Press, Cambridge. \doi{10.1017/cbo9780511812651}
#'
#'   Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics
#'   with S*, 4th ed. Springer, New York. \doi{10.1007/978-0-387-21706-2}
#'
#'   Nash, J. C. (1990). *Compact Numerical Methods for Computers*, 2nd
#'   ed. Adam Hilger, Bristol.
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal
#'   Justice Settings*. Springer, Cham. \doi{10.1007/978-3-030-02272-3}
#' @seealso [sgbst()], [rfcls()], [svmfit()].
#' @examples
#' set.seed(1)
#' x <- cbind(a = rnorm(200), b = rnorm(200))
#' y <- rbinom(200, 1, plogis(x[, 1] - x[, 2]^2))
#' f <- mlpfit(x, y, size = 3, fam = "binomial", decay = 0.01)
#' f
#' predict(f, cbind(a = c(-1, 1), b = c(0, 0)))
#' @export
mlpfit <- function(x, y, size = 2, fam = c("gaussian", "binomial"),
                   decay = 0, w = NULL, wts = NULL, rang = 0.7, maxit = 100,
                   abstol = 1e-4, reltol = 1e-8, newx = NULL, seed = 1) {
  fn <- "mlpfit"
  fam <- .ckmarg("fam", fn)
  xi <- .lrnx(x, fn, min = 1L, cat = FALSE)
  x <- xi$x
  n <- nrow(x)
  size <- .cknum(size, "size", fn, min = 1, max = 1000, whole = TRUE)
  nw <- size * (ncol(x) + 2) + 1
  w <- .lrnw(w, n, fn)
  a <- .mlpy(y, fam, n, fn)
  decay <- .cknum(decay, "decay", fn, min = 0)
  maxit <- .cknum(maxit, "maxit", fn, min = 0, max = .Machine$integer.max,
                  whole = TRUE)
  tol <- c(.cknum(abstol, "abstol", fn), .cknum(reltol, "reltol", fn, min = 0))
  if (is.null(wts)) {
    rang <- .cknum(rang, "rang", fn, min = 0)
    s <- .lrnseed(seed, fn)
    wts <- (2 * .Call(C_clab_r_lrnunif, as.integer(nw), s) - 1) * rang
  } else {
    wts <- as.numeric(.cknum(wts, "wts", fn, scalar = FALSE))
    if (length(wts) != nw) .ckstop(fn, "`wts` must have %d values", nw)
  }
  newx <- if (is.null(newx)) x else .lrnnew(newx, xi, fn)
  ent <- as.integer(fam == "binomial")
  r <- .Call(C_clab_r_mlpfit, x, a$y, w, wts,
             c(as.integer(size), ent, as.integer(maxit)), decay, tol)
  if (!r$conv) {
    warning("mlpfit: no convergence in ", as.integer(maxit),
            " iterations", call. = FALSE)
  }
  o <- list(fit = r$fit, pred = NULL, wts = r$wts, value = r$value,
            iter = r$iter, conv = r$conv, size = as.integer(size), fam = fam,
            decay = decay, lev = a$lev, xi = xi[-1L],
            mdl = c(.lrhead("mlpfit", xi$nm),
                    list(fam = fam, size = as.integer(size),
                         lev = if (is.null(a$lev)) character(0) else a$lev,
                         wts = r$wts)))
  class(o) <- "mlpfit"
  o$pred <- .Call(C_clab_r_mlpp, ncol(x), o$size, ent, o$wts, newx)
  o
}

#' @rdname mlpfit
#' @export
predict.mlpfit <- function(object, newx, type = c("response", "class"),
                           ...) {
  fn <- "predict.mlpfit"
  type <- .ckmarg("type", fn)
  f <- .Call(C_clab_r_mlpp, length(object$xi$nm), object$size,
             as.integer(object$fam == "binomial"), object$wts,
             .lrnnew(newx, object$xi, fn))
  if (type == "response") {
    return(f)
  }
  if (is.null(object$lev)) {
    .ckstop(fn, "`type = \"class\"` is for two classes")
  }
  factor(object$lev[(f > 0.5) + 1L], levels = object$lev)
}

#' @rdname mlpfit
#' @export
print.mlpfit <- function(x, digits = 4L, ...) {
  cat("Perceptron, one hidden layer of ", x$size, " units, ", x$fam,
      ", decay ", format(x$decay), ": objective ",
      format(x$value, digits = digits), " after ", x$iter, " iterations",
      if (!x$conv) " (no convergence)", "\n", sep = "")
  invisible(x)
}

#' The outcome of mlpfit() and bartfx(): 0/1 with the two classes for
#' "binomial", numbers otherwise.
#' @noRd
.mlpy <- function(y, fam, n, fn) {
  if (fam == "binomial") {
    cl <- .lrncls(y, n, fn)
    if (length(cl$lev) != 2L) .ckstop(fn, "`y` must have two classes")
    return(list(y = as.numeric(cl$k), lev = cl$lev))
  }
  if (!is.numeric(y) || is.factor(y)) .ckstop(fn, "`y` must be numbers")
  y <- as.numeric(.cknum(y, "y", fn, scalar = FALSE))
  if (length(y) != n) {
    .ckstop(fn, "`y` must have one value per row of `x`, %d", n)
  }
  list(y = y, lev = NULL)
}
