#' Feed-forward neural network with several hidden layers
#'
#' A perceptron with any number of hidden layers (sizes in `size`), for a
#' numeric outcome, two classes or several classes (softmax output),
#' fitted by minimising the penalised loss with the BFGS method and
#' gradients by back-propagation. It extends [mlpfit()] (one hidden
#' layer, compiled) for comparison with deeper networks (Berk 2016, ch.
#' 8; James et al. 2021, ch. 10).
#'
#' @param x The predictors: a numeric matrix (or data frame of numeric
#'   columns), no missing values. Standardise them first: the network is
#'   not scale-invariant. For the methods, a `dnnfit` object.
#' @param y The outcome: numbers (`"gaussian"`), two classes
#'   (`"binomial"`) or classes (`"multinom"`).
#' @param size The units of each hidden layer: whole numbers from 1 to
#'   1000. Default `c(5, 5)`, two layers of five.
#' @param fam `"gaussian"` (the default), `"binomial"` or `"multinom"`.
#' @param act The hidden activation: `"logistic"` (the default) or
#'   `"relu"`.
#' @param decay The weight decay \eqn{\lambda}{lambda}: from 0. Default `0`.
#' @param w `NULL` (the default: every case weight 1), or case weights,
#'   none negative.
#' @param wts `NULL` for starting weights drawn uniformly on
#'   \eqn{[-rang, rang]}{[-rang, rang]} by the core's generator from
#'   `seed` (R's `runif()` after `set.seed(seed)`), or the starting weights
#'   (layer by layer, each a matrix with
#'   the bias in the first row, by columns).
#' @param rang,seed The range and seed of the starting weights.
#'   Defaults `rang = 0.7`, `seed = 1`.
#' @param maxit,reltol The iterations and relative tolerance of the BFGS
#'   of [stats::optim()] (the core's copy of it).
#'   Defaults `maxit = 200`, `reltol = 1e-8`.
#' @param newx `NULL` (the default: no `pred`), or rows to forecast, for
#'   `dnnfit()`.
#' @param object A `dnnfit` object (for `predict()`).
#' @inheritParams cnfprd
#' @inheritParams adlas
#' @section Model and estimator:
#' With \eqn{a^{(0)} = x}, hidden layers \eqn{a^{(l)} = \sigma(W_l^\top
#' [1, a^{(l-1)}])}{a_l = s(W_l' [1, a_(l-1)])} for \eqn{l = 1, \dots,
#' L}{l = 1, ..., L} (\eqn{\sigma}{s} the logistic function or
#' \eqn{\max(0, u)}{max(0, u)}), and the output \eqn{\eta = W_{L+1}^\top
#' [1, a^{(L)}]}{eta = W_(L+1)' [1, a_L]}: the forecast is \eqn{\eta}{eta}
#' (`"gaussian"`), \eqn{1/(1 + e^{-\eta})}{1 / (1 + exp(-eta))}
#' (`"binomial"`), or the softmax of the \eqn{K} outputs (`"multinom"`).
#' The weights \eqn{\theta}{theta} minimise
#' \deqn{E(\theta) = \sum_i w_i \ell(y_i, \hat f(x_i)) + \lambda
#' \lVert\theta\rVert^2}{E = sum_i w_i loss(y_i, f(x_i)) + lambda
#' ||theta||^2}
#' with \eqn{\ell}{loss} the squared error, the binary or the
#' multinomial cross-entropy, and the decay on every weight, biases
#' included (as `nnet::nnet()`). The gradient is computed by
#' back-propagation (Rumelhart, Hinton and Williams 1986) and the
#' minimum searched by the BFGS of `optim(method = "BFGS")` (vmmin, in the
#' compiled core, shared with [mlpfit()]) from the starting
#' weights; `conv` is `FALSE` when it stops at `maxit`.
#' @section Assumptions and what is not done:
#' The objective has many local minima: the result depends on `wts`
#' (`seed`); fit several seeds and compare. No dropout, no stochastic
#' gradient or minibatches, no early stopping, no convolutional or
#' recurrent layers: a small dense network for tabular risk data. With
#' one hidden layer and logistic activation the model is that of
#' [mlpfit()]; the weights are laid out by layers here.
#' @return An object of class `dnnfit`, a list: `fit` (forecasts at the
#'   rows of `x`: a vector, or for `"multinom"` a matrix of
#'   probabilities), `class` for classes, `wts` (a list of weight
#'   matrices), `value`, `iter`, `conv`, `size`, `fam`, `act`, `decay`,
#'   `lev`, `dims`, `grad` (the gradient at `wts`), `port` (the kept
#'   model, "crimlab model" kind `"dnnfit"`, for [lrmdl()] and [lrprd()]),
#'   and with `newx`, `pred`. `predict()` returns the forecasts at
#'   `newx`; `print()` returns the object invisibly.
#' @references
#'   Rumelhart, D. E., Hinton, G. E. and Williams, R. J. (1986). Learning
#'   representations by back-propagating errors. *Nature*, 323(6088), 533-536.
#'   \doi{10.1038/323533a0}
#'
#'   Ripley, B. D. (1996). *Pattern Recognition and Neural Networks*.
#'   Cambridge University Press, Cambridge. \doi{10.1017/CBO9780511812651}
#'
#'   James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An
#'   Introduction to Statistical Learning with Applications in R*, 2nd ed.
#'   Springer, New York, ch. 10. \doi{10.1007/978-1-0716-1418-1}
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 8, pp. 311-323.
#'   \doi{10.1007/978-3-319-44048-4}
#' @seealso [mlpfit()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- scale(cbind(a = runif(200), b = runif(200)))
#' y <- sin(3 * x[, 1]) + x[, 2]^2 + rnorm(200, sd = 0.1)
#' f <- dnnfit(x, y, size = c(6, 4), decay = 0.01, maxit = 200)
#' f
#' @export
dnnfit <- function(x, y, size = c(5, 5), fam = c("gaussian", "binomial",
                                                  "multinom"),
                   act = c("logistic", "relu"), decay = 0, w = NULL,
                   wts = NULL, rang = 0.7, maxit = 200, reltol = 1e-8,
                   newx = NULL, seed = 1) {
  fn <- "dnnfit"
  fam <- .ckmarg("fam", fn)
  act <- .ckmarg("act", fn)
  xi <- .lrnx(x, fn, cat = FALSE)
  X <- xi$x
  n <- nrow(X)
  size <- .cknum(size, "size", fn, scalar = FALSE, min = 1, max = 1000,
                 whole = TRUE)
  args <- list(x = X, y = NULL, size = as.numeric(size), fam = fam,
               act = act, decay = .cknum(decay, "decay", fn, min = 0),
               w = .lrnw(w, n, fn), wts = NULL, rang = NULL,
               maxit = .cknum(maxit, "maxit", fn, min = 0, whole = TRUE),
               reltol = .cknum(reltol, "reltol", fn, min = 0), lev = NULL,
               nm = xi$nm, newx = if (!is.null(newx)) .lrnnew(newx, xi, fn),
               seed = .ckseed(seed, "seed", fn))
  if (fam == "gaussian") {
    args$y <- .mlpy(y, fam, n, fn)$y
  } else {
    cl <- .lrncls(y, n, fn)
    if (fam == "binomial" && length(cl$lev) != 2L) {
      .ckstop(fn, "`y` must have two classes")
    }
    args$y <- cl$lev[cl$k + 1L]
    args$lev <- cl$lev
  }
  dims <- c(ncol(X), size, if (fam == "multinom") length(cl$lev) else 1L)
  nw <- sum((dims[-length(dims)] + 1) * dims[-1L])
  if (is.null(wts)) {
    args$rang <- .cknum(rang, "rang", fn, min = 0)
  } else {
    th <- if (is.list(wts)) unlist(wts) else wts
    args$wts <- as.numeric(.cknum(th, "wts", fn, scalar = FALSE))
    if (length(args$wts) != nw) .ckstop(fn, "`wts` must have %d values", nw)
  }
  r <- .Call(C_clab_r_svk, fn, args)
  o <- list(wts = r$wts, value = r$value, iter = r$iter,
            conv = r$conv, size = size, fam = fam, act = act,
            decay = args$decay, lev = args$lev, xi = xi, dims = dims,
            grad = r$grad, port = r$port)
  .dnnfit2(fam, maxit, args, r, o)
}

#' @rdname dnnfit
#' @export
predict.dnnfit <- function(object, newx, ...) {
  .dnnm(.lr2p(object$port, .lrnnew(newx, object$xi, "predict.dnnfit")),
        object$lev)
}

#' @rdname dnnfit
#' @export
print.dnnfit <- function(x, digits = 4L, ...) {
  cat("Neural network, hidden layers of ", toString(x$size), " units (",
      x$act, "), ", x$fam, ", decay ", format(x$decay), ": objective ",
      format(x$value, digits = digits), " after ", x$iter, " gradients",
      if (!x$conv) " (no convergence)", "\n", sep = "")
  invisible(x)
}

#' dnnfit() from here on, split off to keep it short.
#' @noRd
.dnnfit2 <- function(fam, maxit, args, r, o) {
  if (!o$conv) warning("dnnfit: no convergence in ", args$maxit,
                       " iterations", call. = FALSE)
  class(o) <- "dnnfit"
  o$fit <- .dnnm(r$fit, o$lev)
  if (fam != "gaussian") o$class <- factor(r$class, o$lev)
  if (!is.null(r$pred)) o$pred <- .dnnm(r$pred, o$lev)
  o
}

#' Probabilities of several classes with the class names.
#' @noRd
.dnnm <- function(P, lev) {
  if (is.matrix(P)) dimnames(P) <- list(NULL, lev)
  P
}
