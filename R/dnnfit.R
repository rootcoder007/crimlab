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
#'   not scale-invariant.
#' @param y The outcome: numbers (`"gaussian"`), two classes
#'   (`"binomial"`) or classes (`"multinom"`).
#' @param size The units of each hidden layer: whole numbers from 1.
#' @param fam `"gaussian"`, `"binomial"` or `"multinom"`.
#' @param act The hidden activation: `"logistic"` or `"relu"`.
#' @param decay The weight decay \eqn{\lambda}{lambda}: from 0.
#' @param w `NULL`, or case weights, none negative.
#' @param wts `NULL` for starting weights drawn uniformly on
#'   \eqn{[-rang, rang]}{[-rang, rang]} by the package's generator from
#'   `seed`, or the starting weights (layer by layer, each a matrix with
#'   the bias in the first row, by columns).
#' @param rang,seed The range and seed of the starting weights.
#' @param maxit,reltol The iterations and relative tolerance of
#'   [stats::optim()].
#' @param newx `NULL`, or rows to forecast.
#' @param object,x A `dnnfit` object (for the methods).
#' @param digits Significant digits printed.
#' @param ... Not used.
#' @details
#' \section{Model and estimator}{
#' With \eqn{a^{(0)} = x}, hidden layers \eqn{a^{(l)} = \sigma(W_l^\top
#' [1, a^{(l-1)}])}{a_l = s(W_l' [1, a_(l-1)])} for \eqn{l = 1, \dots,
#' L}{l = 1, ..., L} (\eqn{\sigma}{s} the logistic function or
#' \eqn{\max(0, u)}{max(0, u)}), and the output \eqn{\eta = W_{L+1}^\top
#' [1, a^{(L)}]}{eta = W_(L+1)' [1, a_L]}: the forecast is \eqn{\eta}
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
#' minimum searched by `optim(method = "BFGS")` from the starting
#' weights; `conv` is `FALSE` when it stops at `maxit`.
#' }
#' \section{Assumptions and what is not done}{
#' The objective has many local minima: the result depends on `wts`
#' (`seed`); fit several seeds and compare. No dropout, no stochastic
#' gradient or minibatches, no early stopping, no convolutional or
#' recurrent layers: a small dense network for tabular risk data. With
#' one hidden layer and logistic activation the model is that of
#' [mlpfit()]; the weights are laid out by layers here.
#' }
#' @return An object of class `dnnfit`, a list: `fit` (forecasts at the
#'   rows of `x`: a vector, or for `"multinom"` a matrix of
#'   probabilities), `class` for classes, `wts` (a list of weight
#'   matrices), `value`, `iter`, `conv`, `size`, `fam`, `act`, `decay`,
#'   `lev`, and with `newx`, `pred`. `predict()` returns the forecasts at
#'   `newx`; `print()` returns the object invisibly.
#' @references
#'   Rumelhart, D. E., Hinton, G. E. and Williams, R. J. (1986). Learning
#'   representations by back-propagating errors. *Nature*, 323, 533-536.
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
#'   Perspective*, 2nd ed. Springer, Cham, ch. 8.
#'   \doi{10.1007/978-3-319-44048-4}
#' @seealso [mlpfit()].
#' @examples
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
  w <- .lrnw(w, n, fn)
  a <- .dny(y, fam, n, fn)
  decay <- .cknum(decay, "decay", fn, min = 0)
  maxit <- .cknum(maxit, "maxit", fn, min = 0, whole = TRUE)
  reltol <- .cknum(reltol, "reltol", fn, min = 0)
  dims <- c(ncol(X), size, ncol(a$Y))
  nw <- sum((dims[-length(dims)] + 1) * dims[-1L])
  if (is.null(wts)) {
    rang <- .cknum(rang, "rang", fn, min = 0)
    th <- (2 * .Call(C_clab_r_lrnunif, as.integer(nw), .lrnseed(seed, fn)) -
             1) * rang
  } else {
    th <- if (is.list(wts)) unlist(wts) else wts
    th <- as.numeric(.cknum(th, "wts", fn, scalar = FALSE))
    if (length(th) != nw) .ckstop(fn, "`wts` must have %d values", nw)
  }
  ob <- function(t) .dnobj(t, X, a$Y, w, dims, fam, act, decay)
  gr <- function(t) .dngrad(t, X, a$Y, w, dims, fam, act, decay)
  r <- stats::optim(th, ob, gr, method = "BFGS",
                    control = list(maxit = maxit, reltol = reltol))
  o <- list(wts = .dnunpk(r$par, dims), value = r$value,
            iter = r$counts[["gradient"]], conv = r$convergence == 0,
            size = size, fam = fam, act = act, decay = decay, lev = a$lev,
            xi = xi, dims = dims)
  if (!o$conv) warning("dnnfit: no convergence in ", maxit, " iterations",
                       call. = FALSE)
  class(o) <- "dnnfit"
  o$fit <- .dnout(o, X)
  if (fam != "gaussian") o$class <- .dncls(o$fit, a$lev)
  if (!is.null(newx)) o$pred <- predict.dnnfit(o, newx)
  o
}

#' the outcome as a matrix (one column, or one per class) and the classes
#' @noRd
.dny <- function(y, fam, n, fn) {
  if (fam == "gaussian") {
    a <- .mlpy(y, fam, n, fn)
    return(list(Y = matrix(a$y, n, 1L), lev = NULL))
  }
  cl <- .lrncls(y, n, fn)
  if (fam == "binomial") {
    if (length(cl$lev) != 2L) .ckstop(fn, "`y` must have two classes")
    return(list(Y = matrix(as.numeric(cl$k), n, 1L), lev = cl$lev))
  }
  list(Y = outer(cl$k, seq_along(cl$lev) - 1L, "==") * 1, lev = cl$lev)
}

#' the weight vector as matrices, layer by layer
#' @noRd
.dnunpk <- function(t, dims) {
  out <- vector("list", length(dims) - 1L)
  at <- 0L
  for (l in seq_along(out)) {
    k <- (dims[l] + 1L) * dims[l + 1L]
    out[[l]] <- matrix(t[at + seq_len(k)], dims[l] + 1L, dims[l + 1L])
    at <- at + k
  }
  out
}

#' activations of every layer (A[[1]] = X) and the output's link eta
#' @noRd
.dnfwd <- function(W, X, act) {
  A <- list(X)
  L <- length(W)
  for (l in seq_len(L - 1L)) {
    z <- cbind(1, A[[l]]) %*% W[[l]]
    A[[l + 1L]] <- if (act == "logistic") stats::plogis(z) else pmax(z, 0)
  }
  list(A = A, eta = cbind(1, A[[L]]) %*% W[[L]])
}

#' forecasts from eta
#' @noRd
.dnlink <- function(eta, fam) {
  switch(fam, gaussian = eta, binomial = stats::plogis(eta), multinom = {
    e <- exp(eta - apply(eta, 1L, max))
    e / rowSums(e)
  })
}

.dnobj <- function(th, X, Y, w, dims, fam, act, decay) {
  eta <- .dnfwd(.dnunpk(th, dims), X, act)$eta
  ls <- switch(fam,
               gaussian = rowSums((Y - eta)^2),
               binomial = pmax(eta, 0) + log1p(exp(-abs(eta))) - Y * eta,
               multinom = {
                 mx <- apply(eta, 1L, max)
                 mx + log(rowSums(exp(eta - mx))) - rowSums(Y * eta)
               })
  sum(w * ls) + decay * sum(th^2)
}

#' the gradient of .dnobj() by back-propagation
#' @noRd
.dngrad <- function(th, X, Y, w, dims, fam, act, decay) {
  W <- .dnunpk(th, dims)
  f <- .dnfwd(W, X, act)
  L <- length(W)
  P <- .dnlink(f$eta, fam)
  # d loss / d eta: 2 (eta - y) for squares, p - y for the entropies
  D <- w * (if (fam == "gaussian") 2 * (f$eta - Y) else P - Y)
  G <- vector("list", L)
  for (l in rev(seq_len(L))) {
    G[[l]] <- crossprod(cbind(1, f$A[[l]]), D)
    if (l > 1L) {
      B <- D %*% t(W[[l]][-1L, , drop = FALSE])
      a <- f$A[[l]]
      D <- B * (if (act == "logistic") a * (1 - a) else (a > 0) * 1)
    }
  }
  unlist(lapply(G, as.numeric)) + 2 * decay * th
}

#' forecasts of a fit at the rows of X
#' @noRd
.dnout <- function(o, X) {
  P <- .dnlink(.dnfwd(o$wts, X, o$act)$eta, o$fam)
  if (o$fam == "multinom") {
    dimnames(P) <- list(NULL, o$lev)
    return(P)
  }
  P[, 1L]
}

.dncls <- function(P, lev) {
  if (is.matrix(P)) {
    return(factor(lev[max.col(P, "first")], lev))
  }
  factor(lev[(P > 0.5) + 1L], lev)
}

#' @rdname dnnfit
#' @export
predict.dnnfit <- function(object, newx, ...) {
  .dnout(object, .lrnnew(newx, object$xi, "predict.dnnfit"))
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
