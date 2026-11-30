#' Quantile regression forests
#'
#' Conditional quantiles of a numeric outcome (counts, response times,
#' sentence lengths) from a regression forest [rfor()]: the forest's
#' leaves weight the training outcomes, and the weighted distribution of
#' those outcomes estimates the conditional distribution at each new row
#' (Meinshausen 2006). Gives forecast intervals and medians, not only the
#' conditional mean.
#'
#' @param x,y The predictors (numeric matrix) and the numeric outcome, as
#'   for [rfor()].
#' @param newx The rows at which to estimate the quantiles; by default
#'   `x` (in-sample, so too narrow for honest intervals).
#' @param tau The probabilities of the quantiles: numbers strictly between
#'   0 and 1.
#' @param ntree,seed,... The trees, the seed and further arguments of
#'   [rfor()] (`mtry`, `minnode`, `frac`, `repl`, `hon`, `imb`, `w`).
#' @param object,x A `qrfor` object (for the methods).
#' @param main,col,pal Title, colours and palette of the plot.
#' @details
#' \section{Estimator}{
#' With \eqn{\ell_b(x)}{l_b(x)} the leaf of tree \eqn{b} reached by
#' \eqn{x} and \eqn{n_b(x)} the number of training rows in it,
#' \deqn{w_i(x) = \frac{1}{B} \sum_{b=1}^{B} \frac{1\{\ell_b(x_i) =
#' \ell_b(x)\}}{n_b(x)}, \quad \hat F(y \mid x) = \sum_i w_i(x) 1\{y_i \le
#' y\}}{w_i(x) = (1 / B) sum_b 1(l_b(x_i) = l_b(x)) / n_b(x), F(y | x) =
#' sum_i w_i(x) 1(y_i <= y)}
#' and the quantile is \eqn{\hat Q_\tau(x) = \inf\{y : \hat F(y \mid x)
#' \ge \tau\}}{Q_tau(x) = inf{y : F(y | x) >= tau}} (a value of `y`;
#' \eqn{\hat F}{F} is compared with \eqn{\tau - 10^{-12}}{tau - 1e-12}
#' against rounding). As in Meinshausen's algorithm, all training rows
#' are dropped down every tree (not only each tree's bag), so `mean`, the
#' weighted mean \eqn{\sum_i w_i(x) y_i}{sum_i w_i(x) y_i}, differs
#' slightly from the forecast of [rfor()].
#' }
#' \section{Algorithm, assumptions and what is not done}{
#' One forest by [rfor()] with `keep = TRUE`; its trees are walked in R
#' for the leaves of the training and new rows; the weights take
#' \eqn{O(m n B)}{O(m n B)} time for \eqn{m} new rows. Meinshausen (2006)
#' shows consistency of \eqn{\hat F}{F} under conditions on the trees
#' (leaves that shrink while holding more and more rows); in finite
#' samples the intervals have no coverage guarantee: calibrate them with
#' [cnfprd()] on held-out rows when coverage matters. In-sample
#' quantiles (`newx = x`) are too narrow. No out-of-bag quantiles, no
#' interpolation between outcome values.
#' }
#' @return An object of class `qrfor`, a list: `q`, a matrix of the
#'   quantiles (rows of `newx` by `tau`); `mean`, the weighted means;
#'   `tau`; `forest`, the [rfor()] fit (kept); `y`. `predict()` returns
#'   the matrix of quantiles at new rows; `plot()` draws, for the rows
#'   ordered by their middle quantile, the outer quantiles as an interval
#'   and the middle one as a point, and returns the object invisibly.
#' @references
#'   Meinshausen, N. (2006). Quantile regression forests. *Journal of
#'   Machine Learning Research*, 7, 983-999.
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 5.
#'   \doi{10.1007/978-3-319-44048-4}
#' @seealso [rfor()], [cnfprd()].
#' @examples
#' set.seed(1)
#' x <- matrix(runif(300 * 2), 300)
#' y <- rpois(300, exp(1 + 2 * x[, 1]))
#' f <- qrfor(x, y, newx = cbind(c(0.1, 0.9), 0.5), ntree = 100)
#' f$q
#' @export
qrfor <- function(x, y, newx = x, tau = c(0.1, 0.5, 0.9), ntree = 500,
                  seed = 1, ...) {
  fn <- "qrfor"
  tau <- .cknum(tau, "tau", fn, scalar = FALSE, min = 0, max = 1)
  if (any(tau <= 0 | tau >= 1)) {
    .ckstop(fn, "`tau` must be strictly between 0 and 1")
  }
  f <- rfor(x, y, newx = newx, ntree = ntree, seed = seed, keep = TRUE, ...)
  o <- list(tau = tau, forest = f, y = as.numeric(y),
            lx = .rfwalk(f$mdl, .rfnewx(x, f$mdl$p, fn))$node)
  class(o) <- "qrfor"
  r <- .qrfw(o, .rfnewx(newx, f$mdl$p, fn))
  o$q <- r$q
  o$mean <- r$mean
  o
}

#' quantiles and weighted means at the rows Z
#' @noRd
.qrfw <- function(o, Z) {
  L <- o$lx
  lz <- .rfwalk(o$forest$mdl, Z)$node
  B <- ncol(L)
  W <- matrix(0, nrow(Z), nrow(L))
  for (b in seq_len(B)) {
    cnt <- table(L[, b])
    nz <- as.numeric(cnt[as.character(lz[, b])])
    # note: m by n per tree, O(m n B); fine for the sizes of risk tools
    W <- W + outer(lz[, b], L[, b], "==") / nz
  }
  W <- W / B
  oy <- order(o$y)
  ys <- o$y[oy]
  Fc <- t(apply(W[, oy, drop = FALSE], 1L, cumsum))
  if (nrow(Z) == 1L || length(oy) == 1L) Fc <- matrix(Fc, nrow(Z))
  q <- vapply(o$tau, function(t) {
    ys[apply(Fc >= t - 1e-12, 1L, function(v) which(v)[1L])]
  }, numeric(nrow(Z)))
  q <- matrix(q, nrow(Z), length(o$tau),
              dimnames = list(NULL, format(o$tau)))
  list(q = q, mean = drop(W %*% o$y))
}

#' @rdname qrfor
#' @export
predict.qrfor <- function(object, newx, ...) {
  .qrfw(object, .rfnewx(newx, object$forest$mdl$p, "predict.qrfor"))$q
}

#' @rdname qrfor
#' @export
plot.qrfor <- function(x, main = NULL, col = NULL, pal = NULL, ...) {
  .pck(x, "qrfor", c("q", "tau"))
  cl <- .pcols(1L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  q <- x$q
  mid <- q[, ceiling(ncol(q) / 2)]
  o <- order(mid)
  k <- seq_along(o)
  .pfrm(range(k), .prange(q), .pmain(main, "Quantile forest forecasts"),
        "Rows, ordered by the middle quantile", "Outcome")
  graphics::segments(k, q[o, 1L], k, q[o, ncol(q)], col = cl)
  graphics::points(k, mid[o], pch = 19, cex = 0.5)
  invisible(x)
}
