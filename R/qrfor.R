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
#'   0 and 1. Default `c(0.1, 0.5, 0.9)`.
#' @param ntree,seed,... The trees (500 by default), the seed (1 by
#'   default) and further arguments of [rfor()] (`mtry`, `minnode`, `frac`,
#'   `repl`, `hon`, `imb`, `w`).
#' @param object A `qrfor` object (for `predict()`; `x` of `print()` and
#'   `plot()` is one too).
#' @inheritParams gamfit
#' @section Estimator:
#' With \eqn{\ell_b(x)}{l_b(x)} the leaf of tree \eqn{b} reached by
#' \eqn{x}, \eqn{c_{bi}}{c_bi} the times row \eqn{i} is in tree \eqn{b}'s
#' bag (with `hon = TRUE`, in the half that sets the leaf means) and
#' \eqn{N_b(x) = \sum_j c_{bj} 1\{\ell_b(x_j) = \ell_b(x)\}}{N_b(x) =
#' sum_j c_bj 1(l_b(x_j) = l_b(x))},
#' \deqn{w_i(x) = \frac{1}{B'} \sum_{b : N_b(x) > 0} \frac{c_{bi}\,
#' 1\{\ell_b(x_i) = \ell_b(x)\}}{N_b(x)}, \quad \hat F(y \mid x) = \sum_i
#' w_i(x) 1\{y_i \le y\}}{w_i(x) = (1 / B') sum_(b : N_b(x) > 0) c_bi
#' 1(l_b(x_i) = l_b(x)) / N_b(x), F(y | x) = sum_i w_i(x) 1(y_i <= y)}
#' over the \eqn{B'}{B'} trees with \eqn{N_b(x) > 0}{N_b(x) > 0} (all of
#' them without `hon`), and the quantile is \eqn{\hat Q_\tau(x) = \inf\{y :
#' \hat F(y \mid x) \ge \tau\}}{Q_tau(x) = inf{y : F(y | x) >= tau}} (a
#' value of `y`; \eqn{\hat F}{F} is compared with \eqn{\tau -
#' 10^{-12}}{tau - 1e-12} against rounding). Only the rows of each tree's
#' bag weigh in its leaves, so without `hon` and without `w` the weighted
#' mean `mean`, \eqn{\sum_i w_i(x) y_i}{sum_i w_i(x) y_i}, is the forecast
#' of [rfor()] (up to rounding).
#' @section Algorithm, assumptions and what is not done:
#' One forest by the kernel of [rfor()] (the same trees for the same
#' settings and seed), which also returns each tree's bag counts (`inb`)
#' and the leaves of the training rows (`lx`); the weights take
#' \eqn{O(m n B)}{O(m n B)} time for \eqn{m} new rows, in the portable
#' core, so R, the command line and Python agree. Meinshausen (2006)
#' shows consistency of \eqn{\hat F}{F} under conditions on the trees
#' (leaves that shrink while holding more and more rows); in finite
#' samples the intervals have no coverage guarantee: calibrate them with
#' [cnfprd()] on held-out rows when coverage matters. In-sample
#' quantiles (`newx = x`) are too narrow. No out-of-bag quantiles, no
#' interpolation between outcome values.
#' @return An object of class `qrfor`, a list: `q`, a matrix of the
#'   quantiles (rows of `newx` by `tau`); `mean`, the weighted means;
#'   `tau`; `forest`, the [rfor()] fit (kept); `y`; `inb`, the bag counts
#'   (rows of `x` by trees); `lx`, the leaves of the rows of `x`; `mdl`,
#'   the kept model (format "crimlab model", kind "qrfor": `tau`, the
#'   trees as in [rfprd()] (`off`, `var`, `cut`, `lft`, `rgt`, `val`),
#'   `y`, `lx`, `inb`), from which `predict()`, [lrprd()], the command
#'   line and Python forecast by the same kernel. `predict()` returns
#'   the matrix of quantiles at new rows; `plot()` draws, for the rows
#'   ordered by their middle quantile, the outer quantiles as an interval
#'   and the middle one as a point, and returns the object invisibly.
#' @references
#'   Meinshausen, N. (2006). Quantile regression forests. *Journal of
#'   Machine Learning Research*, 7, 983-999.
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 5, pp. 205-258.
#'   \doi{10.1007/978-3-319-44048-4}
#' @seealso [rfor()], [cnfprd()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
  dots <- list(...)
  st <- list(mtry = NULL, minnode = 5, frac = 1, repl = TRUE, hon = FALSE,
             imb = 0, w = NULL)
  bad <- setdiff(names(dots), c(names(st), "keep"))
  if (length(bad) || (length(dots) && is.null(names(dots)))) {
    .ckstop(fn, "`...` takes the settings of rfor(): %s",
            toString(names(st)))
  }
  st[names(dots)] <- dots
  st$keep <- NULL
  X <- x
  if (!is.numeric(y) && !is.logical(y)) {
    .ckstop(fn, "`y` must be numbers, one per row of `x`")
  }
  r <- .l2k(fn, c(list(x = X, y = as.numeric(y),
                       newx = .rfnewx(newx, NCOL(X), fn), tau = tau,
                       ntree = ntree, seed = seed), st))
  fo <- r$forest
  fo$mdl <- c(.frhead("rfor", NCOL(X)),
              fo$mdl[c("off", "var", "cut", "lft", "rgt", "val")])
  class(fo) <- "rfor"
  o <- list(tau = tau, forest = fo, y = as.numeric(y), lx = r$lx,
            inb = r$inb, mdl = .l2nm(r$mdl, .qrnm(x)))
  class(o) <- "qrfor"
  o$q <- .qrq(r$q, tau)
  o$mean <- r$mean
  o
}

#' @rdname qrfor
#' @export
predict.qrfor <- function(object, newx, ...) {
  z <- .rfnewx(newx, object$forest$mdl$p, "predict.qrfor")
  .qrq(.l2k("qrfor", list(mdl = object$mdl, newx = z))$q, object$tau)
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

#' the names of the columns of x (V1, V2, ... when it has none)
#' @noRd
.qrnm <- function(x) {
  nm <- colnames(x)
  if (is.null(nm)) paste0("V", seq_len(ncol(x))) else nm
}

#' the kernel's quantiles with the levels as column names
#' @noRd
.qrq <- function(q, tau) {
  matrix(q, ncol = length(tau), dimnames = list(NULL, format(tau)))
}
