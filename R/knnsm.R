# knnsm(): the nearest-neighbour smoother.

#' Nearest-neighbour smoother
#'
#' Smooths \eqn{y} on one or more predictors by the mean of \eqn{y} over
#' the \eqn{k} nearest rows (Berk 2016, ch. 2): a running mean whose
#' window holds a fixed number of neighbours rather than a fixed width,
#' so that it widens where the data are sparse.
#'
#' @section Setting and estimator:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} with predictors \eqn{x_i \in
#' R^p}{x_i in R^p} (one
#' column: a scatterplot smoother) and response \eqn{y_i}. For a point
#' \eqn{z} let \eqn{d_i(z) = \lVert x_i - z \rVert}{d_i(z) = |x_i - z|}
#' (Euclidean, on the scales given) and \eqn{d_{(k)}(z)}{d_(k)(z)} the
#' \eqn{k}-th smallest of them. The neighbourhood is \eqn{N_k(z) = \{i :
#' d_i(z) \le d_{(k)}(z)\}}{N_k(z) = {i : d_i(z) <= d_(k)(z)}} (rows tied
#' at the \eqn{k}-th distance are all kept, so it may hold more than
#' \eqn{k} rows) and
#' \deqn{\hat f(z) = \frac{1}{|N_k(z)|} \sum_{i \in N_k(z)} y_i,}{f(z) =
#'   sum_{i in N_k(z)} y_i / |N_k(z)|,}
#' an estimate of \eqn{f(z) = E[Y \mid X = z]}{f(z) = E[Y | X = z]}.
#' Without `k`, \eqn{k = \max(1, \lfloor span \cdot n + 1/2 \rfloor)}{k =
#' max(1, floor(span n + 1/2))}.
#'
#' @section Degrees of freedom and GCV:
#' The fit at the data is \eqn{\hat y = S y}{y_hat = S y} with \eqn{S_{ij} =
#' 1/|N_k(x_i)|}{S_ij = 1/|N_k(x_i)|} for \eqn{j \in N_k(x_i)}{j in N_k(x_i)};
#' each row
#' is its own neighbour (distance 0), so the effective degrees of freedom
#' (Hastie and Tibshirani 1990, sec. 3.5) are
#' \deqn{df = \operatorname{tr} S = \sum_i \frac{1}{|N_k(x_i)|},}{df =
#'   tr S = sum_i 1 / |N_k(x_i)|,}
#' and with \eqn{RSS = \sum_i (y_i - \hat y_i)^2}{RSS = sum_i (y_i -
#' yhat_i)^2}, \eqn{GCV = n \, RSS / (n - df)^2}{GCV = n RSS / (n -
#' df)^2} (Craven and Wahba 1978), a criterion for choosing \eqn{k}.
#' No standard errors: \eqn{S} is not symmetric and the bias is not
#' estimated.
#'
#' @section Algorithm:
#' For each point all \eqn{n} squared distances, the \eqn{k}-th smallest
#' by selection (`std::nth_element`): time \eqn{O(n (n + n_z) p)}{O(n (n
#' + nz) p)}, memory \eqn{O(n)}{O(n)}. Nothing random.
#'
#' @section Assumptions and what is not done:
#' The smoother is consistent for a continuous \eqn{f} when \eqn{k \to
#' \infty}{k -> Inf} and \eqn{k/n \to 0}{k/n -> 0}. Its bias is largest at
#' the edges of the data, where every neighbour lies on one side (Berk's
#' caution). Columns are used on the scales given: scale them first when
#' they are not comparable. No missing values; no weights; no local
#' slopes (see [lwss()] for local regression).
#'
#' @param x The predictors: a numeric vector or matrix, no missing values.
#' @inheritParams adlas
#' @param k `NULL` (the default) to set it from `span`, or the number of
#'   neighbours: one whole number from 1
#'   to \eqn{n}.
#' @param span Used when `k` is `NULL`: the share of the rows in each
#'   neighbourhood, from 0 to 1. Default `0.25`.
#' @param newx `NULL` (the default) for no predictions, or points at
#'   which to smooth: a vector (one
#'   predictor) or a matrix with the columns of `x`.
#' @param main,col,pal For `plot()`: title, colour of the smooth, palette.
#' @return An object of class `knnsm`, a list: `fit`, \eqn{\hat
#'   f(x_i)}{f_hat(x_i)};
#'   `nn`, \eqn{|N_k(x_i)|}; `pred`, \eqn{\hat f}{f_hat} at `newx` (or `NULL`);
#'   `k`; `df`; `rss`; `gcv`; `x`, `y`. `print()` and `plot()` (one
#'   predictor: the data and the smooth) return their argument invisibly.
#' @references
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
#'   \doi{10.1007/978-3-319-44048-4}
#'
#'   Hastie, T. J. and Tibshirani, R. J. (1990). *Generalized Additive
#'   Models*. Chapman and Hall, London, secs. 2.3, 3.5.
#'
#'   Craven, P. and Wahba, G. (1978). Smoothing noisy data with spline
#'   functions. *Numerische Mathematik*, 31(4), 377-403.
#'   \doi{10.1007/BF01404567}
#' @seealso [lwss()], [splfit()], [knnfit()] for classification.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' age <- sort(runif(80, 15, 60))
#' y <- 10 * exp(-(age - 22)^2 / 60) + rnorm(80)
#' s <- knnsm(age, y, k = 9, newx = c(20, 40))
#' s$pred
#' plot(s)
#' @export
knnsm <- function(x, y, k = NULL, span = 0.25, newx = NULL) {
  fn <- "knnsm"
  x <- if (is.data.frame(x)) as.matrix(x) else x
  if (!is.numeric(x)) .ckstop(fn, "`x` must be a numeric vector or matrix")
  if (!is.null(k)) k <- .cknum(k, "k", fn, min = 1, whole = TRUE)
  r <- .sv(fn, list(x = x, y = y, k = k, span = span, newx = newx), fn)
  class(r) <- fn
  r
}

#' @rdname knnsm
#' @export
print.knnsm <- function(x, ...) {
  cat("Nearest-neighbour smoother: k ", x$k, ", df ",
      format(x$df, digits = 4), ", GCV ", format(x$gcv, digits = 4), "\n",
      sep = "")
  invisible(x)
}

#' @rdname knnsm
#' @export
plot.knnsm <- function(x, main = NULL, col = NULL, pal = NULL, ...) {
  .pck(x, "knnsm", c("fit", "x", "y"))
  if (NCOL(x$x) != 1L) .ckstop("plot", "one predictor only")
  cl <- .pcols(1L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  v <- as.vector(x$x)
  .pfrm(range(v), range(x$y), .pmain(main, paste("k =", x$k)), "x", "y")
  graphics::points(v, x$y, col = "grey50")
  o <- order(v)
  graphics::lines(v[o], x$fit[o], lwd = 2, col = cl)
  invisible(x)
}
