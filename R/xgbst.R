#' Second-order (XGBoost-style) gradient boosting, two or more classes
#'
#' Boosts regression trees by Newton steps on the loss, with the
#' penalties of XGBoost (Chen and Guestrin 2016): an L2 penalty
#' `lambda` and an L1 penalty `alpha` on the leaf values, a cost `gamma`
#' per leaf, a least hessian weight per child, row and column
#' subsampling. Losses: squared error, logistic, Poisson and the
#' multinomial (softmax) loss for several classes, one tree per class
#' and round (Friedman 2001, Algorithm 6; Boehmke and Greenwell 2019, ch. 12).
#'
#' @inheritParams svmkr
#' @param y The outcome: numbers (`"gaussian"`), 0/1 (`"binomial"`),
#'   counts (`"poisson"`) or classes (`"multinom"`: a factor, text or values).
#' @param fam The loss: `"gaussian"`, `"binomial"`, `"poisson"` or
#'   `"multinom"` (default `"gaussian"`).
#' @param ntree The rounds of boosting (default 100).
#' @param eta The shrinkage of each tree: in (0, 1] (default 0.3).
#' @param depth The largest depth of a tree: from 1 to 20 (default 6).
#' @param lambda,alpha The L2 and L1 penalties on the leaf values: from 0
#'   (defaults 1 and 0).
#' @param gamma The least gain of a split (the cost of a leaf): from 0
#'   (default 0).
#' @param minchild The least sum of hessians in a child: from 0 (default 1).
#' @param subsample,colsample The shares of rows (drawn without
#'   replacement for each tree) and of columns (for each tree): in (0, 1]
#'   (default 1 each).
#' @param newx `NULL` (default for `xgbst()`; no `pred`), or rows to
#'   forecast, with the columns of `x`.
#' @param seed The seed of the subsamples: the core's generator draws them
#'   as R's `sample.int()` draws after `set.seed(seed)`, so R, the command
#'   line and Python give the same trees (R's own stream is not touched).
#'   Default 1.
#' @param object A `xgbst` object (for `predict()`; `x` of `print()` and
#'   `plot()` is one too).
#' @param type For `predict()`: `"response"` (means, probabilities;
#'   for classes a matrix) or `"link"` (default `"response"`).
#' @inheritParams cnfprd
#' @param main Title of the plot; `NULL` (default) gives `"Training loss
#'   by round"`.
#' @param ... Not used by `xgbst()`.
#' @section Estimator:
#' The score \eqn{F(x)} (one per class for `"multinom"`) starts at the
#' constant minimising the loss (the mean, the logit of the share, the
#' log of the mean, the log class shares) and after round \eqn{m} is
#' \eqn{F_m = F_{m-1} + \eta f_m}{F_m = F_(m-1) + eta f_m}. With
#' gradients \eqn{g_i} and hessians \eqn{h_i} of the loss at
#' \eqn{F_{m-1}(x_i)}{F_(m-1)(x_i)}: squared error \eqn{g = F - y}, \eqn{h
#' = 1}; logistic \eqn{g = p - y}, \eqn{h = p(1 - p)}; Poisson (log link)
#' \eqn{g = e^F - y}{g = exp(F) - y}, \eqn{h = e^F}{h = exp(F)}; softmax,
#' for class \eqn{k}, \eqn{g = p_k - 1\{y = k\}}{g = p_k - 1(y = k)},
#' \eqn{h = p_k (1 - p_k)} (XGBoost doubles this hessian; here it is the
#' diagonal of the true one). With \eqn{G, H} the sums over the rows of a
#' node and \eqn{T_\alpha(G) = \mathrm{sign}(G) \max(|G| - \alpha,
#' 0)}{T(G) = sign(G) max(|G| - alpha, 0)}, a leaf's value is
#' \eqn{w = -T_\alpha(G) / (H + \lambda)}{w = -T(G) / (H + lambda)}, and
#' the gain of a split into \eqn{L} and \eqn{R} is
#' \deqn{\frac12 \left[\frac{T_\alpha(G_L)^2}{H_L + \lambda} +
#' \frac{T_\alpha(G_R)^2}{H_R + \lambda} - \frac{T_\alpha(G)^2}{H +
#' \lambda}\right] - \gamma}{(1/2) [T(G_L)^2 / (H_L + lambda) +
#' T(G_R)^2 / (H_R + lambda) - T(G)^2 / (H + lambda)] - gamma}
#' (Chen and Guestrin 2016, eq. 7). A node is split at the cut of largest
#' positive gain whose children both have \eqn{H \ge}{H >=} `minchild`,
#' trying every midpoint between distinct values of the sampled columns
#' (the exact greedy algorithm); rows with \eqn{x_j \le c}{x_j <= c} go
#' left.
#' @section Algorithm, assumptions and what is not done:
#' In the compiled core; a tree costs \eqn{O(\mathrm{depth} \cdot p\, n \log
#' n)}{O(depth p n log n)}. The training loss of each round is kept
#' (`loss`), there is no early stopping on held-out rows: choose `ntree`
#' by cross-validation or a test set. Not done: missing
#' values (XGBoost's default directions), histogram or approximate
#' splits, monotone constraints, case weights, `max_delta_step`.
#' With the same settings, `xgboost(tree_method = "exact")` grows the same
#' kind of trees; its doubled softmax hessian, its default `base_score`
#' and its handling of `colsample` differ, so forecasts agree closely,
#' not exactly.
#' @return An object of class `xgbst`, a list: `fit` (fitted response:
#'   a vector, or for classes a matrix of probabilities), `class` for
#'   classes, `loss` (training loss per round, starting at round 0),
#'   `f0`, `ntree`, `fam`, `lev`, `eta`, `nm`, `port` (the kept model,
#'   "crimlab model" kind `"xgbst"`, for [lrmdl()] and [lrprd()]: the
#'   trees, their leaf values times `eta`), and with `newx`, `pred`.
#'   `predict()` returns forecasts at `newx`; `print()` and `plot()` (the
#'   training loss by round) return the object invisibly.
#' @references
#'   Chen, T. and Guestrin, C. (2016). XGBoost: a scalable tree boosting
#'   system. *Proceedings of the 22nd ACM SIGKDD International Conference
#'   on Knowledge Discovery and Data Mining*, 785-794.
#'   \doi{10.1145/2939672.2939785}
#'
#'   Friedman, J. H. (2001). Greedy function approximation: a gradient
#'   boosting machine. *The Annals of Statistics*, 29(5), 1189-1232.
#'   \doi{10.1214/aos/1013203451}
#'
#'   Boehmke, B. and Greenwell, B. M. (2019). *Hands-On Machine Learning
#'   with R*. Chapman and Hall/CRC (Taylor and Francis), Boca Raton, ch. 12.
#'   \doi{10.1201/9780367816377}
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 6, pp. 259-289.
#'   \doi{10.1007/978-3-319-44048-4}
#' @seealso [sgbst()] for gradient boosting as `gbm` does it.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- cbind(a = runif(300), b = runif(300))
#' y <- factor(cut(x[, 1] + 0.3 * rnorm(300), c(-Inf, 0.3, 0.7, Inf),
#'                 labels = c("low", "mid", "high")))
#' f <- xgbst(x, y, "multinom", ntree = 30, depth = 3)
#' f
#' predict(f, cbind(a = c(0.1, 0.9), b = 0.5))
#' @export
xgbst <- function(x, y, fam = c("gaussian", "binomial", "poisson",
                                "multinom"),
                  ntree = 100, eta = 0.3, depth = 6, lambda = 1, alpha = 0,
                  gamma = 0, minchild = 1, subsample = 1, colsample = 1,
                  newx = NULL, seed = 1) {
  fn <- "xgbst"
  fam <- .ckmarg("fam", fn)
  xi <- .lrnx(x, fn, cat = FALSE)
  X <- xi$x
  n <- nrow(X)
  r01 <- function(v, what) {
    v <- .cknum(v, what, fn, min = 0, max = 1)
    if (v <= 0) .ckstop(fn, "`%s` must be in (0, 1]", what)
    v
  }
  args <- list(x = X, y = NULL, fam = fam,
               ntree = .cknum(ntree, "ntree", fn, min = 1, whole = TRUE),
               eta = r01(eta, "eta"),
               depth = .cknum(depth, "depth", fn, min = 1, max = 20,
                              whole = TRUE),
               lambda = .cknum(lambda, "lambda", fn, min = 0),
               alpha = .cknum(alpha, "alpha", fn, min = 0),
               gamma = .cknum(gamma, "gamma", fn, min = 0),
               minchild = .cknum(minchild, "minchild", fn, min = 0),
               subsample = r01(subsample, "subsample"),
               colsample = r01(colsample, "colsample"), lev = NULL,
               nm = xi$nm, newx = if (!is.null(newx)) .lrnnew(newx, xi, fn),
               seed = .ckseed(seed, "seed", fn))
  if (fam == "multinom") {
    cl <- .lrncls(y, n, fn)
    args$y <- cl$lev[cl$k + 1L]
    args$lev <- cl$lev
  } else {
    args$y <- as.numeric(.cknum(y, "y", fn, scalar = FALSE))
    if (length(args$y) != n) {
      .ckstop(fn, "`y` must have one value per row of `x`, %d", n)
    }
  }
  o <- .Call(C_clab_r_svk, fn, args)
  o$lev <- if (is.null(o$lev)) character(0) else o$lev
  o$nm <- xi$nm
  o$xi <- xi
  .xgbst2(fam, o)
}

#' @rdname xgbst
#' @export
predict.xgbst <- function(object, newx, type = c("response", "link"),
                          ...) {
  fn <- "predict.xgbst"
  type <- .ckmarg("type", fn)
  r <- .lr2p(object$port, .lrnnew(newx, object$xi, fn), type)
  if (is.matrix(r)) colnames(r) <- object$lev
  r
}

#' @rdname xgbst
#' @export
print.xgbst <- function(x, digits = 4L, ...) {
  cat("Second-order boosting (", x$fam, "): ", x$ntree,
      " rounds, shrinkage ", format(x$eta), "\n", sep = "")
  cat("Training loss: ", format(x$loss[1L], digits = digits), " at the start, ",
      format(x$loss[length(x$loss)], digits = digits), " at the end\n",
      sep = "")
  invisible(x)
}

#' @rdname xgbst
#' @export
plot.xgbst <- function(x, main = NULL, ...) {
  .pck(x, "xgbst", "loss")
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  r <- seq_along(x$loss) - 1L
  .pfrm(range(r), .prange(x$loss), .pmain(main, "Training loss by round"),
        "Round", "Mean loss")
  graphics::lines(r, x$loss)
  invisible(x)
}

#' xgbst() from here on, split off to keep it short.
#' @noRd
.xgbst2 <- function(fam, o) {
  if (fam == "multinom") {
    colnames(o$fit) <- o$lev
    o$class <- factor(o$class, o$lev)
    if (!is.null(o$pred)) colnames(o$pred) <- o$lev
  }
  class(o) <- "xgbst"
  o
}
