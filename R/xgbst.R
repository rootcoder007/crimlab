#' Second-order (XGBoost-style) gradient boosting, two or more classes
#'
#' Boosts regression trees by Newton steps on the loss, with the
#' penalties of XGBoost (Chen and Guestrin 2016): an L2 penalty
#' `lambda` and an L1 penalty `alpha` on the leaf values, a cost `gamma`
#' per leaf, a least hessian weight per child, row and column
#' subsampling. Losses: squared error, logistic, Poisson and the
#' multinomial (softmax) loss for several classes, one tree per class
#' and round (Friedman 2001, Algorithm 6; Boehmke and Greenwell 2020, ch.
#' 12).
#'
#' @param x The predictors: a numeric matrix (or data frame of numeric
#'   columns), no missing values.
#' @param y The outcome: numbers (`"gaussian"`), 0/1 (`"binomial"`),
#'   counts (`"poisson"`) or classes (`"multinom"`: a factor, text or
#'   values).
#' @param fam The loss: `"gaussian"`, `"binomial"`, `"poisson"` or
#'   `"multinom"`.
#' @param ntree The rounds of boosting.
#' @param eta The shrinkage of each tree: in (0, 1].
#' @param depth The largest depth of a tree: from 1 to 20.
#' @param lambda,alpha The L2 and L1 penalties on the leaf values: from 0.
#' @param gamma The least gain of a split (the cost of a leaf): from 0.
#' @param minchild The least sum of hessians in a child: from 0.
#' @param subsample,colsample The shares of rows (drawn without
#'   replacement for each tree) and of columns (for each tree): in (0, 1].
#' @param newx `NULL`, or rows to forecast, with the columns of `x`.
#' @param seed The seed of R's generator for the subsamples (the caller's
#'   stream is restored).
#' @param object,x A `xgbst` object (for the methods).
#' @param type For `predict()`: `"response"` (means, probabilities;
#'   for classes a matrix) or `"link"`.
#' @param digits Significant digits printed.
#' @param main Title of the plot.
#' @param ... Not used.
#' @details
#' \section{Estimator}{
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
#' }
#' \section{Algorithm, assumptions and what is not done}{
#' Written in R; a tree costs \eqn{O(\mathrm{depth} \cdot p\, n \log
#' n)}{O(depth p n log n)}. The training loss of each round is kept
#' (`loss`), there is no early stopping on held-out rows: choose `ntree`
#' by cross-validation or a test set. Not done: missing
#' values (XGBoost's default directions), histogram or approximate
#' splits, monotone constraints, case weights, `max_delta_step`.
#' With the same settings, `xgboost(tree_method = "exact")` grows the same
#' kind of trees; its doubled softmax hessian, its default `base_score`
#' and its handling of `colsample` differ, so forecasts agree closely,
#' not exactly.
#' }
#' @return An object of class `xgbst`, a list: `fit` (fitted response:
#'   a vector, or for classes a matrix of probabilities), `class` for
#'   classes, `loss` (training loss per round, starting at round 0),
#'   `f0`, `trees`, `fam`, `lev`, `eta`, `nm`, and with `newx`, `pred`.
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
#'   Boehmke, B. and Greenwell, B. (2020). *Hands-On Machine Learning with
#'   R*. Chapman and Hall/CRC, Boca Raton, ch. 12.
#'   \doi{10.1201/9780367816377}
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 6.
#'   \doi{10.1007/978-3-319-44048-4}
#' @seealso [sgbst()] for gradient boosting as `gbm` does it.
#' @examples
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
  ctl <- list(depth = .cknum(depth, "depth", fn, min = 1, max = 20,
                             whole = TRUE),
              lambda = .cknum(lambda, "lambda", fn, min = 0),
              alpha = .cknum(alpha, "alpha", fn, min = 0),
              gamma = .cknum(gamma, "gamma", fn, min = 0),
              minchild = .cknum(minchild, "minchild", fn, min = 0))
  eta <- r01(eta, "eta")
  ss <- r01(subsample, "subsample")
  cs <- r01(colsample, "colsample")
  ntree <- .cknum(ntree, "ntree", fn, min = 1, whole = TRUE)
  a <- .xgy(y, fam, n, fn)
  K <- ncol(a$Y)
  Fm <- matrix(a$f0, n, K, byrow = TRUE)
  trees <- vector("list", ntree)
  loss <- numeric(ntree + 1L)
  loss[1L] <- .xgloss(Fm, a, fam)
  .clseed(.ckseed(seed, "seed", fn), {
    for (m in seq_len(ntree)) {
      rows <- if (ss < 1) sort(sample.int(n, max(1, round(ss * n)))) else
        seq_len(n)
      cols <- sort(sample.int(ncol(X), max(1, round(cs * ncol(X)))))
      gh <- .xggh(Fm, a, fam)
      trees[[m]] <- lapply(seq_len(K), function(k) {
        .xgtree(X, gh$g[, k], gh$h[, k], rows, cols, ctl)
      })
      for (k in seq_len(K)) {
        Fm[, k] <- Fm[, k] + eta * .xgrun(trees[[m]][[k]], X)
      }
      loss[m + 1L] <- .xgloss(Fm, a, fam)
    }
  })
  o <- list(trees = trees, f0 = a$f0, fam = fam, lev = a$lev, eta = eta,
            nm = xi$nm, xi = xi, loss = loss)
  class(o) <- "xgbst"
  o$fit <- .xgresp(Fm, fam, a$lev)
  if (fam == "multinom") {
    o$class <- factor(a$lev[max.col(o$fit, "first")], a$lev)
  }
  if (!is.null(newx)) o$pred <- predict.xgbst(o, newx)
  o
}

#' the outcome as a matrix Y (n by K; K = 1 except for classes), the
#' starting scores f0 and the class labels
#' @noRd
.xgy <- function(y, fam, n, fn) {
  if (fam == "multinom") {
    cl <- .lrncls(y, n, fn)
    Y <- outer(cl$k, seq_along(cl$lev) - 1L, "==") * 1
    return(list(Y = Y, f0 = log(colMeans(Y)), lev = cl$lev))
  }
  y <- as.numeric(.cknum(y, "y", fn, scalar = FALSE))
  if (length(y) != n) {
    .ckstop(fn, "`y` must have one value per row of `x`, %d", n)
  }
  my <- mean(y)
  f0 <- switch(fam, gaussian = my, binomial = {
    if (!all(y %in% c(0, 1)) || my %in% c(0, 1)) {
      .ckstop(fn, "`y` must be 0 or 1, both present")
    }
    stats::qlogis(my)
  }, poisson = {
    if (any(y < 0) || my == 0) {
      .ckstop(fn, "`y` must be counts from 0, not all 0")
    }
    log(my)
  })
  list(Y = matrix(y, n, 1L), f0 = f0, lev = character(0))
}

#' class probabilities from scores (rows), by the softmax
#' @noRd
.xgsm <- function(Fm) {
  e <- exp(Fm - apply(Fm, 1L, max))
  e / rowSums(e)
}

.xgresp <- function(Fm, fam, lev) {
  switch(fam, gaussian = Fm[, 1L], binomial = stats::plogis(Fm[, 1L]),
         poisson = exp(Fm[, 1L]),
         multinom = {
           P <- .xgsm(Fm)
           dimnames(P) <- list(NULL, lev)
           P
         })
}

#' gradients and hessians (n by K)
#' @noRd
.xggh <- function(Fm, a, fam) {
  Y <- a$Y
  switch(fam,
         gaussian = list(g = Fm - Y, h = Fm * 0 + 1),
         binomial = {
           p <- stats::plogis(Fm)
           list(g = p - Y, h = p * (1 - p))
         },
         poisson = list(g = exp(Fm) - Y, h = exp(Fm)),
         multinom = {
           P <- .xgsm(Fm)
           list(g = P - Y, h = P * (1 - P))
         })
}

#' mean training loss: half squared error, negative log likelihood
#' @noRd
.xgloss <- function(Fm, a, fam) {
  y <- a$Y[, 1L]
  switch(fam, gaussian = mean((y - Fm[, 1L])^2) / 2,
         binomial = {
           f <- Fm[, 1L]
           mean(pmax(f, 0) + log1p(exp(-abs(f))) - y * f)
         },
         poisson = mean(exp(Fm[, 1L]) - y * Fm[, 1L]),
         multinom = {
           mx <- apply(Fm, 1L, max)
           mean(mx + log(rowSums(exp(Fm - mx))) - rowSums(a$Y * Fm))
         })
}

.xgT <- function(G, a) sign(G) * pmax(abs(G) - a, 0)

#' one tree on the rows and columns given: var (0 at a leaf), cut, lft,
#' rgt, val
#' @noRd
.xgtree <- function(X, g, h, rows, cols, ctl) {
  tr <- list(var = integer(0), cut = numeric(0), lft = integer(0),
             rgt = integer(0), val = numeric(0))
  grow <- function(r, dep) {
    k <- length(tr$var) + 1L
    G <- sum(g[r])
    H <- sum(h[r])
    tr$var[k] <<- 0L
    tr$cut[k] <<- 0
    tr$lft[k] <<- tr$rgt[k] <<- 0L
    tr$val[k] <<- -.xgT(G, ctl$alpha) / (H + ctl$lambda)
    if (dep >= ctl$depth || length(r) < 2L) {
      return(k)
    }
    sp <- .xgsplit(X, g, h, r, cols, ctl, G, H)
    if (is.null(sp)) {
      return(k)
    }
    l <- X[r, sp$j] <= sp$c
    tr$var[k] <<- sp$j
    tr$cut[k] <<- sp$c
    kl <- grow(r[l], dep + 1L)
    kr <- grow(r[!l], dep + 1L)
    tr$lft[k] <<- kl
    tr$rgt[k] <<- kr
    k
  }
  grow(rows, 0L)
  tr
}

#' the best split of a node by the exact greedy algorithm, or NULL
#' @noRd
.xgsplit <- function(X, g, h, r, cols, ctl, G, H) {
  sc <- function(G, H) .xgT(G, ctl$alpha)^2 / (H + ctl$lambda)
  base <- sc(G, H)
  best <- NULL
  bg <- 0
  for (j in cols) {
    v <- X[r, j]
    o <- order(v)
    vs <- v[o]
    GL <- cumsum(g[r][o])
    HL <- cumsum(h[r][o])
    m <- length(r)
    # a cut between distinct neighbours only
    i <- which(vs[-m] < vs[-1L])
    if (!length(i)) next
    ok <- HL[i] >= ctl$minchild & (H - HL[i]) >= ctl$minchild
    i <- i[ok]
    if (!length(i)) next
    gain <- (sc(GL[i], HL[i]) + sc(G - GL[i], H - HL[i]) - base) / 2 -
      ctl$gamma
    b <- which.max(gain)
    if (gain[b] > bg + 1e-12) {
      bg <- gain[b]
      best <- list(j = j, c = (vs[i[b]] + vs[i[b] + 1L]) / 2)
    }
  }
  best
}

#' the leaf values a tree gives the rows of X
#' @noRd
.xgrun <- function(tr, X) {
  at <- rep(1L, nrow(X))
  repeat {
    i <- which(tr$var[at] > 0L)
    if (!length(i)) break
    a <- at[i]
    l <- X[cbind(i, tr$var[a])] <= tr$cut[a]
    at[i] <- ifelse(l, tr$lft[a], tr$rgt[a])
  }
  tr$val[at]
}

#' @rdname xgbst
#' @export
predict.xgbst <- function(object, newx, type = c("response", "link"),
                          ...) {
  fn <- "predict.xgbst"
  type <- .ckmarg("type", fn)
  Z <- .lrnnew(newx, object$xi, fn)
  K <- length(object$f0)
  Fm <- matrix(object$f0, nrow(Z), K, byrow = TRUE)
  for (t in object$trees) {
    for (k in seq_len(K)) Fm[, k] <- Fm[, k] + object$eta * .xgrun(t[[k]], Z)
  }
  if (type == "link") {
    return(if (K == 1L) Fm[, 1L] else Fm)
  }
  .xgresp(Fm, object$fam, object$lev)
}

#' @rdname xgbst
#' @export
print.xgbst <- function(x, digits = 4L, ...) {
  cat("Second-order boosting (", x$fam, "): ", length(x$trees),
      " rounds, shrinkage ", format(x$eta), "
", sep = "")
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
