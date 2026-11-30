#' Linear and quadratic discriminant analysis
#'
#' Classifies rows by the Gaussian model of each class: linear
#' discriminant analysis (one covariance matrix shared by the classes) or
#' quadratic (one per class), with posterior class probabilities, the
#' canonical (Fisher) discriminant variates for LDA, and forecasts at new
#' rows. A baseline to compare forests and boosting with (James et al.
#' 2021, ch. 4).
#'
#' @param x The predictors: a numeric matrix (or a data frame of numeric
#'   columns), no missing values.
#' @param y The class of each row: a factor (its levels in their order),
#'   or text, logical or numeric values (sorted).
#' @param type `"lda"` or `"qda"`.
#' @param prior `NULL` for the class shares of `y`, or one probability per
#'   class (by name when named), positive and summing to 1.
#' @param newx `NULL`, or rows to forecast: a matrix with the columns of
#'   `x`.
#' @param object,x A `ldafit` object (for the methods).
#' @param digits Significant digits printed.
#' @param main,col,pal Title, colours and palette of the plot.
#' @param ... Not used.
#' @details
#' \section{Model and estimator}{
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n} in classes \eqn{k = 1, \dots,
#' K}{k = 1, ..., K} with \eqn{n_k} rows; \eqn{X \mid Y = k \sim
#' N_p(\mu_k, \Sigma_k)}{X | Y = k ~ N_p(mu_k, Sigma_k)} and \eqn{P(Y = k) =
#' \pi_k}{P(Y = k) = pi_k}. Estimates: \eqn{\hat\mu_k}{mu_k} the class
#' means; for LDA \eqn{\Sigma_k = \Sigma}{Sigma_k = Sigma} estimated by
#' the pooled
#' \deqn{\hat\Sigma = \frac{1}{n - K} \sum_k \sum_{i : y_i = k} (x_i -
#' \hat\mu_k)(x_i - \hat\mu_k)^\top}{Sigma = (1 / (n - K)) sum_k sum_(i:
#' y_i = k) (x_i - mu_k)(x_i - mu_k)'}
#' and for QDA \eqn{\hat\Sigma_k}{Sigma_k} with divisor \eqn{n_k - 1}{n_k
#' - 1} (as `MASS::lda()` and `MASS::qda()`). The discriminant score is
#' \deqn{\delta_k(x) = \log \pi_k - \tfrac12 \log |\hat\Sigma_k| -
#' \tfrac12 (x - \hat\mu_k)^\top \hat\Sigma_k^{-1} (x - \hat\mu_k)}{delta_k
#' (x) = log pi_k - (1/2) log det Sigma_k - (1/2) (x - mu_k)' Sigma_k^-1
#' (x - mu_k)}
#' and the posterior \eqn{P(Y = k \mid x) = e^{\delta_k(x)} / \sum_l
#' e^{\delta_l(x)}}{P(Y = k | x) = exp(delta_k(x)) / sum_l
#' exp(delta_l(x))}, computed after subtracting the largest score. The
#' forecast class is the one of largest posterior (the first among ties).
#' }
#' \section{Canonical variates (LDA)}{
#' With \eqn{\hat\Sigma_B = \sum_k n_k (\hat\mu_k - \bar x)(\hat\mu_k -
#' \bar x)^\top / (K - 1)}{Sigma_B = sum_k n_k (mu_k - xbar)(mu_k -
#' xbar)' / (K - 1)}, the discriminant directions \eqn{a_1, a_2, \dots}{a_1,
#' a_2, ...} are the eigenvectors of \eqn{\hat\Sigma^{-1}
#' \hat\Sigma_B}{Sigma^-1 Sigma_B}, scaled to \eqn{a^\top \hat\Sigma a =
#' 1}{a' Sigma a = 1}, by decreasing eigenvalue, at most \eqn{\min(p, K -
#' 1)}{min(p, K - 1)} of them; `scores` are \eqn{(x_i - \bar x)^\top
#' a_j}{(x_i - xbar)' a_j}. Their signs are arbitrary (here the first
#' nonzero element of each is positive) and `MASS::lda()` scales the same
#' way.
#' }
#' \section{Algorithm, assumptions and failure cases}{
#' Covariances by cross-products, inverses and determinants by the
#' Cholesky factor (\eqn{O(n p^2 + K p^3)}{O(n p^2 + K p^3)}). A
#' covariance matrix that is not positive definite (collinear or constant
#' columns, or for QDA a class with no more rows than columns; in
#' numbers, a column whose \eqn{R^2}{R^2} on the columns before it
#' exceeds \eqn{1 - 10^{-12}}{1 - 1e-12}) is refused:
#' regularised discriminant analysis is not done. The Gaussian model is
#' an assumption: the posterior probabilities are only as good as it is;
#' the forecasts on the rows of `x` are in-sample (resubstitution), so
#' their error is optimistic.
#' }
#' @return An object of class `ldafit`, a list: `type`; `lev`, the
#'   classes; `prior`; `means`, a matrix (classes by columns); `cov`, the
#'   pooled covariance (LDA) or a list of one per class (QDA); `post`, the
#'   posterior probabilities of the rows of `x`; `class`, their forecasts
#'   (a factor); `conf`, the table of classes and forecasts; for LDA
#'   `scaling` (the directions, columns), `scores` and `eig` (the
#'   eigenvalues); `act`, the class of each row (from 1); `ch`, `nm` and
#'   `xi`, the parts `predict()` uses; with `newx`,
#'   `ppost` and `pred`. `predict()` returns a list of `class` and
#'   `post` at `newx`; `print()` and `plot()` (LDA: the first two
#'   canonical variates by class, or the histogram of the first when
#'   there is one; QDA: the posterior of the forecast class by class)
#'   return the object invisibly.
#' @references
#'   James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An
#'   Introduction to Statistical Learning with Applications in R*, 2nd ed.
#'   Springer, New York, sec. 4.4. \doi{10.1007/978-1-0716-1418-1}
#'
#'   Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of
#'   Statistical Learning*, 2nd ed. Springer, New York, sec. 4.3.
#'   \doi{10.1007/978-0-387-84858-7}
#'
#'   Fisher, R. A. (1936). The use of multiple measurements in taxonomic
#'   problems. *Annals of Eugenics*, 7(2), 179-188.
#'   \doi{10.1111/j.1469-1809.1936.tb02137.x}
#' @seealso [knnfit()], [nbfit()], [lgtreg()], [rfcls()].
#' @examples
#' set.seed(1)
#' x <- cbind(a = rnorm(150), b = rnorm(150))
#' y <- factor(ifelse(x[, 1] + x[, 2] + rnorm(150) > 0, "yes", "no"))
#' f <- ldafit(x, y)
#' f
#' predict(f, cbind(a = c(-1, 1), b = 0))$post
#' ldafit(x, y, "qda")$conf
#' @export
ldafit <- function(x, y, type = c("lda", "qda"), prior = NULL,
                   newx = NULL) {
  fn <- "ldafit"
  type <- .ckmarg("type", fn)
  xi <- .lrnx(x, fn, cat = FALSE)
  X <- xi$x
  n <- nrow(X)
  p <- ncol(X)
  cl <- .lrncls(y, n, fn)
  K <- length(cl$lev)
  nk <- tabulate(cl$k + 1L, K)
  pr <- if (is.null(prior)) nk / n else .ldapri(prior, cl$lev, fn)
  M <- rowsum(X, cl$k) / nk
  dimnames(M) <- list(cl$lev, xi$nm)
  R <- X - M[cl$k + 1L, , drop = FALSE]
  if (type == "lda") {
    if (n <= K) .ckstop(fn, "`x` needs more rows than classes")
    S <- crossprod(R) / (n - K)
    cv <- list(.ldachol(S, xi$nm, fn))[rep(1L, K)]
  } else {
    cv <- lapply(seq_len(K), function(k) {
      if (nk[k] <= p) {
        .ckstop(fn, "class %s has %d rows, no more than the %d columns",
                cl$lev[k], nk[k], p)
      }
      Rk <- R[cl$k == k - 1L, , drop = FALSE]
      .ldachol(crossprod(Rk) / (nk[k] - 1), xi$nm, fn)
    })
  }
  o <- list(type = type, lev = cl$lev, prior = stats::setNames(pr, cl$lev),
            means = M, nm = xi$nm, ch = cv, xi = xi)
  o$cov <- if (type == "lda") crossprod(cv[[1L]]) else {
    stats::setNames(lapply(cv, crossprod), cl$lev)
  }
  if (type == "lda") o$cov <- .ldanm(o$cov, xi$nm) else {
    o$cov <- lapply(o$cov, .ldanm, nm = xi$nm)
  }
  o$post <- .ldapost(o, X)
  o$class <- factor(cl$lev[max.col(o$post, "first")], cl$lev)
  o$act <- cl$k + 1L
  o$conf <- table(actual = factor(cl$lev[cl$k + 1L], cl$lev),
                  forecast = o$class)
  if (type == "lda") o <- .ldacan(o, X, nk, cl)
  if (!is.null(newx)) {
    nx <- .lrnnew(newx, xi, fn)
    o$ppost <- .ldapost(o, nx)
    o$pred <- factor(cl$lev[max.col(o$ppost, "first")], cl$lev)
  }
  class(o) <- "ldafit"
  o
}

#' a covariance matrix: its upper Cholesky factor, or a refusal
#' @noRd
.ldachol <- function(S, nm, fn) {
  ch <- suppressWarnings(tryCatch(chol(S), error = function(e) NULL))
  # diag(ch)_j / sd_j = sqrt(1 - R^2) of column j on the ones before it
  if (any(diag(S) <= 0) || is.null(ch) ||
        min(diag(ch) / sqrt(diag(S))) < 1e-6) {
    .ckstop(fn, paste("the covariance matrix is not positive definite:",
                      "collinear or constant columns of `x`"))
  }
  ch
}

.ldanm <- function(S, nm) {
  dimnames(S) <- list(nm, nm)
  S
}

#' one prior probability per class
#' @noRd
.ldapri <- function(prior, lev, fn) {
  pr <- .lrnbylev(prior, lev, "prior", fn)
  if (any(pr <= 0) || abs(sum(pr) - 1) > 1e-8) {
    .ckstop(fn, "`prior` must be positive and sum to 1")
  }
  pr
}

#' posterior probabilities at the rows of X (log-sum-exp)
#' @noRd
.ldapost <- function(o, X) {
  K <- length(o$lev)
  d <- vapply(seq_len(K), function(k) {
    ch <- o$ch[[k]]
    z <- backsolve(ch, t(X) - o$means[k, ], transpose = TRUE)
    log(o$prior[[k]]) - sum(log(diag(ch))) - colSums(z^2) / 2
  }, numeric(nrow(X)))
  d <- matrix(d, nrow(X), K)
  e <- exp(d - apply(d, 1L, max))
  P <- e / rowSums(e)
  dimnames(P) <- list(NULL, o$lev)
  P
}

#' canonical variates of LDA
#' @noRd
.ldacan <- function(o, X, nk, cl) {
  K <- length(o$lev)
  xb <- colMeans(X)
  D <- sweep(o$means, 2L, xb)
  SB <- crossprod(D * sqrt(nk)) / (K - 1)
  ch <- o$ch[[1L]]
  # Sigma^-1 SB = solve(R) solve(R') SB: symmetric form R'^-1 SB R^-1
  A <- backsolve(ch, t(backsolve(ch, SB, transpose = TRUE)),
                 transpose = TRUE)
  e <- eigen((A + t(A)) / 2, symmetric = TRUE)
  q <- min(ncol(X), K - 1L)
  V <- backsolve(ch, e$vectors[, seq_len(q), drop = FALSE])
  for (j in seq_len(q)) {
    f <- V[which(abs(V[, j]) > 0)[1L], j]
    if (f < 0) V[, j] <- -V[, j]
  }
  dimnames(V) <- list(o$nm, paste0("LD", seq_len(q)))
  o$scaling <- V
  o$scores <- sweep(X, 2L, xb) %*% V
  o$eig <- e$values[seq_len(q)]
  o
}

#' @rdname ldafit
#' @export
predict.ldafit <- function(object, newx, ...) {
  nx <- .lrnnew(newx, object$xi, "predict.ldafit")
  P <- .ldapost(object, nx)
  list(class = factor(object$lev[max.col(P, "first")], object$lev),
       post = P)
}

#' @rdname ldafit
#' @export
print.ldafit <- function(x, digits = 4L, ...) {
  cat(if (x$type == "lda") "Linear" else "Quadratic",
      "discriminant analysis:", length(x$lev), "classes,", length(x$nm),
      "columns\nPriors:\n")
  print(x$prior, digits = digits)
  cat("Class means:\n")
  print(x$means, digits = digits)
  cat("Resubstitution error:",
      format(1 - sum(diag(x$conf)) / sum(x$conf), digits = digits), "\n")
  print(x$conf)
  invisible(x)
}

#' @rdname ldafit
#' @export
plot.ldafit <- function(x, main = NULL, col = NULL, pal = NULL, ...) {
  .pck(x, "ldafit", c("post", "class"))
  K <- length(x$lev)
  cl <- .pcols(K, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  k <- x$act
  if (x$type == "lda" && ncol(x$scores) >= 2L) {
    .pfrm(range(x$scores[, 1L]), range(x$scores[, 2L]),
          .pmain(main, "Canonical discriminant variates"), "LD1", "LD2")
    graphics::points(x$scores[, 1L], x$scores[, 2L], col = cl[k],
                     pch = .ppch(k))
    .pkey("topright", x$lev, cl, pch = .ppch(seq_len(K)))
    return(invisible(x))
  }
  v <- if (x$type == "lda") x$scores[, 1L] else apply(x$post, 1L, max)
  .pgrp(seq_along(v), v, x$lev[k],
        .pmain(main, if (x$type == "lda") "First discriminant variate" else
          "Posterior of the forecast class"), "Row",
        if (x$type == "lda") "LD1" else "Posterior", col = col, pal = pal)
  invisible(x)
}
