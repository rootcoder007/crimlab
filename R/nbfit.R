#' Naive Bayes classifier
#'
#' Classifies rows by Bayes' rule under the assumption that the
#' predictors are independent within each class: a normal density per
#' class for a numeric column, class-conditional shares (with optional
#' Laplace smoothing) for a categorical one. A baseline for forests and
#' boosting (James et al. 2021, sec. 4.4.4).
#'
#' @param x The predictors: a numeric matrix or a data frame (numeric
#'   columns, and factor, text or logical columns as categories), no
#'   missing values.
#' @param y The class of each row: a factor, or text, logical or numeric
#'   values.
#' @param laplace The pseudo-count \eqn{a} added to every category count:
#'   one number from 0.
#' @param prior `NULL` for the class shares of `y`, or one probability per
#'   class, positive and summing to 1.
#' @param newx `NULL`, or rows to forecast, with the columns of `x`.
#' @param object A `nbfit` object.
#' @param digits Significant digits printed.
#' @param ... Not used.
#' @details
#' \section{Estimator}{
#' For classes \eqn{k} with \eqn{n_k} rows and prior \eqn{\pi_k}{pi_k}:
#' \deqn{\log P(Y = k \mid x) = \mathrm{const} + \log \pi_k + \sum_j \log
#' f_{kj}(x_j)}{log P(Y = k | x) = const + log pi_k + sum_j log f_kj(x_j)}
#' with, for a numeric column, \eqn{f_{kj}}{f_kj} the normal density of
#' mean \eqn{\bar x_{kj}}{xbar_kj} and standard deviation \eqn{s_{kj}}{s_kj}
#' (divisor \eqn{n_k - 1}{n_k - 1}), and for a column of \eqn{L}
#' categories \eqn{f_{kj}(l) = (n_{kjl} + a) / (n_k + L a)}{f_kj(l) =
#' (n_kjl + a) / (n_k + L a)}, \eqn{n_{kjl}}{n_kjl} the rows of class
#' \eqn{k} in category \eqn{l}. The posterior is normalised after
#' subtracting the largest log score; the forecast is the class of
#' largest posterior (the first among ties). These are the estimates of
#' `e1071::naiveBayes()`, which, unlike this function, replaces
#' densities below 0.001 by 0.001.
#' }
#' \section{Assumptions and failure cases}{
#' Independence of the columns within classes rarely holds; the class
#' forecasts are often good all the same, the probabilities are usually
#' too extreme (recalibrate them with [rcalib()]). A numeric column that
#' is constant within a class (\eqn{s_{kj} = 0}{s_kj = 0}) or a class
#' with one row is refused, naming them; with `laplace = 0` a category
#' unseen in a class gives that class probability 0. A category of
#' `newx` not seen in `x` is refused.
#' }
#' @return An object of class `nbfit`, a list: `lev`, `prior`; `tab`, one
#'   element per column: a matrix of class means and standard deviations
#'   (numeric) or of the probabilities \eqn{f_{kj}(l)}{f_kj(l)} (classes
#'   by categories); `post` and `class`, the in-sample posteriors and
#'   forecasts; `conf`; with `newx`, `ppost` and `pred`; `xi`, the
#'   columns, for `predict()`. `predict()` returns a list of `class` and
#'   `post`; `print()` returns the object invisibly.
#' @references
#'   James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An
#'   Introduction to Statistical Learning with Applications in R*, 2nd ed.
#'   Springer, New York, sec. 4.4.4. \doi{10.1007/978-1-0716-1418-1}
#'
#'   Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of
#'   Statistical Learning*, 2nd ed. Springer, New York, sec. 6.6.3.
#'   \doi{10.1007/978-0-387-84858-7}
#' @seealso [ldafit()], [knnfit()], [rcalib()].
#' @examples
#' set.seed(1)
#' x <- data.frame(age = rnorm(200, 30, 8),
#'                 prior = factor(sample(c("none", "some"), 200, TRUE)))
#' y <- factor(ifelse(x$age < 28 & x$prior == "some", "fail", "none"))
#' f <- nbfit(x, y, laplace = 1)
#' f
#' predict(f, data.frame(age = 22, prior = factor("some")))$post
#' @export
nbfit <- function(x, y, laplace = 0, prior = NULL, newx = NULL) {
  fn <- "nbfit"
  xi <- .lrnx(x, fn)
  X <- xi$x
  n <- nrow(X)
  cl <- .lrncls(y, n, fn)
  K <- length(cl$lev)
  a <- .cknum(laplace, "laplace", fn, min = 0)
  nk <- tabulate(cl$k + 1L, K)
  if (any(nk < 2L)) {
    .ckstop(fn, "class %s has one row", cl$lev[nk < 2L][1L])
  }
  pr <- if (is.null(prior)) nk / n else .ldapri(prior, cl$lev, fn)
  tab <- lapply(seq_len(ncol(X)), function(j) {
    v <- X[, j]
    L <- xi$ncat[j]
    if (L == 0L) {
      m <- tapply(v, cl$k, mean)
      s <- tapply(v, cl$k, stats::sd)
      if (any(s <= 0)) {
        .ckstop(fn, "column `%s` is constant in class %s", xi$nm[j],
                cl$lev[s <= 0][1L])
      }
      return(matrix(c(m, s), K, 2L, dimnames = list(cl$lev, c("mean", "sd"))))
    }
    ct <- table(factor(cl$k, 0:(K - 1L)), factor(v, 0:(L - 1L)))
    f <- (ct + a) / (nk + L * a)
    matrix(f, K, L, dimnames = list(cl$lev, xi$lev[[j]]))
  })
  names(tab) <- xi$nm
  o <- list(lev = cl$lev, prior = stats::setNames(pr, cl$lev), tab = tab,
            xi = xi)
  o$post <- .nbpost(o, X)
  o$class <- factor(cl$lev[max.col(o$post, "first")], cl$lev)
  o$conf <- table(actual = factor(cl$lev[cl$k + 1L], cl$lev),
                  forecast = o$class)
  if (!is.null(newx)) {
    p <- predict.nbfit(o, newx)
    o$ppost <- p$post
    o$pred <- p$class
  }
  class(o) <- "nbfit"
  o
}

#' posteriors at the coded rows X (log-sum-exp; NA where every class has
#' probability 0)
#' @noRd
.nbpost <- function(o, X) {
  K <- length(o$lev)
  d <- matrix(log(o$prior), nrow(X), K, byrow = TRUE)
  for (j in seq_along(o$tab)) {
    tb <- o$tab[[j]]
    if (o$xi$ncat[j] == 0L) {
      for (k in seq_len(K)) {
        d[, k] <- d[, k] +
          stats::dnorm(X[, j], tb[k, 1L], tb[k, 2L], log = TRUE)
      }
    } else {
      d <- d + t(log(tb[, X[, j] + 1L, drop = FALSE]))
    }
  }
  mx <- apply(d, 1L, max)
  e <- exp(d - mx)
  P <- e / rowSums(e)
  P[!is.finite(mx), ] <- NA
  dimnames(P) <- list(NULL, o$lev)
  P
}

#' @rdname nbfit
#' @export
predict.nbfit <- function(object, newx, ...) {
  fn <- "predict.nbfit"
  Z <- .lrnnew(newx, object$xi, fn)
  bad <- which(colSums(Z < 0 & rep(object$xi$ncat > 0L, each = nrow(Z))) > 0)
  if (length(bad)) {
    .ckstop(fn, "column `%s` of `newx` holds a category not seen in `x`",
            object$xi$nm[bad[1L]])
  }
  P <- .nbpost(object, Z)
  list(class = factor(object$lev[max.col(P, "first")], object$lev),
       post = P)
}

#' @rdname nbfit
#' @export
print.nbfit <- function(x, digits = 4L, ...) {
  cat("Naive Bayes:", length(x$lev), "classes,", length(x$tab),
      "columns\nPriors:\n")
  print(x$prior, digits = digits)
  cat("In-sample error:",
      format(1 - sum(diag(x$conf)) / sum(x$conf), digits = digits), "\n")
  print(x$conf)
  invisible(x)
}
