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
#'   columns; `mdl`, the kept model (format "crimlab model", kind "nbfit":
#'   `ncat`, `prior`, `tab` (the tables side by side, two columns per
#'   numeric column), `lev`, `xlev`), from which `predict()`, [lrprd()],
#'   the command line and Python forecast by the same kernel.
#'   `predict()` returns a list of `class` and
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
  lev <- cl$lev
  K <- length(lev)
  a <- .cknum(laplace, "laplace", fn, min = 0)
  nk <- tabulate(cl$k + 1L, K)
  if (any(nk < 2L)) {
    .ckstop(fn, "class %s has one row", lev[nk < 2L][1L])
  }
  pr <- if (is.null(prior)) nk / n else .ldapri(prior, lev, fn)
  for (j in which(xi$ncat == 0L)) {
    flat <- tapply(X[, j], cl$k, function(e) all(e == e[1L]))
    if (any(flat)) {
      .ckstop(fn, "column `%s` is constant in class %s", xi$nm[j],
              lev[flat][1L])
    }
  }
  nx <- if (!is.null(newx)) .nbnew(xi, newx, fn)
  r <- .l2k(fn, list(x = X, ncat = xi$ncat, y = cl$k, laplace = a,
                     prior = pr, newx = nx))
  o <- list(lev = lev, prior = stats::setNames(r$prior, lev),
            tab = .nbtab(r$tab, xi, lev), xi = xi)
  o$post <- .l2pm(r$post, lev)
  o$class <- .l2fac(r$class, lev)
  o$conf <- table(actual = factor(lev[cl$k + 1L], lev), forecast = o$class)
  if (!is.null(nx)) {
    o$ppost <- .l2pm(r$ppost, lev)
    o$pred <- .l2fac(r$pred, lev)
  }
  o$mdl <- .l2nm(r$mdl, xi$nm, lev)
  o$mdl$xlev <- lapply(xi$lev, function(l) if (is.null(l)) character(0) else l)
  class(o) <- "nbfit"
  o
}

#' the kernel's table (classes by the columns' blocks) as one matrix per
#' column of x
#' @noRd
.nbtab <- function(tb, xi, lev) {
  w <- ifelse(xi$ncat > 0L, xi$ncat, 2L)
  off <- c(0L, cumsum(w))
  tab <- lapply(seq_along(w), function(j) {
    m <- tb[, off[j] + seq_len(w[j]), drop = FALSE]
    dimnames(m) <- list(lev, if (xi$ncat[j] > 0L) xi$lev[[j]] else
      c("mean", "sd"))
    m
  })
  names(tab) <- xi$nm
  tab
}

#' rows to forecast, coded, with a category unseen in `x` refused
#' @noRd
.nbnew <- function(xi, newx, fn) {
  Z <- .lrnnew(newx, xi, fn)
  bad <- which(colSums(Z < 0 & rep(xi$ncat > 0L, each = nrow(Z))) > 0)
  if (length(bad)) {
    .ckstop(fn, "column `%s` of `newx` holds a category not seen in `x`",
            xi$nm[bad[1L]])
  }
  Z
}

#' @rdname nbfit
#' @export
predict.nbfit <- function(object, newx, ...) {
  Z <- .nbnew(object$xi, newx, "predict.nbfit")
  r <- .l2k("nbfit", list(mdl = object$mdl, newx = Z))
  list(class = .l2fac(r$class, object$lev),
       post = .l2pm(r$post, object$lev))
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
