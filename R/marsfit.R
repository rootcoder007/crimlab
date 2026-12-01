# marsfit(): multivariate adaptive regression splines.

#' Multivariate adaptive regression splines (MARS)
#'
#' Fits a numeric response by a sum of products of hinge functions chosen
#' from the data (Friedman 1991; Berk 2016, ch. 3): a piecewise-linear
#' regression whose knots, variables and (with `degree > 1`) interactions
#' are found by a forward search and pruned by generalised
#' cross-validation. A smooth relative of the regression tree.
#'
#' @section Model:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n}, \eqn{x_i \in R^p}{x_i in R^p},
#' \eqn{y_i}. A hinge is
#' \eqn{h(x) = \max(0, s(x_v - t))}{h(x) = max(0, s (x_v - t))}, \eqn{s
#' = \pm 1}{s = +1 or -1}; a term \eqn{B_m} is the intercept or a product
#' of hinges in distinct variables (at most `degree` of them); the fit is
#' \eqn{\hat f(x) = \sum_{m \in S} \hat\beta_m B_m(x)}{f(x) = sum_{m in
#' S} beta_m B_m(x)} with least-squares \eqn{\hat\beta}{beta}.
#'
#' @section Algorithm:
#' Forward pass (Friedman 1991, Algorithm 2): from \eqn{\{1\}}{{1}},
#' repeatedly add the pair \eqn{B_m(x)\max(0, x_v - t)}{B_m(x) max(0, x_v
#' - t)} and \eqn{B_m(x)\max(0, t - x_v)}{B_m(x) max(0, t - x_v)} over
#' parents \eqn{B_m} of fewer than `degree` factors, variables \eqn{v}
#' not in \eqn{B_m} and knots \eqn{t} among the distinct values of
#' \eqn{x_v} where \eqn{B_m > 0} (the largest left out; when more than
#' `nknot` remain, `nknot` of them evenly spaced in rank, the first and
#' last included) that lowers the residual sum of squares most; a
#' member of the pair that is a linear combination of the current terms
#' is not added. Each candidate is scored exactly, by the projection of
#' the residual on the pair orthogonalised against the current terms
#' (Gram-Schmidt, twice): \eqn{O(n M)} per candidate. Stop at `nk` terms,
#' or when the best fall in RSS is below `thresh` times the current RSS.
#' Backward pass: from the \eqn{M} forward terms, remove one at a time
#' (never the intercept) the term whose removal raises the RSS least
#' (each subset refitted by least squares); among the \eqn{M} nested
#' subsets keep the one of least
#' \deqn{GCV = \frac{RSS/n}{(1 - C/n)^2}, \quad C = |S| + d \frac{|S| -
#'   1}{2},}{GCV = (RSS / n) / (1 - C / n)^2, C = |S| + d (|S| - 1) / 2,}
#' \eqn{d} = `penalty` (default 2 for `degree = 1`, else 3), the
#' criterion of Friedman (1991) as 'earth' computes it. Nothing random.
#'
#' @section Relation to earth and what is not done:
#' `earth::earth(x, y, degree =, nk =, thresh =, penalty =, pmethod =
#' "backward")` runs the same search, but with Friedman's fast updating,
#' minimum spans between knots (`minspan`, `endspan`) and its own knot
#' set, so knots and terms can differ slightly; on a hinge-shaped test
#' function both find the same variables and knots near the true one,
#' this RSS no larger (tested). No standard errors (Berk: they ignore the
#' search), no generalised (logistic) MARS, no linear-only predictors, no
#' variable importance; categorical columns must be coded as numbers.
#' Time of the forward pass about \eqn{O(nk^3 \, p \, nknot \, n)}{O(nk^3
#' p nknot n)}.
#'
#' @param x The predictors: a numeric matrix or data frame, no missing
#'   values. For `print()`, a `marsfit` object.
#' @inheritParams adlas
#' @param degree The most factors in a term (1, the default: additive).
#' @param nk `NULL` (\eqn{\min(200, \max(20, 2p)) + 1}{min(200, max(20, 2
#'   p)) + 1}, as 'earth'), or the most terms of the forward pass, from 3.
#' @param nknot The most knots tried per variable and parent. Default 50.
#' @param thresh The forward pass stops when the best fall in RSS is
#'   below `thresh` times the RSS: from 0 to 1. Default 0.001.
#' @param penalty `NULL`, or \eqn{d} of the GCV, from 0.
#' @param newx `NULL`, or rows at which to predict.
#' @param object A `marsfit` object.
#' @return An object of class `marsfit`, a list: `coef` (named by the
#'   terms); `terms`, a data frame of the hinges of the kept terms
#'   (`term`, `var`, `knot`, `sign`); `fit`; `pred` (or `NULL`); `rss`;
#'   `gcv`; `rsq`; `nfwd`, the terms of the forward pass; `path`, a data
#'   frame (`size`, `rss`, `gcv`) of the backward pass; `nm`. `predict()`
#'   returns \eqn{\hat f}{f} at `newx`; `print()` its argument invisibly.
#' @references
#'   Friedman, J. H. (1991). Multivariate adaptive regression splines.
#'   *The Annals of Statistics*, 19(1), 1-67.
#'   \doi{10.1214/aos/1176347963}
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 3, pp. 129-186.
#'   \doi{10.1007/978-3-319-44048-4}
#' @seealso [cartr()], [rspfit()], [gamfit()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' x <- cbind(age = runif(150, 15, 60), prior = rpois(150, 3))
#' y <- 2 * pmax(30 - x[, 1], 0) / 10 + 0.5 * x[, 2] + rnorm(150, sd = 0.5)
#' f <- marsfit(x, y)
#' f
#' predict(f, cbind(c(20, 40), c(1, 5)))
#' @export
marsfit <- function(x, y, degree = 1, nk = NULL, nknot = 50, thresh = 0.001,
                    penalty = NULL, newx = NULL) {
  fn <- "marsfit"
  x <- as.matrix(if (is.data.frame(x)) as.matrix(x) else x)
  if (!is.numeric(x)) .ckstop(fn, "`x` must be numeric")
  if (is.null(nk)) nk <- min(200, max(20, 2 * ncol(x))) + 1
  if (!is.null(newx)) {
    # note: the shape as given: the kernel refuses a wrong column count
    newx <- as.matrix(newx)
    newx <- matrix(as.numeric(newx), nrow(newx))
  }
  r <- .sv(fn, list(x = x, y = y, degree = degree, nk = nk, nknot = nknot,
                    thresh = thresh, penalty = penalty, newx = newx))
  nm <- colnames(x)
  if (is.null(nm)) nm <- paste0("x", seq_len(ncol(x)))
  tm <- data.frame(term = r$tid, var = nm[r$var], knot = r$knot,
                   sign = r$sign, stringsAsFactors = FALSE)
  lab <- vapply(seq_along(r$coef), function(k) {
    h <- tm[tm$term == k, , drop = FALSE]
    if (!nrow(h)) return("(Intercept)")
    paste(ifelse(h$sign > 0, sprintf("h(%s-%.6g)", h$var, h$knot),
                 sprintf("h(%.6g-%s)", h$knot, h$var)), collapse = "*")
  }, "")
  o <- list(coef = stats::setNames(r$coef, lab), terms = tm, fit = r$fit,
            pred = if (!is.null(newx)) r$pred, rss = r$rss, gcv = r$gcv,
            rsq = r$rsq, nfwd = r$nfwd,
            path = data.frame(size = r$path$size, rss = r$path$rss,
                              gcv = r$path$gcv), nm = nm, vi = r$var)
  class(o) <- fn
  o
}

#' @rdname marsfit
#' @export
predict.marsfit <- function(object, newx, ...) {
  z <- matrix(as.numeric(as.matrix(newx)), ncol = length(object$nm))
  tm <- object$terms
  B <- matrix(1, nrow(z), length(object$coef))
  for (q in seq_len(nrow(tm))) {
    k <- tm$term[q]
    B[, k] <- B[, k] * pmax(0, tm$sign[q] * (z[, object$vi[q]] - tm$knot[q]))
  }
  drop(B %*% object$coef)
}

#' @rdname marsfit
#' @export
print.marsfit <- function(x, ...) {
  cat("MARS: ", length(x$coef), " of ", x$nfwd, " terms kept; GCV ",
      format(x$gcv, digits = 4), ", R-squared ", format(x$rsq, digits = 4),
      "\n", sep = "")
  print(x$coef, digits = 4)
  invisible(x)
}
