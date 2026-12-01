# ssinf(): inference after model selection by sample splitting.

#' Inference after model selection by sample splitting
#'
#' Chooses predictors by forward stepwise least squares on one random
#' part of the data and tests and estimates the chosen model on the other
#' part (Berk 2016, ch. 2). Intervals and tests computed on the same
#' data that chose the model are not valid: they ignore the search, and
#' are too narrow and too often significant. On held-out rows they keep
#' their stated level for the coefficients of the chosen model, because
#' those rows took no part in choosing it. The naive intervals (the
#' chosen model refitted on all rows) are returned beside them for comparison.
#'
#' @section Setting and procedure:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n}, predictors \eqn{x_{ij}}, \eqn{j =
#' 1, \dots,
#' p}{j = 1, ..., p}, response \eqn{y_i}. A random set \eqn{A} of \eqn{n_A =
#' \lfloor
#' frac \cdot n + 1/2 \rfloor}{n_A = floor(frac n + 1/2)} rows (the first
#' \eqn{n_A} of the order `sample.int(n)` draws after `set.seed(seed)`,
#' R's default generator; [tvtspl()] draws the same) selects, the other
#' \eqn{n_B = n - n_A}{n_B = n - n_A} rows \eqn{B} infer.
#'
#' Selection on \eqn{A}: start from the intercept; at each step add the
#' predictor that most reduces the residual sum of squares, and keep it
#' when it lowers
#' \deqn{C(M) = n_A \log(RSS_A(M)/n_A) + k \, |M|,}{C(M) = n_A
#'   log(RSS_A(M) / n_A) + k |M|,}
#' \eqn{|M|} the coefficients (intercept included), \eqn{k = 2} (AIC) or
#' \eqn{\log n_A}{log n_A} (BIC) (`extractAIC()` of R's `lm`); stop
#' otherwise, or after `maxp` predictors.
#'
#' Inference on \eqn{B}: with \eqn{X_B} the intercept and the chosen
#' columns at the rows of \eqn{B} (\eqn{q} columns),
#' \eqn{\hat\beta = (X_B'X_B)^{-1}X_B'y_B}{beta = (X_B'X_B)^-1 X_B'y_B},
#' \eqn{\hat\sigma^2 = RSS_B/(n_B - q)}{sigma^2 = RSS_B / (n_B - q)},
#' \eqn{se_j = \hat\sigma \sqrt{[(X_B'X_B)^{-1}]_{jj}}}{se_j = sigma
#' sqrt([(X_B'X_B)^-1]_jj)}, the interval \eqn{\hat\beta_j \pm
#' t_{n_B - q, (1+level)/2} \, se_j}{beta_j +/- t_{n_B-q,(1+level)/2}
#' se_j} and the two-sided p-value of \eqn{H_0: \beta_j = 0}{H0: beta_j =
#' 0} from \eqn{t = \hat\beta_j/se_j}{t = beta_j / se_j} on \eqn{n_B - q}
#' degrees of freedom. Exact under a normal linear model for \eqn{y} given
#' the chosen columns; otherwise (Berk's view) they are intervals for the
#' best linear approximation within the chosen columns, valid in large
#' samples only with a sandwich variance, which is not done here.
#'
#' @section Assumptions and what is not done:
#' The guarantee is conditional on the model chosen on \eqn{A} and holds
#' because \eqn{A} and \eqn{B} are independent: rows that are not
#' independent (repeat offenders) must be split by person beforehand. The
#' price is half the data for each task, and another split gives another
#' model. The simultaneous intervals of Berk, Brown, Buja, Zhang and Zhao
#' (2013, PoSI), valid for any selection on all the data, and the exact
#' conditional (selective) inference of Lee, Sun, Sun and Taylor (2016)
#' are not computed: the help of their R packages (`PoSI`,
#' `selectiveInference`) describes them. Numeric predictors, no missing
#' values; ties in the reduction go to the first column.
#'
#' @param x The predictors: a numeric matrix or data frame, no missing
#'   values. For `print()`, an `ssinf` object.
#' @inheritParams adlas
#' @param frac The share of the rows that selects: from 0 to 1, leaving at
#'   least 3 rows on each side (default 0.5).
#' @param crit `"aic"` or `"bic"` (default `"aic"`).
#' @param maxp `NULL` (the default: \eqn{\min(p, n_A - 2, n_B - 2)}{min(p,
#'   n_A - 2, n_B - 2)}), or the most predictors to choose: one whole
#'   number from 0, capped at that bound.
#' @inheritParams rspfit
#' @param seed The seed of the split: one whole number from 0 to
#'   2147483647 (default 1).
#' @return An object of class `ssinf`, a list: `sel`, the chosen columns
#'   in the order they entered (names when `x` has them); `crit`, \eqn{C}
#'   after each step (the first for the intercept alone); `split` and
#'   `naive`, data frames (`est`, `se`, `t`, `p`, `lo`, `hi`) for the
#'   intercept and the chosen columns, on \eqn{B} and on all rows, with
#'   their degrees of freedom in attribute `df`; `rowsa`, the rows of
#'   \eqn{A}; `level`. `print()` returns its argument invisibly.
#' @references
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
#'   \doi{10.1007/978-3-319-44048-4}
#'
#'   Berk, R., Brown, L., Buja, A., Zhang, K. and Zhao, L. (2013). Valid
#'   post-selection inference. *The Annals of Statistics*, 41(2),
#'   802-837. \doi{10.1214/12-AOS1077}
#'
#'   Lee, J. D., Sun, D. L., Sun, Y. and Taylor, J. E. (2016). Exact
#'   post-selection inference, with application to the lasso. *The
#'   Annals of Statistics*, 44(3), 907-927. \doi{10.1214/15-AOS1371}
#' @seealso [tvtspl()], [enpath()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(11)
#' x <- matrix(rnorm(300), 60, dimnames = list(NULL, paste0("v", 1:5)))
#' y <- 1 + 2 * x[, 2] - x[, 4] + rnorm(60)
#' s <- ssinf(x, y, seed = 3)
#' s
#' @export
ssinf <- function(x, y, frac = 0.5, crit = c("aic", "bic"), maxp = NULL,
                  level = 0.95, seed = 1) {
  fn <- "ssinf"
  x <- if (is.data.frame(x)) as.matrix(x) else as.matrix(x)
  if (!is.numeric(x)) .ckstop(fn, "`x` must be numeric")
  crit <- .ckmarg("crit", fn)
  seed <- .cknum(seed, "seed", fn, min = 0, max = 2147483647, whole = TRUE)
  r <- .sv(fn, list(x = x, y = y, frac = frac, crit = crit, maxp = maxp,
                    level = level, seed = seed))
  nm <- colnames(x)
  if (is.null(nm)) nm <- paste0("x", seq_len(ncol(x)))
  sel <- as.integer(r$sel)
  tb <- function(t) {
    d <- data.frame(est = t$est, se = t$se, t = t$t, p = t$p, lo = t$lo,
                    hi = t$hi, row.names = c("(Intercept)", nm[sel]))
    attr(d, "df") <- t$df
    d
  }
  o <- list(sel = stats::setNames(sel, nm[sel]), crit = r$crit,
            split = tb(r$split), naive = tb(r$naive), rowsa = r$rowsa,
            level = level)
  class(o) <- fn
  o
}

#' @rdname ssinf
#' @export
print.ssinf <- function(x, ...) {
  cat("Chosen on ", length(x$rowsa), " rows: ",
      if (length(x$sel)) toString(names(x$sel)) else "none",
      "\nInference on the other rows (", attr(x$split, "df"), " df):\n",
      sep = "")
  print(x$split, digits = 4)
  cat("Naive, on all rows (ignores the selection):\n")
  print(x$naive, digits = 4)
  invisible(x)
}
