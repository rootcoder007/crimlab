# tvtspl(): training, evaluation and test sets.

#' Training, evaluation and test sets
#'
#' Deals \eqn{n} rows at random into three disjoint sets: training data to
#' fit a learner, evaluation data to tune it (choose its complexity), and
#' test data, used once, to estimate the error of the forecasts of the
#' tuned learner (Berk 2016, ch. 1). Within strata when `strata` is
#' given, so that each stratum (for example the outcome class, or the
#' court) is split in the same shares.
#'
#' @section Setting and definition:
#' Rows \eqn{i = 1, \dots, n}{i = 1, ..., n}, shares \eqn{f = (f_1, f_2, f_3)}
#' scaled to
#' sum to one, strata \eqn{h} with \eqn{m_h} rows (one stratum when
#' `strata` is `NULL`). In stratum \eqn{h} the rows are put in a random
#' order \eqn{\pi_h}{pi_h}; with \eqn{r(v) = \lfloor v + 1/2 \rfloor}{r(v) =
#' floor(v + 1/2)},
#' \deqn{c_1 = r(f_1 m_h), \quad c_2 = r((f_1 + f_2) m_h),}{c1 = r(f1
#'   m_h), c2 = r((f1 + f2) m_h),}
#' the rows \eqn{\pi_h(1), \dots, \pi_h(c_1)}{pi_h(1..c1)} form the
#' training set, \eqn{\pi_h(c_1 + 1), \dots, \pi_h(c_2)}{pi_h(c1+1..c2)}
#' the evaluation set and the rest the test set. Each set holds a simple
#' random sample (without replacement) of each stratum, of fixed size.
#'
#' @section Algorithm:
#' One generator, seeded with `seed`, draws the strata in increasing
#' order of their codes (the sorted distinct values of `strata`); each
#' permutation is the one `sample.int(m_h)` draws in R: with
#' `set.seed(seed)` and `RNGkind("Mersenne-Twister", "Inversion",
#' "Rejection")`, R's defaults, `sample.int(n)` without strata gives the
#' same order (tested). The generator is the compiled one: R's random
#' state is neither read nor changed. Time \eqn{O(n \log n)}{O(n log n)}.
#'
#' @section Assumptions and what is not done:
#' The three sets estimate the same population only when rows are
#' exchangeable; rows that are not independent (several arrests of one
#' person, several calls at one address) belong in one set, which this
#' split does not ensure: split the persons, then expand. A share of 0 for
#' evaluation or test leaves that set empty. Berk's advice is that the
#' test set be used once, after all tuning; nothing here enforces it.
#' Cross-validation (`fold` of the learners, [lrncmp()]) uses the data
#' more fully when \eqn{n} is small.
#'
#' @param n The number of rows: one whole number, at least 3.
#' @param frac The shares of the training, evaluation and test sets:
#'   three numbers, the first positive, none negative (scaled to sum 1).
#'   Default `c(0.5, 0.25, 0.25)`.
#' @param strata `NULL` (default; one stratum), or one value per row (factor,
#'   text or numbers): each stratum is split in the shares `frac`. No missing
#'   values.
#' @param seed The seed of the draws: one whole number from 0 to
#'   2147483647 (default 1).
#' @param x A `tvtspl` object (for `print()`).
#' @inheritParams adlas
#' @return An object of class `tvtspl`, a list: `set`, a factor with
#'   levels `train`, `eval`, `test`, one value per row; `idx`, a list of
#'   the row numbers of each set; `count`, the sizes of the three sets;
#'   `frac`, the shares used (summing to 1). `print()` returns its
#'   argument invisibly.
#' @references
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 1, pp. 1-53.
#'   \doi{10.1007/978-3-319-44048-4}
#'
#'   Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of
#'   Statistical Learning*, 2nd ed. Springer, New York, ch. 7.
#'   \doi{10.1007/978-0-387-84858-7}
#' @seealso [lrncmp()] for nested cross-validation, [strsmp()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' s <- tvtspl(20, c(0.5, 0.25, 0.25), seed = 3)
#' s$count
#' table(s$set, rep(c("a", "b"), 10))
#' tvtspl(20, strata = rep(c("a", "b"), 10), seed = 3)$count
#' @export
tvtspl <- function(n, frac = c(0.5, 0.25, 0.25), strata = NULL, seed = 1) {
  fn <- "tvtspl"
  n <- .cknum(n, "n", fn, min = 3, whole = TRUE)
  frac <- .cknum(frac, "frac", fn, scalar = FALSE, min = 0)
  if (length(frac) != 3L || frac[1L] <= 0) {
    .ckstop(fn, paste("`frac` must be three shares, the first positive,",
                      "none negative"))
  }
  seed <- .cknum(seed, "seed", fn, min = 0, max = 2147483647, whole = TRUE)
  if (!is.null(strata)) {
    if (length(strata) != n || anyNA(strata)) {
      .ckstop(fn, "`strata` must have one value per row, %d, none missing",
              n)
    }
    strata <- as.numeric(factor(strata))
  }
  r <- .sv(fn, list(n = n, frac = frac, strata = strata, seed = seed), fn)
  r$set <- factor(r$set, levels = c("train", "eval", "test"))
  class(r) <- "tvtspl"
  r
}

#' @rdname tvtspl
#' @export
print.tvtspl <- function(x, ...) {
  cat("Training, evaluation and test sets of ", sum(x$count), " rows:\n",
      sep = "")
  print(x$count)
  invisible(x)
}
