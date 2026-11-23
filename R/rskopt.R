# Risk-assessment family (rsk): bootstrap internal validation (Harrell's
# optimism correction).

#' Bootstrap internal validation: optimism-corrected performance
#'
#' Estimates how much the performance of a fitted model on the cases it
#' was fitted to overstates its performance on new cases from the same
#' population, by the bootstrap optimism of Efron (1983) as used by
#' Harrell, Lee and Mark (1996): the whole fitting procedure is repeated on
#' resamples of the cases, and the average drop in performance from the
#' resample to the original cases is subtracted from the apparent
#' performance. Any fitting procedure and any performance measures can be
#' given as functions; this is the internal validation Fazel et al. (2016)
#' report for a risk tool.
#'
#' @section Setting and notation:
#' The data are \eqn{n} cases \eqn{D = (d_1, \dots, d_n)}{D = (d_1, ...,
#' d_n)} (the rows of `data`), taken as independent draws from a
#' population. `fit` maps a data set to a model \eqn{M(D)}; `perf` maps a
#' model and a data set to one or more measures \eqn{P(M, D)} (numbers, a
#' named vector for several). The estimand is the expected performance of
#' \eqn{M(D)} on new cases from the population,
#' \eqn{\theta = E_{\mathrm{new}}[P(M(D), D_{\mathrm{new}})]}{theta =
#' E_new[P(M(D), D_new)]}.
#'
#' @section The estimator:
#' The apparent performance is \eqn{A = P(M(D), D)}. For
#' \eqn{b = 1, \dots, B}{b = 1, ..., B} (`nboot`), \eqn{D_b^*}{D*_b} is a
#' resample of \eqn{n} cases drawn with replacement, \eqn{M_b = M(D_b^*)}{M_b
#' = M(D*_b)}, and
#' \deqn{O_b = P(M_b, D_b^*) - P(M_b, D), \qquad \hat O = \frac{1}{B'}
#'   \sum_{b \in \mathcal{B}} O_b, \qquad \hat\theta = A - \hat O,}{O_b =
#'   P(M_b, D*_b) - P(M_b, D), O = (1/B') sum over successful b of O_b,
#'   theta = A - O,}
#' with \eqn{\mathcal{B}}{the successful b} the \eqn{B'} replicates in
#' which `fit` and `perf` returned finite values (`nok`). For a measure
#' where larger is better (AUC, accuracy) the optimism is usually
#' positive; for a loss (Brier score, deviance) usually negative; the sign
#' convention above is the same for both.
#'
#' @section Monte Carlo error:
#' `se` is the Monte Carlo standard error of \eqn{\hat O}{O},
#' \eqn{s_O / \sqrt{B'}}{s_O / sqrt(B')} with \eqn{s_O} the standard
#' deviation of the \eqn{O_b}: it measures the error from using finitely
#' many resamples, not the sampling uncertainty of \eqn{\hat\theta}{theta},
#' for which this method gives no standard error or interval.
#'
#' @section Assumptions and what it means:
#' The bootstrap stands in for drawing new samples from the population;
#' the correction is valid when every step that used the data (selection
#' of predictors, tuning, weighting such as [eqbase()], choice of cut) is
#' inside `fit`, so that it is repeated in every resample. It estimates
#' performance in the population sampled, not in another place or time
#' (external validation). With clustered or dependent cases, resampling
#' single rows understates the optimism.
#'
#' @section Algorithm and conventions:
#' One call of `fit` and `perf` on the original data, then for each
#' resample one call of `fit` and two of `perf`: \eqn{B + 1} fits in all.
#' A replicate in which `fit` or `perf` fails, or returns a value that is
#' not finite, is dropped and counted; all failing is refused. The resample
#' indices come from R's generator (`sample.int()`), set from `seed`
#' and restored afterwards when `seed` is given.
#'
#' @section What it does not do:
#' It does not give the .632 or .632+ estimators, a calibration slope, or
#' a confidence interval for the corrected performance; it does not run
#' anything in parallel.
#'
#' @param fit A function of one argument, a data set with the rows of
#'   `data`, returning a model.
#' @param perf A function of two arguments, a model returned by `fit` and a
#'   data set, returning one number or a named numeric vector of the same
#'   length every time.
#' @param data The cases: a data frame or matrix, one row per case.
#' @param nboot The number of resamples: one whole number, at least 1.
#' @param seed `NULL` to draw from R's generator as it stands, or a seed:
#'   one whole number.
#' @return A list of class `"optbs"`:
#'   \item{perf}{A data frame with one row per measure: `measure`, `app`
#'     (apparent), `opt` (mean optimism), `corr` (corrected), `se` (Monte
#'     Carlo standard error of `opt`).}
#'   \item{rep}{A matrix of the optimism \eqn{O_b}, one row per resample
#'     (`NA` for one that failed) and one column per measure.}
#'   \item{nok}{The number of resamples used.}
#'   \item{nboot}{As given.}
#' @references Efron, B. (1983). Estimating the error rate of a prediction
#'   rule: improvement on cross-validation. *Journal of the American
#'   Statistical Association*, 78(382), 316-331.
#'   \doi{10.1080/01621459.1983.10477973}
#'
#'   Harrell, F. E., Lee, K. L. and Mark, D. B. (1996). Multivariable
#'   prognostic models: issues in developing models, evaluating
#'   assumptions and adequacy, and measuring and reducing errors.
#'   *Statistics in Medicine*, 15(4), 361-387.
#'
#'   Fazel, S., Chang, Z., Fanshawe, T., Langstrom, N., Lichtenstein, P.,
#'   Larsson, H. and Mallett, S. (2016). Prediction of violent reoffending
#'   on release from prison: derivation and external validation of a
#'   scalable tool. *The Lancet Psychiatry*, 3(6), 535-543.
#' @seealso [lrncmp()] for held-out and nested cross-validated comparison
#'   of learners; [rskslm()] (its `fold` argument).
#' @examples
#' set.seed(1)
#' d <- data.frame(x = rnorm(60))
#' d$y <- rbinom(60, 1, plogis(d$x))
#' fit <- function(d) stats::glm(y ~ x, binomial, d)
#' brier <- function(m, d) {
#'   mean((d$y - stats::predict(m, d, type = "response"))^2)
#' }
#' optbs(fit, brier, d, nboot = 50, seed = 2)$perf
#' @export
optbs <- function(fit, perf, data, nboot = 200, seed = NULL) {
  fn <- "optbs"
  if (!is.function(fit)) {
    .ckstop(fn, "`fit` must be a function of a data set")
  }
  if (!is.function(perf)) {
    .ckstop(fn, "`perf` must be a function of a model and a data set")
  }
  if (!is.data.frame(data) && !is.matrix(data)) {
    .ckstop(fn, "`data` must be a data frame or matrix, one row per case")
  }
  n <- nrow(data)
  if (!n) {
    .ckstop(fn, "`data` must hold at least one case")
  }
  nb <- .rknb(nboot, fn, min = 1)
  a <- .rkperf(perf(fit(data), data), NULL, fn)
  k <- length(a)
  rp <- .rksd(seed, fn, vapply(seq_len(nb), function(b) {
    i <- sample.int(n, n, replace = TRUE)
    db <- data[i, , drop = FALSE]
    r <- tryCatch({
      m <- fit(db)
      .rkperf(perf(m, db), k, fn) - .rkperf(perf(m, data), k, fn)
    }, error = function(e) rep(NA_real_, k))
    if (all(is.finite(r))) r else rep(NA_real_, k)
  }, numeric(k)))
  rp <- matrix(rp, ncol = k, byrow = k > 1L, dimnames = list(NULL, names(a)))
  ok <- stats::complete.cases(rp)
  if (!any(ok)) {
    .ckstop(fn, "`fit` or `perf` failed in every resample")
  }
  o <- colMeans(rp[ok, , drop = FALSE])
  s <- if (sum(ok) > 1L) apply(rp[ok, , drop = FALSE], 2L, stats::sd) else NA
  out <- list(
    perf = data.frame(measure = names(a), app = unname(a), opt = unname(o),
                      corr = unname(a - o), se = unname(s / sqrt(sum(ok))),
                      stringsAsFactors = FALSE),
    rep = rp, nok = sum(ok), nboot = nb
  )
  class(out) <- "optbs"
  out
}

#' The value of perf(): finite numbers, k of them when k is given; named
#' p1, p2, ... when unnamed.
#' @noRd
.rkperf <- function(v, k, fn) {
  if (!is.numeric(v) || !length(v) || !all(is.finite(v)) ||
        (!is.null(k) && length(v) != k)) {
    .ckstop(fn, "`perf` must return finite numbers, the same number each time")
  }
  if (is.null(names(v))) {
    names(v) <- if (length(v) == 1L) "perf" else paste0("p", seq_along(v))
  }
  v
}

#' @param x A result of `optbs()`.
#' @param digits The number of significant digits printed.
#' @param ... Not used.
#' @rdname optbs
#' @export
print.optbs <- function(x, digits = 4, ...) {
  cat(sprintf("Bootstrap optimism, %d of %d resamples\n", x$nok, x$nboot))
  print(x$perf, digits = digits, row.names = FALSE)
  invisible(x)
}
