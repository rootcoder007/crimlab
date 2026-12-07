# Risk-assessment family (rsk): the cut on a score for a cost ratio or a
# cap, and the helpers for scores and 0/1 outcomes that the family shares.

#' Cut-off for a target cost ratio or a cap on the share flagged
#'
#' Finds the cut on a risk score (a case is flagged when its score exceeds
#' the cut) that delivers what the stakeholders asked for: a target ratio
#' of the cost of a false negative to the cost of a false positive, a cap
#' on the share of cases flagged, or both; and reports the confusion table
#' the cut produces, for all cases and by group, with bootstrap intervals
#' that carry the uncertainty of choosing the cut.
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} are independent draws of a
#' score \eqn{S} and an outcome \eqn{Y \in \{0, 1\}}{Y in {0, 1}} (1 the
#' event the tool is meant to forecast). The rule with cut \eqn{c} flags
#' \eqn{\hat Y_c = 1\{S > c\}}{Yhat_c = 1{S > c}}, with counts
#' \eqn{TP(c)}, \eqn{FP(c)}, \eqn{TN(c)}, \eqn{FN(c)} and use rate
#' \eqn{u(c) = (TP(c) + FP(c)) / n}. Let \eqn{R_{fn}}{Rfn} and
#' \eqn{R_{fp}}{Rfp} be the costs of a false negative and of a false
#' positive and \eqn{r = R_{fn} / R_{fp}}{r = Rfn / Rfp} (`ratio`). The
#' candidate cuts are \eqn{-\infty}{-Inf} (flag every case) and each
#' distinct score (the largest flags none): every rule of this form on
#' these cases is among them.
#'
#' @section The four choices:
#' `mthd = "ratio"` (Berk 2019, sec. 7.1) takes the cut whose table shows
#' the target ratio: a rule that makes \eqn{r} false positives for each
#' false negative treats a false negative as \eqn{r} times as costly, so
#' \deqn{\hat c = \arg\min_c \left| \log \frac{FP(c)}{FN(c)} - \log r
#'   \right|}{c = argmin_c |log(FP(c) / FN(c)) - log(r)|}
#' over the candidates with \eqn{FP(c) > 0} and \eqn{FN(c) > 0}.
#' \eqn{FP(c) / FN(c)} does not increase with \eqn{c}, so the minimum is
#' where the ratio crosses \eqn{r}.
#'
#' `mthd = "cost"` takes the cut of least total cost on these cases,
#' \deqn{\hat c = \arg\min_c \{FP(c) + r \, FN(c)\},}{c = argmin_c (FP(c) +
#'   r FN(c)),}
#' the empirical risk minimiser under the loss \eqn{R_{fp} = 1}{Rfp = 1},
#' \eqn{R_{fn} = r}{Rfn = r}.
#'
#' `mthd = "bayes"` uses no outcomes: for a calibrated probability
#' \eqn{S = \Pr(Y = 1 \mid X)}{S = Pr(Y = 1 | X)}, flagging costs
#' \eqn{(1 - S) R_{fp}}{(1 - S) Rfp} in expectation and not flagging
#' \eqn{S R_{fn}}{S Rfn}, so the cost-minimising rule flags when
#' \deqn{S > c_B = \frac{R_{fp}}{R_{fp} + R_{fn}} = \frac{1}{1 + r}.}{S >
#'   cB = Rfp / (Rfp + Rfn) = 1 / (1 + r).}
#' The result always reports \eqn{c_B}{cB} (`bayes`) next to the cut
#' chosen: a `"cost"` cut far from it says the score is not calibrated
#' (see `rskval()`, [plotcal()]).
#'
#' With `ratio = NULL`, the cut is the lowest one that meets the cap
#' (`mthd` is then `"cap"`): \eqn{\hat c = \min\{c: u(c) \le
#' \mathrm{cap}\}}{c = min{c: u(c) <= cap}}.
#'
#' With both `ratio` and `cap`, the choice is made among the candidates
#' with \eqn{u(c) \le \mathrm{cap}}{u(c) <= cap} (for `"bayes"`: the lowest
#' such cut at or above \eqn{c_B}{cB}); `capped` is `TRUE` when the cap
#' changed the choice, the conflict between a cost ratio and a resource
#' limit of Berk (2019, sec. 7.2). Ties go to the highest cut (fewest flagged).
#'
#' @section The table at the cut:
#' For all cases and for each group, at the one cut \eqn{\hat c}{c}:
#' \eqn{u}, \eqn{tpr = TP / (TP + FN)}, \eqn{fpr = FP / (FP + TN)},
#' \eqn{ppv = TP / (TP + FP)}, \eqn{npv = TN / (TN + FN)},
#' \eqn{fpfn = FP / FN} (the cost ratio the table implies),
#' \eqn{fpt = FP / TP} (false positives per true positive; \eqn{ppv = 1 /
#' (1 + fpt)}, the ceiling of Berk and Hyatt 2015) and the cost per case
#' in units of one false positive,
#' \deqn{\mathrm{loss} = \frac{FP + r \, FN}{n}}{loss = (FP + r FN) / n}
#' (\eqn{r = 1} when `ratio` is `NULL`). The same cut applies to every
#' group; cuts that differ by group are [eqthr()].
#'
#' @section Uncertainty:
#' With `nboot > 0` the cases are resampled with replacement `nboot`
#' times; in each resample the cut is chosen again by the same rule (among
#' the scores of that resample) and its table recomputed, so the intervals
#' include the uncertainty of the choice. Limits are percentile limits
#' (quantile type 7 at \eqn{(1 \mp \mathrm{level}) / 2}{(1 -+ level) / 2})
#' of the finite replicates (for the cut itself, which moves over the
#' scores, the order statistics: quantile type 1); `fpfn` and `fpt` take
#' the limits of the shares \eqn{FP / (FP + FN)} and \eqn{FP / (FP +
#' TP)}, turned into odds.
#' A resample in which no cut qualifies is left out. The percentile
#' interval of a cut is a description of its sampling variation: the cut
#' is a non-smooth functional (it moves over the observed scores), for
#' which bootstrap coverage is not guaranteed. The score is taken as
#' given: refitting the model is not repeated (see [optbs()]).
#' Wilson intervals of the rates at a fixed cut are in [cnftab()].
#'
#' @section Algorithm and assumptions:
#' The scores are sorted once and the counts \eqn{TP(c)}, \eqn{FP(c)} at
#' every candidate cut follow by cumulative sums (\eqn{O(n \log n)}{O(n
#' log n)}); the chosen cut is found by a scan of the candidates. The
#' resamples are drawn by R's generator at `seed`. The intervals assume
#' independent cases and a score fixed in advance; `"bayes"` assumes the
#' score is a calibrated probability.
#'
#' @section Conventions:
#' Missing values are refused. Tied scores fall on the same side of any
#' cut. `"ratio"` needs a candidate with both kinds of error and refuses
#' otherwise. A rate with an empty denominator is `NaN`. The result does
#' not depend on the order of the cases. Sorting costs \eqn{O(n \log
#' n)}{O(n log n)}; each bootstrap replicate \eqn{O(n)}.
#'
#' @section What it does not do:
#' It does not fit or recalibrate the score, does not weight the learner
#' by costs (Berk's own route changes the fit, by stratified sampling or
#' case weights; this function moves the cut of a given score, which
#' changes the classes but not the ranking), and does not choose the cost
#' ratio: that is a decision for stakeholders.
#'
#' @param score The risk scores: finite numbers, one per case; higher
#'   means riskier. Probabilities in \[0, 1\] for `mthd = "bayes"`.
#' @param y The outcomes: 0 or 1 (or `FALSE`/`TRUE`), one per case, both
#'   present.
#' @param ratio `NULL`, or the target cost ratio of a false negative to a
#'   false positive: one positive number.
#' @param cap `NULL`, or the largest share of cases that may be flagged:
#'   one number from 0 to 1.
#' @param grp `NULL`, or the group of each case, for the table by group.
#' @param mthd With `ratio`: `"ratio"` (the default), `"cost"` or
#'   `"bayes"`.
#' @inheritParams cnftab
#' @inheritParams ctrhon
#' @param nboot 0 (the default) for no intervals, or the number of
#'   bootstrap replicates.
#' @param seed `NULL` to draw from R's generator, or one whole number: the
#'   generator is set from it and restored afterwards.
#' @return A list of class `"cstcut"`:
#'   \item{cut}{The cut chosen (`-Inf` when every case is flagged).}
#'   \item{cutlo, cuthi}{Its bootstrap limits (`NaN` when `nboot` is 0).}
#'   \item{capped}{`TRUE` when the cap changed the choice.}
#'   \item{bayes}{\eqn{1 / (1 + r)} (`NaN` without `ratio`).}
#'   \item{tab}{A data frame with a row for all cases (`group` `"all"`)
#'     and, with `grp`, one per group: `group`, `n`, `tp`, `fp`, `tn`,
#'     `fn`, `use`, `tpr`, `fpr`, `ppv`, `npv`, `fpfn`, `fpt`, `loss`.}
#'   \item{lo, hi}{`NULL` when `nboot` is 0; otherwise data frames of the
#'     limits: `group` and the eight statistics from `use` to `loss`.}
#'   \item{path}{A data frame of every candidate cut on all cases: `cut`,
#'     `tp`, `fp`, `tn`, `fn`, `use`, `fpfn`, `loss`, `ok` (meets the cap).}
#'   \item{mthd, ratio, cap, level, nboot}{As used (`ratio` and `cap`
#'     `NaN` when not given).}
#' @references Berk, R. (2019). *Machine Learning Risk Assessments in
#'   Criminal Justice Settings*. Springer.
#'   \doi{10.1007/978-3-030-02272-3}
#'
#'   Berk, R. and Hyatt, J. (2015). Machine learning forecasts of risk to
#'   inform sentencing decisions. *Federal Sentencing Reporter*, 27(4),
#'   222-228. \doi{10.1525/fsr.2015.27.4.222}
#'
#'   Elkan, C. (2001). The foundations of cost-sensitive learning. In
#'   *Proceedings of the Seventeenth International Joint Conference on
#'   Artificial Intelligence (IJCAI-01)*, 973-977.
#'
#'   Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the
#'   Bootstrap*. New York: Chapman and Hall.
#'   \doi{10.1007/978-1-4899-4541-9}
#' @seealso [cnftab()] for the table and its intervals at a given cut;
#'   [eqthr()] for cuts by group; [fair()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' y <- rbinom(500, 1, 0.2)
#' s <- plogis(rnorm(500, 1.5 * y - 1.8))
#' r <- cstcut(s, y, ratio = 5)
#' r$cut
#' r$tab
#' cstcut(s, y, ratio = 5, cap = 0.3)$capped
#' cstcut(s, y, cap = 0.1, nboot = 99, seed = 1)$cuthi
#' @export
cstcut <- function(score, y, ratio = NULL, cap = NULL, grp = NULL,
                   mthd = c("ratio", "cost", "bayes"), level = 0.95,
                   nboot = 0, seed = NULL) {
  fn <- "cstcut"
  a <- .rkcuta(score, y, ratio, cap, grp, level, nboot, fn)
  a$mthd <- if (is.null(a$r)) "cap" else .ckmarg("mthd", fn)
  if (a$mthd == "bayes" && (min(a$s) < 0 || max(a$s) > 1)) {
    .ckstop(fn, "`score` must be probabilities in [0, 1] for mthd = \"bayes\"")
  }
  out <- .rkcutr(a, seed, fn)
  out$level <- level
  class(out) <- "cstcut"
  out
}

#' @param x A result of `cstcut()`.
#' @param digits The number of significant digits printed. Default 4.
#' @rdname cstcut
#' @export
print.cstcut <- function(x, digits = 4, ...) {
  cat(sprintf("Cut %s (%s%s): flag when the score exceeds it\n",
              format(x$cut, digits = digits), x$mthd,
              if (x$capped) ", changed by the cap" else ""))
  if (x$nboot > 0L) {
    cat(sprintf("  bootstrap limits %s to %s, level %s\n",
                format(x$cutlo, digits = digits),
                format(x$cuthi, digits = digits), format(x$level)))
  }
  if (!is.nan(x$bayes)) {
    cat(sprintf("  cut for calibrated probabilities 1 / (1 + ratio): %s\n",
                format(x$bayes, digits = digits)))
  }
  print(x$tab, digits = digits, row.names = FALSE)
  invisible(x)
}

#' Scores: finite numbers, one per case (n of them when n is given).
#' @noRd
.rkscr <- function(s, what, fn, n = NULL) {
  v <- .cknum(s, what, fn, scalar = FALSE)
  if (!is.null(dim(s))) {
    .ckstop(fn, "`%s` must be a vector, one value per case", what)
  }
  if (!is.null(n) && length(v) != n) {
    .ckstop(fn, "`%s` must have one value per case (%d), not %d", what, n,
            length(v))
  }
  v
}

#' Outcomes: 0 or 1 (or FALSE/TRUE), n of them, as integers.
#' @noRd
.rkbin <- function(y, what, fn, n, both = FALSE) {
  ok <- (is.numeric(y) || is.logical(y)) && is.null(dim(y)) &&
    length(y) == n && !anyNA(y) && all(y == 0 | y == 1)
  if (!ok) {
    .ckstop(fn, "`%s` must be 0 or 1 (or TRUE or FALSE), one per case", what)
  }
  v <- as.integer(y)
  if (both && (all(v == 0L) || all(v == 1L))) {
    .ckstop(fn, "`%s` must hold both outcomes, 0 and 1", what)
  }
  v
}

#' A positive ratio or NULL.
#' @noRd
.rkrat <- function(ratio, fn, what = "ratio") {
  if (is.null(ratio)) {
    return(NULL)
  }
  .cknum(ratio, what, fn, positive = TRUE)
}

#' The checked arguments of cstcut().
#' @noRd
.rkcuta <- function(score, y, ratio, cap, grp, level, nboot, fn) {
  s <- .rkscr(score, "score", fn)
  n <- length(s)
  y <- .rkbin(y, "y", fn, n, both = TRUE)
  r <- .rkrat(ratio, fn)
  if (!is.null(cap)) {
    cap <- .cknum(cap, "cap", fn, min = 0, max = 1)
  }
  g <- .rkgrp(grp, fn, n)
  z <- .rklvl(level, fn)
  nb <- .rknb(nboot, fn)
  if (is.null(r) && is.null(cap)) {
    .ckstop(fn, "give `ratio`, `cap` or both")
  }
  list(s = s, y = y, r = r, cap = cap, g = g, z = z, nb = nb)
}

#' The computation of cstcut() from its checked arguments.
#' @noRd
.rkcutr <- function(a, seed, fn) {
  nb <- a$nb
  st <- if (nb > 0L && is.null(seed)) .cbst()
  if (nb > 0L && !is.null(seed)) seed <- .ckseed(seed, "seed", fn)
  k <- .Call(C_clab_r_svk, "cstcut",
             list(s = as.double(a$s), y = as.double(a$y),
                  g = as.double(as.integer(a$g)), gl = levels(a$g),
                  md = match(a$mthd, c("cap", "ratio", "cost", "bayes")) - 1,
                  r = a$r, cap = a$cap, z = a$z, nboot = nb,
                  st = if (length(st) > 1L) st,
                  seed = if (nb > 0L) {
                    if (length(st) == 1L) st else seed
                  }))
  if (isTRUE(k$none)) {
    .ckstop(fn, "no cut leaves both false positives and false negatives")
  }
  if (!is.null(k$st)) .cbrs(as.integer(k$st))
  list(
    cut = k$cut, cutlo = .nan(k$cutlo), cuthi = .nan(k$cuthi),
    capped = k$capped, bayes = .nan(k$bayes), tab = .nan(k$tab), lo = k$lo,
    hi = k$hi, path = k$path,
    mthd = a$mthd, ratio = if (is.null(a$r)) NaN else a$r,
    cap = if (is.null(a$cap)) NaN else a$cap, level = NA_real_, nboot = nb
  )
}
