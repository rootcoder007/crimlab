# Risk-assessment family (rsk): reweighting to equal base rates.

#' Case weights that give every group the same base rate
#'
#' A remedy applied before fitting (Berk 2019, secs. 6.4 and 7.3): weights
#' for the training cases under which each group has the same share of
#' positive outcomes, so that a learner fitted with them no longer sees
#' different base rates. With the pooled base rate as the target these are
#' the reweighing weights of Kamiran and Calders (2012), which make the
#' outcome independent of the group. Returns the weights, the base rates
#' before and after, the effective sample size the weighting leaves, and,
#' when forecasts are supplied, the table of fairness measures by group
#' before and after.
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} have an outcome \eqn{y_i \in
#' \{0, 1\}}{y_i in {0, 1}}, a group \eqn{g_i} and a prior weight
#' \eqn{w_i} (1 when `w` is `NULL`). The base rate of group \eqn{g} is
#' \deqn{p_g = \frac{\sum_{i: g_i = g} w_i y_i}{\sum_{i: g_i = g} w_i},}{p_g
#'   = sum_(i in g) w_i y_i / sum_(i in g) w_i,}
#' estimating \eqn{\Pr(Y = 1 \mid G = g)}{Pr(Y = 1 | G = g)}. The target
#' \eqn{p^*}{p*} is the pooled rate \eqn{\sum_i w_i y_i / \sum_i w_i}{sum_i
#' w_i y_i / sum_i w_i} (the default), the rate of the group `ref`, or the
#' number `target`.
#'
#' @section The weights:
#' Each case's weight is multiplied by a factor that depends on its group
#' and outcome,
#' \deqn{w_i^* = w_i \times \begin{cases} p^* / p_{g_i} & y_i = 1, \\
#'   (1 - p^*) / (1 - p_{g_i}) & y_i = 0, \end{cases}}{w*_i = w_i p* /
#'   p_g(i) when y_i = 1, and w_i (1 - p*) / (1 - p_g(i)) when y_i = 0,}
#' the only factors constant within group and outcome that leave each
#' group's total weight unchanged and give it the base rate \eqn{p^*}{p*}:
#' \deqn{\sum_{i: g_i = g} w_i^* = W_g p_g \frac{p^*}{p_g} + W_g (1 - p_g)
#'   \frac{1 - p^*}{1 - p_g} = W_g, \qquad \frac{\sum_{i: g_i = g} w_i^*
#'   y_i}{\sum_{i: g_i = g} w_i^*} = p^*,}{sum_(i in g) w*_i = W_g p_g p* /
#'   p_g + W_g (1 - p_g)(1 - p*) / (1 - p_g) = W_g, and sum_(i in g) w*_i
#'   y_i / sum_(i in g) w*_i = p*,}
#' with \eqn{W_g} the group's total prior weight. With the pooled target,
#' the factor is \eqn{\Pr(G = g) \Pr(Y = y) / \Pr(G = g, Y = y)}{Pr(G = g)
#' Pr(Y = y) / Pr(G = g, Y = y)} in sample shares, the reweighing of
#' Kamiran and Calders (2012). Example: a group with base rate
#' 0.4 moved to 0.2 has factors 0.5 for its positives and 4/3 for its negatives.
#'
#' Unequal weights cost precision. `ess` is Kish's effective sample size
#' of each group after weighting,
#' \deqn{\mathrm{ess}_g = \frac{(\sum_{i: g_i = g} w_i^*)^2}{\sum_{i: g_i =
#'   g} w_i^{*2}},}{ess_g = (sum_(i in g) w*_i)^2 / sum_(i in g) w*_i^2,}
#' and `essr` its ratio to the same quantity under the prior weights.
#'
#' @section Before and after tables:
#' With `pred` (0/1 forecasts of a model fitted without the weights) and
#' `pred2` (those of the model refitted with them: the refit is the
#' analyst's, with a learner that takes case weights), `tab` and `tab2`
#' give for each group, on the cases as observed (unweighted, as Berk's
#' tables on test data): the base rate, the use rate, `tpr`, `fpr`, `fnr`,
#' `ppv`, `npv` and `fpfn` (false positives over false negatives, the cost
#' ratio the table implies), each as defined in [cnftab()] and
#' [cstcut()]. Comparing the two shows what the remedy changed and what
#' it cost: Berk (2019, sec. 7.3) finds the error rates and forecasting
#' accuracies of two groups brought together while the implied cost
#' ratios move apart and accuracy falls.
#'
#' @section Assumptions and what the weights mean:
#' The weights change the data a learner sees, not the cases: they treat
#' a positive outcome in one group as counting for less (or more) than in
#' another, which is itself unequal treatment, and they are a remedy only
#' on the view that the difference in recorded base rates should not
#' inform the forecasts (for instance because it reflects how outcomes
#' are recorded; see [nsbnd()]). Equal base rates make it possible, not
#' certain, for error rates and forecasting accuracy to be equal across
#' groups together ([impfpr()]). The weights are functions of estimated
#' base rates: there is no interval here, and an analysis that uses them
#' should repeat the weighting inside any resampling ([optbs()]).
#'
#' @section Algorithm:
#' Two passes: the group base rates and the target, then the factors and
#' Kish's sums; closed form, \eqn{O(n)}, no iteration and no randomness.
#'
#' @section Conventions:
#' Missing values are refused. A group whose base rate is 0 or 1 cannot
#' be moved to another rate and is refused by name, as is a target of 0
#' or 1. Groups are ordered as a factor's levels, otherwise sorted as
#' text. Computing time is linear in `n`.
#'
#' @section What it does not do:
#' It does not fit a model, choose the target (the pooled rate and a
#' group's own rate give different answers, and Berk notes that the
#' choice of which group's rate to adopt is a policy decision), or adjust
#' forecasts after fitting (see [eqthr()]). [fair()] and [fairdf()]
#' measure disparities; `eqbase()` is a remedy and shows its price.
#'
#' @param y The outcomes: 0 or 1 (or `FALSE`/`TRUE`), one per case.
#' @param grp The group of each case: labels, no missing values.
#' @param target `NULL`, or the base rate every group is given: one number
#'   strictly between 0 and 1.
#' @param ref `NULL`, or the label of the group whose base rate is the
#'   target. With `target` and `ref` both `NULL` the pooled base rate is used.
#' @param w `NULL`, or prior case weights: positive numbers, one per case.
#' @param pred `NULL`, or 0/1 forecasts from the model fitted without the
#'   weights.
#' @param pred2 `NULL`, or 0/1 forecasts from the model refitted with the
#'   weights.
#' @return A list of class `"eqbase"`:
#'   \item{w}{The weights, one per case in the order given.}
#'   \item{fac}{A data frame with one row per group: `group`, `n`, `base`
#'     (the base rate before), `fpos` and `fneg` (the factors for its
#'     positive and negative cases), `basew` (the base rate under the
#'     weights: the target), `ess`, `essr`.}
#'   \item{target}{The target base rate.}
#'   \item{tab, tab2}{`NULL`, or the tables by group for `pred` and
#'     `pred2`: `group`, `n`, `base`, `use`, `tpr`, `fpr`, `fnr`, `ppv`,
#'     `npv`, `fpfn`.}
#' @references Berk, R. (2019). *Machine Learning Risk Assessments in
#'   Criminal Justice Settings*. Springer.
#'   \doi{10.1007/978-3-030-02272-3}
#'
#'   Kamiran, F. and Calders, T. (2012). Data preprocessing techniques for
#'   classification without discrimination. *Knowledge and Information
#'   Systems*, 33(1), 1-33. \doi{10.1007/s10115-011-0463-8}
#'
#'   Kish, L. (1965). *Survey Sampling*. New York: Wiley.
#' @seealso [eqthr()] for a remedy after fitting; [fairfr()] for the
#'   trade-off; [cnftab()], [fair()], [impfpr()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' g <- rep(c("a", "b"), each = 200)
#' y <- rbinom(400, 1, ifelse(g == "a", 0.4, 0.2))
#' r <- eqbase(y, g, ref = "b")
#' r$fac
#' tapply(r$w * y, g, sum) / tapply(r$w, g, sum)
#' @export
eqbase <- function(y, grp, target = NULL, ref = NULL, w = NULL, pred = NULL,
                   pred2 = NULL) {
  fn <- "eqbase"
  n <- length(y)
  if (!n) {
    .ckstop(fn, "`y` must hold at least one case")
  }
  y <- .rkbin(y, "y", fn, n)
  if (is.null(grp)) {
    .ckstop(fn, "`grp` must be a vector of labels, one per case")
  }
  g <- .rkgrp(grp, fn, n)
  w0 <- if (is.null(w)) {
    rep(1, n)
  } else {
    .rkscr(.cknum(w, "w", fn, scalar = FALSE, positive = TRUE), "w", fn, n)
  }
  wg <- tapply(w0, g, sum)
  pg <- tapply(w0 * y, g, sum) / wg
  ps <- .rkeqt(target, ref, pg, sum(w0 * y) / sum(w0), levels(g), fn)
  bad <- which(pg <= 0 | pg >= 1)
  if (length(bad)) {
    .ckstop(fn, "group %s has base rate %s: it cannot be moved to %s",
            levels(g)[bad[1L]], format(pg[[bad[1L]]]), format(ps))
  }
  fp <- ps / pg
  fq <- (1 - ps) / (1 - pg)
  gi <- as.integer(g)
  ws <- w0 * ifelse(y == 1L, fp[gi], fq[gi])
  kish <- function(v) tapply(v, g, sum)^2 / tapply(v^2, g, sum)
  fac <- data.frame(
    group = levels(g), n = as.vector(table(g)), base = as.vector(pg),
    fpos = as.vector(fp), fneg = as.vector(fq),
    basew = as.vector(tapply(ws * y, g, sum) / tapply(ws, g, sum)),
    ess = as.vector(kish(ws)), essr = as.vector(kish(ws) / kish(w0)),
    stringsAsFactors = FALSE
  )
  tb <- function(p, what) {
    if (!is.null(p)) .rkgtab(y, .rkbin(p, what, fn, n), g)
  }
  out <- list(w = ws, fac = fac, target = ps, tab = tb(pred, "pred"),
              tab2 = tb(pred2, "pred2"))
  class(out) <- "eqbase"
  out
}

#' @param x A result of `eqbase()`.
#' @inheritParams cstcut
#' @inheritParams ctrhon
#' @rdname eqbase
#' @export
print.eqbase <- function(x, digits = 4, ...) {
  cat(sprintf("Weights to base rate %s in every group\n",
              format(x$target, digits = digits)))
  print(x$fac, digits = digits, row.names = FALSE)
  for (k in c("tab", "tab2")) {
    if (!is.null(x[[k]])) {
      cat(if (k == "tab") "Before (pred):\n" else "After (pred2):\n")
      print(x[[k]], digits = digits, row.names = FALSE)
    }
  }
  invisible(x)
}

#' The table of a 0/1 forecast by group for eqbase(): one row per group.
#' @noRd
.rkgtab <- function(y, pred, g) {
  r <- t(vapply(levels(g), function(l) {
    i <- g == l
    tp <- sum(i & pred == 1L & y == 1L)
    fp <- sum(i & pred == 1L & y == 0L)
    tn <- sum(i & pred == 0L & y == 0L)
    fn <- sum(i & pred == 0L & y == 1L)
    c(n = sum(i), base = (tp + fn) / sum(i), use = (tp + fp) / sum(i),
      tpr = tp / (tp + fn), fpr = fp / (fp + tn), fnr = fn / (tp + fn),
      ppv = tp / (tp + fp), npv = tn / (tn + fn), fpfn = fp / fn)
  }, numeric(9)))
  data.frame(group = levels(g), r, stringsAsFactors = FALSE, row.names = NULL)
}

#' The target base rate of eqbase(): `target`, the rate of group `ref`,
#' or the pooled rate ps.
#' @noRd
.rkeqt <- function(target, ref, pg, ps, lev, fn) {
  if (!is.null(target) && !is.null(ref)) {
    .ckstop(fn, "give `target` or `ref`, not both")
  }
  if (!is.null(target)) {
    ps <- .cknum(target, "target", fn)
  } else if (!is.null(ref)) {
    k <- if (length(ref) == 1L) match(as.character(ref), lev) else NA
    if (is.na(k)) {
      .ckstop(fn, "`ref` must be the label of one group")
    }
    ps <- pg[[k]]
  }
  if (ps <= 0 || ps >= 1) {
    .ckstop(fn, "the target base rate must be strictly between 0 and 1, not %s",
            format(ps))
  }
  ps
}
