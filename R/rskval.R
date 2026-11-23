#' Validation of a risk score: discrimination, Brier score, calibration
#'
#' How well does a risk score (an actuarial tool's level, a predicted
#' probability of reconviction or of failing to appear) separate the
#' cases that had the outcome from those that did not, and, when it is a
#' probability, do the outcomes happen as often as it says? `rskval()`
#' gives the area under the ROC curve with DeLong's variance, overall and
#' by group, the test that two groups' areas are equal, the paired test
#' of two scores on the same cases, the Brier score with Murphy's
#' decomposition, the calibration intercept and slope, calibration in the
#' large, the expected and maximum calibration errors, the
#' Hosmer-Lemeshow statistic and the table behind a calibration plot. A
#' score that is a level (1 to K) gets the area and the outcome rate at
#' each level with an exact interval.
#'
#' **Discrimination.** With \eqn{m} cases that had the outcome and
#' \eqn{n} that did not, the area is the Mann-Whitney statistic
#' \deqn{\hat A = \frac{1}{m n} \sum_{i} \sum_{j} \psi(s_i, s_j), \qquad
#'   \psi = 1 \ (s_i > s_j),\ \tfrac12 \ (s_i = s_j),\ 0 \ (s_i < s_j),}{
#'   A = sum_i sum_j psi(s_i, s_j) / (m n), psi = 1 if s_i > s_j, 1/2 if
#'   s_i = s_j, 0 if s_i < s_j,}
#' the chance that a case with the outcome scores above one without it
#' (Hanley and McNeil 1982). With \eqn{V_{10,i}}{V10_i} the mean of
#' \eqn{\psi}{psi} over \eqn{j} and \eqn{V_{01,j}}{V01_j} its mean over
#' \eqn{i}, DeLong, DeLong and Clarke-Pearson (1988) estimate
#' \deqn{\widehat{\mathrm{var}}(\hat A) = \frac{S_{10}}{m} +
#'   \frac{S_{01}}{n},}{var(A) = S10 / m + S01 / n,}
#' \eqn{S_{10}}{S10} and \eqn{S_{01}}{S01} the sample variances of the
#' \eqn{V_{10,i}}{V10_i} and the \eqn{V_{01,j}}{V01_j}. The interval is
#' on the logit scale, \eqn{\mathrm{logit}\,\hat A \pm z\,\mathrm{se} /
#' \{\hat A (1 - \hat A)\}}{logit(A) +/- z se / (A (1 - A))}. Two groups
#' are independent samples, so the variance of the difference of their
#' areas is the sum of the two (`dif`); for two scores on the same cases
#' (`score2`) the variance of the difference is that formula applied to
#' the differences of the two scores' \eqn{V_{10}}{V10} and
#' \eqn{V_{01}}{V01} (`pair`). The area does not depend on the base
#' rate, but it is not a measure of fairness by itself: groups can have
#' equal areas and unequal error rates at any cut ([fair()]).
#'
#' **Brier score.** For probabilities \eqn{p_i}, \eqn{\mathrm{BS} =
#' \frac1N \sum_i (p_i - y_i)^2}{BS = sum_i (p_i - y_i)^2 / N} (Brier
#' 1950). With the cases in bins \eqn{b} of \eqn{n_b} cases, mean score
#' \eqn{\bar p_b}{pbar_b} and outcome rate \eqn{\bar o_b}{obar_b}, and
#' \eqn{\bar o}{obar} the overall rate, Murphy (1973) splits it into
#' \deqn{\mathrm{rel} = \frac1N \sum_b n_b (\bar p_b - \bar o_b)^2,
#'   \quad \mathrm{res} = \frac1N \sum_b n_b (\bar o_b - \bar o)^2,
#'   \quad \mathrm{unc} = \bar o (1 - \bar o),}{rel = sum_b n_b (pbar_b -
#'   obar_b)^2 / N, res = sum_b n_b (obar_b - obar)^2 / N, unc = obar (1
#'   - obar),}
#' and \eqn{\mathrm{BS} = \mathrm{rel} - \mathrm{res} +
#' \mathrm{unc}}{BS = rel - res + unc} exactly when every bin holds one
#' value of the score (at most `bins` distinct values); with more
#' values the bins pool neighbouring scores and the identity holds for
#' the binned score only. `scaled` is \eqn{1 - \mathrm{BS} /
#' \mathrm{unc}}{1 - BS / unc}, the share of the uncertainty the score
#' removes (0 for the base rate given to everyone).
#'
#' **Calibration.** The logistic regression of the outcome on
#' \eqn{\mathrm{logit}\,p}{logit(p)} (Cox 1958) has intercept 0 and
#' slope 1 for a calibrated score; a slope below 1 says the scores are
#' too extreme. `citl`, calibration in the large, is the intercept with
#' the slope fixed at 1; `oe` the outcomes observed over those expected,
#' \eqn{\sum y_i / \sum p_i}{sum(y) / sum(p)}. The intervals are Wald
#' intervals. These are `NA` when a score is exactly 0 or 1 or the
#' regression has no finite maximum. The expected and the maximum
#' calibration errors are the mean, weighted by \eqn{n_b}, and the
#' largest of \eqn{|\bar o_b - \bar p_b|}{|obar_b - pbar_b|} over the
#' bins. The Hosmer-Lemeshow statistic is \eqn{\sum_b (O_b - E_b)^2 /
#' \{E_b (1 - E_b / n_b)\}}{sum_b (O_b - E_b)^2 / (E_b (1 - E_b /
#' n_b))} on the number of bins less 2 degrees of freedom; it depends on
#' the bins, has little power in small samples and rejects trivial
#' miscalibration in large ones, and its reference distribution assumes
#' the score was fitted to these cases: read it with the slope and the
#' table, not alone.
#'
#' **Bins.** With at most `bins` distinct scores every distinct score is
#' a bin (the levels of a tool). Otherwise the cases are cut into
#' `bins` groups of equal size in order of the score, a case going to
#' the group \eqn{\lceil \mathrm{bins} \cdot c / N \rceil}{ceiling(bins
#' c / N)} with \eqn{c} the number of cases at or below its score, so
#' that equal scores stay together. The interval of a bin's outcome
#' rate is the exact one of Clopper and Pearson (1934).
#'
#' **Cuts.** With `cut`, a case is predicted to have the outcome when
#' its score is above the cut (as in [fair()]), and `thr` gives, per
#' group and cut, the four counts, the sensitivity \eqn{TP / (TP +
#' FN)}, specificity \eqn{TN / (TN + FP)} and the predictive values
#' \eqn{TP / (TP + FP)} and \eqn{TN / (TN + FN)}, and the cost-weighted
#' error
#' \deqn{\mathrm{cerr} = \frac{c\, FN + FP}{c\, (TP + FN) + FP + TN},}{
#'   cerr = (c FN + FP) / (c (TP + FN) + FP + TN),}
#' the share of cases misclassified when a missed outcome weighs
#' \eqn{c} = `cost` times a false alarm (Berk 2019); with `cost = 1` it
#' is the error rate. [fair()] adds intervals and ratios between groups
#' at one cut.
#'
#' `w` are counts: a row of weight 3 stands for three cases, so that a
#' table of risk level by outcome can be given as its cells; the result
#' is that of the expanded rows. They are not survey weights: no design
#' enters the variances. The areas and DeLong's components are computed
#' from the cumulative counts at the sorted distinct scores, in order
#' \eqn{n \log n}{n log n} (the midrank identity of Sun and Xu 2014),
#' with no matrix of pairs. Missing values are refused.
#'
#' @param score The score of each case: finite numbers, none missing;
#'   higher means more risk.
#' @param y The outcome of each case: 0 or 1 (or `FALSE` or `TRUE`),
#'   both present.
#' @param grp `NULL` or the group of each case: labels.
#' @param w `NULL` or the number of cases each row stands for: positive
#'   numbers.
#' @param score2 `NULL` or a second score of the same cases, compared
#'   with `score` by the paired test.
#' @param bins The number of bins: one whole number from 2.
#' @param cut `NULL` or the cuts at which to classify: finite numbers.
#' @param cost The cost of a missed outcome relative to a false alarm:
#'   one positive number.
#' @param prob `NULL` (the score is taken as a probability when every
#'   value lies in 0 to 1), or `TRUE` or `FALSE` to say whether it is
#'   one. The Brier score and the calibration measures are computed for
#'   probabilities only.
#' @param level The confidence level of the intervals: one number
#'   strictly between 0 and 1.
#' @return An object of class `rskval`, a list of data frames with the
#'   group in `grp` (`"all"` for all cases, then one row per group):
#'   `auc` (`grp`, `n`, `n1`, `n0`, the cases with and without the
#'   outcome, `auc`, `se`, `lo`, `hi`); `dif`, `NULL` without `grp`,
#'   otherwise one row per pair of groups (`g1`, `g2`, `dif`, the first
#'   area less the second, `se`, `z`, `p`); `pair`, `NULL` without
#'   `score2`, otherwise (`grp`, `auc1`, `auc2`, `dif`, `se`, `z`, `p`);
#'   `brier` (`grp`, `brier`, `rel`, `res`, `unc`, `scaled`) and `cal`
#'   (`grp`, `int`, `intlo`, `inthi`, `slope`, `slopelo`, `slopehi`,
#'   `citl`, `citllo`, `citlhi`, `oe`, `ece`, `mce`, `hl`, `hldf`,
#'   `hlp`), both `NULL` when the score is not a probability; `tab`, one
#'   row per group and bin (`grp`, `bin`, `n`, `events`, `pred`, the mean
#'   score, `obs`, the outcome rate, `lo`, `hi`); `thr`, `NULL` without
#'   `cut`, otherwise one row per group and cut (`grp`, `cut`, `tp`, `fp`,
#'   `tn`, `fn`, `sens`, `spec`, `ppv`, `npv`, `cerr`); and `n`, `prob`,
#'   `bins`, `cost` and `level`. A measure that cannot be computed in a
#'   group (one outcome only) is `NA`.
#' @references
#'   Hanley, J. A. and McNeil, B. J. (1982). The meaning and use of the
#'   area under a receiver operating characteristic (ROC) curve.
#'   *Radiology*, 143(1), 29-36. \doi{10.1148/radiology.143.1.7063747}
#'
#'   DeLong, E. R., DeLong, D. M. and Clarke-Pearson, D. L. (1988).
#'   Comparing the areas under two or more correlated receiver operating
#'   characteristic curves: a nonparametric approach. *Biometrics*,
#'   44(3), 837-845. \doi{10.2307/2531595}
#'
#'   Brier, G. W. (1950). Verification of forecasts expressed in terms of
#'   probability. *Monthly Weather Review*, 78(1), 1-3.
#'   \doi{10.1175/1520-0493(1950)078<0001:VOFEIT>2.0.CO;2}
#'
#'   Murphy, A. H. (1973). A new vector partition of the probability
#'   score. *Journal of Applied Meteorology*, 12(4), 595-600.
#'   \doi{10.1175/1520-0450(1973)012<0595:ANVPOT>2.0.CO;2}
#'
#'   Cox, D. R. (1958). Two further applications of a model for binary
#'   regression. *Biometrika*, 45(3-4), 562-565.
#'   \doi{10.1093/biomet/45.3-4.562}
#'
#'   Hosmer, D. W. and Lemeshow, S. (1980). Goodness of fit tests for the
#'   multiple logistic regression model. *Communications in Statistics -
#'   Theory and Methods*, 9(10), 1043-1069.
#'   \doi{10.1080/03610928008827941}
#'
#'   Steyerberg, E. W., Vickers, A. J., Cook, N. R., Gerds, T., Gonen,
#'   M., Obuchowski, N., Pencina, M. J. and Kattan, M. W. (2010).
#'   Assessing the performance of prediction models: a framework for
#'   traditional and novel measures. *Epidemiology*, 21(1), 128-138.
#'   \doi{10.1097/EDE.0b013e3181c30fb2}
#'
#'   Sun, X. and Xu, W. (2014). Fast implementation of DeLong's algorithm
#'   for comparing the areas under correlated receiver operating
#'   characteristic curves. *IEEE Signal Processing Letters*, 21(11),
#'   1389-1393. \doi{10.1109/LSP.2014.2337313}
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal
#'   Justice Settings*. Springer, Cham.
#'
#'   Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
#'   fiducial limits illustrated in the case of the binomial.
#'   *Biometrika*, 26(4), 404-413. \doi{10.1093/biomet/26.4.404}
#' @seealso [fair()] and [fairdf()] for error rates at one cut by group,
#'   [lnroc()] for lineup ROC curves.
#' @examples
#' set.seed(3)
#' n <- 500
#' g <- sample(c("a", "b"), n, TRUE)
#' lp <- rnorm(n, -0.5)
#' y <- rbinom(n, 1, plogis(lp))
#' p <- plogis(1.4 * lp + 0.2) # too extreme, and too high
#' r <- rskval(p, y, grp = g)
#' r
#' r$cal[1, c("int", "slope", "citl", "oe")]
#' op <- par(no.readonly = TRUE)
#' plot(r)
#' par(op)
#' # a tool with four levels, given as a table of counts
#' lv <- rskval(c(1, 2, 3, 4, 1, 2, 3, 4), rep(0:1, each = 4),
#'              w = c(120, 90, 60, 20, 10, 25, 40, 35), cut = 2:3,
#'              cost = 5)
#' lv$tab
#' lv$thr
#' try(rskval(c(0.1, 0.2), c(1, 1)))
#' @export
rskval <- function(
  score,
  y,
  grp = NULL,
  w = NULL,
  score2 = NULL,
  bins = 10,
  cut = NULL,
  cost = 1,
  prob = NULL,
  level = 0.95
) {
  fn <- "rskval"
  d <- .rvin(score, y, grp, w, score2, prob, fn)
  bins <- .cknum(bins, "bins", fn, min = 2, whole = TRUE)
  if (!is.null(cut)) cut <- .cknum(cut, "cut", fn, scalar = FALSE)
  cost <- .cknum(cost, "cost", fn, positive = TRUE)
  d[["cut"]] <- cut
  d[["cost"]] <- cost
  level <- .evlev(level, fn)
  z <- stats::qnorm(1 - (1 - level) / 2)
  lab <- c("all", d[["glev"]])
  parts <- lapply(seq_along(lab), function(k) {
    i <- if (k == 1L) rep(TRUE, length(d[["s"]])) else d[["g"]] == k - 1L
    .rvone(d, i, lab[k], bins, z, level)
  })
  bind <- function(nm) {
    r <- do.call(rbind, lapply(parts, `[[`, nm))
    if (!is.null(r)) row.names(r) <- NULL
    r
  }
  auc <- bind("auc")
  structure(
    list(
      auc = auc[setdiff(names(auc), "var")],
      dif = if (length(lab) > 1L) .rvdif(auc[-1L, ]),
      pair = bind("pair"), brier = bind("brier"), cal = bind("cal"),
      tab = bind("tab"), thr = bind("thr"), n = sum(d[["w"]]),
      prob = d[["prob"]], bins = bins, cost = cost, level = level
    ),
    class = "rskval"
  )
}

#' @export
print.rskval <- function(x, ...) {
  cat("rskval: ", format(x[["n"]]), " cases; area under the ROC curve (",
      format(100 * x[["level"]]), "% intervals)\n", sep = "")
  print(x[["auc"]], row.names = FALSE)
  if (!is.null(x[["dif"]])) {
    cat("difference of areas between groups:\n")
    print(x[["dif"]], row.names = FALSE)
  }
  if (!is.null(x[["pair"]])) {
    cat("score against score2, paired:\n")
    print(x[["pair"]], row.names = FALSE)
  }
  if (!is.null(x[["thr"]])) {
    cat("at the cuts (cost of a missed outcome ", format(x[["cost"]]),
        "):\n", sep = "")
    print(x[["thr"]], row.names = FALSE)
  }
  if (!is.null(x[["brier"]])) {
    cat("Brier score:\n")
    print(x[["brier"]], row.names = FALSE)
    cat("calibration:\n")
    print(x[["cal"]][c("grp", "int", "slope", "citl", "oe", "ece", "hlp")],
          row.names = FALSE)
  }
  invisible(x)
}

#' @export
plot.rskval <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  fn <- "rskval"
  d <- x[["tab"]]
  gs <- unique(d[["grp"]])
  if (length(gs) > 1L) gs <- gs[-1L]
  d <- d[d[["grp"]] %in% gs, ]
  cl <- .pcols(length(gs), col, pal, fn)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  yl <- c(0, max(d[["hi"]], if (x[["prob"]]) 1 else 0))
  graphics::plot(
    range(d[["pred"]], if (x[["prob"]]) c(0, 1)), yl, type = "n",
    xlab = if (x[["prob"]]) "Predicted probability" else "Score",
    ylab = "Observed rate", ...
  )
  graphics::title(main = .pmain(main, "Observed rate by score", fn),
                  font.main = 2, cex.main = 1.05)
  if (x[["prob"]]) graphics::abline(0, 1, lty = 2, col = "grey50")
  for (k in seq_along(gs)) {
    s <- d[d[["grp"]] == gs[k], ]
    graphics::segments(s[["pred"]], s[["lo"]], s[["pred"]], s[["hi"]],
                       col = cl[k])
    graphics::lines(s[["pred"]], s[["obs"]], type = "b", pch = 19,
                    col = cl[k], lwd = 2)
  }
  if (length(gs) > 1L) {
    graphics::legend("topleft", legend = gs, col = cl, lwd = 2, bty = "n")
  }
  invisible(d)
}

#' The arguments of rskval(), checked.
#' @noRd
.rvin <- function(score, y, grp, w, score2, prob, fn) {
  s <- .cknum(score, "score", fn, scalar = FALSE)
  n <- length(s)
  yy <- .ev01(y, "y", n, fn)
  wt <- if (is.null(w)) rep(1, n) else .evnum(w, "w", n, fn, positive = TRUE)
  if (all(yy == 1) || all(yy == 0)) {
    .ckstop(fn, "`y` must hold both outcomes, 0 and 1")
  }
  s2 <- if (!is.null(score2)) .evnum(score2, "score2", n, fn)
  gr <- list(code = rep(1L, n), lev = character())
  if (!is.null(grp)) gr <- .eblab(grp, "grp", fn, n)
  in01 <- all(s >= 0 & s <= 1)
  if (is.null(prob)) {
    prob <- in01
  } else if (.ckflag(prob, "prob", fn) && !in01) {
    .ckstop(fn, "`score` must lie in 0 to 1 to be a probability (`prob`)")
  }
  list(s = as.numeric(s), y = yy, w = wt, s2 = s2, g = gr[["code"]],
       glev = gr[["lev"]], prob = prob)
}

#' The mean of psi over the other outcome for each row: V10 for a row
#' with the outcome, V01 for one without, with the area and the weights
#' of the two outcomes.
#' @noRd
.rvpsi <- function(s, y, w) {
  u <- sort(unique(s))
  j <- match(s, u)
  a <- .evtab(j, w * y, length(u))
  b <- .evtab(j, w * (1 - y), length(u))
  m <- sum(a)
  n <- sum(b)
  v10 <- (cumsum(b) - b / 2) / n
  v01 <- (m - cumsum(a) + a / 2) / m
  v <- ifelse(y == 1, v10[j], v01[j])
  list(v = v, auc = sum(a * v10) / m, m = m, n = n)
}

#' DeLong's variance of the area (or of a difference of areas) from the
#' rows' components v, centred at est.
#' @noRd
.rvvar <- function(v, est, y, w, m, n) {
  if (!(m > 1) || !(n > 1)) {
    return(NA_real_)
  }
  e <- w * (v - est)^2
  sum(e[y == 1]) / (m - 1) / m + sum(e[y == 0]) / (n - 1) / n
}

#' Every measure of the rows i, labelled g.
#' @noRd
.rvone <- function(d, i, g, bins, z, level) {
  s <- d[["s"]][i]
  y <- d[["y"]][i]
  w <- d[["w"]][i]
  n1 <- sum(w * y)
  n0 <- sum(w) - n1
  both <- n1 > 0 && n0 > 0
  a <- if (both) .rvpsi(s, y, w)
  est <- if (both) a[["auc"]] else NA_real_
  v <- if (both) .rvvar(a[["v"]], est, y, w, n1, n0) else NA_real_
  ci <- .rvlogit(est, sqrt(v), z)
  r <- list(auc = data.frame(grp = g, n = sum(w), n1 = n1, n0 = n0,
                             auc = est, se = sqrt(v), lo = ci[1L],
                             hi = ci[2L], var = v))
  if (!is.null(d[["s2"]])) {
    r[["pair"]] <- .rvpair(a, d[["s2"]][i], y, w, g, both)
  }
  b <- .rvbin(s, w, bins)
  r[["tab"]] <- .rvtab(b, s, y, w, g, level)
  if (!is.null(d[["cut"]])) {
    r[["thr"]] <- .rvthr(s, y, w, g, d[["cut"]], d[["cost"]])
  }
  if (d[["prob"]]) {
    r[["brier"]] <- .rvbrier(r[["tab"]], s, y, w, g)
    r[["cal"]] <- .rvcal(r[["tab"]], s, y, w, g, z)
  }
  r
}

#' The classification of the rows at each cut (positive above it).
#' @noRd
.rvthr <- function(s, y, w, g, cut, cost) {
  m <- vapply(cut, function(k) {
    pos <- s > k
    c(sum(w[pos & y == 1]), sum(w[pos & y == 0]), sum(w[!pos & y == 0]),
      sum(w[!pos & y == 1]))
  }, numeric(4))
  tp <- m[1L, ]
  fp <- m[2L, ]
  tn <- m[3L, ]
  fn <- m[4L, ]
  data.frame(
    grp = g, cut = cut, tp = tp, fp = fp, tn = tn, fn = fn,
    sens = tp / (tp + fn), spec = tn / (tn + fp), ppv = tp / (tp + fp),
    npv = tn / (tn + fn),
    cerr = (cost * fn + fp) / (cost * (tp + fn) + fp + tn)
  )
}

#' The interval of an area on the logit scale (NA at 0, 1 or no se).
#' @noRd
.rvlogit <- function(a, se, z) {
  if (is.na(a) || is.na(se) || a <= 0 || a >= 1) {
    return(c(NA_real_, NA_real_))
  }
  h <- z * se / (a * (1 - a))
  stats::plogis(stats::qlogis(a) + c(-h, h))
}

#' The paired comparison of the two scores of the rows.
#' @noRd
.rvpair <- function(a, s2, y, w, g, both) {
  o <- data.frame(grp = g, auc1 = NA_real_, auc2 = NA_real_,
                  dif = NA_real_, se = NA_real_, z = NA_real_,
                  p = NA_real_)
  if (!both) {
    return(o)
  }
  b <- .rvpsi(s2, y, w)
  df <- a[["auc"]] - b[["auc"]]
  se <- sqrt(.rvvar(a[["v"]] - b[["v"]], df, y, w, a[["m"]], a[["n"]]))
  o[1L, -1L] <- c(a[["auc"]], b[["auc"]], df, se, df / se,
                  2 * stats::pnorm(-abs(df / se)))
  o
}

#' The differences of the areas of every pair of groups.
#' @noRd
.rvdif <- function(a) {
  k <- nrow(a)
  if (k < 2L) {
    return(NULL)
  }
  ij <- which(upper.tri(diag(k)), arr.ind = TRUE)
  ij <- ij[order(ij[, 1L], ij[, 2L]), , drop = FALSE]
  i <- ij[, 1L]
  j <- ij[, 2L]
  df <- a[["auc"]][i] - a[["auc"]][j]
  se <- sqrt(a[["var"]][i] + a[["var"]][j])
  data.frame(g1 = a[["grp"]][i], g2 = a[["grp"]][j], dif = df, se = se,
             z = df / se, p = 2 * stats::pnorm(-abs(df / se)))
}

#' The bin of each row: every distinct score when there are at most
#' `bins`, otherwise `bins` groups of equal weight in order of the
#' score, equal scores together; numbered from 1 without gaps.
#' @noRd
.rvbin <- function(s, w, bins) {
  u <- sort(unique(s))
  j <- match(s, u)
  if (length(u) <= bins) {
    return(j)
  }
  wu <- .evtab(j, w, length(u))
  cw <- cumsum(wu)
  b <- pmin(pmax(ceiling(bins * cw / cw[length(cw)] - 1e-9), 1), bins)
  match(b, unique(b))[j]
}

#' The table of the bins.
#' @noRd
.rvtab <- function(b, s, y, w, g, level) {
  nb <- max(b)
  n <- .evtab(b, w, nb)
  ev <- .evtab(b, w * y, nb)
  a <- 1 - level
  lo <- ifelse(ev > 0, stats::qbeta(a / 2, ev, n - ev + 1), 0)
  hi <- ifelse(ev < n, stats::qbeta(1 - a / 2, ev + 1, n - ev), 1)
  data.frame(grp = g, bin = seq_along(n), n = n, events = ev,
             pred = .evtab(b, w * s, nb) / n, obs = ev / n,
             lo = lo, hi = hi)
}

#' The Brier score and Murphy's decomposition on the bins of tab.
#' @noRd
.rvbrier <- function(tab, s, y, w, g) {
  N <- sum(w)
  ob <- sum(w * y) / N
  bs <- sum(w * (s - y)^2) / N
  unc <- ob * (1 - ob)
  data.frame(
    grp = g, brier = bs,
    rel = sum(tab[["n"]] * (tab[["pred"]] - tab[["obs"]])^2) / N,
    res = sum(tab[["n"]] * (tab[["obs"]] - ob)^2) / N, unc = unc,
    scaled = if (unc > 0) 1 - bs / unc else NA_real_
  )
}

#' The logistic regression of y on the columns of X with offset off and
#' counts w, by Newton-Raphson from 0: the coefficients and their
#' variance, or NULL when there is no finite maximum.
#' @noRd
.rvlgt <- function(X, y, w, off) {
  b <- numeric(ncol(X))
  for (it in 1:100) {
    p <- stats::plogis(off + drop(X %*% b))
    v <- .evinv(crossprod(X * (w * p * (1 - p)), X))
    if (is.null(v)) {
      return(NULL)
    }
    st <- drop(v %*% crossprod(X, w * (y - p)))
    b <- b + st
    if (!all(is.finite(b)) || max(abs(b)) > 1e6) {
      return(NULL)
    }
    if (max(abs(st)) < 1e-10) {
      return(list(b = b, v = v))
    }
  }
  NULL
}

#' The calibration measures.
#' @noRd
.rvcal <- function(tab, s, y, w, g, z) {
  N <- sum(w)
  o <- data.frame(grp = g, int = NA_real_, intlo = NA_real_,
                  inthi = NA_real_, slope = NA_real_, slopelo = NA_real_,
                  slopehi = NA_real_, citl = NA_real_, citllo = NA_real_,
                  citlhi = NA_real_, oe = sum(w * y) / sum(w * s))
  if (all(s > 0 & s < 1)) {
    lp <- stats::qlogis(s)
    f <- .rvlgt(cbind(1, lp), y, w, 0)
    if (!is.null(f)) {
      se <- sqrt(diag(f[["v"]]))
      o[1L, 2:7] <- c(f[["b"]][1L] + c(0, -z, z) * se[1L],
                      f[["b"]][2L] + c(0, -z, z) * se[2L])
    }
    f <- .rvlgt(matrix(1, length(y), 1L), y, w, lp)
    if (!is.null(f)) {
      o[1L, 8:10] <- f[["b"]] + c(0, -z, z) * sqrt(f[["v"]][1L])
    }
  }
  gap <- abs(tab[["obs"]] - tab[["pred"]])
  E <- tab[["n"]] * tab[["pred"]]
  # a bin predicted 0 or 1 adds nothing when it is right, infinity when not
  ok <- E > 0 & tab[["pred"]] < 1
  hl <- sum(ifelse(ok, (tab[["events"]] - E)^2 / (E * (1 - tab[["pred"]])),
                   ifelse(tab[["events"]] == E, 0, Inf)))
  df <- nrow(tab) - 2
  o[["ece"]] <- sum(tab[["n"]] * gap) / N
  o[["mce"]] <- max(gap)
  o[["hl"]] <- hl
  o[["hldf"]] <- df
  o[["hlp"]] <- if (df >= 1) {
    stats::pchisq(hl, df, lower.tail = FALSE)
  } else {
    NA_real_
  }
  o
}
