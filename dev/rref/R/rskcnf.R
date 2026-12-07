# Risk-assessment family (rsk): the confusion table read both ways, and
# the helpers the family shares (labels, Wilson and Newcombe intervals,
# percentile limits, the seed).

#' Confusion table read by row and by column, for K classes
#'
#' Cross-tabulates the actual class of each case against the class
#' forecast for it and reads the table both ways (Berk 2019, sec. 5.4): by
#' row, the classification accuracy of each actual class (how often cases
#' of that class were forecast correctly; its complement is the false
#' negative or false positive rate); by column, the forecasting accuracy
#' of each forecast class (how often that forecast was right). It adds the
#' base rate and the use (selection) rate of each class, the ratio of the
#' two kinds of error for every pair of classes (the relative cost of the
#' errors that the table implies), the skill of each forecast against
#' forecasting that class for everyone, the mean loss under a loss matrix,
#' Wilson or bootstrap intervals, and, with `grp`, the same for each group
#' with the differences from a base group.
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} are taken as independent
#' draws of a pair (actual class \eqn{Y}, forecast class \eqn{\hat Y}{Yhat})
#' with values in the classes \eqn{1, \dots, K}{1, ..., K}; the forecasts
#' are fixed functions of the cases (the tool is not refitted). The table
#' is \eqn{n_{ab} = \#\{i: Y_i = a, \hat Y_i = b\}}{n_ab = #{i: Y_i = a,
#' Yhat_i = b}}, rows the actual class and columns the forecast, with
#' margins \eqn{n_{a\cdot}}{n_a.}, \eqn{n_{\cdot b}}{n_.b}. The estimands
#' and their estimators (sample proportions) are, for class \eqn{a},
#' \deqn{\begin{aligned}
#'   \mathrm{base}_a &= \Pr(Y = a), & \widehat{\mathrm{base}}_a &=
#'     n_{a\cdot} / n, \\
#'   \mathrm{use}_a &= \Pr(\hat Y = a), & \widehat{\mathrm{use}}_a &=
#'     n_{\cdot a} / n, \\
#'   \mathrm{cacc}_a &= \Pr(\hat Y = a \mid Y = a), &
#'     \widehat{\mathrm{cacc}}_a &= n_{aa} / n_{a\cdot}, \\
#'   \mathrm{facc}_a &= \Pr(Y = a \mid \hat Y = a), &
#'     \widehat{\mathrm{facc}}_a &= n_{aa} / n_{\cdot a},
#' \end{aligned}}{base_a = Pr(Y = a), est. n_a. / n; use_a = Pr(Yhat = a),
#'   est. n_.a / n; cacc_a = Pr(Yhat = a | Y = a), est. n_aa / n_a.;
#'   facc_a = Pr(Y = a | Yhat = a), est. n_aa / n_.a,}
#' with \eqn{\mathrm{cerr}_a = 1 - \mathrm{cacc}_a}{cerr_a = 1 - cacc_a}
#' and \eqn{\mathrm{ferr}_a = 1 - \mathrm{facc}_a}{ferr_a = 1 - facc_a}.
#' With two classes, negative (first) and positive (second), `cerr` of
#' the negative class is the false positive rate, `cerr` of the positive
#' class the false negative rate, `cacc` the specificity and the
#' sensitivity, and `facc` the negative and the positive predictive value.
#' Overall, \eqn{\mathrm{acc} = \sum_a n_{aa} / n}{acc = sum_a n_aa / n}
#' and `err` is its complement.
#'
#' @section Error ratios (implied relative costs):
#' For classes \eqn{a} before \eqn{b}, `ratio` is
#' \deqn{r_{ab} = \frac{n_{ab}}{n_{ba}}, \quad \text{estimating} \quad
#'   \frac{\Pr(Y = a, \hat Y = b)}{\Pr(Y = b, \hat Y = a)}.}{r_ab = n_ab /
#'   n_ba, estimating Pr(Y = a, Yhat = b) / Pr(Y = b, Yhat = a).}
#' With classes 0 and 1 this is false positives over false negatives. A
#' procedure that accepts \eqn{r} false positives for each false negative
#' behaves as if a false negative cost \eqn{r} times a false positive
#' (Berk 2019, secs. 5.3 and 7.1): the ratio is the cost ratio of false
#' negatives to false positives implied by the table, to be compared with
#' the ratio the stakeholders asked for. It is `Inf` when
#' \eqn{n_{ba} = 0 < n_{ab}}{n_ba = 0 < n_ab} and `NaN` when both are 0.
#'
#' @section Loss and skill:
#' With loss matrix \eqn{L} (\eqn{L_{ab}}{L_ab} the loss of forecasting
#' \eqn{b} for a case of class \eqn{a}; the 0-1 loss when `loss` is
#' `NULL`), the mean loss and the least mean loss of one forecast for
#' everyone are
#' \deqn{\mathrm{loss} = \frac{1}{n} \sum_{a,b} n_{ab} L_{ab}, \qquad
#'   \mathrm{lossk} = \min_b \frac{1}{n} \sum_a n_{a\cdot} L_{ab}, \qquad
#'   \mathrm{skill} = 1 - \frac{\mathrm{loss}}{\mathrm{lossk}}.}{loss =
#'   sum_ab n_ab L_ab / n, lossk = min_b sum_a n_a. L_ab / n, skill = 1 -
#'   loss / lossk.}
#' Under the 0-1 loss, `loss` is `err` and `lossk` is one minus the
#' largest base rate: the error of forecasting the modal class for
#' everyone. `skill` is positive when the forecasts do better than that,
#' and can be very negative for a tool tuned to unequal costs when it is
#' judged by the 0-1 loss. By class, the skill of forecast \eqn{a}
#' compares its forecasting error with the error of forecasting \eqn{a}
#' for every case, which is \eqn{1 - \mathrm{base}_a}{1 - base_a}:
#' \deqn{\mathrm{skill}_a = 1 - \frac{1 - \widehat{\mathrm{facc}}_a}{1 -
#'   \widehat{\mathrm{base}}_a}.}{skill_a = 1 - (1 - facc_a) / (1 -
#'   base_a).}
#'
#' @section Wrong forecasts per right forecast:
#' For forecast class \eqn{a}, `fpt` is the number of wrong forecasts of
#' \eqn{a} for each right one,
#' \deqn{\mathrm{fpt}_a = \frac{n_{\cdot a} - n_{aa}}{n_{aa}}, \qquad
#'   \widehat{\mathrm{facc}}_a = \frac{1}{1 + \mathrm{fpt}_a}.}{fpt_a =
#'   (n_.a - n_aa) / n_aa, facc_a = 1 / (1 + fpt_a).}
#' With two classes it is false positives per true positive. The identity
#' is the ceiling Berk and Hyatt (2015) point to: a tool tuned to accept
#' \eqn{r} false positives for each true positive cannot have a
#' forecasting accuracy of the positive class above \eqn{1 / (1 + r)}
#' (one third for \eqn{r = 2}), whatever the learner. `fpt` is `Inf` for a
#' class forecast but never rightly, `NaN` for one never forecast.
#'
#' @section Intervals:
#' With `nboot = 0`, each proportion \eqn{x / m} above (`base`, `use`,
#' `cacc`, `facc`, `acc`) has the Wilson (1927) score interval at normal
#' quantile \eqn{z = \Phi^{-1}((1 + \mathrm{level}) / 2)}{z = qnorm((1 +
#' level) / 2)}:
#' \deqn{\frac{x + z^2 / 2}{m + z^2} \pm \frac{z}{m + z^2}
#'   \sqrt{\frac{x (m - x)}{m} + \frac{z^2}{4}},}{(x + z^2 / 2) / (m +
#'   z^2) +- z / (m + z^2) sqrt(x (m - x) / m + z^2 / 4),}
#' the set of \eqn{p} with \eqn{(x - m p)^2 \le z^2 m p (1 - p)}{(x - m
#' p)^2 <= z^2 m p (1 - p)}; for `cacc` and `facc` it is conditional on
#' the margin \eqn{m}. The ratio \eqn{r_{ab}}{r_ab} is the odds
#' \eqn{\pi / (1 - \pi)}{pi / (1 - pi)} of \eqn{\pi = n_{ab} / (n_{ab} +
#' n_{ba})}{pi = n_ab / (n_ab + n_ba)}, a binomial proportion given the
#' number of errors of the pair: its limits are the odds of the Wilson
#' limits of \eqn{\pi}{pi}. The skills and the loss have no interval
#' (`NaN`). A difference between a group and the base group has
#' Newcombe's (1998) hybrid score interval (his method 10): with
#' \eqn{(l_1, u_1)}, \eqn{(l_2, u_2)} the Wilson limits of the two
#' proportions \eqn{p_1}, \eqn{p_2},
#' \deqn{\Big(p_1 - p_2 - \sqrt{(p_1 - l_1)^2 + (u_2 - p_2)^2}, \;
#'   p_1 - p_2 + \sqrt{(u_1 - p_1)^2 + (p_2 - l_2)^2}\Big).}{(p1 - p2 -
#'   sqrt((p1 - l1)^2 + (u2 - p2)^2), p1 - p2 + sqrt((u1 - p1)^2 + (p2 -
#'   l2)^2)).}
#' These intervals are asymptotic (score intervals keep close to nominal
#' coverage for small \eqn{m}); they are not simultaneous.
#'
#' With `nboot > 0`, all intervals (the skills and the loss included) are
#' percentile bootstrap intervals (Efron and Tibshirani 1993): the cases
#' of each group are resampled with replacement `nboot` times, separately
#' by group (group sizes fixed), every statistic is recomputed, and the
#' limits are the \eqn{(1 - \mathrm{level}) / 2}{(1 - level) / 2} and
#' \eqn{(1 + \mathrm{level}) / 2}{(1 + level) / 2} quantiles (type 7 of
#' [stats::quantile()]) of the finite replicates; for a ratio the
#' quantiles are taken of \eqn{\pi}{pi} and turned into odds. Resampling
#' cases is drawing the \eqn{K^2} cell counts from a multinomial
#' distribution with the observed shares, which is how it is computed.
#' A replicate with an empty denominator is left out of that statistic.
#' The bootstrap treats the forecasts as given: it does not carry the
#' uncertainty of fitting the tool (see [optbs()] for that).
#'
#' @section Algorithm and assumptions:
#' One pass tabulates the \eqn{K \times K}{K x K} counts of each group;
#' every statistic is a closed form of the counts; a bootstrap replicate
#' is a multinomial draw of the cells from R's generator at `seed`
#' (restored afterwards). Nothing is iterated. The intervals assume the
#' cases are independent draws and the forecasts fixed (see Setting);
#' with clustered cases (several per person or officer) they are too narrow.
#'
#' @section Conventions:
#' Missing values are refused. Classes are the union of the values of `y`
#' and `pred`: a factor's levels in their order (those of `y` first),
#' otherwise sorted as text, byte by byte (so `"10"` before `"2"`; use a
#' factor for another order); a class
#' never forecast has `facc` `NaN`, one never observed `cacc` `NaN`.
#' Groups are ordered the same way. The result does not depend on the
#' order of the cases. Computing time is linear in `n` plus
#' `nboot` times \eqn{K^2} per group.
#'
#' @section What it does not do:
#' It does not choose a cut-off (see [cstcut()]), measure discrimination
#' or calibration of a score (see `rskval()`, [lnroc()]), or test whether
#' the groups differ; it does not say which of the rates ought to be equal
#' between groups, and when base rates differ they cannot all be
#' ([impfpr()]). [fair()] gives the two-class rates with ratios to a base
#' group and [fairdf()] the differences in flagging; `cnftab()` adds the
#' reading by column for any number of classes, the error ratios, the
#' skill and the loss. With two classes its `cacc`, `facc` and Wilson
#' limits equal `tnr`/`tpr` and `npv`/`ppv` of [fair()].
#'
#' @param y The actual class of each case: numbers, text, a factor or
#'   `TRUE`/`FALSE`, no missing values.
#' @param pred The class forecast for each case, in the labels of `y`.
#' @param grp `NULL`, or the group of each case: labels, no missing values.
#' @param loss `NULL` for the 0-1 loss, or a K x K matrix: entry
#'   `[a, b]` the loss of forecasting class `b` for a case of class `a`,
#'   non-negative, 0 on the diagonal.
#' @param base The group the differences are taken against: its label or
#'   its position from 1. Default 1, the first group.
#' @param level The confidence level, strictly between 0 and 1. Default 0.95.
#' @param nboot 0 (the default) for Wilson and Newcombe intervals, or the
#'   number of bootstrap replicates for percentile intervals.
#' @param seed `NULL` to draw from R's generator (so that [set.seed()]
#'   fixes the draws), or one whole number: the generator is set from it
#'   and restored afterwards.
#' @return A list of class `"cnftab"`:
#'   \item{tab}{The table of counts, rows the actual class and columns the
#'     forecast; with `grp`, a named list of one table per group.}
#'   \item{cls}{A data frame with one row per group and class: `group`
#'     (`"all"` without `grp`), `class`, `n` (cases of the class), `nf`
#'     (cases forecast in it), `base`, `use`, `cacc`, `facc`, each
#'     followed by its limits (`baselo`, `basehi`, ...), `cerr`, `ferr`,
#'     `fpt`, and `skill` with `skilllo`, `skillhi`.}
#'   \item{pair}{A data frame with one row per group and pair of classes:
#'     `group`, `a`, `b`, `nab` (actual `a` forecast `b`), `nba`, `ratio`
#'     (`nab / nba`), `lo`, `hi`.}
#'   \item{sum}{A data frame with one row per group: `group`, `n`, `acc`,
#'     `acclo`, `acchi`, `err`, `loss`, `losslo`, `losshi`, `lossk`,
#'     `skill`, `skilllo`, `skillhi`.}
#'   \item{dif}{`NULL` with one group; otherwise a data frame with one row
#'     per other group, statistic (`stat`: `"base"`, `"use"`, `"cacc"`,
#'     `"facc"`) and class: `est` (the group's value minus the base
#'     group's), `lo`, `hi`.}
#'   \item{lev}{The class labels.}
#'   \item{base}{The base group's label.}
#'   \item{ci}{`"wilson"` or `"bootstrap"`.}
#'   \item{level, nboot}{As given.}
#' @references Berk, R. (2019). *Machine Learning Risk Assessments in
#'   Criminal Justice Settings*. Springer.
#'   \doi{10.1007/978-3-030-02272-3}
#'
#'   Berk, R. and Hyatt, J. (2015). Machine learning forecasts of risk to
#'   inform sentencing decisions. *Federal Sentencing Reporter*, 27(4),
#'   222-228. \doi{10.1525/fsr.2015.27.4.222}
#'
#'   Wilson, E. B. (1927). Probable inference, the law of succession, and
#'   statistical inference. *Journal of the American Statistical
#'   Association*, 22(158), 209-212.
#'   \doi{10.1080/01621459.1927.10502953}
#'
#'   Newcombe, R. G. (1998). Interval estimation for the difference
#'   between independent proportions: comparison of eleven methods.
#'   *Statistics in Medicine*, 17(8), 873-890.
#'   \doi{10.1002/(SICI)1097-0258(19980430)17:8<873::AID-SIM779>3.0.CO;2-I}
#'
#'   Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the
#'   Bootstrap*. New York: Chapman and Hall.
#'   \doi{10.1007/978-1-4899-4541-9}
#' @seealso [cstcut()] for the cut that gives a wanted ratio; [fair()],
#'   [fairdf()] and [impfpr()] for two-class fairness tables; [eqthr()]
#'   and [eqbase()] for remedies.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' y <- rbinom(400, 1, 0.2)
#' p <- as.integer(plogis(rnorm(400, 2 * y - 1.5)) > 0.4)
#' r <- cnftab(y, p)
#' r
#' r$pair
#' g <- rep(c("a", "b"), 200)
#' cnftab(y, p, g)$dif
#' @export
cnftab <- function(y, pred, grp = NULL, loss = NULL, base = 1, level = 0.95,
                   nboot = 0, seed = NULL) {
  fn <- "cnftab"
  y <- .rklab(y, "y", fn)
  n <- length(y)
  pred <- .rklab(pred, "pred", fn, n)
  g <- .rkgrp(grp, fn, n)
  z <- .rklvl(level, fn)
  nb <- .rknb(nboot, fn)
  lev <- .rkcls(y, pred)
  l <- .rkloss(loss, length(lev), fn)
  b <- .rkbase(base, levels(g), fn)
  yf <- factor(as.character(y), levels = lev)
  pf <- factor(as.character(pred), levels = lev)
  tabs <- lapply(split(seq_len(n), g), function(i) {
    unclass(table(yf[i], pf[i], dnn = c("actual", "forecast")))
  })
  bts <- if (nb > 0L) {
    .rksd(seed, fn, lapply(tabs, .rkbt, l = l, nboot = nb))
  }
  r <- lapply(seq_along(tabs), function(j) {
    .rkcnf1(tabs[[j]], l, z, lev, names(tabs)[j], bts[[j]])
  })
  bind <- function(w) do.call(rbind, lapply(r, `[[`, w))
  out <- list(
    tab = if (is.null(grp)) tabs[[1L]] else tabs,
    cls = bind("cls"), pair = bind("pair"), sum = bind("sum"),
    dif = if (length(tabs) > 1L) .rkdif(tabs, b, z, lev, bts),
    lev = lev, base = levels(g)[b],
    ci = if (nb > 0L) "bootstrap" else "wilson", level = level, nboot = nb
  )
  class(out) <- "cnftab"
  out
}

#' @param x A result of `cnftab()`.
#' @param digits The number of decimals printed. Default 4.
#' @inheritParams ctrhon
#' @rdname cnftab
#' @export
print.cnftab <- function(x, digits = 4, ...) {
  tabs <- if (is.list(x$tab)) x$tab else list(all = x$tab)
  for (g in names(tabs)) {
    if (length(tabs) > 1L) {
      cat("Group ", g, "\n", sep = "")
    }
    n <- tabs[[g]]
    cl <- x$cls[x$cls$group == g, ]
    m <- cbind(n, n = cl$n, cacc = round(cl$cacc, digits))
    m <- rbind(m, nf = c(cl$nf, sum(n), NA),
               facc = c(round(cl$facc, digits), NA, NA))
    cat("Actual class by row, forecast by column\n")
    print(m, na.print = "")
    pa <- x$pair[x$pair$group == g, ]
    for (i in seq_len(nrow(pa))) {
      cat(sprintf("errors %s as %s : %s as %s = %s\n", pa$a[i], pa$b[i],
                  pa$b[i], pa$a[i], format(round(pa$ratio[i], digits))))
    }
    s <- x$sum[x$sum$group == g, ]
    cat(sprintf("accuracy %s, loss %s, skill %s\n",
                format(round(s$acc, digits)), format(round(s$loss, digits)),
                format(round(s$skill, digits))))
  }
  cat(sprintf("Intervals: %s, level %s\n", x$ci, format(x$level)))
  invisible(x)
}

#' Wilson score limits of x / m at normal quantile z: a two-column matrix
#' (lo, hi), NaN where m is 0.
#' @noRd
.rkwil <- function(x, m, z) {
  ctr <- (x + z^2 / 2) / (m + z^2)
  h <- z / (m + z^2) * sqrt(x * (m - x) / m + z^2 / 4)
  r <- cbind(lo = pmax(0, ctr - h), hi = pmin(1, ctr + h))
  r[m == 0, ] <- NaN
  r
}

#' Newcombe's hybrid score limits of x1 / m1 - x2 / m2 (method 10).
#' @noRd
.rknwc <- function(x1, m1, x2, m2, z) {
  a <- .rkwil(x1, m1, z)
  b <- .rkwil(x2, m2, z)
  p1 <- x1 / m1
  p2 <- x2 / m2
  d <- p1 - p2
  cbind(
    lo = d - sqrt((p1 - a[, 1L])^2 + (b[, 2L] - p2)^2),
    hi = d + sqrt((a[, 2L] - p1)^2 + (p2 - b[, 1L])^2)
  )
}

#' The level of an interval, strictly between 0 and 1, as the normal
#' quantile of (1 + level) / 2.
#' @noRd
.rklvl <- function(level, fn) {
  v <- .cknum(level, "level", fn)
  if (v <= 0 || v >= 1) {
    .ckstop(fn, "`level` must be strictly between 0 and 1")
  }
  stats::qnorm((1 + v) / 2)
}

#' Labels (numbers, text, a factor, TRUE/FALSE), none missing, n of them.
#' @noRd
.rklab <- function(v, what, fn, n = NULL) {
  ok <- is.factor(v) || is.character(v) || is.numeric(v) || is.logical(v)
  if (!ok || !is.null(dim(v))) {
    .ckstop(fn, "`%s` must be a vector of labels, one per case", what)
  }
  if (!length(v)) {
    .ckstop(fn, "`%s` must hold at least one case", what)
  }
  if (anyNA(v)) {
    .ckstop(fn, "`%s` must have no missing values", what)
  }
  if (!is.null(n) && length(v) != n) {
    .ckstop(fn, "`%s` must have one value per case (%d), not %d", what, n,
            length(v))
  }
  .cktxt(v, what, fn)
}

#' The sorted distinct labels of vectors that are not factors: as text
#' (as.character()), compared byte by byte as [fair()] sorts groups, so
#' that "10" comes before "2".
#' @noRd
.rkord <- function(...) {
  u <- unique(unlist(lapply(list(...), as.character)))
  sort(u, method = "radix")
}

#' The class labels of outcome and forecast together: a factor's levels in
#' their order (the outcome's first), otherwise sorted.
#' @noRd
.rkcls <- function(y, pred) {
  if (!is.factor(y) && !is.factor(pred)) {
    return(.rkord(y, pred))
  }
  a <- if (is.factor(y)) levels(y) else .rkord(y)
  b <- if (is.factor(pred)) levels(pred) else .rkord(pred)
  union(a, b)
}

#' A grouping vector as a factor: the levels of a factor that occur, in
#' their order, otherwise sorted; NULL gives one group, "all".
#' @noRd
.rkgrp <- function(grp, fn, n) {
  if (is.null(grp)) {
    return(factor(rep("all", n)))
  }
  g <- .rklab(grp, "grp", fn, n)
  if (is.factor(g)) {
    return(droplevels(g))
  }
  factor(as.character(g), levels = .rkord(g))
}

#' The base group as a position: a label or a position from 1.
#' @noRd
.rkbase <- function(base, lev, fn) {
  if (length(base) != 1L || is.na(base)) {
    .ckstop(fn, "`base` must be one group's label or position")
  }
  i <- match(as.character(base), lev)
  if (is.na(i) && is.numeric(base) && base == round(base) && base >= 1 &&
        base <= length(lev)) {
    i <- as.integer(base)
  }
  if (is.na(i)) {
    .ckstop(fn, "`base` must be one group's label or position, not %s",
            as.character(base))
  }
  i
}

#' The number of bootstrap replicates: a whole number from 0.
#' @noRd
.rknb <- function(nboot, fn, min = 0) {
  as.integer(.cknum(nboot, "nboot", fn, min = min, max = 1e6, whole = TRUE))
}

#' expr with R's generator set from seed and restored after, or, for a
#' NULL seed, with the caller's stream.
#' @noRd
.rksd <- function(seed, fn, expr) {
  if (is.null(seed)) {
    return(expr)
  }
  .clseed(.ckseed(seed, "seed", fn), expr)
}

#' Percentile limits (quantile type 7) of the finite values of each row
#' of m; NaN for a row without one.
#' @noRd
.rkpct <- function(m, z) {
  a <- stats::pnorm(-z)
  r <- t(apply(m, 1L, function(v) {
    v <- v[is.finite(v)]
    if (!length(v)) {
      return(c(NaN, NaN))
    }
    stats::quantile(v, c(a, 1 - a), names = FALSE, type = 7)
  }))
  colnames(r) <- c("lo", "hi")
  r
}

#' The loss matrix of cnftab(): K x K, finite, non-negative, zero on the
#' diagonal; NULL is the 0-1 loss.
#' @noRd
.rkloss <- function(loss, k, fn) {
  if (is.null(loss)) {
    return(1 - diag(k))
  }
  l <- .cknum(loss, "loss", fn, scalar = FALSE, min = 0)
  if (!is.matrix(l) || nrow(l) != k || ncol(l) != k) {
    .ckstop(fn, "`loss` must be a %d x %d matrix, one row and column per class",
            k, k)
  }
  if (any(diag(l) != 0)) {
    .ckstop(fn, "`loss` must be 0 on its diagonal (a correct forecast)")
  }
  if (all(l == 0)) {
    .ckstop(fn, "`loss` must have a positive entry")
  }
  l
}

#' The statistics of one K x K table of counts n (rows the outcome,
#' columns the forecast) as one vector: base, use, cacc, facc and skill by
#' class, then for each pair a < b the share n_ab / (n_ab + n_ba), then
#' acc, loss, lossk and skill.
#' @noRd
.rkstat <- function(n, l, pr) {
  tot <- sum(n)
  rs <- rowSums(n)
  cs <- colSums(n)
  d <- diag(n)
  facc <- d / cs
  nab <- n[pr]
  nba <- n[pr[, 2:1, drop = FALSE]]
  ls <- sum(n * l) / tot
  lk <- min(colSums(rs * l)) / tot
  c(rs / tot, cs / tot, d / rs, facc, 1 - (1 - facc) / (1 - rs / tot),
    nab / (nab + nba), sum(d) / tot, ls, lk, 1 - ls / lk)
}

#' The class pairs a < b as a two-column index matrix.
#' @noRd
.rkpair <- function(k) {
  if (k < 2L) {
    return(matrix(0L, 0L, 2L))
  }
  t(utils::combn(k, 2L))
}

#' One group's tables for cnftab(): cls, pair and sum, with Wilson limits
#' (bt NULL) or percentile limits from the replicates bt (statistics by row).
#' @noRd
.rkcnf1 <- function(n, l, z, lev, g, bt) {
  k <- nrow(n)
  pr <- .rkpair(k)
  np <- nrow(pr)
  s <- .rkstat(n, l, pr)
  tot <- sum(n)
  rs <- rowSums(n)
  cs <- colSums(n)
  d <- diag(n)
  nab <- n[pr]
  nba <- n[pr[, 2:1, drop = FALSE]]
  nan <- cbind(lo = NaN, hi = NaN)
  if (is.null(bt)) {
    ci <- rbind(
      .rkwil(rs, tot, z), .rkwil(cs, tot, z), .rkwil(d, rs, z),
      .rkwil(d, cs, z), nan[rep(1L, k), , drop = FALSE],
      .rkwil(nab, nab + nba, z), .rkwil(sum(d), tot, z),
      nan[rep(1L, 3L), , drop = FALSE]
    )
  } else {
    ci <- .rkpct(bt, z)
  }
  i <- function(j) (j - 1L) * k + seq_len(k)
  cl <- data.frame(
    group = g, class = lev, n = rs, nf = cs,
    base = s[i(1L)], baselo = ci[i(1L), 1L], basehi = ci[i(1L), 2L],
    use = s[i(2L)], uselo = ci[i(2L), 1L], usehi = ci[i(2L), 2L],
    cacc = s[i(3L)], cacclo = ci[i(3L), 1L], cacchi = ci[i(3L), 2L],
    facc = s[i(4L)], facclo = ci[i(4L), 1L], facchi = ci[i(4L), 2L],
    cerr = 1 - s[i(3L)], ferr = 1 - s[i(4L)], fpt = (cs - d) / d,
    skill = s[i(5L)], skilllo = ci[i(5L), 1L], skillhi = ci[i(5L), 2L],
    stringsAsFactors = FALSE, row.names = NULL
  )
  j <- 5L * k + seq_len(np)
  od <- function(p) p / (1 - p)
  pa <- data.frame(
    group = rep(g, np), a = lev[pr[, 1L]], b = lev[pr[, 2L]], nab = nab,
    nba = nba, ratio = nab / nba, lo = od(ci[j, 1L]), hi = od(ci[j, 2L]),
    stringsAsFactors = FALSE, row.names = NULL
  )
  e <- 5L * k + np
  sm <- data.frame(
    group = g, n = tot, acc = s[e + 1L], acclo = ci[e + 1L, 1L],
    acchi = ci[e + 1L, 2L], err = 1 - s[e + 1L], loss = s[e + 2L],
    losslo = ci[e + 2L, 1L], losshi = ci[e + 2L, 2L], lossk = s[e + 3L],
    skill = s[e + 4L], skilllo = ci[e + 4L, 1L], skillhi = ci[e + 4L, 2L],
    stringsAsFactors = FALSE, row.names = NULL
  )
  list(cls = cl, pair = pa, sum = sm)
}

#' Bootstrap replicates of .rkstat() for one table: nboot multinomial
#' draws of its cells (a resample of its rows with replacement), one
#' column per replicate.
#' @noRd
.rkbt <- function(n, l, nboot) {
  pr <- .rkpair(nrow(n))
  dr <- stats::rmultinom(nboot, sum(n), as.vector(n))
  apply(dr, 2L, function(v) .rkstat(matrix(v, nrow(n)), l, pr))
}

#' The differences of base, use, cacc and facc between each group and the
#' base group: Newcombe limits (bts NULL) or percentile limits.
#' @noRd
.rkdif <- function(tabs, b, z, lev, bts) {
  k <- length(lev)
  cnt <- function(n) {
    list(
      x = c(rowSums(n), colSums(n), diag(n), diag(n)),
      m = c(rep(sum(n), 2L * k), rowSums(n), colSums(n))
    )
  }
  r0 <- cnt(tabs[[b]])
  out <- lapply(setdiff(seq_along(tabs), b), function(g) {
    r <- cnt(tabs[[g]])
    ci <- if (is.null(bts)) {
      .rknwc(r$x, r$m, r0$x, r0$m, z)
    } else {
      i <- seq_len(4L * k)
      .rkpct(bts[[g]][i, , drop = FALSE] - bts[[b]][i, , drop = FALSE], z)
    }
    data.frame(
      group = names(tabs)[g],
      stat = rep(c("base", "use", "cacc", "facc"), each = k),
      class = rep(lev, 4L), est = r$x / r$m - r0$x / r0$m,
      lo = ci[, 1L], hi = ci[, 2L], stringsAsFactors = FALSE,
      row.names = NULL
    )
  })
  do.call(rbind, out)
}
