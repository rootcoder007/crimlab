#' Recalibrate a risk score: logistic (Platt), isotonic or beta
#'
#' Maps a risk score to probabilities that agree with the outcome rates
#' of a calibration sample, by one of three maps fitted to the
#' calibration rows: logistic (Platt) scaling, isotonic regression (pool
#' adjacent violators) or beta calibration. The calibration of the score
#' before and after (Brier score, log loss, calibration intercept and
#' slope) is returned, on the calibration rows and, with `ynew`, on new rows.
#'
#' @param score The scores of the calibration rows: finite numbers;
#'   probabilities strictly between 0 and 1 for `method = "beta"` and for
#'   `link = "logit"`.
#' @param y The outcomes of the calibration rows: 0 or 1 (or `FALSE` and
#'   `TRUE`), both present.
#' @param newscore `NULL`, or scores of new rows to recalibrate.
#' @param method `"platt"`, `"isotonic"` or `"beta"`.
#' @param link For `"platt"`: `"logit"` to regress on the logit of the
#'   score (a probability), `"identity"` on the score itself (any
#'   numbers, such as a points total).
#' @param w `NULL`, or case weights of the calibration rows, none negative.
#' @param ynew `NULL`, or the outcomes of the new rows, for the
#'   calibration before and after on them.
#' @param x A `rcalib` object.
#' @inheritParams cnfprd
#' @param bins The number of equal-count bins of the reliability diagram.
#' @param main,col,pal Title, colours and palette of the plot, for `rcalib()`.
#' @inheritParams adlas
#' @section Notation:
#' Calibration rows \eqn{i = 1, \dots, n}{i = 1, ..., n} with score
#' \eqn{s_i}, outcome \eqn{y_i \in \{0, 1\}}{y_i in {0, 1}} and weight
#' \eqn{w_i} (1 by default). The map \eqn{\hat g}{g_hat} gives the recalibrated
#' probability \eqn{\hat g(s)}{g_hat(s)}; it estimates \eqn{g(s) = P(Y = 1 \mid
#' S =
#' s)}{g(s) = P(Y = 1 | S = s)}.
#' @section Logistic (Platt) scaling:
#' \deqn{\hat g(s) = \frac{1}{1 + \exp\{-(a + b\, h(s))\}}}{g(s) = 1 /
#' (1 + exp(-(a + b h(s))))}
#' with \eqn{h(s) = \log\{s/(1 - s)\}}{h(s) = log(s / (1 - s))} (`link =
#' "logit"`) or \eqn{h(s) = s}, and \eqn{(a, b)} the weighted maximum
#' likelihood estimates of the logistic regression of \eqn{y} on
#' \eqn{h(s)} (Platt 2000). Platt's adjustment of the 0/1 targets is not
#' applied.
#' @section Beta calibration:
#' \deqn{\hat g(s) = \frac{1}{1 + \exp\{-(c + a \log s - b \log(1 -
#' s))\}}}{g(s) = 1 / (1 + exp(-(c + a log s - b log(1 - s))))}
#' fitted by weighted maximum likelihood (Kull, Silva Filho and Flach
#' 2017). The map is monotone when \eqn{a, b \ge 0}{a, b >= 0}: as in
#' their software, when the fit gives \eqn{a < 0}, the model is refitted
#' without \eqn{\log s}{log s} (\eqn{a = 0}); then, when \eqn{b < 0},
#' without \eqn{\log(1 - s)}{log(1 - s)} (\eqn{b = 0}). With \eqn{a = b}
#' it is logistic scaling on the logit.
#' @section Isotonic regression:
#' \eqn{\hat g}{g_hat} is the non-decreasing step function minimising
#' \eqn{\sum_i w_i \{y_i - g(s_i)\}^2}{sum_i w_i (y_i - g(s_i))^2}
#' (Zadrozny and Elkan 2002), computed by pool adjacent violators over
#' the distinct scores in increasing order (rows with equal scores form
#' one block, of their weighted mean): adjacent blocks whose means do
#' not increase are merged into one of their weighted mean until every
#' block's mean is above the one before
#' (Ayer et al. 1955). A new score takes the value of the block of the
#' largest calibration score at or below it, and that of the first block
#' below the smallest (a step function, not an interpolation; scikit-learn
#' interpolates linearly between blocks).
#' @section Measures of calibration:
#' With forecast \eqn{p_i}: Brier score \eqn{\sum_i w_i (y_i - p_i)^2 /
#' \sum_i w_i}{sum w_i (y_i - p_i)^2 / sum w_i}; log loss \eqn{-\sum_i
#' w_i \{y_i \log p_i + (1 - y_i) \log(1 - p_i)\} / \sum_i w_i}{-sum w_i
#' (y_i log p_i + (1 - y_i) log(1 - p_i)) / sum w_i}, with \eqn{p_i}
#' clipped to \eqn{[10^{-15}, 1 - 10^{-15}]}{[1e-15, 1 - 1e-15]};
#' calibration intercept and slope, the coefficients of the weighted
#' logistic regression of \eqn{y} on \eqn{\mathrm{logit}(p_i)}{logit(p_i)}
#' (Cox 1958; slope 1 and intercept 0 for a calibrated forecast). These
#' are computed for the score itself only when it lies from 0 to 1
#' (else `NA`), with the same clipping for the logit. On the calibration
#' rows the values after
#' recalibration are optimistic (the map was fitted to them); those on
#' new rows (`ynew`) are not.
#' @section Algorithm:
#' Logistic and beta: iteratively reweighted least squares
#' ([stats::glm.fit()], tolerance \eqn{10^{-10}}{1e-10}, at most 100
#' steps); a fit that does not converge, or separated outcomes (for
#' Platt: every 0 at or below every 1 in h(s), or above; for beta: a
#' linear predictor beyond 30 in absolute value),
#' is refused. Isotonic: one pass with a stack of blocks, \eqn{O(n \log
#' n)}{O(n log n)} for the sort.
#' @section Assumptions and failure cases:
#' The calibration rows come from the population where the probabilities
#' will be used; a map fitted in one period or place need not hold in
#' another. Logistic scaling assumes the logit of the true probability is
#' linear in \eqn{h(s)}; beta calibration that it is linear in \eqn{\log
#' s}{log s} and \eqn{\log(1 - s)}{log(1 - s)}; isotonic regression only
#' that it is non-decreasing in the score, but it needs more rows and
#' gives ties (steps). Recalibration does not change how well the score
#' ranks cases (the AUC) except through ties made by isotonic steps. It
#' is not done by group: fit one map per group to calibrate within groups.
#' @return An object of class `rcalib`, a list: `method`, `link`; `coef`
#'   (`a`, `b` for Platt; `c`, `a`, `b` for beta; for isotonic `NULL`);
#'   `knots`, for isotonic a data frame of the blocks (`lo`, the smallest
#'   score of the block, `prob`, its value, `n`, its rows); `prob`, the
#'   recalibrated probabilities of the calibration rows; `pnew`, those of
#'   `newscore`; `fit`, a data frame of the measures (`rows`, `when`,
#'   `brier`, `logloss`, `cint`, `cslope`) before and after, on the
#'   calibration rows and with `ynew` on the new rows; `score`, `y` and
#'   `w` of the calibration rows. `predict()` returns the recalibrated
#'   probabilities of new scores; `print()` and `plot()` (the reliability
#'   diagram before and after, observed rate against mean forecast in
#'   equal-count bins, with the diagonal) return the object invisibly.
#' @references
#'   Platt, J. C. (2000). Probabilistic outputs for support vector
#'   machines and comparisons to regularized likelihood methods. In
#'   Smola, A. J., Bartlett, P., Schoelkopf, B. and Schuurmans, D.
#'   (eds.), *Advances in Large Margin Classifiers*, 61-74. MIT Press,
#'   Cambridge, MA.
#'
#'   Zadrozny, B. and Elkan, C. (2002). Transforming classifier scores
#'   into accurate multiclass probability estimates. *Proceedings of the
#'   Eighth ACM SIGKDD International Conference on Knowledge Discovery
#'   and Data Mining*, 694-699. \doi{10.1145/775047.775151}
#'
#'   Kull, M., Silva Filho, T. and Flach, P. (2017). Beta calibration: a
#'   well-founded and easily implemented improvement on logistic
#'   calibration for binary classifiers. *Proceedings of the 20th
#'   International Conference on Artificial Intelligence and Statistics*,
#'   PMLR 54, 623-631.
#'
#'   Ayer, M., Brunk, H. D., Ewing, G. M., Reid, W. T. and Silverman, E.
#'   (1955). An empirical distribution function for sampling with
#'   incomplete information. *The Annals of Mathematical Statistics*,
#'   26(4), 641-647. \doi{10.1214/aoms/1177728423}
#'
#'   Cox, D. R. (1958). Two further applications of a model for binary
#'   regression. *Biometrika*, 45(3/4), 562-565. \doi{10.2307/2333203}
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 9, pp. 325-332.
#'   \doi{10.1007/978-3-319-44048-4}
#' @seealso [rskval()] for the full validation of a risk score,
#'   [lrcal()] for the pool-adjacent-violators calibration of likelihood
#'   ratios, [cnfprd()] for conformal sets.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(2)
#' s <- runif(500)
#' # a score that is too extreme: the true probability is milder
#' y <- rbinom(500, 1, plogis(0.5 * qlogis(s)))
#' r <- rcalib(s[1:300], y[1:300], s[301:500], ynew = y[301:500])
#' r
#' predict(r, c(0.05, 0.5, 0.95))
#' rcalib(s, y, method = "isotonic")$knots[1:3, ]
#' @export
rcalib <- function(score, y, newscore = NULL,
                   method = c("platt", "isotonic", "beta"),
                   link = c("logit", "identity"), w = NULL, ynew = NULL) {
  fn <- "rcalib"
  method <- .ckmarg("method", fn)
  link <- .ckmarg("link", fn)
  s <- as.numeric(.cknum(score, "score", fn, scalar = FALSE))
  n <- length(s)
  y <- .rcy(y, n, "y", fn)
  w <- if (is.null(w)) rep(1, n) else .lrnw(w, n, fn)
  if (length(unique(y[w > 0])) < 2L) {
    .ckstop(fn, "`y` must hold both 0 and 1 in rows of positive weight")
  }
  p01 <- method == "beta" || (method == "platt" && link == "logit")
  if (p01 && any(s <= 0 | s >= 1)) {
    .ckstop(fn, "`score` must be strictly between 0 and 1 for this method")
  }
  if (!is.null(newscore)) {
    ns <- as.numeric(.cknum(newscore, "newscore", fn, scalar = FALSE))
    if (p01 && any(ns <= 0 | ns >= 1)) {
      .ckstop(fn, "`newscore` must be strictly between 0 and 1 for this method")
    }
  }
  r <- list(method = method, link = link, coef = NULL, knots = NULL)
  if (method == "isotonic") {
    r$knots <- .rciso(s, y, w)
  } else {
    r$coef <- .rcfit(s, y, w, method, link, fn)
  }
  class(r) <- "rcalib"
  r$prob <- .rcmap(r, s)
  r$pnew <- if (!is.null(newscore)) .rcmap(r, ns)
  r$fit <- rbind(.rcmeas(s, y, w, "calibration", "before"),
                 .rcmeas(r$prob, y, w, "calibration", "after"))
  .rcalib2(score, y, newscore, w, ynew, fn, s, ns, r)
}

#' @rdname rcalib
#' @param object A `rcalib` object.
#' @export
predict.rcalib <- function(object, newscore, ...) {
  fn <- "predict.rcalib"
  v <- as.numeric(.cknum(newscore, "newscore", fn, scalar = FALSE))
  p01 <- object$method == "beta" ||
    (object$method == "platt" && object$link == "logit")
  if (p01 && any(v <= 0 | v >= 1)) {
    .ckstop(fn, "`newscore` must be strictly between 0 and 1 for this method")
  }
  .rcmap(object, v)
}

#' @rdname rcalib
#' @export
print.rcalib <- function(x, digits = 4L, ...) {
  cat("Recalibration by", switch(x$method, platt = "logistic (Platt) scaling",
                                 isotonic = "isotonic regression",
                                 beta = "beta calibration"),
      "of", length(x$score), "rows\n")
  if (!is.null(x$coef)) print(x$coef, digits = digits)
  if (!is.null(x$knots)) cat(nrow(x$knots), "steps\n")
  print(x$fit, digits = digits, row.names = FALSE)
  invisible(x)
}

#' @rdname rcalib
#' @export
plot.rcalib <- function(x, bins = 10, main = NULL, col = NULL, pal = NULL,
                        ...) {
  .pck(x, "rcalib", c("score", "y", "prob"))
  bins <- .cknum(bins, "bins", "plot", min = 2, whole = TRUE)
  cl <- .pcols(2L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  g <- ceiling(rank(x$score, ties.method = "first") * bins /
                 length(x$score))
  bf <- tapply(x$score, g, mean)
  af <- tapply(x$prob, g, mean)
  ob <- tapply(x$y, g, mean)
  lim <- if (all(x$score >= 0 & x$score <= 1)) c(0, 1) else .prange(bf, ob)
  .pfrm(lim, c(0, 1), .pmain(main, "Reliability before and after"),
        "Mean forecast in the bin", "Observed rate")
  graphics::abline(0, 1, lty = 2, col = "#636363")
  graphics::lines(bf, ob, type = "b", pch = 1, col = cl[1L])
  graphics::lines(af, ob, type = "b", pch = 19, col = cl[2L])
  .pkey("topleft", c("score", "recalibrated"), cl, lty = 1, pch = c(1, 19))
  invisible(x)
}

#' rcalib() from here on, split off to keep it short.
#' @noRd
.rcalib2 <- function(score, y, newscore, w, ynew, fn, s, ns, r) {
  if (!is.null(ynew)) {
    if (is.null(newscore)) .ckstop(fn, "`ynew` needs `newscore`")
    yn <- .rcy(ynew, length(ns), "ynew", fn)
    wn <- rep(1, length(ns))
    r$fit <- rbind(r$fit, .rcmeas(ns, yn, wn, "new", "before"),
                   .rcmeas(r$pnew, yn, wn, "new", "after"))
  }
  r$score <- s
  r$y <- y
  r$w <- w
  r
}

#' 0/1 outcomes, n of them
#' @noRd
.rcy <- function(y, n, what, fn) {
  if (is.logical(y)) y <- as.numeric(y)
  if (!is.numeric(y) || length(y) != n || anyNA(y) || !all(y %in% c(0, 1))) {
    .ckstop(fn, "`%s` must be 0 or 1, one per score, %d, none missing",
            what, n)
  }
  as.numeric(y)
}

#' weighted logistic regression by IRLS: coefficients, or NULL when it
#' does not converge or the outcomes are separated
#' @noRd
.rcglm <- function(X, y, w) {
  f <- suppressWarnings(stats::glm.fit(
    X, y, weights = w, family = stats::binomial(),
    control = list(epsilon = 1e-10, maxit = 100)))
  if (!f$converged || !all(is.finite(f$coefficients)) ||
        max(abs(f$linear.predictors)) > 30) {
    return(NULL)
  }
  f$coefficients
}

#' the Platt or beta map, fitted
#' @noRd
.rcfit <- function(s, y, w, method, link, fn) {
  bad <- function() {
    .ckstop(fn, "the logistic fit did not converge (separated outcomes?)")
  }
  if (method == "platt") {
    h <- if (link == "logit") stats::qlogis(s) else s
    # separated: every 0 on one side of every 1 (no finite maximum)
    h0 <- h[y == 0 & w > 0]
    h1 <- h[y == 1 & w > 0]
    if (max(h0) <= min(h1) || max(h1) <= min(h0)) bad()
    b <- .rcglm(cbind(1, h), y, w)
    if (is.null(b)) bad()
    return(c(a = b[[1L]], b = b[[2L]]))
  }
  X <- cbind(1, log(s), -log1p(-s))
  b <- .rcglm(X, y, w)
  if (is.null(b)) bad()
  cf <- c(c = b[[1L]], a = b[[2L]], b = b[[3L]])
  if (cf[["a"]] < 0) {
    b <- .rcglm(X[, c(1L, 3L)], y, w)
    if (is.null(b)) bad()
    cf <- c(c = b[[1L]], a = 0, b = b[[2L]])
  }
  if (cf[["b"]] < 0) {
    b <- .rcglm(X[, if (cf[["a"]] == 0) 1L else 1:2, drop = FALSE], y, w)
    if (is.null(b)) bad()
    cf <- c(c = b[[1L]], a = if (cf[["a"]] == 0) 0 else b[[2L]], b = 0)
  }
  cf
}

#' pool adjacent violators over the distinct scores: the blocks
#' @noRd
.rciso <- function(s, y, w) {
  u <- sort(unique(s[w > 0]))
  k <- match(s, u)
  ok <- w > 0
  sw <- as.numeric(tapply(w[ok], k[ok], sum))
  sy <- as.numeric(tapply(w[ok] * y[ok], k[ok], sum))
  sn <- as.numeric(tapply(rep(1, sum(ok)), k[ok], sum))
  # a stack of blocks: first distinct score, weight, weighted sum, rows
  lo <- bw <- by <- bn <- numeric(length(u))
  top <- 0L
  for (j in seq_along(u)) {
    top <- top + 1L
    lo[top] <- u[j]
    bw[top] <- sw[j]
    by[top] <- sy[j]
    bn[top] <- sn[j]
    while (top > 1L && by[top - 1L] / bw[top - 1L] >= by[top] / bw[top]) {
      bw[top - 1L] <- bw[top - 1L] + bw[top]
      by[top - 1L] <- by[top - 1L] + by[top]
      bn[top - 1L] <- bn[top - 1L] + bn[top]
      top <- top - 1L
    }
  }
  i <- seq_len(top)
  data.frame(lo = lo[i], prob = by[i] / bw[i], n = bn[i])
}

#' the fitted map at scores v
#' @noRd
.rcmap <- function(r, v) {
  if (r$method == "isotonic") {
    k <- findInterval(v, r$knots$lo)
    return(r$knots$prob[pmax(k, 1L)])
  }
  cf <- r$coef
  if (r$method == "platt") {
    h <- if (r$link == "logit") stats::qlogis(v) else v
    return(stats::plogis(cf[["a"]] + cf[["b"]] * h))
  }
  stats::plogis(cf[["c"]] + cf[["a"]] * log(v) - cf[["b"]] * log1p(-v))
}

#' Brier, log loss, calibration intercept and slope of forecasts p
#' @noRd
.rcmeas <- function(p, y, w, rows, when) {
  sw <- sum(w)
  ok <- all(p >= 0 & p <= 1)
  q <- pmin(pmax(p, 1e-15), 1 - 1e-15)
  ci <- c(NA_real_, NA_real_)
  if (ok) {
    b <- .rcglm(cbind(1, stats::qlogis(q)), y, w)
    if (!is.null(b)) ci <- b
  }
  data.frame(rows = rows, when = when,
             brier = if (ok) sum(w * (y - p)^2) / sw else NA_real_,
             logloss = if (ok) {
               -sum(w * (y * log(q) + (1 - y) * log1p(-q))) / sw
             } else {
               NA_real_
             },
             cint = ci[1L], cslope = ci[2L], stringsAsFactors = FALSE)
}
