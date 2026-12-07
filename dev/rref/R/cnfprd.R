#' Conformal prediction intervals and sets for risk forecasts
#'
#' Turns the forecasts of any learner into intervals (a numeric outcome)
#' or sets of classes (a categorical outcome) that hold the true value
#' with probability at least `level` in finite samples, whatever the
#' learner and the distribution of the data, so long as the calibration
#' rows and the new rows are exchangeable. Three forms: split conformal
#' (forecasts of held-out calibration rows), CV+ (out-of-fold forecasts
#' and the forecasts of each fold's model at the new rows) and Mondrian
#' conformal (the same within groups, so that coverage holds in each
#' group, for example each district, and not only on average).
#'
#' @param pcal The forecasts at the calibration rows: a numeric vector
#'   (numeric outcome), or a numeric matrix of class probabilities with
#'   one column per class named by its class (categorical outcome).
#'   With `fold`, the out-of-fold forecasts (each row's forecast by the
#'   model fitted without its fold).
#' @param ycal The outcomes at the calibration rows: numbers, or classes
#'   (factor, text or numbers) among the column names of `pcal`.
#' @param pnew The forecasts at the new rows: a numeric vector, or a
#'   matrix with the columns of `pcal`. With `fold`, a matrix with one
#'   column per fold, column `k` the forecasts of the model fitted
#'   without fold `k`.
#' @param level The coverage asked for, \eqn{1 - \alpha}{1 - alpha}: one
#'   number strictly between 0 and 1. Default `0.9`.
#' @param grp `NULL` (one group, `all`), or the group of each calibration
#'   row (Mondrian conformal): a vector without missing values.
#' @param newgrp The group of each new row, among those of `grp`; needed
#'   with `grp`.
#' @param fold `NULL` for split conformal, or the fold of each
#'   calibration row, whole numbers 1 to K (CV+, numeric outcome only).
#' @param bycls For a categorical outcome, `TRUE` to calibrate each class
#'   on its own rows (class-conditional coverage); `FALSE`, one threshold.
#'   Default `FALSE`.
#' @param ynew `NULL`, or the outcomes of the new rows, to report the
#'   coverage achieved (overall and by group).
#' @param x A `cnfprd` object.
#' @param digits Significant digits printed. Default `4`.
#' @param main,col,pal Title, colours and palette of the plot, as in the
#'   package's other plots.
#' @inheritParams adlas
#' @section Notation:
#' Calibration rows \eqn{i = 1, \dots, n}{i = 1, ..., n} with outcome
#' \eqn{Y_i} and forecast \eqn{\hat\mu(X_i)}{mu(X_i)} (numeric) or class
#' probabilities \eqn{\hat\pi_c(X_i)}{pi_c(X_i)}; new rows \eqn{j}. The
#' nonconformity score is
#' \deqn{R_i = |Y_i - \hat\mu(X_i)|}{R_i = |Y_i - mu(X_i)|}
#' for a numeric outcome and
#' \deqn{R_i = 1 - \hat\pi_{Y_i}(X_i)}{R_i = 1 - pi_{Y_i}(X_i)}
#' for classes (the least-ambiguous set-valued score of Sadinle, Lei and
#' Wasserman 2019). With groups, every quantity below is computed within
#' the group \eqn{g} of the new row from the \eqn{n_g} calibration rows
#' of that group (with `bycls = TRUE`, within each candidate class).
#' @section Split conformal:
#' With \eqn{k = \lceil (n + 1)(1 - \alpha) \rceil}{k = ceiling((n + 1)
#' (1 - alpha))} and \eqn{R_{(k)}} the \eqn{k}-th smallest score
#' (\eqn{+\infty}{Inf} when \eqn{k > n}),
#' \deqn{C(x) = [\hat\mu(x) - R_{(k)}, \hat\mu(x) + R_{(k)}]}{C(x) =
#' [mu(x) - R_(k), mu(x) + R_(k)]}
#' for a numeric outcome and
#' \deqn{C(x) = \{c : 1 - \hat\pi_c(x) \le R_{(k)}\}}{C(x) = {c : 1 -
#' pi_c(x) <= R_(k)}}
#' for classes. If the scores of the calibration rows and of the new row
#' are exchangeable, \eqn{P(Y \in C(X)) \ge 1 - \alpha}{P(Y in C(X)) >=
#' 1 - alpha}, and, without ties among the scores, below \eqn{1 - \alpha
#' + 1/(n + 1)}{1 - alpha + 1/(n + 1)} (Vovk, Gammerman and Shafer 2005;
#' Lei et al. 2018, Theorem 2.2). The ceiling is taken of
#' \eqn{(n + 1)(1 - \alpha) - 10^{-9}}{(n + 1)(1 - alpha) - 1e-9}, so
#' that a product such as \eqn{10 \times 0.7}{10 x 0.7}, which floating
#' point makes slightly larger than 7, is not rounded up to 8. The
#' guarantee as computed is therefore
#' \eqn{k/(n + 1) \ge 1 - \alpha - 10^{-9}/(n + 1)}{k/(n + 1) >= 1 - alpha
#' - 1e-9/(n + 1)}: it equals \eqn{1 - \alpha}{1 - alpha} unless
#' \eqn{(n + 1)(1 - \alpha)}{(n + 1)(1 - alpha)} lies within
#' \eqn{10^{-9}}{1e-9} above a whole number.
#' @section CV+:
#' With folds \eqn{k(i)}, \eqn{\hat\mu_{-k}}{mu_-k} the model fitted
#' without fold \eqn{k} and \eqn{R_i = |Y_i - \hat\mu_{-k(i)}(X_i)|}{R_i
#' = |Y_i - mu_-k(i)(X_i)|}, the interval at \eqn{x} is
#' \deqn{\left[ q^-\{\hat\mu_{-k(i)}(x) - R_i\},\;
#' q^+\{\hat\mu_{-k(i)}(x) + R_i\} \right]}{[ q-{mu_-k(i)(x) - R_i},
#' q+{mu_-k(i)(x) + R_i} ]}
#' where \eqn{q^-}{q-} is the \eqn{\lfloor \alpha (n + 1) \rfloor}{floor(
#' alpha (n + 1))}-th smallest of the \eqn{n} values (\eqn{-\infty}{-Inf}
#' when that is 0) and \eqn{q^+}{q+} the \eqn{\lceil (1 - \alpha)(n + 1)
#' \rceil}{ceiling((1 - alpha)(n + 1))}-th smallest (\eqn{+\infty}{Inf}
#' past \eqn{n}), with the same guard of \eqn{10^{-9}}{1e-9}. Its
#' coverage is at least \eqn{1 - 2\alpha - \sqrt{2/n}}{1 - 2 alpha -
#' sqrt(2/n)} for any learner (Barber et al. 2021, Theorem 4); in
#' practice it is close to \eqn{1 - \alpha}{1 - alpha}. `fit` is the
#' mean of the fold forecasts at each new row.
#' @section Algorithm:
#' A sort of the scores of each group, \eqn{O(n \log n)}{O(n log n)};
#' for CV+, two sorts of \eqn{n_g} values per new row, \eqn{O(m n \log
#' n)}{O(m n log n)}. Nothing is refitted here: the learner is fitted by
#' the caller (see the examples).
#' @section Assumptions and failure cases:
#' Exchangeability of calibration and new rows (within each group for
#' Mondrian conformal). The guarantee is marginal over the draw of the
#' data: it says nothing about coverage at one given \eqn{x}, and it
#' fails when the new rows come from a different population or period
#' (drift) than the calibration rows. A group with fewer than
#' \eqn{1/\alpha - 1}{1/alpha - 1} calibration rows gets an infinite
#' interval (every class, for sets). A group of `newgrp` absent from
#' `grp` is refused. Ties among scores keep the lower bound. An empty
#' set of classes can occur (no class probable enough) and is returned
#' as such. Adaptive (APS/RAPS) scores, conformalised quantile
#' regression and CV+ for classes are not done.
#' @section Relation to other software:
#' For the same forecasts and scores, the split and CV+ intervals are
#' those of MAPIE (`method = "base"` and `"plus"`) and the split ones
#' those of `conformalInference::conformal.pred.split()`.
#' @return An object of class `cnfprd`, a list: `type` (`"split"` or
#'   `"cvplus"`); `task` (`"numeric"` or `"class"`); for a numeric
#'   outcome `lo`, `hi` and `fit` (the interval and the forecast at each
#'   new row); for classes `set`, a logical matrix (new rows by classes),
#'   and `size`, the number of classes in each set; `q`, the score
#'   threshold \eqn{R_{(k)}} by group (split; by group and class with
#'   `bycls`, a matrix); `ncal`, the calibration rows by group; `grp`,
#'   the group of each new row; `level`; and with `ynew`, `cover`, a data
#'   frame of the share of new rows covered, overall and by group
#'   (`group`, `n`, `cover`), and `hit`, whether each new row was
#'   covered, and for a numeric outcome `ynew`. `print()` and `plot()`
#'   return the object invisibly;
#'   `plot()` draws the intervals of the new rows ordered by forecast
#'   (the true values marked when `ynew` is given), or the bar chart of
#'   set sizes.
#' @references
#'   Vovk, V., Gammerman, A. and Shafer, G. (2005). *Algorithmic Learning
#'   in a Random World*. Springer, New York.
#'
#'   Lei, J., G'Sell, M., Rinaldo, A., Tibshirani, R. J. and Wasserman,
#'   L. (2018). Distribution-free predictive inference for regression.
#'   *Journal of the American Statistical Association*, 113(523),
#'   1094-1111. \doi{10.1080/01621459.2017.1307116}
#'
#'   Barber, R. F., Candes, E. J., Ramdas, A. and Tibshirani, R. J.
#'   (2021). Predictive inference with the jackknife+. *The Annals of
#'   Statistics*, 49(1), 486-507. \doi{10.1214/20-AOS1965}
#'
#'   Sadinle, M., Lei, J. and Wasserman, L. (2019). Least ambiguous
#'   set-valued classifiers with bounded error levels. *Journal of the
#'   American Statistical Association*, 114(525), 223-234.
#'   \doi{10.1080/01621459.2017.1395341}
#'
#'   Berk, R. A. (2016). *Statistical Learning from a Regression
#'   Perspective*, 2nd ed. Springer, Cham, ch. 1 and 9.
#'   \doi{10.1007/978-3-319-44048-4}
#' @seealso [rfor()], [rfcls()], [lgtreg()] for learners whose forecasts
#'   it calibrates; [rcalib()] to recalibrate probabilities; [qrfor()]
#'   for quantile forests.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(1)
#' x <- matrix(runif(600 * 2), 600)
#' y <- 10 * x[, 1] + rexp(600) * (1 + 3 * x[, 2])
#' tr <- 1:300
#' ca <- 301:500
#' te <- 501:600
#' f <- rfor(x[tr, ], y[tr], ntree = 100, keep = TRUE)
#' r <- cnfprd(predict(f, x[ca, ]), y[ca], predict(f, x[te, ]),
#'             level = 0.9, ynew = y[te])
#' r
#' # Mondrian: coverage within each half of x2
#' g <- ifelse(x[, 2] > 0.5, "high", "low")
#' cnfprd(predict(f, x[ca, ]), y[ca], predict(f, x[te, ]), grp = g[ca],
#'        newgrp = g[te], ynew = y[te])$cover
#' @export
cnfprd <- function(pcal, ycal, pnew, level = 0.9, grp = NULL, newgrp = NULL,
                   fold = NULL, bycls = FALSE, ynew = NULL) {
  fn <- "cnfprd"
  .cnfprd2(pcal, ycal, pnew, level, grp, newgrp, fold, bycls, ynew, fn)
}

#' @rdname cnfprd
#' @export
print.cnfprd <- function(x, digits = 4L, ...) {
  cat(if (x$type == "split") "Split" else "CV+", " conformal ",
      if (x$task == "numeric") "intervals" else "sets of classes",
      " at level ", format(x$level), "; ", length(x$grp), " new rows\n",
      sep = "")
  cat("Calibration rows by group:\n")
  print(x$ncal)
  if (!is.null(x$q)) {
    cat("Score thresholds:\n")
    print(x$q, digits = digits)
  }
  if (x$task == "class") {
    cat("Mean set size:", format(mean(x$size), digits = digits), "\n")
  } else {
    w <- x$hi - x$lo
    cat("Median width:", format(stats::median(w), digits = digits), "\n")
  }
  if (!is.null(x$cover)) {
    cat("Coverage of the new rows:\n")
    print(x$cover, digits = digits, row.names = FALSE)
  }
  invisible(x)
}

#' @rdname cnfprd
#' @export
plot.cnfprd <- function(x, main = NULL, col = NULL, pal = NULL, ...) {
  .pck(x, "cnfprd", c("task", "grp"))
  if (x$task == "class") {
    tb <- table(factor(x$size, 0:ncol(x$set)))
    .pbars(as.numeric(tb), names(tb),
           .pmain(main, "Sizes of the conformal sets"), "New rows",
           col = col, pal = pal)
    return(invisible(x))
  }
  cl <- .pcols(2L, col, pal)
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  o <- order(x$fit)
  k <- seq_along(o)
  fin <- is.finite(c(x$lo, x$hi))
  yl <- .prange(c(x$lo, x$hi)[fin], x$fit, x$ynew)
  .pfrm(range(k), yl, .pmain(main, "Conformal intervals of the new rows"),
        "New rows, ordered by forecast", "Outcome")
  graphics::segments(k, pmax(x$lo[o], yl[1L]), k, pmin(x$hi[o], yl[2L]),
                     col = cl[1L])
  graphics::points(k, x$fit[o], pch = 19, cex = 0.5)
  if (!is.null(x$ynew)) {
    # the outcomes outside their interval in the second colour
    graphics::points(k, x$ynew[o], pch = 4, cex = 0.6,
                     col = ifelse(x$hit[o], "#636363", cl[2L]))
    .pkey("topleft", c("forecast", "outcome", "outcome outside"),
          c("black", "#636363", cl[2L]), pch = c(19, 4, 4))
  }
  invisible(x)
}

#' cnfprd() from here on, split off to keep it short.
#' @noRd
.cnfprd2 <- function(pcal, ycal, pnew, level, grp, newgrp, fold, bycls, ynew,
                     fn) {
  a <- 1 - .cknum(level, "level", fn, min = 0, max = 1)
  if (a <= 0 || a >= 1) .ckstop(fn, "`level` must be strictly between 0 and 1")
  cls <- is.matrix(pcal)
  if (!is.numeric(pcal) || !length(pcal) || !all(is.finite(pcal))) {
    .ckstop(fn, "`pcal` must be finite numbers: a vector or a matrix")
  }
  n <- if (cls) nrow(pcal) else length(pcal)
  if (length(ycal) != n) {
    .ckstop(fn, "`ycal` must have one value per calibration row, %d", n)
  }
  if (anyNA(ycal)) .ckstop(fn, "`ycal` must have no missing values")
  if (!is.null(fold) && cls) {
    .ckstop(fn, "`fold` (CV+) is for a numeric outcome only")
  }
  m <- .cfnew(pnew, pcal, cls, fold, n, fn)
  g <- .cfgrp(grp, newgrp, n, m$m, fn)
  if (cls) {
    r <- .cfcls(pcal, ycal, m$p, a, g, .ckflag(bycls, "bycls", fn), fn)
  } else {
    ycal <- .cknum(ycal, "ycal", fn, scalar = FALSE)
    r <- if (is.null(fold)) .cfsplit(pcal, ycal, m$p, a, g) else
      .cfcvp(pcal, ycal, m$p, m$fold, a, g)
  }
  r$grp <- g$new
  r$level <- 1 - a
  if (!is.null(ynew)) r <- .cfcov(r, ynew, m$m, fn)
  class(r) <- "cnfprd"
  r
}

#' k-th smallest of v (Inf past the end, -Inf at 0), k from the index t
#' guarded against representation error, upward (ceiling) or downward
#' @noRd
.cfk <- function(t, up) if (up) ceiling(t - 1e-9) else floor(t + 1e-9)

.cfq <- function(v, k) {
  if (k > length(v)) {
    return(Inf)
  }
  if (k < 1) {
    return(-Inf)
  }
  sort(v, method = "radix")[k]
}

#' new forecasts checked: p (vector or matrix), m rows, folds from 1
#' @noRd
.cfnew <- function(pnew, pcal, cls, fold, n, fn) {
  if (!is.numeric(pnew) || !length(pnew) || !all(is.finite(pnew))) {
    .ckstop(fn, "`pnew` must be finite numbers")
  }
  if (cls) {
    if (!is.matrix(pnew) || ncol(pnew) != ncol(pcal)) {
      .ckstop(fn, "`pnew` must be a matrix with the %d columns of `pcal`",
              ncol(pcal))
    }
    return(list(p = pnew, m = nrow(pnew)))
  }
  if (is.null(fold)) {
    if (is.matrix(pnew) && ncol(pnew) > 1L) {
      .ckstop(fn, "`pnew` must be a vector without `fold`")
    }
    return(list(p = as.numeric(pnew), m = length(pnew)))
  }
  f <- .cknum(fold, "fold", fn, scalar = FALSE, min = 1, whole = TRUE)
  if (length(f) != n) {
    .ckstop(fn, "`fold` must have one value per calibration row, %d", n)
  }
  K <- max(f)
  if (K < 2 || !all(seq_len(K) %in% f)) {
    .ckstop(fn, "`fold` must number at least two folds, none empty")
  }
  if (!is.matrix(pnew) || ncol(pnew) != K) {
    .ckstop(fn, "`pnew` must be a matrix with one column per fold, %d", K)
  }
  list(p = pnew, m = nrow(pnew), fold = as.integer(f))
}

#' groups: cal (factor), new (factor of the same levels)
#' @noRd
.cfgrp <- function(grp, newgrp, n, m, fn) {
  if (is.null(grp)) {
    if (!is.null(newgrp)) .ckstop(fn, "`newgrp` needs `grp`")
    return(list(cal = factor(rep("all", n)), new = factor(rep("all", m))))
  }
  if (is.null(newgrp)) .ckstop(fn, "`grp` needs `newgrp`")
  if (length(grp) != n || anyNA(grp)) {
    .ckstop(fn, paste("`grp` must have one value per calibration row, %d,",
                      "none missing"), n)
  }
  if (length(newgrp) != m || anyNA(newgrp)) {
    .ckstop(fn, "`newgrp` must have one value per new row, %d, none missing",
            m)
  }
  lv <- sort(unique(as.character(grp)), method = "radix")
  out <- setdiff(unique(as.character(newgrp)), lv)
  if (length(out)) {
    .ckstop(fn, "`newgrp` holds a group with no calibration row: %s", out[1L])
  }
  list(cal = factor(as.character(grp), lv),
       new = factor(as.character(newgrp), lv))
}

#' split conformal for a numeric outcome
#' @noRd
.cfsplit <- function(pcal, ycal, pnew, a, g) {
  s <- abs(ycal - pcal)
  lv <- levels(g$cal)
  q <- ncal <- stats::setNames(numeric(length(lv)), lv)
  for (h in lv) {
    v <- s[g$cal == h]
    ncal[h] <- length(v)
    q[h] <- .cfq(v, .cfk((length(v) + 1) * (1 - a), TRUE))
  }
  qq <- unname(q[as.character(g$new)])
  list(type = "split", task = "numeric", lo = pnew - qq, hi = pnew + qq,
       fit = pnew, q = q, ncal = ncal)
}

#' CV+ for a numeric outcome
#' @noRd
.cfcvp <- function(pcal, ycal, pnew, fold, a, g) {
  s <- abs(ycal - pcal)
  lv <- levels(g$cal)
  ncal <- c(table(g$cal))
  m <- nrow(pnew)
  lo <- hi <- numeric(m)
  for (j in seq_len(m)) {
    i <- g$cal == g$new[j]
    mu <- pnew[j, fold[i]]
    nj <- sum(i)
    lo[j] <- .cfq(mu - s[i], .cfk(a * (nj + 1), FALSE))
    hi[j] <- .cfq(mu + s[i], .cfk((1 - a) * (nj + 1), TRUE))
  }
  list(type = "cvplus", task = "numeric", lo = lo, hi = hi,
       fit = rowMeans(pnew), q = NULL, ncal = ncal[lv])
}

#' split conformal sets of classes (one threshold per group, or per group
#' and class with bycls)
#' @noRd
.cfcls <- function(pcal, ycal, pnew, a, g, bycls, fn) {
  cn <- colnames(pcal)
  if (is.null(cn) || anyNA(cn) || anyDuplicated(cn)) {
    .ckstop(fn, "`pcal` must name its columns by class, each once")
  }
  if (!identical(colnames(pnew), cn) && !is.null(colnames(pnew))) {
    .ckstop(fn, "`pnew` must have the columns of `pcal`, in their order")
  }
  yk <- match(as.character(ycal), cn)
  if (anyNA(yk)) {
    .ckstop(fn, "`ycal` holds a class that is not a column of `pcal`: %s",
            as.character(ycal)[is.na(yk)][1L])
  }
  s <- 1 - pcal[cbind(seq_along(yk), yk)]
  lv <- levels(g$cal)
  K <- length(cn)
  q <- matrix(NA_real_, length(lv), if (bycls) K else 1L,
              dimnames = list(lv, if (bycls) cn else "all"))
  for (h in lv) {
    for (k in seq_len(ncol(q))) {
      v <- s[g$cal == h & (!bycls | yk == k)]
      q[h, k] <- .cfq(v, .cfk((length(v) + 1) * (1 - a), TRUE))
    }
  }
  qn <- q[as.character(g$new), , drop = FALSE]
  if (!bycls) qn <- qn[, rep(1L, K), drop = FALSE]
  set <- (1 - pnew) <= qn
  dimnames(set) <- list(NULL, cn)
  list(type = "split", task = "class", set = set, size = rowSums(set),
       q = if (bycls) q else q[, 1L], ncal = c(table(g$cal))[lv])
}

#' coverage of the new rows, overall and by group
#' @noRd
.cfcov <- function(r, ynew, m, fn) {
  if (length(ynew) != m || anyNA(ynew)) {
    .ckstop(fn, "`ynew` must have one value per new row, %d, none missing", m)
  }
  if (r$task == "numeric") {
    y <- .cknum(ynew, "ynew", fn, scalar = FALSE)
    hit <- y >= r$lo & y <= r$hi
    r$ynew <- y
  } else {
    k <- match(as.character(ynew), colnames(r$set))
    if (anyNA(k)) .ckstop(fn, "`ynew` holds a class that is not a column")
    hit <- r$set[cbind(seq_len(m), k)]
  }
  lv <- levels(r$grp)
  gs <- c("all", if (length(lv) > 1L) lv)
  cv <- vapply(gs, function(h) {
    i <- if (h == "all") rep(TRUE, m) else r$grp == h
    if (any(i)) mean(hit[i]) else NA_real_
  }, 0)
  nn <- vapply(gs, function(h) if (h == "all") m else sum(r$grp == h), 0)
  r$hit <- hit
  r$cover <- data.frame(group = gs, n = nn, cover = unname(cv),
                        stringsAsFactors = FALSE)
  r
}
