# Risk-assessment family (rsk): integer risk scores (RiskSLIM and SLIM
# objectives), exact by enumeration when the lattice is small, otherwise
# by rounding and discrete coordinate descent with a certified lower
# bound from the continuous relaxation.

#' Integer risk scores
#'
#' Fits a scoring system: small integer points for each predictor and an
#' integer intercept, at most `size` of the points non-zero, chosen to
#' minimise the mean logistic loss (the risk score problem of Ustun and
#' Rudin 2019, RiskSLIM, whose risks are \eqn{\mathrm{plogis}}{plogis} of
#' the total) or the weighted 0-1 loss (SLIM, Zeng, Ustun and Rudin 2017)
#' plus a charge `c0` for each non-zero point. Small problems are solved
#' exactly by enumerating every candidate; larger ones by a heuristic
#' (rounding the continuous relaxation, then discrete coordinate descent)
#' returned with a certified lower bound and the optimality gap, labelled
#' as a heuristic. Returns the points, the table from score to risk,
#' the loss, the bound and gap, training and cross-validated AUC and
#' calibration error.
#'
#' @section Setting and notation:
#' Cases \eqn{i = 1, \dots, n}{i = 1, ..., n} have predictors \eqn{x_i
#' \in \mathbb{R}^d}{x_i in R^d} (typically 0/1 indicators) and outcome
#' \eqn{y_i \in \{0, 1\}}{y_i in {0, 1}}; \eqn{m_i = 2 y_i - 1}{m_i = 2
#' y_i - 1}. A scoring system is an integer intercept \eqn{b \in \{-B,
#' \dots, B\}}{b in {-B, ..., B}} (`imax`) and integer points
#' \eqn{\lambda_j \in \{-C, \dots, C\}}{lambda_j in {-C, ..., C}}
#' (`cmax`) with \eqn{\lVert \lambda \rVert_0 \le k}{||lambda||_0 <= k}
#' (`size`); the score of case \eqn{i} is \eqn{z_i = b + x_i^\top
#' \lambda}{z_i = b + x_i' lambda}. Case weights are \eqn{w_i = w_+}{w_i
#' = w+} (`wpos`) for \eqn{y_i = 1} and 1 otherwise.
#'
#' @section The problem:
#' \deqn{\min_{b, \lambda} \; \frac{1}{n} \sum_{i=1}^n w_i\, \ell(m_i
#'   z_i) + c_0 \lVert \lambda \rVert_0,}{min over (b, lambda) of (1/n)
#'   sum_i w_i l(m_i z_i) + c0 ||lambda||_0,}
#' with \eqn{\ell(v) = \log(1 + e^{-v})}{l(v) = log(1 + exp(-v))} for
#' `loss = "logistic"` (the predicted risk of a score \eqn{z} is then
#' \eqn{1 / (1 + e^{-z})}{1 / (1 + exp(-z))}) and \eqn{\ell(v) =
#' \mathbf{1}\{v \le 0\}}{l(v) = 1{v <= 0}} for `loss = "01"` (a score of
#' 0 counts as an error for either outcome, as in SLIM; the forecast is
#' positive when \eqn{z_i > 0}). The intercept is not charged. `loss` in
#' the result is the first term, `obj` the whole objective.
#'
#' @section Exact search:
#' When the number of candidates
#' \deqn{N = (2B + 1) \sum_{s=0}^{\min(k, d)} \binom{d}{s} (2C)^s}{N =
#'   (2B + 1) sum_(s = 0)^min(k, d) choose(d, s) (2C)^s}
#' is at most `maxenum` (or `exact = TRUE`), every candidate is evaluated:
#' supports in increasing size (in the order of [utils::combn()]), the
#' non-zero values of each, the intercept. The result is a global
#' optimum (`mthd = "enum"`, `lower = obj`, `gap = 0`). Ties within a
#' relative \eqn{10^{-12}}{1e-12} go to the least \eqn{|b| + \sum_j
#' |\lambda_j|}{|b| + sum_j |lambda_j|}, then to the first enumerated.
#' Time is \eqn{O(nN)}{O(n N)}.
#'
#' @section Heuristic search and its bound:
#' Otherwise (`mthd = "heuristic"`): (i) the continuous relaxation, the
#' least mean weighted logistic loss over the box \eqn{|b| \le B}{|b| <=
#' B}, \eqn{|\lambda_j| \le C}{|lambda_j| <= C} without the count of
#' non-zeros, by cyclic coordinate descent with projected Newton steps
#' halved until the loss does not rise (at most 500 sweeps; stop when no
#' coordinate moves by more than \eqn{10^{-12}}{1e-12}); (ii) the \eqn{k}
#' largest relaxed points in absolute value rounded to the nearest
#' integer (ties to even), the others set to 0, the intercept rounded;
#' (iii) discrete coordinate descent: each coordinate in turn, intercept
#' first, moved to the integer value of least objective in its range when
#' that lowers the objective, never past \eqn{k} non-zero points, until a
#' sweep moves nothing (at most 100 sweeps). For the logistic loss the
#' lower bound is
#' \deqn{L = f(\tilde\beta) + \sum_j \min_{u_j \in [-h_j, h_j]}
#'   \nabla_j f(\tilde\beta)\,(u_j - \tilde\beta_j) \le \min f \le
#'   \mathrm{obj}^*,}{L = f(beta~) + sum_j min over u_j in [-h_j, h_j] of
#'   grad_j f(beta~) (u_j - beta~_j) <= min f <= obj*,}
#' with \eqn{f} the mean weighted logistic loss, \eqn{\tilde\beta}{beta~}
#' the relaxed point and \eqn{h_j} its box: valid because \eqn{f} is
#' convex, whether or not the descent converged, and below the optimum
#' of the integer problem since that problem is the relaxation with more
#' constraints and a non-negative charge. `gap` is \eqn{(\mathrm{obj} -
#' L) / \mathrm{obj}}{(obj - L) / obj}. The 0-1 loss has no convex
#' relaxation: its heuristic starts from the logistic one's rounding and
#' has no bound (`lower` and `gap` are `NaN`).
#'
#' This is not the lattice cutting-plane algorithm of Ustun and Rudin
#' (2019) nor the integer program of SLIM, which need a mixed-integer
#' solver; the heuristic results are not certified optimal, and the gap
#' is often loose because the bound ignores integrality and the charge
#' for non-zeros. Only naive rounding is tried (not their sequential
#' rounding or polishing), and there is no branch and bound.
#'
#' @section Score table, AUC and calibration:
#' `tab` has one row per score value taken by the cases: `score`, `n`,
#' `events`, `obs` (the observed share of \eqn{y = 1}) and, for the
#' logistic loss, `risk` \eqn{= 1 / (1 + e^{-z})}{= 1 / (1 + exp(-z))}.
#' `auc` is the Mann-Whitney estimate on the scores (ties count one half);
#' `ece` the expected calibration error of Ustun and Rudin (2019),
#' \deqn{\mathrm{ece} = \frac{1}{n} \sum_i |p_i - \bar y_{z_i}|,}{ece =
#'   (1/n) sum_i |p_i - ybar(z_i)|,}
#' with \eqn{p_i} the predicted risk and \eqn{\bar y_z}{ybar(z)} the
#' observed share among the cases of score \eqn{z} (logistic loss only).
#' Both are unweighted and optimistic on the training cases. With `fold`,
#' the model is refitted (with the same settings and choice of method)
#' without each fold, the held-out cases are scored, and `cv` gives the
#' AUC and calibration error of the pooled held-out scores.
#'
#' @section Assumptions and conventions:
#' The loss is the empirical risk on the cases given; the points are
#' bounded, so separation and collinear or constant columns cause no
#' failure (a constant column acts as a second intercept and is charged).
#' Missing values are refused; `y` must hold both outcomes. Columns are
#' named `x1`, `x2`, ... when `x` has no names. `size` above the number
#' of columns allows them all.
#'
#' @section What it does not do:
#' It does not choose `c0`, `size` or the ranges (cross-validate them),
#' does not enforce other operational constraints, does not scale or
#' binarise the predictors, and gives no standard errors for the points.
#'
#' @param x The predictors: a numeric matrix or data frame, one row per
#'   case (0/1 indicators in the usual use); for `print()`, a result of
#'   `rskslm()`.
#' @inheritParams eqbase
#' @inheritParams cstcut
#' @inheritParams ctrhon
#' @param size The most non-zero points: one whole number, at least 0
#'   (default 5).
#' @param cmax The largest absolute point: one whole number, at least 1
#'   (default 5).
#' @param imax The largest absolute intercept: one whole number, at least
#'   0 (default 10).
#' @param c0 The charge for each non-zero point: one number, at least 0
#'   (default 1e-6).
#' @param loss `"logistic"` (RiskSLIM) or `"01"` (SLIM). Default `"logistic"`.
#' @param wpos The weight of a case with \eqn{y = 1} (that of
#'   \eqn{y = 0} is 1): one positive number (default 1).
#' @param exact `NULL` (the default) to enumerate when there are at most
#'   `maxenum` candidates, `TRUE` to enumerate, `FALSE` for the heuristic.
#' @param maxenum The most candidates enumerated when `exact` is `NULL`
#'   (default 2e5).
#' @param fold `NULL` (the default) for no cross-validation, or the fold
#'   of each case: whole numbers from 1 to the number of folds, each used,
#'   at least two.
#' @return A list of class `"rskslm"`:
#'   \item{points}{The intercept and points, named `(Intercept)` and by
#'     the columns of `x`.}
#'   \item{tab}{The score table: `score`, `n`, `events`, `obs`, `risk`
#'     (`NaN` for the 0-1 loss).}
#'   \item{loss, obj}{The loss term and the objective of the result.}
#'   \item{nnz}{The number of non-zero points.}
#'   \item{lower, gap}{A lower bound on the optimal objective and the
#'     relative gap (`obj` and 0 for an exact search).}
#'   \item{mthd}{`"enum"` or `"heuristic"`.}
#'   \item{ncand}{The number of candidates of the lattice, \eqn{N}.}
#'   \item{auc, ece}{On the training cases.}
#'   \item{cv}{`NULL`, or a list with `auc` and `ece` of the held-out
#'     scores and `z`, the held-out score of each case.}
#' @references Ustun, B. and Rudin, C. (2019). Learning optimized risk
#'   scores. *Journal of Machine Learning Research*, 20(150), 1-75.
#'
#'   Zeng, J., Ustun, B. and Rudin, C. (2017). Interpretable
#'   classification models for recidivism prediction. *Journal of the
#'   Royal Statistical Society, Series A*, 180(3), 689-722.
#'   \doi{10.1111/rssa.12227}
#'
#'   Berk, R. (2019). *Machine Learning Risk Assessments in Criminal
#'   Justice Settings*. Springer. \doi{10.1007/978-3-030-02272-3}
#' @seealso [lgtreg()] and [enpath()] for unrestricted coefficients;
#'   [cnftab()], [cstcut()] for the table at a cut of the score.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' x <- cbind(a = c(1, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0),
#'            b = c(1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 1))
#' y <- c(1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 0, 1)
#' r <- rskslm(x, y, size = 2, cmax = 2, imax = 3, c0 = 0.01)
#' r$points
#' r$tab
#' rskslm(x, y, size = 2, cmax = 2, imax = 3, c0 = 0.01, loss = "01")$points
#' @export
rskslm <- function(x, y, size = 5, cmax = 5, imax = 10, c0 = 1e-6,
                   loss = c("logistic", "01"), wpos = 1, exact = NULL,
                   maxenum = 2e5, fold = NULL) {
  fn <- "rskslm"
  x <- .rkx(x, fn)
  y <- .rkbin(y, "y", fn, nrow(x), both = TRUE)
  a <- list(
    size = .cknum(size, "size", fn, min = 0, whole = TRUE),
    cmax = .cknum(cmax, "cmax", fn, min = 1, whole = TRUE),
    imax = .cknum(imax, "imax", fn, min = 0, whole = TRUE),
    c0 = .cknum(c0, "c0", fn, min = 0),
    lgt = .ckmarg("loss", fn) == "logistic",
    wpos = .cknum(wpos, "wpos", fn, positive = TRUE),
    exact = if (!is.null(exact)) .ckflag(exact, "exact", fn),
    maxenum = .cknum(maxenum, "maxenum", fn, min = 0)
  )
  fold <- .rkfold(fold, nrow(x), fn)
  r <- .rkslm1(x, y, a)
  p <- if (a$lgt) stats::plogis(r$z) else rep(NaN, length(r$z))
  u <- sort(unique(r$z))
  j <- match(r$z, u)
  ev <- tabulate(j[y == 1L], length(u))
  nn <- tabulate(j, length(u))
  out <- list(
    points = stats::setNames(c(r$b, r$lam), c("(Intercept)", colnames(x))),
    tab = data.frame(score = u, n = nn, events = ev, obs = ev / nn,
                     risk = if (a$lgt) stats::plogis(u) else NaN),
    loss = r$loss, obj = r$obj, nnz = sum(r$lam != 0), lower = r$lower,
    gap = (r$obj - r$lower) / r$obj, mthd = r$mthd,
    ncand = .rkncand(ncol(x), a$size, a$cmax, a$imax),
    auc = .rkauc(r$z, y), ece = if (a$lgt) .rkece(r$z, y, p) else NaN,
    cv = if (!is.null(fold)) .rkslmcv(x, y, a, fold, fn)
  )
  if (r$mthd == "enum") {
    out$gap <- 0
  }
  class(out) <- "rskslm"
  out
}

#' @rdname rskslm
#' @export
print.rskslm <- function(x, digits = 4, ...) {
  cat(sprintf("Integer risk score (%s): loss %s, objective %s\n",
              if (x$mthd == "enum") "exact, by enumeration" else "heuristic",
              format(x$loss, digits = digits), format(x$obj, digits = digits)))
  if (x$mthd != "enum") {
    cat(sprintf("  lower bound %s, gap %s: not certified optimal\n",
                format(x$lower, digits = digits),
                format(x$gap, digits = digits)))
  }
  p <- x$points[x$points != 0 | names(x$points) == "(Intercept)"]
  print(p)
  print(x$tab, digits = digits, row.names = FALSE)
  invisible(x)
}

#' A numeric matrix of predictors with names: finite, no missing values,
#' at least one row and column.
#' @noRd
.rkx <- function(x, fn) {
  if (is.data.frame(x)) {
    ok <- vapply(x, function(v) is.numeric(v) || is.logical(v), TRUE)
    if (!all(ok)) {
      .ckstop(fn, "`x` column %s must be numeric", names(x)[!ok][1L])
    }
    x <- as.matrix(x)
  }
  if (!is.matrix(x) || !(is.numeric(x) || is.logical(x)) || !length(x)) {
    .ckstop(fn, "`x` must be a numeric matrix or data frame, one row per case")
  }
  storage.mode(x) <- "double"
  if (!all(is.finite(x))) {
    .ckstop(fn, "`x` must be finite, with no missing values")
  }
  if (is.null(colnames(x))) {
    colnames(x) <- paste0("x", seq_len(ncol(x)))
  }
  x
}

#' Mean weighted loss of scores z (a vector, or a matrix with one column
#' per candidate): logistic log(1 + exp(-m z)) or SLIM's 0-1 loss
#' 1{m z <= 0}, with m = 2 y - 1 and weights w.
#' @noRd
.rkls <- function(z, m, w, lgt) {
  v <- m * z
  l <- if (lgt) {
    ifelse(v > 0, log1p(exp(-v)), -v + log1p(exp(v)))
  } else {
    (v <= 0) * 1
  }
  if (is.matrix(z)) colSums(w * l) / nrow(z) else sum(w * l) / length(z)
}

#' The number of candidates of the lattice, with the intercept.
#' @noRd
.rkncand <- function(d, size, cmax, imax) {
  s <- 0:min(size, d)
  (2 * imax + 1) * sum(choose(d, s) * (2 * cmax)^s)
}

#' Exact search by enumeration: supports by size (in combn order), the
#' non-zero values of each (first column fastest, from -cmax up), the
#' intercept from -imax up. The best has the least objective; ties
#' (within 1e-12 relative) go to the least sum of absolute values, then
#' to the first enumerated.
#' @noRd
.rkenum <- function(x, m, w, a) {
  d <- ncol(x)
  vals <- c(-(a$cmax:1), 1:a$cmax)
  bs <- -a$imax:a$imax
  best <- list(obj = Inf, l1 = Inf, b = 0, lam = numeric(d))
  for (s in 0:min(a$size, d)) {
    sup <- if (s) utils::combn(d, s) else matrix(integer(0), 0L, 1L)
    k <- if (s) as.matrix(expand.grid(rep(list(vals), s))) else matrix(0, 1, 0)
    for (j in seq_len(ncol(sup))) {
      z0 <- if (s) {
        x[, sup[, j], drop = FALSE] %*% t(k)
      } else {
        matrix(0, nrow(x), 1)
      }
      for (b in bs) {
        ob <- .rkls(z0 + b, m, w, a$lgt) + a$c0 * s
        l1 <- abs(b) + rowSums(abs(k))
        best <- .rkbetter(best, ob, l1, function(i) {
          lam <- numeric(d)
          lam[sup[, j]] <- k[i, ]
          list(b = b, lam = lam)
        })
      }
    }
  }
  best
}

#' The candidate kept between best and the vector ob of objectives (with
#' l1 the sums of absolute values; mk(i) the coefficients of candidate i).
#' @noRd
.rkbetter <- function(best, ob, l1, mk) {
  lo <- min(ob)
  tol <- 1e-12 * max(1, abs(lo))
  if (lo > best$obj + 1e-12 * max(1, abs(best$obj))) {
    return(best)
  }
  i <- which(ob <= lo + tol)
  i <- i[which.min(l1[i])]
  if (lo < best$obj - 1e-12 * max(1, abs(best$obj)) || l1[i] < best$l1) {
    r <- mk(i)
    return(list(obj = ob[i], l1 = l1[i], b = r$b, lam = r$lam))
  }
  best
}

#' The continuous relaxation: least mean weighted logistic loss over the
#' box |b| <= imax, |lam_j| <= cmax, by cyclic coordinate descent with
#' projected Newton steps halved until the loss does not rise by more than
#' its rounding (64 eps max(1, |f|): near the optimum a Newton step lowers
#' the loss by less than that, and a strict test would stop the descent
#' where the rounding of the sum says so, at a gradient of 1e-8 or so); at
#' most 500 sweeps, stopping when no coordinate moves by more than 1e-12.
#' Returns the point, its loss and the lower bound
#' f(beta) + sum_j min over the box of g_j (u_j - beta_j), valid for any
#' beta since the loss is convex.
#' @noRd
.rkrlx <- function(x, m, w, a) {
  xx <- cbind(1, x)
  p <- ncol(xx)
  hi <- c(a$imax, rep(a$cmax, p - 1L))
  be <- numeric(p)
  z <- numeric(nrow(x))
  n <- nrow(x)
  f <- .rkls(z, m, w, TRUE)
  for (it in seq_len(500L)) {
    mv <- 0
    for (j in seq_len(p)) {
      pr <- stats::plogis(z)
      g <- sum(w * (pr - (m + 1) / 2) * xx[, j]) / n
      h <- sum(w * pr * (1 - pr) * xx[, j]^2) / n
      st <- g / max(h, 1e-12)
      tl <- 64 * .Machine$double.eps * max(1, abs(f))
      for (k in 0:30) {
        nb <- min(hi[j], max(-hi[j], be[j] - st))
        zn <- z + (nb - be[j]) * xx[, j]
        fv <- .rkls(zn, m, w, TRUE)
        if (fv <= f + tl) break
        st <- st / 2
      }
      if (fv <= f + tl) {
        mv <- max(mv, abs(nb - be[j]))
        be[j] <- nb
        z <- zn
        f <- fv
      }
    }
    if (mv < 1e-12) break
  }
  pr <- stats::plogis(z)
  g <- colSums(w * (pr - (m + 1) / 2) * xx) / n
  lb <- f + sum(ifelse(g > 0, g * (-hi - be), g * (hi - be)))
  list(be = be, f = f, lower = lb)
}

#' Discrete coordinate descent from integer coefficients (b, lam): each
#' coordinate in turn (intercept first) moved to the integer value of
#' least objective in its range if that is strictly lower (ties: the
#' smallest value), keeping at most size non-zero; sweeps until none
#' moves, at most 100.
#' @noRd
.rkdcd <- function(x, m, w, a, b, lam) {
  xx <- cbind(1, x)
  be <- c(b, lam)
  z <- drop(xx %*% be)
  obj <- function(zz, bb) .rkls(zz, m, w, a$lgt) + a$c0 * sum(bb[-1L] != 0)
  cur <- obj(z, be)
  for (it in seq_len(100L)) {
    moved <- FALSE
    for (j in seq_along(be)) {
      r <- if (j == 1L) a$imax else a$cmax
      v <- -r:r
      if (j > 1L && be[j] == 0 && sum(be[-1L] != 0) >= a$size) v <- 0
      zs <- z + outer(xx[, j], v - be[j])
      ob <- .rkls(zs, m, w, a$lgt) + a$c0 * (sum(be[-1L] != 0) -
        (j > 1L && be[j] != 0) + (j > 1L) * (v != 0))
      k <- which.min(ob)
      if (ob[k] < cur - 1e-12 * max(1, abs(cur))) {
        z <- zs[, k]
        be[j] <- v[k]
        cur <- ob[k]
        moved <- TRUE
      }
    }
    if (!moved) break
  }
  list(b = be[1L], lam = be[-1L], obj = cur)
}

#' The heuristic: relaxation, the size largest coefficients rounded to
#' the nearest integer (ties to even), the rest 0, then discrete
#' coordinate descent.
#' @noRd
.rkheur <- function(x, m, w, a) {
  r <- .rkrlx(x, m, w, a)
  lam <- r$be[-1L]
  keep <- order(-abs(lam), seq_along(lam))[seq_len(min(a$size, length(lam)))]
  l0 <- numeric(length(lam))
  l0[keep] <- round(lam[keep])
  h <- .rkdcd(x, m, w, a, round(r$be[1L]), l0)
  h$lower <- if (a$lgt) r$lower else NaN
  h$relax <- r$f
  h
}

#' Area under the ROC curve of scores z for outcomes y (ties count 1/2).
#' @noRd
.rkauc <- function(z, y) {
  np <- sum(y == 1L)
  nn <- sum(y == 0L)
  (sum(rank(z)[y == 1L]) - np * (np + 1) / 2) / (np * nn)
}

#' Expected calibration error: the mean over cases of |p_i - the observed
#' rate among the cases with the same score|.
#' @noRd
.rkece <- function(z, y, p) {
  ob <- stats::ave(as.numeric(y), z)
  mean(abs(p - ob))
}

#' One fit of rskslm() on rows x, y; returns the coefficients, the
#' objective's parts and the method.
#' @noRd
.rkslm1 <- function(x, y, a) {
  m <- 2 * y - 1
  w <- ifelse(y == 1L, a$wpos, 1)
  nc <- .rkncand(ncol(x), a$size, a$cmax, a$imax)
  ex <- if (is.null(a$exact)) nc <= a$maxenum else a$exact
  if (ex) {
    r <- .rkenum(x, m, w, a)
    r$lower <- r$obj
    r$mthd <- "enum"
  } else {
    r <- .rkheur(x, m, w, a)
    r$mthd <- "heuristic"
  }
  r$nenum <- if (ex) nc else NaN
  z <- drop(x %*% r$lam) + r$b
  r$loss <- .rkls(z, m, w, a$lgt)
  r$obj <- r$loss + a$c0 * sum(r$lam != 0)
  r$z <- z
  r
}

#' Folds: NULL, or whole numbers 1..K, each used, K >= 2.
#' @noRd
.rkfold <- function(fold, n, fn) {
  if (is.null(fold)) {
    return(NULL)
  }
  f <- .rkscr(.cknum(fold, "fold", fn, scalar = FALSE, min = 1, whole = TRUE),
              "fold", fn, n)
  k <- max(f)
  if (k < 2 || !all(seq_len(k) %in% f)) {
    .ckstop(fn, "`fold` must use every fold from 1 to %d, and at least two",
            k)
  }
  as.integer(f)
}

#' Held-out scores of rskslm() by fold, their AUC and calibration error.
#' @noRd
.rkslmcv <- function(x, y, a, fold, fn) {
  z <- numeric(length(y))
  for (k in seq_len(max(fold))) {
    i <- fold == k
    if (length(unique(y[!i])) < 2L) {
      .ckstop(fn, "the cases outside fold %d hold one outcome only", k)
    }
    r <- .rkslm1(x[!i, , drop = FALSE], y[!i], a)
    z[i] <- drop(x[i, , drop = FALSE] %*% r$lam) + r$b
  }
  list(auc = .rkauc(z, y),
       ece = if (a$lgt) .rkece(z, y, stats::plogis(z)) else NaN, z = z)
}
