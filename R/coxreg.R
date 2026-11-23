#' Cox proportional-hazards regression
#'
#' How the hazard of an event (a first arrest, a reconviction, the end of
#' a placement, the disposition of a case) differs with covariates, with
#' no assumption about the shape of the hazard over time (Cox 1972).
#' `coxreg()` maximises the partial likelihood with Efron's or Breslow's
#' treatment of tied event times, within strata when asked, for durations
#' or for `(start, time]` intervals (left truncation, covariates that
#' change over time), with case weights, and returns the coefficients and
#' hazard ratios with their intervals, the likelihood-ratio, score and
#' Wald tests, a variance robust to clustering, the baseline cumulative
#' hazard and survival, Schoenfeld residuals with the test of proportional
#' hazards of Grambsch and Therneau (1994), and Harrell's concordance.
#'
#' With \eqn{r_i = \exp(x_i^\top \beta)}{r_i = exp(x_i' beta)}, \eqn{D_j}
#' the \eqn{d_j} events at the distinct event time \eqn{t_j} of a stratum
#' and \eqn{R_j} the rows of the stratum at risk there (`start` below
#' \eqn{t_j}, `time` at or after it), the log partial likelihood is, with
#' Efron's ties,
#' \deqn{\ell(\beta) = \sum_j \Big[\sum_{i \in D_j} w_i x_i^\top \beta -
#'   \bar w_j \sum_{k=0}^{d_j - 1} \log\Big(\sum_{i \in R_j} w_i r_i -
#'   \frac{k}{d_j} \sum_{i \in D_j} w_i r_i\Big)\Big],}{l(beta) = sum_j
#'   [sum_(i in D_j) w_i x_i' beta - wbar_j sum_(k=0)^(d_j - 1) log(sum_(i
#'   in R_j) w_i r_i - (k / d_j) sum_(i in D_j) w_i r_i)],}
#' \eqn{\bar w_j}{wbar_j} the mean weight of the events at \eqn{t_j} (1
#' without weights); with Breslow's ties the fraction \eqn{k / d_j} is 0.
#' The two agree when no two events of a stratum share a time. Tied times
#' are not treated by the exact (discrete) partial likelihood.
#'
#' **Weights.** `w` multiplies each row's contribution, as
#' `survival::coxph(weights = )` does. Alone, the weights are taken as
#' frequencies: a row of weight 3 stands for three identical records
#' (a count of placements), and the variance `nvar` is the one the
#' repeated rows would give (exactly so with Breslow's ties; with
#' Efron's, the ties among the copies of one row are not multiplied).
#' For sampling weights give `clus` as well (the sampled unit, or
#' `seq_along(time)`): the sandwich variance then treats the weights as
#' sampling weights, as `coxph(robust = TRUE)` does.
#'
#' The likelihood is maximised by Newton-Raphson from 0 on covariates
#' centred at their means, the step halved while it lowers the
#' likelihood, until the relative change of the log-likelihood is below
#' `tol`. The variance `nvar` is the inverse of the observed information.
#' With `clus`, `var` is the grouped sandwich
#' \eqn{D^\top D}{D'D} of Lin and Wei (1989), \eqn{D} the sum within
#' clusters of the rows' weighted score residuals times `nvar`; give
#' `clus = seq_along(time)` for the variance robust to a misspecified
#' model without clustering, and the person when one person has several
#' rows. Standard errors, intervals and the Wald test use `var`; the
#' likelihood-ratio and score tests do not allow for clustering.
#'
#' When a covariate orders the events perfectly the likelihood has no
#' maximum: a coefficient runs to plus or minus infinity while the
#' likelihood converges (monotone likelihood). `coxreg()` then warns,
#' names the terms, and sets `conv` to 0; the coefficient reported is
#' where the iterations stopped, and its Wald test and interval mean
#' nothing (the likelihood-ratio test still does).
#'
#' The baseline cumulative hazard of a stratum is Breslow's estimator,
#' \eqn{\hat H_0(t) = \sum_{t_j \le t} \sum_{i \in D_j} w_i / \sum_{i \in
#' R_j} w_i r_i}{H0(t) = sum_(t_j <= t) sum_(i in D_j) w_i / sum_(i in
#' R_j) w_i r_i}, with the denominators of the likelihood above under
#' Efron's ties; `base` gives it at the covariate values `at`,
#' \eqn{\hat H_0(t) \exp(a^\top \hat\beta)}{H0(t) exp(a' beta)}, with the
#' survival \eqn{\exp(-\hat H)}{exp(-H)}. No standard error is given for
#' the curve.
#'
#' The Schoenfeld residual of an event is its covariates less their
#' mean over the risk set weighted by \eqn{w_i r_i}. The test of
#' proportional hazards is the score test of adding \eqn{x \cdot
#' g(t)}{x g(t)} to the model, \eqn{g(t)} one minus the Kaplan-Meier
#' estimate of all rows just before \eqn{t}, centred at its mean over
#' the events: per coefficient on 1 degree of freedom and for all
#' together (`GLOBAL`), as `survival::cox.zph(terms = FALSE)` computes
#' it. A small p-value says the coefficient changes with time; the
#' residuals in `sch`, smoothed against time, show how.
#'
#' The concordance is the share of comparable pairs in which the row
#' with the higher linear predictor has the event first (pairs within a
#' stratum, one of them an event, the other still at risk and not an
#' event at that time; equal predictors count one half), with the
#' standard error of the infinitesimal jackknife, in which each row
#' (or cluster) is one unit whatever its weight.
#'
#' A hazard ratio describes an association in these data given the
#' covariates in the model; recorded events (arrests, convictions) are
#' events of recording. Cause-specific hazards with competing events are
#' fitted by treating the other causes as censored; see [cmprk()].
#'
#' Missing values are refused, in every argument.
#'
#' @param time The time to the event or to the end of observation:
#'   finite numbers from 0, none missing.
#' @param event 1 (or `TRUE`) where the time is an event and 0 (or
#'   `FALSE`) where it is censored; at least one event.
#' @param x The covariates: a data frame or list of columns, a numeric
#'   matrix, or one vector, one row per time. Factor, text and logical
#'   columns enter as indicators of each level but the first (a factor's
#'   levels in their order, text sorted in the C locale).
#' @param strata `NULL` or the stratum of each row: labels. Each stratum
#'   has its own baseline hazard.
#' @param clus `NULL` or the cluster of each row: labels, at least two
#'   clusters.
#' @param ties `"efron"` (the default) or `"breslow"`.
#' @param start `NULL`, or the time at which each row comes under
#'   observation: numbers below `time`. The row is at risk on
#'   `(start, time]`.
#' @param w `NULL` or the weight of each row: positive numbers,
#'   frequencies without `clus` and sampling weights with it (see
#'   Details).
#' @param at `NULL` (the mean of each column of the design) or the
#'   covariate values of the curve in `base`: one number per coefficient,
#'   in their order or named by term.
#' @param level The confidence level of the intervals: one number
#'   strictly between 0 and 1.
#' @param maxit The most Newton-Raphson iterations: a whole number from
#'   1.
#' @param tol The relative change of the log-likelihood that ends the
#'   iterations: one positive number.
#' @return An object of class `coxreg`, a list: `coef`, one row per
#'   coefficient (`term`, `est`, `se`, `z`, `p`, `hr`, `lo`, `hi`, the
#'   last three the hazard ratio and its interval); `loglik`, a named
#'   vector (`null`, `fit`); `test`, the tests that every coefficient is
#'   0 (`test`: `"lr"`, `"score"`, `"wald"`; `stat`, `df`, `p`); `conc`,
#'   a named vector (`c`, `se`, and the weighted numbers of pairs `con`,
#'   `dis`, `tie`); `zph`, the test of proportional hazards (`term`,
#'   `chisq`, `df`, `p`; the last row `GLOBAL`); `base`, one row per
#'   stratum and event time (`strata`, `time`, `nrisk`, `nevent`, `haz`,
#'   `surv`); `sch`, one row per event in order of stratum and time
#'   (`strata`, `time`, then a column per coefficient); `var` and `nvar`,
#'   the variance matrices (the same without `clus`); `lp`, the linear
#'   predictor of each row at the centred covariates; `means`, the column
#'   means; `at`; `n`, `nevent`, `ncl` (0 without `clus`), `iter`, `conv`
#'   (1 when converged), `ties` and `level`.
#' @references
#'   Cox, D. R. (1972). Regression models and life-tables. *Journal of
#'   the Royal Statistical Society, Series B*, 34(2), 187-220.
#'   \doi{10.1111/j.2517-6161.1972.tb00899.x}
#'
#'   Breslow, N. (1974). Covariance analysis of censored survival data.
#'   *Biometrics*, 30(1), 89-99. \doi{10.2307/2529620}
#'
#'   Efron, B. (1977). The efficiency of Cox's likelihood function for
#'   censored data. *Journal of the American Statistical Association*,
#'   72(359), 557-565. \doi{10.1080/01621459.1977.10480613}
#'
#'   Harrell, F. E., Califf, R. M., Pryor, D. B., Lee, K. L. and Rosati,
#'   R. A. (1982). Evaluating the yield of medical tests. *JAMA*,
#'   247(18), 2543-2546. \doi{10.1001/jama.1982.03320430047030}
#'
#'   Lin, D. Y. and Wei, L. J. (1989). The robust inference for the Cox
#'   proportional hazards model. *Journal of the American Statistical
#'   Association*, 84(408), 1074-1078.
#'   \doi{10.1080/01621459.1989.10478874}
#'
#'   Grambsch, P. M. and Therneau, T. M. (1994). Proportional hazards
#'   tests and diagnostics based on weighted residuals. *Biometrika*,
#'   81(3), 515-526. \doi{10.1093/biomet/81.3.515}
#'
#'   Therneau, T. M. and Grambsch, P. M. (2000). *Modeling Survival Data:
#'   Extending the Cox Model*. Springer, New York.
#'   \doi{10.1007/978-1-4757-3294-8}
#' @seealso [kmrec()] for Kaplan-Meier curves and the log-rank test,
#'   [spcure()] for a split-population model, [cmprk()] for competing
#'   events.
#' @examples
#' set.seed(4)
#' n <- 200
#' prior <- rbinom(n, 1, 0.4)
#' age <- round(runif(n, 18, 50))
#' tt <- rexp(n, 0.01 * exp(0.7 * prior - 0.03 * (age - 30)))
#' cens <- runif(n, 50, 400)
#' r <- coxreg(pmin(tt, cens), tt <= cens, data.frame(prior, age))
#' r
#' r$zph
#' # the survival curve of a 25-year-old with a prior record
#' b <- coxreg(pmin(tt, cens), tt <= cens, data.frame(prior, age),
#'             at = c(1, 25))$base
#' head(b)
#' try(coxreg(c(1, 2, 3), c(0, 0, 0), c(1, 2, 3)))
#' @export
coxreg <- function(
  time,
  event,
  x,
  strata = NULL,
  clus = NULL,
  ties = c("efron", "breslow"),
  start = NULL,
  w = NULL,
  at = NULL,
  level = 0.95,
  maxit = 30,
  tol = 1e-12
) {
  fn <- "coxreg"
  ties <- .ckmarg("ties", fn)
  d <- .cxin(time, event, x, strata, clus, start, w, fn)
  level <- .evlev(level, fn)
  maxit <- .cknum(maxit, "maxit", fn, min = 1, whole = TRUE)
  tol <- .cknum(tol, "tol", fn, positive = TRUE)
  at <- .cxat(at, d, fn)
  s <- .cxset(d, ties == "efron")
  f <- .cxnr(d, s, maxit, tol)
  .cxwarn(f, colnames(d[["X"]]), fn)
  .cxout(d, s, f, at, level, ties)
}

#' @export
print.coxreg <- function(x, ...) {
  cat(
    "coxreg: ", x[["n"]], " rows, ", x[["nevent"]], " events",
    if (x[["ncl"]] > 0L) paste0(", ", x[["ncl"]], " clusters"),
    "; ", x[["ties"]], " ties",
    if (x[["conv"]] != 1L) " (not converged)",
    "\n", sep = ""
  )
  print(x[["coef"]], row.names = FALSE)
  t <- x[["test"]]
  cat(
    "log-likelihood ", format(x[["loglik"]][["fit"]]),
    "; likelihood-ratio chi-square ", format(t[["stat"]][1L]), " on ",
    t[["df"]][1L], " df, p ", format(t[["p"]][1L]), "\n",
    "concordance ", format(x[["conc"]][["c"]]), " (se ",
    format(x[["conc"]][["se"]]), "); proportional hazards, global p ",
    format(x[["zph"]][["p"]][nrow(x[["zph"]])]), "\n",
    sep = ""
  )
  invisible(x)
}

#' One confidence level strictly between 0 and 1.
#' @noRd
.evlev <- function(level, fn) {
  ok <- is.numeric(level) && length(level) == 1L && is.finite(level) &&
    level > 0 && level < 1
  if (!ok) {
    .ckstop(fn, "`level` must be one number strictly between 0 and 1")
  }
  as.numeric(level)
}

#' Numbers, one per row (n of them), none missing.
#' @noRd
.evnum <- function(v, what, n, fn, ...) {
  v <- .cknum(v, what, fn, scalar = FALSE, ...)
  if (length(v) != n) {
    .ckstop(fn, "`%s` must have one value per row, %d", what, n)
  }
  as.numeric(v)
}

#' 0 and 1 (or FALSE and TRUE), one per row, none missing.
#' @noRd
.ev01 <- function(v, what, n, fn) {
  ok <- (is.logical(v) || is.numeric(v)) && is.null(dim(v)) &&
    !anyNA(v) && all(v %in% c(0, 1))
  if (!ok) {
    .ckstop(fn, "`%s` must be 0 or 1 (or FALSE or TRUE), none missing", what)
  }
  if (length(v) != n) {
    .ckstop(fn, "`%s` must have one value per row, %d", what, n)
  }
  as.numeric(v)
}

#' The inverse of a symmetric positive definite matrix, or NULL when it
#' is not positive definite.
#' @noRd
.evinv <- function(a) {
  if (!all(is.finite(a))) {
    return(NULL)
  }
  r <- tryCatch(chol(a), error = function(e) NULL)
  if (is.null(r)) NULL else chol2inv(r)
}

#' The covariates as a numeric design matrix with named columns, no
#' intercept: numbers as they are, factor, text and logical columns as
#' indicators of each level but the first.
#' @noRd
.evx <- function(x, n, fn) {
  x <- .evxdf(x, fn)
  if (!length(x) || nrow(x) != n) {
    .ckstop(fn, "`x` must hold covariates, one row per time (%d)", n)
  }
  nm <- names(x)
  nm[!nzchar(nm)] <- paste0("x", which(!nzchar(nm)))
  if (anyDuplicated(nm)) {
    .ckstop(fn, "`x` has two columns named %s", nm[anyDuplicated(nm)])
  }
  cols <- lapply(seq_along(x), function(j) .evxcol(x[[j]], nm[j], fn))
  m <- do.call(cbind, cols)
  if (is.null(m) || !ncol(m)) {
    .ckstop(fn, "`x` has no column that varies")
  }
  m
}

#' x as a data frame of columns.
#' @noRd
.evxdf <- function(x, fn) {
  if (is.matrix(x) && (is.numeric(x) || is.logical(x))) {
    cn <- colnames(x)
    x <- as.data.frame(x)
    names(x) <- if (is.null(cn)) paste0("x", seq_along(x)) else cn
    return(x)
  }
  if (is.data.frame(x)) {
    return(.cktxtdf(x, "x", fn))
  }
  if (is.list(x)) {
    ok <- length(x) && all(vapply(x, is.atomic, NA)) &&
      length(unique(lengths(x))) == 1L
    if (!ok) {
      .ckstop(fn, "`x` must be columns of one length")
    }
    if (is.null(names(x))) names(x) <- paste0("x", seq_along(x))
    return(.cktxtdf(as.data.frame(x, stringsAsFactors = FALSE), "x", fn))
  }
  if (is.atomic(x) && !is.null(x) && is.null(dim(x))) {
    return(.cktxtdf(data.frame(x = x, stringsAsFactors = FALSE), "x", fn))
  }
  .ckstop(fn, "`x` must be a data frame, a numeric matrix or a vector")
}

#' The design columns of one covariate.
#' @noRd
.evxcol <- function(v, nm, fn) {
  if (anyNA(v)) {
    .ckstop(fn, "column `%s` of `x` has missing values", nm)
  }
  if (is.numeric(v) && !is.factor(v)) {
    if (!all(is.finite(v))) {
      .ckstop(fn, "column `%s` of `x` must be finite", nm)
    }
    return(matrix(as.numeric(v), ncol = 1L, dimnames = list(NULL, nm)))
  }
  if (!(is.factor(v) || is.character(v) || is.logical(v))) {
    .ckstop(fn, "column `%s` of `x` must be numbers, text, logical or %s",
            nm, "a factor")
  }
  s <- as.character(v)
  lev <- if (is.factor(v)) {
    levels(droplevels(v))
  } else {
    sort(unique(s), method = "radix")
  }
  lev <- lev[-1L]
  if (!length(lev)) {
    return(NULL)
  }
  m <- matrix(0, length(s), length(lev),
              dimnames = list(NULL, paste0(nm, lev)))
  for (k in seq_along(lev)) m[s == lev[k], k] <- 1
  m
}

#' The first column that is constant, or a linear combination of the
#' columns before it, within the groups g (0 when there is none).
#' @noRd
.evdep <- function(X, g) {
  q <- X
  for (j in seq_len(ncol(q))) {
    q[, j] <- X[, j] - stats::ave(X[, j], g)
  }
  for (j in seq_len(ncol(q))) {
    v <- q[, j]
    tot <- sum(v^2)
    for (k in seq_len(j - 1L)) {
      v <- v - sum(v * q[, k]) * q[, k]
    }
    s <- sum(v^2)
    if (!(s > 1e-12 * tot)) {
      return(j)
    }
    q[, j] <- v / sqrt(s)
  }
  0L
}

#' The arguments of coxreg(), checked.
#' @noRd
.cxin <- function(time, event, x, strata, clus, start, w, fn) {
  t1 <- .cknum(time, "time", fn, scalar = FALSE, min = 0)
  n <- length(t1)
  ev <- .ev01(event, "event", n, fn)
  if (!any(ev == 1)) {
    .ckstop(fn, "`event` has no events: every time is censored")
  }
  X <- .evx(x, n, fn)
  t0 <- rep(-Inf, n)
  if (!is.null(start)) {
    t0 <- .evnum(start, "start", n, fn)
    if (any(t0 >= t1)) {
      .ckstop(fn, "`start` must be below `time` in every row")
    }
  }
  wt <- if (is.null(w)) rep(1, n) else .evnum(w, "w", n, fn, positive = TRUE)
  st <- list(code = rep(1L, n), lev = "all")
  if (!is.null(strata)) st <- .eblab(strata, "strata", fn, n)
  cl <- NULL
  if (!is.null(clus)) {
    cl <- .eblab(clus, "clus", fn, n)
    if (length(cl[["lev"]]) < 2L) {
      .ckstop(fn, "`clus` must have at least two clusters")
    }
  }
  j <- .evdep(X, st[["code"]])
  if (j > 0L) {
    .ckstop(fn, paste("column `%s` of `x` is constant%s or a linear",
                      "combination of the columns before it"),
            colnames(X)[j], if (is.null(strata)) "" else " within strata")
  }
  mu <- colMeans(X)
  list(t1 = as.numeric(t1), t0 = t0, ev = ev, X = sweep(X, 2L, mu), mu = mu,
       w = wt, st = st[["code"]], slev = st[["lev"]], cl = cl, n = n,
       trunc = !is.null(start))
}

#' The covariate values of the baseline curve.
#' @noRd
.cxat <- function(at, d, fn) {
  mu <- d[["mu"]]
  if (is.null(at)) {
    return(mu)
  }
  p <- length(mu)
  if (!is.numeric(at) || length(at) != p || !all(is.finite(at))) {
    .ckstop(fn, "`at` must be one finite number per coefficient, %d", p)
  }
  if (!is.null(names(at))) {
    if (!setequal(names(at), names(mu))) {
      .ckstop(fn, "`at` must be named by the terms: %s",
              toString(names(mu)))
    }
    at <- at[names(mu)]
  }
  stats::setNames(as.numeric(at), names(mu))
}

#' What does not change with the coefficients: the event times of each
#' stratum, where the risk set of each ends in the rows ordered by
#' falling `time` (and by falling `start`), and the steps of the ties.
#' @noRd
.cxset <- function(d, efron) {
  st <- d[["st"]]
  o1 <- order(st, -d[["t1"]])
  o0 <- order(st, -d[["t0"]])
  evr <- which(d[["ev"]] == 1)
  key <- .clkey(st, d[["t1"]])
  ue <- evr[!duplicated(key[evr])]
  ue <- ue[order(st[ue], d[["t1"]][ue])]
  es <- st[ue]
  et <- d[["t1"]][ue]
  J <- length(ue)
  ns <- tabulate(st, length(d[["slev"]]))
  off <- cumsum(c(0L, ns))[es]
  c1 <- c0 <- integer(J)
  for (g in unique(es)) {
    r <- st == g
    k <- es == g
    c1[k] <- sum(r) - findInterval(et[k], sort(d[["t1"]][r]),
                                   left.open = TRUE)
    c0[k] <- sum(r) - findInterval(et[k], sort(d[["t0"]][r]),
                                   left.open = TRUE)
  }
  ej <- match(key, key[ue])
  ej[d[["ev"]] != 1] <- 0L
  dj <- tabulate(ej[evr], J)
  wd <- as.numeric(rowsum(d[["w"]][evr], ej[evr]))
  jj <- if (efron) rep(seq_len(J), dj) else seq_len(J)
  fr <- if (efron) (sequence(dj) - 1) / dj[jj] else numeric(J)
  hw <- if (efron) (wd / dj)[jj] else wd
  p <- ncol(d[["X"]])
  ix <- which(upper.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  list(o1 = o1, o0 = o0, off = off, p1 = off + c1, p0 = off + c0,
       es = es, et = et, J = J, ej = ej, evr = evr, dj = dj, wd = wd,
       jj = jj, fr = fr, hw = hw, pa = ix[, 1L], pb = ix[, 2L],
       nrisk = c1 - c0)
}

#' The sums of the columns of v over the risk set of each event time.
#' @noRd
.cxsum <- function(v, d, s) {
  cs <- rbind(0, apply(v[s[["o1"]], , drop = FALSE], 2L, cumsum))
  r <- cs[s[["p1"]] + 1L, , drop = FALSE] -
    cs[s[["off"]] + 1L, , drop = FALSE]
  if (d[["trunc"]]) {
    cs <- rbind(0, apply(v[s[["o0"]], , drop = FALSE], 2L, cumsum))
    r <- r - (cs[s[["p0"]] + 1L, , drop = FALSE] -
                cs[s[["off"]] + 1L, , drop = FALSE])
  }
  r
}

#' The log partial likelihood at b with its score and information, and
#' the pieces the residuals need: per step of a tied time its event time
#' (jj), the hazard increment (h), the mean of the covariates (m) and the
#' information (iv, one column per pair of covariates).
#' @noRd
.cxev <- function(d, s, b) {
  X <- d[["X"]]
  p <- ncol(X)
  eta <- drop(X %*% b)
  r <- d[["w"]] * exp(eta)
  pa <- s[["pa"]]
  pb <- s[["pb"]]
  v <- cbind(r, r * X, r * X[, pa, drop = FALSE] * X[, pb, drop = FALSE])
  S <- .cxsum(v, d, s)
  e <- s[["evr"]]
  D <- rowsum(v[e, , drop = FALSE], s[["ej"]][e])
  jj <- s[["jj"]]
  A <- S[jj, , drop = FALSE] - s[["fr"]] * D[jj, , drop = FALSE]
  phi <- A[, 1L]
  m <- A[, 1L + seq_len(p), drop = FALSE] / phi
  hw <- s[["hw"]]
  iv <- hw * (A[, -seq_len(p + 1L), drop = FALSE] / phi -
                m[, pa, drop = FALSE] * m[, pb, drop = FALSE])
  I <- matrix(0, p, p)
  I[cbind(pa, pb)] <- colSums(iv)
  I[cbind(pb, pa)] <- I[cbind(pa, pb)]
  ll <- sum(d[["w"]][e] * eta[e]) - sum(hw * log(phi))
  U <- colSums(d[["w"]][e] * X[e, , drop = FALSE]) - colSums(hw * m)
  list(b = b, ll = ll, U = U, I = I, eta = eta, phi = phi, m = m, iv = iv)
}

#' Newton-Raphson from 0 with step halving. conv: 1 converged, 0 the
#' iterations ran out or the information stopped being positive
#' definite; inf: the terms whose coefficient is still moving although
#' the likelihood has converged, whose information has vanished, or
#' that are implausibly large when the iterations ran out.
#' @noRd
.cxnr <- function(d, s, maxit, tol) {
  f <- f0 <- .cxev(d, s, numeric(ncol(d[["X"]])))
  iter <- 0L
  conv <- 0L
  sing <- FALSE
  while (iter < maxit && conv == 0L) {
    v <- .evinv(f[["I"]])
    if (is.null(v)) {
      sing <- TRUE
      break
    }
    iter <- iter + 1L
    g <- .cxstep(d, s, f, drop(v %*% f[["U"]]), tol)
    if (is.null(g)) break
    conv <- g[["conv"]]
    f <- g[["f"]]
  }
  v <- .evinv(f[["I"]])
  if (is.null(v)) {
    sing <- TRUE
    conv <- 0L
    inf <- which(!(diag(f[["I"]]) > 1e-8 * diag(f0[["I"]])))
  } else if (conv == 1L) {
    stp <- abs(drop(v %*% f[["U"]]))
    inf <- which(stp > tol & stp > sqrt(tol) * abs(f[["b"]]))
    if (length(inf)) conv <- 0L
  } else {
    # the iterations ran out: a coefficient past 10 standard deviations
    # of its covariate is on its way to infinity
    inf <- which(abs(f[["b"]]) * sqrt(colMeans(d[["X"]]^2)) > 10)
  }
  list(f = f, f0 = f0, v = v, iter = iter, conv = conv, inf = inf,
       sing = sing)
}

#' One step from f along st, halved while the likelihood is not finite
#' or falls; NULL when no halving helps.
#' @noRd
.cxstep <- function(d, s, f, st, tol) {
  for (h in 0:30) {
    g <- .cxev(d, s, f[["b"]] + st)
    if (is.finite(g[["ll"]])) {
      if (abs(g[["ll"]] - f[["ll"]]) <= tol * max(abs(g[["ll"]]), 1)) {
        return(list(f = g, conv = 1L))
      }
      if (g[["ll"]] > f[["ll"]]) {
        return(list(f = g, conv = 0L))
      }
    }
    st <- st / 2
  }
  NULL
}

#' The warning of a fit that did not converge.
#' @noRd
.cxwarn <- function(f, terms, fn) {
  if (f[["conv"]] == 1L) {
    return(invisible())
  }
  if (length(f[["inf"]])) {
    warning(fn, ": the likelihood has no maximum in ",
            toString(terms[f[["inf"]]]), ": the coefficient runs to ",
            "infinity (monotone likelihood); its estimate, standard ",
            "error and Wald test mean nothing (`conv` is 0).",
            call. = FALSE)
  } else if (f[["sing"]]) {
    warning(fn, ": the information matrix is not positive definite; ",
            "the fit is not a maximum (`conv` is 0).", call. = FALSE)
  } else {
    warning(fn, ": no convergence in ", f[["iter"]], " iterations ",
            "(`conv` is 0).", call. = FALSE)
  }
}

#' The first and last event time (as positions in the event times of
#' all strata) inside each row's (start, time].
#' @noRd
.cxrng <- function(d, s) {
  lo <- hi <- integer(d[["n"]])
  base <- 0L
  for (g in unique(s[["es"]])) {
    r <- d[["st"]] == g
    tg <- s[["et"]][s[["es"]] == g]
    hi[r] <- base + findInterval(d[["t1"]][r], tg)
    lo[r] <- base + findInterval(d[["t0"]][r], tg)
    base <- base + length(tg)
  }
  # a row of a stratum with no event keeps lo = hi = 0: no event time
  list(lo = lo, hi = hi)
}

#' The score residuals (one row per row of the data, unweighted) and
#' the Schoenfeld residuals (one row per event), with the pieces by
#' event time: the hazard increments H and the means mb.
#' @noRd
.cxres <- function(d, s, f) {
  X <- d[["X"]]
  jj <- s[["jj"]]
  h <- s[["hw"]] / f[["phi"]]
  hm <- h * f[["m"]]
  H <- as.numeric(rowsum(h, jj))
  M <- rowsum(hm, jj)
  Hd <- as.numeric(rowsum((1 - s[["fr"]]) * h, jj))
  Md <- rowsum((1 - s[["fr"]]) * hm, jj)
  mb <- rowsum(f[["m"]], jj) / as.numeric(table(jj))
  cH <- c(0, cumsum(H))
  cM <- rbind(0, apply(M, 2L, cumsum))
  g <- .cxrng(d, s)
  ah <- cH[g[["hi"]] + 1L] - cH[g[["lo"]] + 1L]
  am <- cM[g[["hi"]] + 1L, , drop = FALSE] -
    cM[g[["lo"]] + 1L, , drop = FALSE]
  e <- s[["evr"]]
  j <- s[["ej"]][e]
  # an event is at risk at its own time with the falling share of the ties
  ah[e] <- ah[e] - H[j] + Hd[j]
  am[e, ] <- am[e, , drop = FALSE] - M[j, , drop = FALSE] +
    Md[j, , drop = FALSE]
  L <- -exp(f[["eta"]]) * (X * ah - am)
  sch <- X[e, , drop = FALSE] - mb[j, , drop = FALSE]
  L[e, ] <- L[e, , drop = FALSE] + sch
  list(L = L, sch = sch, H = H, j = j)
}

#' One minus the Kaplan-Meier estimate of all rows just before each
#' event time of s (strata and weights ignored), centred at its mean
#' over the events.
#' @noRd
.cxkm <- function(d, s) {
  e <- s[["evr"]]
  tm <- sort(unique(d[["t1"]][e]))
  dn <- tabulate(match(d[["t1"]][e], tm), length(tm))
  nr <- d[["n"]] - findInterval(tm, sort(d[["t1"]]), left.open = TRUE) -
    (d[["n"]] - findInterval(tm, sort(d[["t0"]]), left.open = TRUE))
  km <- cumprod(1 - dn / nr)
  g <- (1 - c(1, km))[match(s[["et"]], tm)]
  g - sum(g * s[["dj"]]) / sum(s[["dj"]])
}

#' The test of proportional hazards: the score test of x g(t) added to
#' the model, per coefficient and for all.
#' @noRd
.cxzph <- function(d, s, f, sch, j) {
  p <- ncol(d[["X"]])
  g <- .cxkm(d, s)
  ge <- g[s[["jj"]]]
  sym <- function(v) {
    m <- matrix(0, p, p)
    m[cbind(s[["pa"]], s[["pb"]])] <- v
    m[cbind(s[["pb"]], s[["pa"]])] <- v
    m
  }
  i0 <- sym(colSums(f[["iv"]]))
  i1 <- sym(colSums(ge * f[["iv"]]))
  i2 <- sym(colSums(ge^2 * f[["iv"]]))
  im <- rbind(cbind(i0, i1), cbind(i1, i2))
  u <- colSums(d[["w"]][s[["evr"]]] * g[j] * sch)
  one <- function(k) {
    kk <- c(seq_len(p), p + k)
    v <- .evinv(im[kk, kk, drop = FALSE])
    if (is.null(v)) NA_real_ else sum(u[k] * (v[-seq_len(p), -seq_len(p),
                                               drop = FALSE] %*% u[k]))
  }
  ch <- c(vapply(seq_len(p), one, 0), one(seq_len(p)))
  df <- c(rep(1, p), p)
  data.frame(term = c(colnames(d[["X"]]), "GLOBAL"), chisq = ch, df = df,
             p = stats::pchisq(ch, df, lower.tail = FALSE))
}

#' A binary indexed tree over m positions: add(i, v) adds v at the
#' positions i, sum(i) gives the totals over positions 1 to i.
#' @noRd
.evbit <- function(m) {
  tr <- numeric(m)
  add <- function(i, v) {
    while (length(i)) {
      if (anyDuplicated(i)) {
        a <- rowsum(v, i)
        i <- as.integer(rownames(a))
        v <- a[, 1L]
      }
      tr[i] <<- tr[i] + v
      i <- i + bitwAnd(i, -i)
      ok <- i <= m
      i <- i[ok]
      v <- v[ok]
    }
  }
  sum <- function(i) {
    r <- numeric(length(i))
    a <- i > 0L
    while (any(a)) {
      r[a] <- r[a] + tr[i[a]]
      i[a] <- i[a] - bitwAnd(i[a], -i[a])
      a <- i > 0L
    }
    r
  }
  list(add = add, sum = sum)
}

#' For each row of one stratum without late entry, the weight of the
#' rows it forms a concordant, a discordant and a tied pair with
#' (columns): a pair is an event and a row with a later time, or with
#' the same time and no event. Two passes over the distinct times with a
#' binary indexed tree over the ranks of eta.
#' @noRd
.cxcon1 <- function(t, e, eta, w) {
  n <- length(t)
  rk <- match(eta, sort(unique(eta)))
  rows <- split(seq_len(n), match(t, sort(unique(t))))
  out <- matrix(0, n, 3L)
  ask <- function(bt, tot, i, up) {
    lt <- bt$sum(rk[i] - 1L)
    le <- bt$sum(rk[i])
    hi <- tot - le
    cbind(if (up) hi else lt, if (up) lt else hi, le - lt)
  }
  # falling time: each event against the rows that outlast it
  bt <- .evbit(max(rk))
  tot <- 0
  for (k in rev(seq_along(rows))) {
    i <- rows[[k]]
    ev <- i[e[i] == 1]
    ce <- i[e[i] != 1]
    if (length(ce)) {
      bt$add(rk[ce], w[ce])
      tot <- tot + sum(w[ce])
    }
    if (length(ev)) {
      out[ev, ] <- out[ev, ] + ask(bt, tot, ev, FALSE)
      bt$add(rk[ev], w[ev])
      tot <- tot + sum(w[ev])
    }
  }
  # rising time: each row against the events before it
  bt <- .evbit(max(rk))
  tot <- 0
  for (k in seq_along(rows)) {
    i <- rows[[k]]
    ev <- i[e[i] == 1]
    ce <- i[e[i] != 1]
    if (length(ev)) {
      if (tot > 0) out[ev, ] <- out[ev, ] + ask(bt, tot, ev, TRUE)
      bt$add(rk[ev], w[ev])
      tot <- tot + sum(w[ev])
    }
    if (length(ce) && tot > 0) {
      out[ce, ] <- out[ce, ] + ask(bt, tot, ce, TRUE)
    }
  }
  out
}

#' The same for rows with late entry, every event against every row.
#' @noRd
.cxcon0 <- function(d, s, eta) {
  # ponytail: O(events x rows) with late entry; the tree of .cxcon1()
  # with removals at entry if truncated data ever come this large
  n <- d[["n"]]
  w <- d[["w"]]
  out <- matrix(0, n, 3L)
  for (i in s[["evr"]]) {
    ti <- d[["t1"]][i]
    ok <- d[["st"]] == d[["st"]][i] & d[["t0"]] < ti &
      (d[["t1"]] > ti | (d[["t1"]] == ti & d[["ev"]] == 0))
    a <- ok & eta < eta[i]
    b <- ok & eta > eta[i]
    e <- ok & eta == eta[i]
    out[i, ] <- out[i, ] + c(sum(w[a]), sum(w[b]), sum(w[e]))
    out[a, 1L] <- out[a, 1L] + w[i]
    out[b, 2L] <- out[b, 2L] + w[i]
    out[e, 3L] <- out[e, 3L] + w[i]
  }
  out
}

#' Harrell's concordance of the linear predictor with its
#' infinitesimal-jackknife standard error (summed within clusters).
#' @noRd
.cxconc <- function(d, s, eta) {
  w <- d[["w"]]
  if (d[["trunc"]]) {
    m <- .cxcon0(d, s, eta)
  } else {
    m <- matrix(0, d[["n"]], 3L)
    for (g in unique(s[["es"]])) {
      i <- which(d[["st"]] == g)
      m[i, ] <- .cxcon1(d[["t1"]][i], d[["ev"]][i], eta[i], w[i])
    }
  }
  con <- sum(w * m[, 1L]) / 2
  dis <- sum(w * m[, 2L]) / 2
  tie <- sum(w * m[, 3L]) / 2
  np <- con + dis + tie
  if (!(np > 0)) {
    return(c(c = NA_real_, se = NA_real_, con = 0, dis = 0, tie = 0))
  }
  sd <- (con - dis) / np
  u <- w * ((m[, 1L] - m[, 2L]) - sd * rowSums(m)) / np
  if (!is.null(d[["cl"]])) u <- as.numeric(rowsum(u, d[["cl"]][["code"]]))
  c(c = (sd + 1) / 2, se = sqrt(sum(u^2)) / 2, con = con, dis = dis,
    tie = tie)
}

#' The result of coxreg().
#' @noRd
.cxout <- function(d, s, f, at, level, ties) {
  ft <- f[["f"]]
  nm <- colnames(d[["X"]])
  p <- length(nm)
  rs <- .cxres(d, s, ft)
  nv <- f[["v"]]
  if (is.null(nv)) nv <- matrix(NA_real_, p, p)
  rv <- nv
  ncl <- 0L
  if (!is.null(d[["cl"]])) {
    ncl <- length(d[["cl"]][["lev"]])
    D <- rowsum(d[["w"]] * rs[["L"]], d[["cl"]][["code"]]) %*% nv
    rv <- crossprod(D)
  }
  dimnames(nv) <- dimnames(rv) <- list(nm, nm)
  b <- ft[["b"]]
  se <- sqrt(diag(rv))
  z <- stats::qnorm(1 - (1 - level) / 2)
  co <- data.frame(term = nm, est = b, se = se, z = b / se,
                   p = 2 * stats::pnorm(-abs(b / se)), hr = exp(b),
                   lo = exp(b - z * se), hi = exp(b + z * se))
  f0 <- f[["f0"]]
  v0 <- .evinv(f0[["I"]])
  vi <- .evinv(rv)
  st <- c(
    2 * (ft[["ll"]] - f0[["ll"]]),
    if (is.null(v0)) NA_real_ else sum(f0[["U"]] * (v0 %*% f0[["U"]])),
    if (is.null(vi)) NA_real_ else sum(b * (vi %*% b))
  )
  te <- data.frame(test = c("lr", "score", "wald"), stat = st,
                   df = rep(p, 3L),
                   p = stats::pchisq(st, p, lower.tail = FALSE))
  mult <- exp(sum((at - d[["mu"]]) * b))
  hz <- as.numeric(unlist(tapply(rs[["H"]], s[["es"]], cumsum))) * mult
  base <- data.frame(strata = d[["slev"]][s[["es"]]], time = s[["et"]],
                     nrisk = s[["nrisk"]], nevent = s[["dj"]], haz = hz,
                     surv = exp(-hz))
  e <- s[["evr"]]
  o <- order(d[["st"]][e], d[["t1"]][e])
  sch <- data.frame(strata = d[["slev"]][d[["st"]][e]][o],
                    time = d[["t1"]][e][o], rs[["sch"]][o, , drop = FALSE],
                    check.names = FALSE)
  structure(
    list(
      coef = co, loglik = c(null = f0[["ll"]], fit = ft[["ll"]]),
      test = te, conc = .cxconc(d, s, ft[["eta"]]),
      zph = .cxzph(d, s, ft, rs[["sch"]], rs[["j"]]), base = base,
      sch = sch, var = rv, nvar = nv, lp = ft[["eta"]], means = d[["mu"]],
      at = at, n = d[["n"]], nevent = length(e), ncl = ncl,
      iter = f[["iter"]], conv = f[["conv"]], ties = ties, level = level
    ),
    class = "coxreg"
  )
}
