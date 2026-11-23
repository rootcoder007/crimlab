#' Panel attrition: response model, weights and worst-case bounds
#'
#' For a panel in person-period form: the response rate of each period, a
#' model of response on baseline covariates (logistic, or weighting
#' classes), the inverse-probability weights that restore the baseline
#' sample among those who remain, their spread, the balance of the
#' covariates before and after weighting, and, for an outcome, its
#' weighted mean beside the bounds that hold whatever the reasons for
#' attrition.
#'
#' The baseline sample is the persons who respond in the first period;
#' its covariates `x` and weight \eqn{b_i} (`base`; 1 without) are read
#' on that period's rows. A person without a row in a later period did
#' not respond in it. With `mono = TRUE` response is monotone: a person
#' counts as a respondent of period \eqn{t} when responding in every
#' period up to \eqn{t} (a later return is not used), and the persons
#' eligible at \eqn{t} are the respondents of \eqn{t - 1}; with
#' `mono = FALSE` every baseline person is eligible in every period.
#'
#' Among those eligible at \eqn{t}, \eqn{p_{it}}{p_it} is the fitted
#' probability of response: from the logistic regression of response on
#' `x` weighted by \eqn{b_i} (`meth = "logit"`, fitted as [svyreg()] fits
#' it), or the weighted response rate of the person's class, the cells of
#' `x` crossed (`meth = "class"`). The attrition factor of a respondent
#' is
#' \deqn{A_{it} = \prod_{s \le t} \frac{\bar r_s}{p_{is}} \quad
#'   \textrm{(monotone)}, \qquad A_{it} = \frac{\bar r_t}{p_{it}} \quad
#'   \textrm{(otherwise)},}{A_it = prod_(s <= t) rbar_s / p_is (monotone),
#'   A_it = rbar_t / p_it (otherwise),}
#' with \eqn{\bar r_s}{rbar_s} the weighted response rate among those
#' eligible at \eqn{s} (`stab = TRUE`, stabilised weights) or 1; the
#' weight is \eqn{w_{it} = b_i A_{it}}{w_it = b_i A_it} (Robins, Rotnitzky
#' and Zhao 1995; Fitzgerald, Gottschalk and Moffitt 1998). Under
#' attrition that depends on `x` alone (missing at random given the
#' baseline covariates) the weighted respondents represent the baseline
#' sample. With `trim`, the factors of a period's respondents are cut to
#' the two quantiles of their distribution (the products run on the
#' factors before the cut).
#'
#' `per` reports for each period the persons eligible and responding, the
#' weighted response rate `rate`, the weighted share `cum` of the
#' baseline sample that responds, and of the weights \eqn{w_{it}}{w_it}
#' of its \eqn{n_t} respondents Kish's (1965) design effect, effective
#' size and coefficient of variation:
#' \deqn{\mathrm{deff} = \frac{n_t \sum_i w_{it}^2}{(\sum_i w_{it})^2},
#'   \qquad n_{\mathrm{eff}} = \frac{n_t}{\mathrm{deff}}, \qquad
#'   \mathrm{cv} = 100 \sqrt{\mathrm{deff} - 1}.}{deff = n sum w^2 / (sum
#'   w)^2, effn = n / deff, cv = 100 sqrt(deff - 1).}
#'
#' With an outcome `y`, `raw` is its mean among the respondents with the
#' baseline weights and `est` with the attrition weights. Without any
#' assumption on the persons lost, an outcome known to lie between
#' \eqn{y_0} and \eqn{y_1} (`rng`; 0 and 1 for an outcome of 0 and 1) has
#' its baseline-population mean between
#' \deqn{L_t = c_t \bar y_t + (1 - c_t) y_0 \quad \textrm{and} \quad U_t =
#'   c_t \bar y_t + (1 - c_t) y_1,}{L = c ybar + (1 - c) y0 and U = c ybar
#'   + (1 - c) y1,}
#' \eqn{c_t} the weighted share of the baseline sample whose outcome is
#' observed at \eqn{t} and \eqn{\bar y_t}{ybar_t} their weighted mean
#' (`raw`): the worst-case bounds of Manski (2003, ch. 1; Horowitz and
#' Manski 2000). `blo` and `bhi` are \eqn{L_t - z\, \mathrm{se}(L_t)}{L -
#' z se(L)} and \eqn{U_t + z\, \mathrm{se}(U_t)}{U + z se(U)}, each bound
#' the weighted mean over the baseline sample of the outcome with
#' \eqn{y_0} (or \eqn{y_1}) in place of a missing value, its standard
#' error that of a weighted mean of independent persons, and \eqn{z} the
#' normal quantile of `level` (cut at \eqn{y_0} and \eqn{y_1}): an
#' interval that covers the whole identified range with at least that
#' confidence.
#'
#' `bal` gives for each period and column of the design matrix of `x` the
#' baseline mean, the respondents' mean with the baseline weights and
#' with the attrition weights, and both as standardised differences from
#' the baseline mean (in baseline standard deviations): `smd1` near 0
#' says the weights restore the baseline distribution of that covariate,
#' not that attrition is ignorable. `rr` gives the response rate among
#' those eligible by each level of a text, factor or logical covariate
#' and, for a numeric one, at or below (`"low"`) and above (`"high"`) its
#' baseline median.
#'
#' Missing values: `id` and `time` must be complete; a missing `resp` is
#' no response; a missing `y` is an outcome not observed; the baseline
#' rows of `x` and `base` must be complete.
#'
#' Errors: `d` not a data frame, or with no rows; a column name that is
#' not one piece of text, or names no column; a person with two rows in
#' one period; fewer than two periods; `resp` other than 0, 1, `TRUE`,
#' `FALSE` or missing; neither `resp` nor `y`; no respondent in the first
#' period; baseline covariates or weights missing, weights not positive;
#' a response model that does not converge (a covariate that separates
#' the respondents: use fewer covariates or `meth = "class"`); `trim` not
#' two increasing numbers from 0 to 1; `rng` not two increasing numbers,
#' or not holding every `y`; `level` outside 0 to 1.
#'
#' @param d The panel in person-period form (as [wdlng()] makes it): a
#'   data frame, one row per person and period.
#' @param id,time The names of the columns of `d` holding the person and
#'   the period (numbers in their order, or labels in sorted order).
#' @param resp `NULL` (a person responds where `y` is not missing) or the
#'   name of the column holding response: 0 and 1, or `TRUE` and `FALSE`.
#' @param x `NULL` (no covariates: one response rate per period) or the
#'   names of the baseline covariates. Factor, text and logical columns
#'   enter as indicators of each level but the first.
#' @param y `NULL` or the name of a numeric outcome column.
#' @param base `NULL` or the name of the column holding the baseline
#'   weight: positive numbers.
#' @param meth `"logit"`, the logistic response model, or `"class"`,
#'   weighting classes.
#' @param mono `TRUE` for monotone attrition (cumulative weights),
#'   `FALSE` for a model of each period on its own.
#' @param trim The two quantiles at which the factors are cut: two
#'   increasing numbers from 0 to 1; `NULL` or `c(0, 1)` for no cut.
#' @param stab `TRUE` for stabilised weights.
#' @param rng `NULL` or the two limits between which `y` must lie, for
#'   the bounds: two increasing numbers.
#' @param level The confidence level of `blo` and `bhi`: one number
#'   strictly between 0 and 1.
#' @return An object of class `panatt`, a list: `per`, one row per period
#'   (`time`, `elig`, `resp`, `rate`, `cum`, `effn`, `deff`, `cv`, and
#'   with `y`: `ny` the outcomes observed, `raw`, `est`, `lo`, `hi`,
#'   `blo`, `bhi`); `w`, one row per respondent and period (`id`, `time`,
#'   `p` the fitted probability, `a` the attrition factor, `w` the
#'   weight); `coef`, the response models (`time`, `term`, `est`, `se`
#'   robust to the weights, `or`; `NULL` for `"class"`); `bal` (`time`,
#'   `term`, `base`, `raw`, `adj`, `smd0`, `smd1`; `NULL` without `x`);
#'   `rr` (`time`, `var`, `lev`, `elig`, `rate`; `NULL` without `x`);
#'   `n`, the baseline persons; `ndrop`, the persons left out for not
#'   responding in the first period; `meth`, `mono` and `level`.
#' @references
#'   Robins, J. M., Rotnitzky, A. and Zhao, L. P. (1995). Analysis of
#'   semiparametric regression models for repeated outcomes in the
#'   presence of missing data. *Journal of the American Statistical
#'   Association*, 90(429), 106-121.
#'   \doi{10.1080/01621459.1995.10476493}
#'
#'   Fitzgerald, J., Gottschalk, P. and Moffitt, R. (1998). An analysis of
#'   sample attrition in panel data: the Michigan Panel Study of Income
#'   Dynamics. *Journal of Human Resources*, 33(2), 251-299.
#'   \doi{10.2307/146433}
#'
#'   Horowitz, J. L. and Manski, C. F. (2000). Nonparametric analysis of
#'   randomized experiments with missing covariate and outcome data.
#'   *Journal of the American Statistical Association*, 95(449), 77-84.
#'   \doi{10.1080/01621459.2000.10473902}
#'
#'   Manski, C. F. (2003). *Partial Identification of Probability
#'   Distributions*. Springer, New York. \doi{10.1007/b97478}
#'
#'   Kish, L. (1965). *Survey Sampling*. Wiley, New York.
#'   ISBN 978-0-471-48900-9.
#' @seealso [wdlng()] for the person-period form, [cipw()] and
#'   [smdbal()] for weights from a propensity already estimated,
#'   [mnarsn()] for the sensitivity of a comparison to outcomes missing
#'   not at random, [svyreg()].
#' @examples
#' set.seed(1)
#' n <- 300
#' p <- data.frame(id = rep(1:n, 3), wave = rep(1:3, each = n),
#'                 age = rep(round(runif(n, 16, 60)), 3),
#'                 sex = rep(sample(c("f", "m"), n, TRUE), 3))
#' p$arrest <- rbinom(3 * n, 1, 0.3 - 0.003 * (p$age - 16))
#' # the young leave more often, and stay out
#' gone <- rbinom(n, 1, plogis(-1.5 - 0.04 * (p$age[1:n] - 38)))
#' gone3 <- pmax(gone, rbinom(n, 1, 0.15))
#' p$arrest[p$wave == 2 & gone == 1] <- NA
#' p$arrest[p$wave == 3 & gone3 == 1] <- NA
#' r <- panatt(p, "id", "wave", x = c("age", "sex"), y = "arrest")
#' r$per
#' r$bal
#' try(panatt(p, "id", "wave"))
#' @export
panatt <- function(
  d,
  id,
  time,
  resp = NULL,
  x = NULL,
  y = NULL,
  base = NULL,
  meth = c("logit", "class"),
  mono = TRUE,
  trim = c(0.01, 0.99),
  stab = TRUE,
  rng = NULL,
  level = 0.95
) {
  fn <- "panatt"
  meth <- .ckmarg("meth", fn)
  mono <- .ckflag(mono, "mono", fn)
  stab <- .ckflag(stab, "stab", fn)
  level <- .xpopen(level, "level", fn)
  trim <- .pa2(trim, "trim", 0, 1, fn)
  p <- .padat(d, id, time, resp, x, y, base, fn)
  rng <- .parng(rng, p, fn)
  nt <- length(p[["tl"]])
  n <- length(p[["ids"]])
  A <- rep(1, n)
  E <- rep(TRUE, n)
  per <- w <- cf <- bal <- rr <- vector("list", nt)
  for (t in seq_len(nt)) {
    R <- p[["R"]][, t]
    if (mono) R <- R & E
    s <- .pastep(p, E, R, t, meth, stab, fn)
    A <- if (mono) A * s[["f"]] else s[["f"]]
    a <- .patrim(A, R, trim)
    per[[t]] <- .paper(p, E, R, a, t, rng, level)
    w[[t]] <- data.frame(id = p[["ids"]][R], time = rep(p[["tl"]][t], sum(R)),
                         p = s[["p"]][R], a = a[R], w = (p[["b"]] * a)[R],
                         stringsAsFactors = FALSE)
    if (t > 1L) {
      cf[[t]] <- s[["coef"]]
      bal[[t]] <- .pabal(p, R, a, t)
      rr[[t]] <- .parr(p, E, R, t)
    }
    if (mono) E <- R
  }
  out <- list(per = do.call(rbind, per), w = do.call(rbind, w),
              coef = do.call(rbind, cf), bal = do.call(rbind, bal),
              rr = do.call(rbind, rr), n = n, ndrop = p[["ndrop"]],
              meth = meth, mono = mono, level = level)
  class(out) <- "panatt"
  out
}

#' @export
print.panatt <- function(x, ...) {
  cat("panatt: ", x[["n"]], " persons at baseline, ", nrow(x[["per"]]),
      " periods (", x[["meth"]], if (x[["mono"]]) ", monotone", ")\n",
      sep = "")
  print(x[["per"]], row.names = FALSE, digits = 4)
  invisible(x)
}

#' Two increasing numbers from lo to hi (NULL passes).
#' @noRd
.pa2 <- function(v, what, lo, hi, fn) {
  if (is.null(v)) {
    return(NULL)
  }
  ok <- is.numeric(v) && length(v) == 2L && all(is.finite(v)) &&
    v[[1L]] < v[[2L]] && v[[1L]] >= lo && v[[2L]] <= hi
  if (!ok) {
    .ckstop(fn, "`%s` must be two increasing numbers%s", what,
            if (is.finite(lo)) sprintf(" from %g to %g", lo, hi) else "")
  }
  as.numeric(v)
}

#' One column of d by its name (NULL passes when opt).
#' @noRd
.pacol <- function(d, nm, what, fn, opt = FALSE) {
  if (is.null(nm) && opt) {
    return(NULL)
  }
  if (!is.character(nm) || length(nm) != 1L || is.na(nm)) {
    .ckstop(fn, "`%s` must be the name of one column of `d`", what)
  }
  if (!nm %in% names(d)) .ckstop(fn, "`d` has no column named %s", nm)
  v <- d[[nm]]
  if (is.factor(v)) as.character(v) else v
}

#' The panel of panatt(): ids, the baseline persons in their order of
#' appearance; tl, the periods; R, response (persons by periods); Y, the
#' outcome observed (NA otherwise); b, the baseline weights; xb, the
#' baseline covariates, and X, their design matrix.
#' @noRd
.padat <- function(d, id, time, resp, x, y, base, fn) {
  if (!is.data.frame(d) || !nrow(d)) {
    .ckstop(fn, "`d` must be a data frame with one row at least")
  }
  i <- .pacol(d, id, "id", fn)
  tm <- .pacol(d, time, "time", fn)
  if (anyNA(i) || anyNA(tm)) {
    .ckstop(fn, "the columns `id` and `time` must have no missing values")
  }
  yv <- .pacol(d, y, "y", fn, TRUE)
  rv <- .pacol(d, resp, "resp", fn, TRUE)
  if (is.null(yv) && is.null(rv)) {
    .ckstop(fn, "give `resp`, the response column, or `y`, whose %s",
            "missing values mark no response")
  }
  if (!is.null(yv) && !is.numeric(yv)) .ckstop(fn, "`y` must be numeric")
  if (!is.null(yv)) yv[!is.finite(yv)] <- NA
  r <- .paresp(rv, yv, fn)
  tl <- if (is.numeric(tm)) {
    sort(unique(tm))
  } else {
    sort(unique(as.character(tm)), method = "radix")
  }
  if (length(tl) < 2L) .ckstop(fn, "`time` must hold two periods or more")
  tk <- match(tm, tl)
  i <- as.character(i)
  if (anyDuplicated(.clkey(i, tk))) {
    .ckstop(fn, "a person has two rows in one period: %s",
            i[[anyDuplicated(.clkey(i, tk))]])
  }
  r1 <- which(tk == 1L & r)
  if (!length(r1)) .ckstop(fn, "no person responds in the first period")
  ids <- i[r1]
  k <- match(i, ids)
  in0 <- !is.na(k)
  R <- matrix(FALSE, length(ids), length(tl))
  R[cbind(k[in0], tk[in0])] <- r[in0]
  Y <- matrix(NA_real_, length(ids), length(tl))
  if (!is.null(yv)) {
    Y[cbind(k[in0], tk[in0])] <- yv[in0]
    Y[!R] <- NA
  }
  c(list(ids = ids, tl = tl, R = R, Y = Y, hasy = !is.null(yv),
         ndrop = length(unique(i)) - length(ids)),
    .pabase(d[r1, , drop = FALSE], x, base, fn))
}

#' Response of each row: the column resp (0, 1, TRUE, FALSE; missing is
#' no response), or the outcome observed.
#' @noRd
.paresp <- function(rv, yv, fn) {
  if (is.null(rv)) {
    return(!is.na(yv))
  }
  if (!(is.logical(rv) || is.numeric(rv)) ||
        !all(rv %in% c(0, 1, NA))) {
    .ckstop(fn, "`resp` must be 0 and 1, or TRUE and FALSE")
  }
  !is.na(rv) & rv == 1
}

#' The baseline weights b and covariates of the baseline rows d0: xb, the
#' columns; X, their design matrix; asg, the column of xb behind each
#' column of X.
#' @noRd
.pabase <- function(d0, x, base, fn) {
  n <- nrow(d0)
  b <- rep(1, n)
  if (!is.null(base)) {
    b <- .pacol(d0, base, "base", fn)
    if (!is.numeric(b) || !all(is.finite(b)) || any(b <= 0)) {
      .ckstop(fn, "the baseline weights `base` must be positive numbers")
    }
    b <- as.numeric(b)
  }
  if (is.null(x)) {
    X <- matrix(1, n, 1L, dimnames = list(NULL, "(Intercept)"))
    return(list(b = b, xb = NULL, X = X, asg = 0L))
  }
  if (!is.character(x) || anyNA(x) || anyDuplicated(x)) {
    .ckstop(fn, "`x` must be the names of columns of `d`, each once")
  }
  if (!all(x %in% names(d0))) {
    .ckstop(fn, "`d` has no column named %s", x[!x %in% names(d0)][[1L]])
  }
  xb <- d0[x]
  rownames(xb) <- NULL
  bad <- vapply(xb, function(v) {
    if (is.numeric(v)) !all(is.finite(v)) else anyNA(v)
  }, NA)
  if (any(bad)) {
    .ckstop(fn, "the baseline covariate %s has missing values",
            x[bad][[1L]])
  }
  X <- .dsgn(xb, fn)
  list(b = b, xb = xb, X = X, asg = attr(X, "assign"))
}

#' The limits of the outcome for the bounds: rng checked against y, 0
#' and 1 for an outcome of 0 and 1, NULL otherwise.
#' @noRd
.parng <- function(rng, p, fn) {
  rng <- .pa2(rng, "rng", -Inf, Inf, fn)
  if (!p[["hasy"]]) {
    return(NULL)
  }
  y <- p[["Y"]][!is.na(p[["Y"]])]
  if (is.null(rng)) {
    return(if (all(y %in% c(0, 1))) c(0, 1))
  }
  if (any(y < rng[[1L]] | y > rng[[2L]])) {
    .ckstop(fn, "`rng` must hold every value of `y`")
  }
  rng
}

#' One period: p, the fitted probability of response of each person
#' eligible (E; R the respondents); f, the factor rbar / p of the
#' respondents (1 elsewhere); coef, the response model.
#' @noRd
.pastep <- function(p, E, R, t, meth, stab, fn) {
  n <- length(E)
  b <- p[["b"]]
  pr <- rep(1, n)
  cf <- NULL
  rb <- if (any(E)) sum(b[E & R]) / sum(b[E]) else 0
  if (t > 1L && any(E) && meth == "class") {
    g <- if (is.null(p[["xb"]])) rep("1", n) else do.call(.clkey, p[["xb"]])
    k <- match(g[E], unique(g[E]))
    pr[E] <- (rowsum(b[E] * R[E], k) / rowsum(b[E], k))[k]
  }
  if (t > 1L && any(E) && meth == "logit") {
    m <- .palgt(p, E, R, rb, fn)
    pr[E] <- m[["p"]]
    cf <- data.frame(time = rep(p[["tl"]][t], nrow(m[["coef"]])),
                     m[["coef"]], stringsAsFactors = FALSE)
  }
  f <- rep(1, n)
  f[R] <- (if (stab && t > 1L) rb else 1) / pr[R]
  list(p = pr, f = f, coef = cf)
}

#' The logistic response model among those eligible: p, the fitted
#' probabilities, and coef (term, est, se, or). Everyone or no one
#' responding has no model: p is the rate.
#' @noRd
.palgt <- function(p, E, R, rb, fn) {
  X <- p[["X"]][E, , drop = FALSE]
  X <- X[, colSums(abs(X)) > 0, drop = FALSE]
  r <- as.numeric(R[E])
  b <- p[["b"]][E]
  if (rb <= 0 || rb >= 1) {
    na <- rep(NA_real_, ncol(X))
    return(list(p = rep(rb, length(r)), coef = data.frame(
      term = colnames(X), est = na, se = na, or = na,
      stringsAsFactors = FALSE
    )))
  }
  ft <- .srfit(X, r, b, rep(0, length(r)), "binomial", 1e-10, 50)
  if (!ft[["conv"]]) {
    .ckstop(fn, "the response model did not converge (%s): %s",
            "a covariate may separate the respondents",
            "use fewer covariates or `meth = \"class\"`")
  }
  des <- .sgdsg(length(r), NULL, NULL, NULL, fn)
  V <- ft[["Ai"]] %*% .sgvar(X * (b * (r - ft[["mu"]])), des) %*% ft[["Ai"]]
  list(p = ft[["mu"]], coef = data.frame(
    term = colnames(X), est = ft[["b"]], se = sqrt(diag(V)),
    or = exp(ft[["b"]]), stringsAsFactors = FALSE
  ))
}

#' The factors A of the respondents R cut to their quantiles trim.
#' @noRd
.patrim <- function(A, R, trim) {
  if (is.null(trim) || !any(R)) {
    return(A)
  }
  q <- stats::quantile(A[R], trim, names = FALSE, type = 7)
  A[R] <- pmin(pmax(A[R], q[[1L]]), q[[2L]])
  A
}

#' The row of per for period t.
#' @noRd
.paper <- function(p, E, R, a, t, rng, level) {
  b <- p[["b"]]
  w <- (b * a)[R]
  nr <- sum(R)
  nn <- function(v) if (is.finite(v)) v else NA_real_
  deff <- nn(nr * sum(w^2) / sum(w)^2)
  out <- data.frame(time = p[["tl"]][t], elig = sum(E), resp = nr,
                    rate = nn(sum(b[E & R]) / sum(b[E])),
                    cum = sum(b[R]) / sum(b), effn = nr / deff, deff = deff,
                    cv = if (is.na(deff) || deff - 1 < 1e-12) {
                      # equal weights: 0, not the rounding of deff
                      0 * deff
                    } else {
                      100 * sqrt(deff - 1)
                    },
                    stringsAsFactors = FALSE)
  if (!p[["hasy"]]) {
    return(out)
  }
  y <- p[["Y"]][, t]
  o <- R & !is.na(y)
  out[["ny"]] <- sum(o)
  out[["raw"]] <- nn(sum(b[o] * y[o]) / sum(b[o]))
  out[["est"]] <- nn(sum((b * a)[o] * y[o]) / sum((b * a)[o]))
  bd <- rep(NA_real_, 4L)
  if (!is.null(rng) && any(o)) {
    z <- stats::qnorm(0.5 + level / 2)
    n <- length(b)
    l <- vapply(rng, function(y0) {
      v <- ifelse(o, y, y0)
      m <- sum(b * v) / sum(b)
      c(m, sqrt(n / (n - 1) * sum((b * (v - m))^2)) / sum(b))
    }, c(0, 0))
    bd <- c(l[1L, ], max(l[1L, 1L] - z * l[2L, 1L], rng[[1L]]),
            min(l[1L, 2L] + z * l[2L, 2L], rng[[2L]]))
    bd[!is.finite(bd)] <- NA_real_
  }
  out[c("lo", "hi", "blo", "bhi")] <- as.list(bd)
  out
}

#' The balance of the baseline covariates at period t: the baseline
#' mean, the respondents' with the baseline and the attrition weights,
#' and their standardised differences.
#' @noRd
.pabal <- function(p, R, a, t) {
  X <- p[["X"]][, -1L, drop = FALSE]
  if (!ncol(X) || !any(R)) {
    return(NULL)
  }
  b <- p[["b"]]
  wm <- function(w, k) colSums(X[k, , drop = FALSE] * w[k]) / sum(w[k])
  all <- rep(TRUE, length(b))
  m0 <- wm(b, all)
  sd0 <- sqrt(colSums((X - rep(m0, each = nrow(X)))^2 * b) / sum(b))
  sd0[sd0 == 0] <- NA_real_
  m1 <- wm(b, R)
  m2 <- wm(b * a, R)
  # a difference within rounding of 0 (exact balance) is 0
  smd <- function(m) {
    z <- (m - m0) / sd0
    z[which(abs(z) < 1e-12)] <- 0
    z
  }
  data.frame(time = rep(p[["tl"]][t], ncol(X)), term = colnames(X),
             base = m0, raw = m1, adj = m2, smd0 = smd(m1), smd1 = smd(m2),
             stringsAsFactors = FALSE, row.names = NULL)
}

#' The response rate at period t among those eligible, by the levels of
#' each covariate (a numeric one: low and high, at its baseline median).
#' @noRd
.parr <- function(p, E, R, t) {
  xb <- p[["xb"]]
  if (is.null(xb) || !any(E)) {
    return(NULL)
  }
  b <- p[["b"]]
  r <- lapply(names(xb), function(k) {
    v <- xb[[k]]
    g <- if (is.numeric(v)) {
      ifelse(v <= stats::median(v), "low", "high")
    } else {
      as.character(v)
    }
    lv <- sort(unique(g[E]), method = "radix")
    j <- match(g[E], lv)
    data.frame(time = rep(p[["tl"]][t], length(lv)), var = k, lev = lv,
               elig = tabulate(j, length(lv)),
               rate = as.vector(rowsum(b[E] * R[E], j) / rowsum(b[E], j)),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, r)
}
