# Small-sample intervals of a proportion, a count or a rate, and the
# sensitivity of a mean to outcomes missing not at random. The command
# line and the other languages compute the same in C++ (cli/jesta.inc).

#' Small-sample intervals for a proportion, a count or a rate
#'
#' Confidence intervals that keep their level when the counts are small:
#' for a proportion of `x` events in `n` trials, and for a count `x` of
#' events, or the rate `x / expo` when an exposure (person-years, a
#' population) is given. The usual interval, the estimate plus and minus
#' a multiple of its standard error, covers far less often than it claims
#' when `x` is small or near `n` (Brown, Cai and DasGupta 2001); a few
#' deaths in custody, the escapes of one year or the complaints against one
#' unit are such counts. Every argument is vectorised.
#'
#' With \eqn{\alpha = 1 - } `level`, \eqn{z} the normal quantile at
#' \eqn{1 - \alpha / 2}, \eqn{\hat p = x / n} and \eqn{B(q; a, b)} the
#' \eqn{q} quantile of the beta distribution, the methods for a
#' proportion:
#' * `"wilson"` (the default with `n`): the score interval of Wilson
#'   (1927),
#'   \deqn{\frac{\hat p + z^2 / (2n) \pm z \sqrt{\hat p (1 - \hat p) / n +
#'   z^2 / (4 n^2)}}{1 + z^2 / n};}
#' * `"cp"`: the exact interval of Clopper and Pearson (1934),
#'   \eqn{B(\alpha / 2; x, n - x + 1)} to \eqn{B(1 - \alpha / 2; x + 1,
#'   n - x)}, 0 below when \eqn{x = 0} and 1 above when \eqn{x = n};
#' * `"ac"`: the interval of Agresti and Coull (1998), the Wald interval
#'   at \eqn{\tilde n = n + z^2} and \eqn{\tilde p = (x + z^2 / 2) /
#'   \tilde n}, \eqn{\tilde p \pm z \sqrt{\tilde p (1 - \tilde p) /
#'   \tilde n}}, kept within 0 and 1;
#' * `"jeffreys"`: the quantiles of the Jeffreys posterior,
#'   \eqn{B(\alpha / 2; x + 1/2, n - x + 1/2)} to
#'   \eqn{B(1 - \alpha / 2; x + 1/2, n - x + 1/2)}, with the lower end 0
#'   when \eqn{x = 0} and the upper end 1 when \eqn{x = n}, as Brown, Cai
#'   and DasGupta (2001) set it;
#' * `"midp"`: the mid-p interval (Berry and Armitage 1995), the
#'   proportions \eqn{p} at which \eqn{P(X > x) + P(X = x) / 2} and
#'   \eqn{P(X < x) + P(X = x) / 2}, for \eqn{X} binomial on \eqn{n} and
#'   \eqn{p}, equal \eqn{\alpha / 2}: the exact interval with half the
#'   chance of the count observed, less conservative than `"cp"`. Each end
#'   is found by bisection on \eqn{[0, 1]} until the halves meet in the
#'   last digit of a double.
#'
#' For a count, without `n`:
#' * `"garwood"` (the default without `n`): the exact interval of Garwood
#'   (1936), \eqn{G(\alpha / 2; x)} to \eqn{G(1 - \alpha / 2; x + 1)},
#'   \eqn{G(q; a)} the \eqn{q} quantile of the gamma distribution of shape
#'   \eqn{a} (half the chi-square quantiles on \eqn{2x} and \eqn{2x + 2}
#'   degrees of freedom), 0 below when \eqn{x = 0};
#' * `"byar"`: Byar's approximation to it, as Rothman and Boice (1979)
#'   give it and the SEER*Stat help of the National Cancer Institute
#'   writes it out,
#'   \deqn{x \left(1 - \frac{1}{9x} - \frac{z}{3 \sqrt x}\right)^3
#'   \quad\textrm{to}\quad (x + 1) \left(1 - \frac{1}{9(x + 1)} +
#'   \frac{z}{3 \sqrt{x + 1}}\right)^3,}
#'   the lower end 0 when \eqn{x = 0} (and when the cube would be below 0,
#'   at a level far above 0.99).
#'
#' With `expo` the count's interval is divided by the exposure and
#' multiplied by `per`: the rate per `per` units of exposure (1e5 for a
#' rate per 100,000). A proportion is multiplied by `per` too (100 for a
#' percentage). [grprr()] gives the Wilson and Clopper-Pearson intervals
#' of proportions and the exact interval of rates for groups, with their
#' ratios; [svypci()] gives the intervals of a proportion estimated from a
#' complex survey; the Wilson and Clopper-Pearson intervals here are
#' computed by the same code as those of [svypci()], at the sample size.
#'
#' An interval describes the uncertainty of a count as a sample of a
#' process; it says nothing about why the events happened.
#'
#' Errors: `x` not whole numbers from 0; `n` not whole numbers from 1, or
#' an `x` above its `n`; `expo` not positive, or given with `n`; a method
#' for a proportion without `n`, or one for a count with `n`; `method` not
#' one of the seven; `level` outside (0, 1); `per` not one positive
#' number; arguments of different lengths (a length of 1 is repeated).
#'
#' @param x The events: whole numbers from 0; `NA` allowed.
#' @param n `NULL` for a count, or the trials of a proportion: whole
#'   numbers from 1, none below its `x`.
#' @param expo `NULL`, or the exposure of each count (person-years, a
#'   population): positive numbers. Not with `n`.
#' @param method `NULL` (`"wilson"` with `n`, `"garwood"` without), or
#'   one of `"wilson"`, `"cp"`, `"ac"`, `"jeffreys"`, `"midp"` (with `n`),
#'   `"garwood"`, `"byar"` (without).
#' @param level The confidence level: one number strictly between 0 and
#'   1.
#' @param per The scale of a rate or a proportion: one positive number.
#' @return A data frame with a row per count: `x`, `est` (the proportion,
#'   the count or the rate) and the interval `lo`, `hi`, on the scale of
#'   `est`. `NA` where an input is missing.
#' @references
#'   Wilson, E. B. (1927). Probable inference, the law of succession, and
#'   statistical inference. *Journal of the American Statistical
#'   Association*, 22(158), 209-212.
#'   \doi{10.1080/01621459.1927.10502953}
#'
#'   Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
#'   fiducial limits illustrated in the case of the binomial.
#'   *Biometrika*, 26(4), 404-413. \doi{10.1093/biomet/26.4.404}
#'
#'   Garwood, F. (1936). Fiducial limits for the Poisson distribution.
#'   *Biometrika*, 28(3-4), 437-442. \doi{10.1093/biomet/28.3-4.437}
#'
#'   Agresti, A. and Coull, B. A. (1998). Approximate is better than
#'   "exact" for interval estimation of binomial proportions. *The
#'   American Statistician*, 52(2), 119-126.
#'   \doi{10.1080/00031305.1998.10480550}
#'
#'   Brown, L. D., Cai, T. T. and DasGupta, A. (2001). Interval estimation
#'   for a binomial proportion. *Statistical Science*, 16(2), 101-133.
#'   \doi{10.1214/ss/1009213286}
#'
#'   Berry, G. and Armitage, P. (1995). Mid-P confidence intervals: a
#'   brief review. *The Statistician*, 44(4), 417. \doi{10.2307/2348891}
#'
#'   Rothman, K. J. and Boice, J. D. Jr. (1979). *Epidemiologic Analysis
#'   with a Programmable Calculator*. NIH Publication 79-1649. US
#'   Government Printing Office.
#'
#'   National Cancer Institute. SEER*Stat help: Byar approximate
#'   confidence limits for the standardized incidence ratio.
#' @seealso [grprr()] for rates and proportions of groups and their
#'   ratios; [svypci()] for a proportion from a complex survey.
#' @examples
#' # 2 escapes in 40 transfers: five intervals
#' for (m in c("wilson", "cp", "ac", "jeffreys", "midp")) {
#'   print(smlci(2, 40, method = m))
#' }
#' # as percentages, for several units at once
#' smlci(c(0, 3, 12), c(25, 25, 60), per = 100)
#' # 4 deaths in custody over 18,250 person-years, per 100,000
#' smlci(4, expo = 18250, per = 1e5)
#' smlci(4, expo = 18250, per = 1e5, method = "byar")
#' try(smlci(5, 4))
#' @export
smlci <- function(
  x,
  n = NULL,
  expo = NULL,
  method = NULL,
  level = 0.95,
  per = 1
) {
  fn <- "smlci"
  ms <- c("wilson", "cp", "ac", "jeffreys", "midp", "garwood", "byar")
  if (is.null(method)) {
    method <- if (is.null(n)) "garwood" else "wilson"
  }
  method <- .ckarg(method, ms, "method", fn)
  bin <- method %in% ms[1:5]
  if (bin && is.null(n)) {
    .ckstop(fn, "method \"%s\" is for a proportion: give `n`", method)
  }
  if (!bin && !is.null(n)) {
    .ckstop(fn, "method \"%s\" is for a count: leave `n` out", method)
  }
  a <- 1 - .eslev(level, fn)
  .esper(per, fn)
  v <- .essml(x, n, expo, fn)
  ci <- if (bin) .esbin(method, v[["x"]], v[["n"]], a) else
    .espoi(method, v[["x"]], a)
  sc <- if (bin) per else if (is.null(expo)) 1 else per / v[["e"]]
  est <- if (bin) v[["x"]] / v[["n"]] else v[["x"]]
  data.frame(
    x = v[["x"]], est = est * sc, lo = ci[[1L]] * sc, hi = ci[[2L]] * sc
  )
}

#' Sensitivity of a mean to outcomes missing not at random
#'
#' How far the outcomes that are missing would have to differ from those
#' observed before the conclusion about a mean, or about the difference in
#' means between two arms, changes. A follow-up that loses the people who
#' reoffended, or a survey that loses the victims who were hurt worst, is
#' missing not at random: the observed mean is then biased, and no test on
#' the observed data can tell by how much. The analysis here assumes a
#' difference and shows what it does.
#'
#' The delta adjustment of a pattern-mixture model (Rubin 1977; Little
#' 1993; National Research Council 2010, ch. 5; Cro et al. 2020): the
#' missing outcomes of an arm are taken to have the mean of its observed
#' outcomes shifted by \eqn{\delta}; \eqn{\delta = 0} is missing at
#' random. With \eqn{n} units, \eqn{r} of them observed, \eqn{\pi = r /
#' n}, observed mean \eqn{\bar y} and variance \eqn{s^2}, the mean of the
#' arm is
#' \deqn{\mu(\delta) = \bar y + (1 - \pi)\,\delta,}
#' with the variance \eqn{s^2 / r + \delta^2 \pi (1 - \pi) / n} by the
#' delta method (\eqn{\delta} fixed, the share observed estimated). It is
#' the estimate that delta-adjusted imputation without covariates
#' approaches as the imputations grow. With `d`, the estimate is the
#' difference of the two arms' means, \eqn{\delta} shifting the treated
#' arm, the control arm, or both by the same amount (`arm`), and the
#' variances add. The interval is normal.
#'
#' The tipping points are the shifts nearest 0, below (`down`) and above
#' (`up`), at which an end of the interval reaches `null`: where the
#' interval starts or stops excluding it. With the estimate
#' \eqn{e + C\delta} and the variance \eqn{V + Q\delta^2} they are the
#' roots of \eqn{(e - m + C\delta)^2 = z^2 (V + Q\delta^2)}, \eqn{m} the
#' null and \eqn{z} the normal quantile; `NA` where there is none (no
#' missing outcomes, say).
#'
#' With `lim`, the known least and greatest outcome (0 and 1 for a
#' reoffence), the worst-case bounds of Manski (1990): each arm's mean lies
#' between \eqn{\pi \bar y + (1 - \pi) L} and \eqn{\pi \bar y + (1 - \pi)
#' U}, whatever the missing outcomes are, computed by [mtrbnd()] with no
#' assumption on the observed and the missing as its two groups; the
#' difference lies between the lower bound of the treated less the upper
#' of the controls and the upper less the lower. The bounds are estimates,
#' without sampling error.
#'
#' How it relates to the other functions: [mcartst()] tests whether the
#' values are missing completely at random, which, when rejected, says the
#' complete cases mislead, but not by how much; [mipmm()] imputes under
#' missing at random given covariates, the \eqn{\delta = 0} case of an
#' analysis with covariates; this function asks how wrong missing at
#' random may be before it matters, without covariates. [misrd()] is about
#' a group recorded wrongly, not about a value missing.
#'
#' The result is a sensitivity analysis: it shows which assumptions about
#' the missing outcomes support a conclusion, not which assumption holds.
#'
#' Errors: `y` not numeric, or infinite where observed; `d` not 0 or 1,
#' one per value of `y`; fewer than two observed outcomes (in each arm,
#' with `d`); `delta` not finite numbers; `lim` not two numbers, the lower
#' below the upper, or an observed outcome outside it; `null` not one
#' number; `level` outside (0, 1); `arm` not one of the three.
#'
#' @param y The outcomes, `NA` where missing.
#' @param d `NULL` for one mean, or the arm of each unit: 0 or 1 (or
#'   `FALSE`, `TRUE`), none missing.
#' @param delta The shifts of the missing outcomes' mean, on the scale of
#'   `y`: finite numbers; `NULL` for nine shifts from minus to plus the
#'   standard deviation of the observed outcomes, by quarters (a choice of
#'   display, not a recommendation).
#' @param arm With `d`, the arm whose missing outcomes are shifted:
#'   `"treated"` (the default), `"control"` or `"both"`.
#' @param lim `NULL`, or the least and the greatest possible outcome, for
#'   the worst-case bounds.
#' @param null The value of the mean or the difference against which the
#'   conclusion is drawn: one number.
#' @param level The confidence level: one number strictly between 0 and
#'   1.
#' @return A list: `tab`, a data frame with a row per shift (`delta`,
#'   `est`, `se`, `lo`, `hi`); `tip`, the tipping points (`down`, `up`);
#'   `bounds`, the worst-case bounds (`lower`, `upper`; `NA` without
#'   `lim`); and `pobs`, the share observed (`all`, or `treated` and
#'   `control`).
#' @references
#'   Rubin, D. B. (1977). Formalizing subjective notions about the effect
#'   of nonrespondents in sample surveys. *Journal of the American
#'   Statistical Association*, 72(359), 538-543.
#'   \doi{10.1080/01621459.1977.10480610}
#'
#'   Little, R. J. A. (1993). Pattern-mixture models for multivariate
#'   incomplete data. *Journal of the American Statistical Association*,
#'   88(421), 125-134. \doi{10.1080/01621459.1993.10594302}
#'
#'   Manski, C. F. (1990). Nonparametric bounds on treatment effects.
#'   *American Economic Review*, 80(2), 319-323.
#'
#'   National Research Council (2010). *The Prevention and Treatment of
#'   Missing Data in Clinical Trials*. National Academies Press.
#'   ISBN 978-0-309-15814-5. \doi{10.17226/12955}
#'
#'   Cro, S., Morris, T. P., Kenward, M. G. and Carpenter, J. R. (2020).
#'   Sensitivity analysis for clinical trials with missing continuous
#'   outcome data using controlled multiple imputation: a practical guide.
#'   *Statistics in Medicine*, 39(21), 2815-2842. \doi{10.1002/sim.8569}
#' @seealso [mcartst()] to test missing completely at random; [mipmm()]
#'   to impute under missing at random; [mtrbnd()] for bounds on
#'   treatment effects.
#' @examples
#' # days to rearrest in two arms, some lost to follow-up
#' y <- c(40, 55, NA, 62, 38, NA, 70, 51, 45, NA,
#'        30, 35, 41, NA, 28, 33, NA, 39, 36, 31)
#' d <- rep(c(1, 0), each = 10)
#' r <- mnarsn(y, d)
#' r$tab
#' r$tip
#' # the shift of both arms at which the difference loses significance
#' mnarsn(y, d, delta = c(-10, 0, 10), arm = "both")$tip
#' # a reoffence, 0 or 1: the worst-case bounds as well
#' mnarsn(c(1, 0, 0, NA, 1, NA, 0, 0), lim = c(0, 1))$bounds
#' try(mnarsn(c(1, NA, NA)))
#' @export
mnarsn <- function(
  y,
  d = NULL,
  delta = NULL,
  arm = c("treated", "control", "both"),
  lim = NULL,
  null = 0,
  level = 0.95
) {
  fn <- "mnarsn"
  arm <- .ckmarg("arm", fn)
  g <- .esmy(y, d, fn)
  z <- stats::qnorm(1 - (1 - .eslev(level, fn)) / 2)
  if (!is.numeric(null) || length(null) != 1L || !is.finite(null)) {
    .ckstop(fn, "`null` must be one number")
  }
  if (is.null(delta)) {
    delta <- stats::sd(y, na.rm = TRUE) * seq(-1, 1, by = 0.25)
  }
  if (!is.numeric(delta) || !length(delta) || !all(is.finite(delta))) {
    .ckstop(fn, "`delta` must be finite numbers")
  }
  delta <- as.numeric(delta)
  .eslim(lim, y, fn)
  k <- .esco(g, arm)
  se <- sqrt(k[["v"]] + k[["q"]] * delta^2)
  est <- k[["e"]] + k[["c"]] * delta
  b <- if (is.null(lim)) c(NA_real_, NA_real_) else .esbnd(g, lim)
  list(
    tab = data.frame(
      delta = delta, est = est, se = se, lo = est - z * se, hi = est + z * se
    ),
    tip = .estip(k, z, null),
    bounds = c(lower = b[[1L]], upper = b[[2L]]),
    pobs = vapply(g, function(v) mean(!is.na(v)), 0)
  )
}

#' One level, checked; the level itself.
#' @noRd
.eslev <- function(level, fn) {
  if (
    !is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1
  ) {
    .ckstop(fn, "`level` must be one number in (0, 1)")
  }
  level
}

#' One positive number as `per`, or the refusal.
#' @noRd
.esper <- function(per, fn) {
  if (!is.numeric(per) || length(per) != 1L || !is.finite(per) ||
        per <= 0) {
    .ckstop(fn, "`per` must be one positive number")
  }
  invisible(per)
}

#' Numbers or NA, at least one, none infinite.
#' @noRd
.esnv <- function(v, what, fn) {
  if (!is.numeric(v) || !length(v)) {
    .ckstop(fn, "`%s` must be numeric", what)
  }
  v <- as.numeric(v)
  if (any(is.infinite(v))) {
    .ckstop(fn, "`%s` must be finite numbers or NA", what)
  }
  v
}

#' The counts, trials and exposures of smlci() checked, at one length.
#' @noRd
.essml <- function(x, n, e, fn) {
  x <- .esnv(x, "x", fn)
  if (any(x < 0 | x != floor(x), na.rm = TRUE)) {
    .ckstop(fn, "`x` must be whole numbers from 0")
  }
  a <- list(x = x)
  if (!is.null(n)) {
    n <- .esnv(n, "n", fn)
    if (any(n < 1 | n != floor(n), na.rm = TRUE)) {
      .ckstop(fn, "`n` must be whole numbers from 1")
    }
    a[["n"]] <- n
  }
  if (!is.null(e)) {
    if (!is.null(n)) {
      .ckstop(fn, "give `n` (a proportion) or `expo` (a rate), not both")
    }
    e <- .esnv(e, "expo", fn)
    if (any(e <= 0, na.rm = TRUE)) {
      .ckstop(fn, "`expo` must be positive numbers")
    }
    a[["e"]] <- e
  }
  len <- lengths(a)
  if (!all(len %in% c(1L, max(len)))) {
    .ckstop(fn, "the arguments must have one length, or length 1")
  }
  a <- lapply(a, rep_len, max(len))
  if (!is.null(n) && any(a[["x"]] > a[["n"]], na.rm = TRUE)) {
    .ckstop(fn, "`x` must not be above `n`")
  }
  a
}

#' The limits of a proportion by method: the lower, the upper.
#' @noRd
.esbin <- function(method, x, n, a) {
  z <- stats::qnorm(1 - a / 2)
  switch(
    method,
    wilson = .svyint("wilson", x / n, NA_real_, n, NA_real_, a),
    cp = .svyint("beta", x / n, NA_real_, n, NA_real_, a),
    ac = {
      nt <- n + z^2
      pt <- (x + z^2 / 2) / nt
      h <- z * sqrt(pt * (1 - pt) / nt)
      list(pmax(0, pt - h), pmin(1, pt + h))
    },
    jeffreys = list(
      ifelse(x > 0, suppressWarnings(stats::qbeta(a / 2, x + 0.5,
                                                  n - x + 0.5)), 0),
      ifelse(x < n, suppressWarnings(stats::qbeta(1 - a / 2, x + 0.5,
                                                  n - x + 0.5)), 1)
    ),
    list(
      vapply(seq_along(x), function(i) .esbis(x[[i]], n[[i]], a, TRUE), 0),
      vapply(seq_along(x), function(i) .esbis(x[[i]], n[[i]], a, FALSE), 0)
    )
  )
}

#' One end of the mid-p interval of x of n by bisection (low: the lower).
#' @noRd
.esbis <- function(x, n, a, low) {
  if (is.na(x) || is.na(n)) {
    return(NA_real_)
  }
  if ((low && x == 0) || (!low && x == n)) {
    return(if (low) 0 else 1)
  }
  l <- 0
  h <- 1
  for (k in seq_len(200L)) {
    m <- (l + h) / 2
    if (m <= l || m >= h) {
      break
    }
    f <- if (low) {
      0.5 * stats::dbinom(x, n, m) +
        stats::pbinom(x, n, m, lower.tail = FALSE)
    } else {
      stats::pbinom(x - 1, n, m) + 0.5 * stats::dbinom(x, n, m)
    }
    if (low == (f < a / 2)) l <- m else h <- m
  }
  (l + h) / 2
}

#' The limits of a count by method: the lower, the upper.
#' @noRd
.espoi <- function(method, x, a) {
  if (method == "garwood") {
    return(list(
      ifelse(x > 0, stats::qgamma(a / 2, x), 0),
      stats::qgamma(1 - a / 2, x + 1)
    ))
  }
  z <- stats::qnorm(1 - a / 2)
  x1 <- x + 1
  lo <- x * (1 - 1 / (9 * x) - z / (3 * sqrt(x)))^3
  list(
    ifelse(x > 0, pmax(0, lo), 0),
    x1 * (1 - 1 / (9 * x1) + z / (3 * sqrt(x1)))^3
  )
}

#' The outcomes of mnarsn() checked, as a list of arms: all, or treated
#' and control.
#' @noRd
.esmy <- function(y, d, fn) {
  if (!is.numeric(y) || !length(y)) {
    .ckstop(fn, "`y` must be numeric")
  }
  y <- as.numeric(y)
  if (any(is.infinite(y))) {
    .ckstop(fn, "`y` must be finite where observed")
  }
  if (is.null(d)) {
    if (sum(!is.na(y)) < 2L) {
      .ckstop(fn, "`y` needs two observed values at least")
    }
    return(list(all = y))
  }
  if (
    !(is.numeric(d) || is.logical(d)) || length(d) != length(y) ||
      anyNA(d) || !all(d %in% c(0, 1))
  ) {
    .ckstop(fn, "`d` must be 0 or 1 (or FALSE or TRUE), one per value of `y`")
  }
  g <- list(treated = y[d == 1], control = y[d == 0])
  if (any(vapply(g, function(v) sum(!is.na(v)), 0L) < 2L)) {
    .ckstop(fn, "each arm needs two observed values at least")
  }
  g
}

#' The limits of the outcome checked (NULL passes).
#' @noRd
.eslim <- function(lim, y, fn) {
  if (is.null(lim)) {
    return(invisible(NULL))
  }
  if (
    !is.numeric(lim) || length(lim) != 2L || !all(is.finite(lim)) ||
      lim[[1L]] >= lim[[2L]]
  ) {
    .ckstop(fn, "`lim` must be two numbers, the lower below the upper")
  }
  if (any(y < lim[[1L]] | y > lim[[2L]], na.rm = TRUE)) {
    .ckstop(fn, "`y` must lie within `lim`")
  }
  invisible(NULL)
}

#' The estimate e + c delta and the variance v + q delta^2 of mnarsn(),
#' from the arms g.
#' @noRd
.esco <- function(g, arm) {
  s <- lapply(g, function(v) {
    o <- v[!is.na(v)]
    p <- length(o) / length(v)
    c(m = mean(o), v = stats::var(o) / length(o),
      q = p * (1 - p) / length(v), c = 1 - p)
  })
  if (length(s) == 1L) {
    return(as.list(c(e = s[[1L]][["m"]], s[[1L]][c("v", "q", "c")])))
  }
  t1 <- s[["treated"]]
  t0 <- s[["control"]]
  w <- switch(arm, treated = c(1, 0), control = c(0, 1), c(1, 1))
  list(
    e = t1[["m"]] - t0[["m"]],
    v = t1[["v"]] + t0[["v"]],
    q = w[[1L]] * t1[["q"]] + w[[2L]] * t0[["q"]],
    c = w[[1L]] * t1[["c"]] - w[[2L]] * t0[["c"]]
  )
}

#' The tipping points: the roots nearest 0 of (e - m + c delta)^2 =
#' z^2 (v + q delta^2), below and above.
#' @noRd
.estip <- function(k, z, null) {
  u <- k[["e"]] - null
  a <- k[["c"]]^2 - z^2 * k[["q"]]
  b <- 2 * k[["c"]] * u
  cc <- u^2 - z^2 * k[["v"]]
  r <- numeric(0)
  if (a == 0) {
    if (b != 0) r <- -cc / b
  } else {
    dis <- b^2 - 4 * a * cc
    if (dis >= 0) r <- c(-b - sqrt(dis), -b + sqrt(dis)) / (2 * a)
  }
  dn <- r[r < 0]
  up <- r[r > 0]
  c(
    down = if (length(dn)) max(dn) else NA_real_,
    up = if (length(up)) min(up) else NA_real_
  )
}

#' The worst-case bounds of the mean (or the difference) by mtrbnd():
#' the observed and the missing as two groups, no assumption.
#' @noRd
.esbnd <- function(g, lim) {
  b <- lapply(g, function(v) {
    if (!anyNA(v)) {
      return(c(mean(v), mean(v)))
    }
    z <- factor(ifelse(is.na(v), "mis", "obs"), c("mis", "obs"))
    yv <- ifelse(is.na(v), lim[[1L]], v)
    r <- mtrbnd(yv, z, lim[[1L]], lim[[2L]], "none")[["bnd"]]
    c(r[["lower"]][[2L]], r[["upper"]][[2L]])
  })
  if (length(b) == 1L) {
    return(b[[1L]])
  }
  c(b[[1L]][[1L]] - b[[2L]][[2L]], b[[1L]][[2L]] - b[[2L]][[1L]])
}
