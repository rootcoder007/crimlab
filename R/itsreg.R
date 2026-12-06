#' Interrupted time series: segmented regression
#'
#' Estimates how the level and the slope of a series changed at one or
#' more known dates (a policy, a reform, the start of the pandemic), with
#' the counterfactual the earlier trend implies, by segmented regression
#' (Wagner et al. 2002; Bernal, Cummins and Gasparrini 2017): least
#' squares with Newey-West standard errors, Prais-Winsten regression for
#' first-order autocorrelation, or a log-linear Poisson model with an
#' exposure for counts. A control series turns it into a comparative
#' interrupted time series. It does not choose the date (see [stpcp()]),
#' and it does not model autocorrelation beyond these two corrections
#' (see [sarfc()]).
#'
#' @section Setting, notation and model:
#' For periods \eqn{t_1 < \dots < t_n}{t_1 < ... < t_n} with outcomes
#' \eqn{y_i}, and interruptions \eqn{a_1 < \dots < a_m}{a_1 < ... < a_m}
#' (`at`, each the last period before a change), let \eqn{D_{ij} = 1(t_i >
#' a_j)}{D_ij = 1(t_i > a_j)}. The linear predictor is
#' \deqn{\eta_i = \beta_0 + \beta_1 t_i + \sum_{j=1}^m \{\delta_j D_{ij} +
#'   \gamma_j (t_i - a_j) D_{ij}\} + s_i' \theta,}{eta_i = b0 + b1 t_i +
#'   sum_j (d_j D_ij + g_j (t_i - a_j) D_ij) + s_i' theta,}
#' with \eqn{\delta_j}{d_j} the change in level at \eqn{a_j} (`level`),
#' \eqn{\gamma_j}{g_j} the change in slope (`slope`), and \eqn{s_i} the
#' seasonal terms: an indicator for each label of `seas` but the first in
#' sorted order, and for `harm` \eqn{= H} the pairs \eqn{\sin(2 \pi h t_i
#' / P)}{sin(2 pi h t_i / P)}, \eqn{\cos(2 \pi h t_i / P)}{cos(2 pi h t_i
#' / P)}, \eqn{h = 1, \dots, H}{h = 1, ..., H}, \eqn{P} = `per`. For
#' `"ols"` and `"pw"`, \eqn{E(y_i) = \eta_i}{E(y_i) = eta_i}; for
#' `"poisson"` and `"quasi"`, \eqn{\log E(y_i) = \log e_i + \eta_i}{log
#' E(y_i) = log(e_i) + eta_i} with \eqn{e_i} = `expo` (1 without), so
#' that \eqn{\exp(\delta_j)}{exp(d_j)} is a rate ratio. The estimand is
#' the difference between the series after \eqn{a_j} and the
#' continuation of its earlier trend, \eqn{\delta_j + \gamma_j k}{d_j +
#' g_j k} at \eqn{k} periods after \eqn{a_j} (`eff`; on the log scale
#' for counts, where `eff` reports the rate ratio \eqn{\exp(\delta_j +
#' \gamma_j k)}{exp(d_j + g_j k)}). The counterfactual `cf` is
#' \eqn{\eta_i}{eta_i} with every \eqn{D_{ij}}{D_ij} set to 0.
#'
#' With a control series \eqn{c_i} (`ctl`) the two series are stacked,
#' \eqn{G = 1} for the series of interest and 0 for the control, and
#' \deqn{\eta_{iG} = x_i' \beta + G\, x_i' \beta^G + s_i'
#'   \theta,}{eta_iG = x_i' b + G x_i' bG + s_i' theta,}
#' \eqn{x_i = (1, t_i, D_{i1}, (t_i - a_1) D_{i1}, \dots)}{x_i = (1, t_i,
#' D_i1, (t_i - a_1) D_i1, ...)}: the terms `grp:level` and `grp:slope`
#' are the changes of the series beyond those of the control, `eff`
#' reports them, and the counterfactual of the series sets its own
#' \eqn{G D} terms to 0, keeping the changes it shares with the control.
#'
#' @section Estimation:
#' `"ols"`: \eqn{\hat\beta = (X'X)^{-1} X'y}{b = (X'X)^-1 X'y}, by a QR
#' decomposition of the design \eqn{X} (rows \eqn{x_i'}). The variance is
#' the heteroskedasticity and autocorrelation consistent estimator of
#' Newey and West (1987) with Bartlett weights and the degrees-of-freedom
#' factor: with residuals \eqn{\hat u_i}{u_i}, scores \eqn{g_i = x_i \hat
#' u_i}{g_i = x_i u_i} and lag \eqn{L},
#' \deqn{\hat V = \frac{n}{n - k} (X'X)^{-1} \Big[\sum_{i=1}^n g_i g_i' +
#'   \sum_{l=1}^L \Big(1 - \frac{l}{L + 1}\Big) \sum_{i=l+1}^n (g_i
#'   g_{i-l}' + g_{i-l} g_i')\Big] (X'X)^{-1},}{V = n / (n - k) (X'X)^-1
#'   [sum_i g_i g_i' + sum_(l=1..L) (1 - l / (L + 1)) sum_(i>l) (g_i
#'   g_(i-l)' + g_(i-l) g_i')] (X'X)^-1,}
#' \eqn{k} the number of coefficients; `lag = 0` gives White's
#' estimator. Lags count rows, so the periods should be equally spaced.
#' With `lag = NULL` the lag is the automatic one of Newey and West
#' (1994, their equations 2.2 and 3.8 to 3.10 for the Bartlett kernel,
#' without prewhitening): with \eqn{h_i} the sum of the elements of
#' \eqn{g_i} other than the constant's, \eqn{\sigma_j = n^{-1}
#' \sum_{i>j} h_i h_{i-j}}{sigma_j = sum_(i>j) h_i h_(i-j) / n},
#' \eqn{q = \lfloor 4 (n / 100)^{2/9} \rfloor}{q = floor(4 (n /
#' 100)^(2/9))}, \eqn{s_0 = \sigma_0 + 2 \sum_{j=1}^q \sigma_j}{s0 =
#' sigma_0 + 2 sum_(j=1..q) sigma_j} and \eqn{s_1 = 2 \sum_{j=1}^q j
#' \sigma_j}{s1 = 2 sum_(j=1..q) j sigma_j},
#' \deqn{L = \lfloor 1.1447\, \{(s_1 / s_0)^2\}^{1/3}\, n^{1/3}
#'   \rfloor.}{L = floor(1.1447 ((s1 / s0)^2)^(1/3) n^(1/3)).}
#' This is `sandwich::NeweyWest(lm(...), prewhite = FALSE, adjust =
#' TRUE)`. With `ctl` the scores of the two series at one period are
#' added before the sums (Driscoll and Kraay 1998), so the variance also
#' allows the two series to be correlated at each period; \eqn{n} is then
#' the number of rows, twice the periods, in the factor and the number of
#' periods in the lag rule.
#'
#' `"pw"`: Prais and Winsten's (1954) feasible generalised least squares
#' for \eqn{u_i = \rho u_{i-1} + \epsilon_i}{u_i = rho u_(i-1) + eps_i}:
#' the rows are transformed to \eqn{\sqrt{1 - \rho^2}\,(y_1,
#' x_1)}{sqrt(1 - rho^2) (y_1, x_1)} and \eqn{(y_i - \rho y_{i-1}, x_i -
#' \rho x_{i-1})}{(y_i - rho y_(i-1), x_i - rho x_(i-1))}, least squares
#' on them gives \eqn{\hat\beta}{b}, and \eqn{\hat\rho = \sum_{i \ge 2}
#' \hat u_i \hat u_{i-1} / \sum_{i \ge 2} \hat u_{i-1}^2}{rho = sum_(i>=2)
#' u_i u_(i-1) / sum_(i>=2) u_(i-1)^2} from the residuals \eqn{\hat u = y
#' - X \hat\beta}{u = y - X b}; the two steps are repeated from the least
#' squares residuals until \eqn{\rho}{rho} changes by less than
#' \eqn{10^{-10}}{1e-10} (at most 200 times; `conv` says whether it
#' did). The variance is \eqn{\hat\sigma^2 (X^{*\prime} X^*)^{-1}}{s^2
#' (X*'X*)^-1} of the transformed rows, \eqn{\hat\sigma^2}{s^2} their
#' residual sum of squares over \eqn{n - k}. The periods must be equally
#' spaced; not available with `ctl`.
#'
#' `"poisson"` and `"quasi"`: the Poisson maximum likelihood estimate by
#' iteratively reweighted least squares from \eqn{\mu_i = y_i +
#' 0.1}{mu_i = y_i + 0.1}, until the deviance changes by less than
#' \eqn{10^{-10}}{1e-10} relative to itself plus 0.1 (at most 100
#' iterations; `conv`). `"poisson"` reports the Newey-West variance
#' above with \eqn{g_i = x_i (y_i - \hat\mu_i)}{g_i = x_i (y_i - mu_i)}
#' and \eqn{(X' \hat W X)^{-1}}{(X'WX)^-1}, \eqn{\hat W = \mathrm{diag}
#' (\hat\mu_i)}{W = diag(mu_i)}, in place of \eqn{(X'X)^{-1}}{(X'X)^-1},
#' which is robust to overdispersion and to autocorrelation up to the
#' lag. `"quasi"` reports the model variance scaled by the dispersion,
#' \eqn{\hat\phi (X' \hat W X)^{-1}}{phi (X'WX)^-1}, \eqn{\hat\phi =
#' (n - k)^{-1} \sum_i (y_i - \hat\mu_i)^2 / \hat\mu_i}{phi = sum_i (y_i
#' - mu_i)^2 / mu_i / (n - k)}, as `glm(family = quasipoisson)`, which
#' allows overdispersion but not autocorrelation.
#'
#' @section Intervals and tests:
#' Each coefficient has `stat` \eqn{= \hat\beta / se}{= b / se}, tested
#' against 0 two-sided, and the interval \eqn{\hat\beta \pm q\, se}{b +-
#' q se}: Student's t on \eqn{n - k} degrees of freedom for `"ols"`,
#' `"pw"` and `"quasi"`, the standard normal for `"poisson"`. The same
#' holds for a linear combination \eqn{c'\hat\beta}{c'b} with standard
#' error \eqn{\sqrt{c' \hat V c}}{sqrt(c'Vc)}: the effects of `eff`
#' (\eqn{c} picks \eqn{\delta_j + k \gamma_j}{d_j + k g_j}), the fitted
#' values and the counterfactual of `fit` (\eqn{c = x_i}); for counts
#' the estimate and the limits are exponentiated (and multiplied by the
#' exposure in `fit`), `se` staying on the log scale. The reference
#' distributions are asymptotic, and poor for short series.
#'
#' `chk` describes the residuals \eqn{r_i} (response residuals for
#' `"ols"`, the transformed rows' residuals for `"pw"`, Pearson
#' residuals \eqn{(y_i - \hat\mu_i) / \sqrt{\hat\mu_i}}{(y_i - mu_i) /
#' sqrt(mu_i)} for counts; of the series of interest with `ctl`): the
#' Durbin-Watson statistic \eqn{\sum_{i \ge 2} (r_i - r_{i-1})^2 /
#' \sum_i r_i^2}{sum_(i>=2) (r_i - r_(i-1))^2 / sum_i r_i^2} (near 2
#' without first-order autocorrelation; no p-value is given), and the
#' Ljung-Box statistic \eqn{Q = n (n + 2) \sum_{l=1}^h \hat\rho_l^2 / (n
#' - l)}{Q = n (n + 2) sum_(l=1..h) rho_l^2 / (n - l)}, with
#' \eqn{\hat\rho_l = \sum_{i>l} (r_i - \bar r)(r_{i-l} - \bar r) /
#' \sum_i (r_i - \bar r)^2}{rho_l = sum_(i>l) (r_i - rbar)(r_(i-l) -
#' rbar) / sum_i (r_i - rbar)^2} (`acf`), referred to chi-square on
#' \eqn{h = \min(10, \lfloor n / 5 \rfloor)}{h = min(10, floor(n / 5))}
#' degrees of freedom (at least 1), which is approximate for residuals.
#'
#' @section Assumptions:
#' The changes are causal only if, without the interruption, the series
#' would have continued its earlier (linear, seasonal) course, nothing
#' else changed at the same date, and the date was fixed in advance and
#' not chosen from the data. A control series relaxes the first to: the
#' two series would have changed alike. Standard errors need the error
#' process to be stationary; few periods before or after an interruption
#' make every estimate fragile, whatever its interval says.
#'
#' @section Edge cases:
#' Missing values are refused (a gap would shift the lags): fill or drop
#' them first. Fewer than three periods before the first interruption,
#' between two, or after the last is an error, as is an interruption
#' outside the periods and a term that is a linear combination of the
#' others (the error names it). A warning says when the seasons observed
#' before and after an interruption differ, the seasonal terms then
#' resting on one side only. A constant series is fitted exactly, with
#' standard errors of 0 and no tests.
#'
#' @param y The series, in period order: finite numbers; counts from 0
#'   for `"poisson"` and `"quasi"`.
#' @param t `NULL` for the periods 1, 2, ..., or the periods: strictly
#'   increasing numbers.
#' @param at The interruptions: one or more values on the scale of `t`,
#'   each the last period before a change (a value between two periods
#'   does as well). `NULL`, the default, is refused.
#' @param expo `NULL`, or the exposure of each period for the count
#'   models (population, days): positive numbers.
#' @param seas `NULL`, or the season of each period (month, quarter): labels.
#' @param harm The number of pairs of sine and cosine terms: a whole
#'   number from 0; needs `per`. Default `0`.
#' @param per `NULL`, or the length of the seasonal cycle on the scale
#'   of `t`: one positive number.
#' @param ctl `NULL`, or a control series, one value per period.
#' @param cexpo `NULL`, or the exposure of the control series.
#' @param mthd `"ols"` (the default), `"pw"`, `"poisson"` or `"quasi"`.
#' @param lag `NULL` (the automatic lag), or the Newey-West lag of
#'   `"ols"` and `"poisson"`: a whole number from 0, below the number of
#'   periods.
#' @param k `NULL` (1 and the periods from each interruption to the
#'   end), or the horizons of `eff`: numbers from 0, in units of `t`.
#' @inheritParams ppmlfe
#' @return A list of class `itsreg`: `coef`, a data frame of the
#'   coefficients (`term`, `est`, `se`, `stat`, `p`, `lo`, `hi`), named
#'   `(const)`, `trend`, `level` and `slope` (numbered with several
#'   interruptions), `seas:<label>`, `sin<h>`, `cos<h>`, and with `ctl`
#'   `grp` and `grp:<term>`; `eff`, a data frame of the effects (`at`,
#'   `k`, `est`, `se`, `lo`, `hi`, `p`; rate ratios for counts); `fit`,
#'   a data frame with a row per period (`t`, `y`, `fit`, `lo`, `hi`,
#'   `cf`, `cflo`, `cfhi`); `vcov`, the variance matrix of the
#'   coefficients; `chk`, a named vector (`dw`, `lb`, `df`, `p`); `acf`,
#'   the residual autocorrelations at lags 1 to `df`; `lag` (`NA` when
#'   not used); `rho` (`NA` but for `"pw"`); `disp`, the dispersion
#'   \eqn{\hat\phi}{phi} of the count models, the residual variance
#'   otherwise; `conv`; `n`, `df` (the residual degrees of freedom),
#'   `at`, `mthd` and `level`.
#' @references
#'   Wagner, A. K., Soumerai, S. B., Zhang, F. and Ross-Degnan, D.
#'   (2002). Segmented regression analysis of interrupted time series
#'   studies in medication use research. *Journal of Clinical Pharmacy
#'   and Therapeutics*, 27(4), 299-309.
#'   \doi{10.1046/j.1365-2710.2002.00430.x}
#'
#'   Bernal, J. L., Cummins, S. and Gasparrini, A. (2017). Interrupted
#'   time series regression for the evaluation of public health
#'   interventions: a tutorial. *International Journal of Epidemiology*,
#'   46(1), 348-355. \doi{10.1093/ije/dyw098}
#'
#'   Newey, W. K. and West, K. D. (1987). A simple, positive
#'   semi-definite, heteroskedasticity and autocorrelation consistent
#'   covariance matrix. *Econometrica*, 55(3), 703-708.
#'   \doi{10.2307/1913610}
#'
#'   Newey, W. K. and West, K. D. (1994). Automatic lag selection in
#'   covariance matrix estimation. *The Review of Economic Studies*,
#'   61(4), 631-653. \doi{10.2307/2297912}
#'
#'   Driscoll, J. C. and Kraay, A. C. (1998). Consistent covariance
#'   matrix estimation with spatially dependent panel data. *The Review
#'   of Economics and Statistics*, 80(4), 549-560.
#'   \doi{10.1162/003465398557825}
#'
#'   Prais, S. J. and Winsten, C. B. (1954). Trend estimators and serial
#'   correlation. Cowles Commission Discussion Paper 383, Chicago.
#'
#'   Ljung, G. M. and Box, G. E. P. (1978). On a measure of lack of fit
#'   in time series models. *Biometrika*, 65(2), 297-303.
#'   \doi{10.1093/biomet/65.2.297}
#'
#'   Durbin, J. and Watson, G. S. (1950). Testing for serial correlation
#'   in least squares regression: I. *Biometrika*, 37(3-4), 409-428.
#'   \doi{10.1093/biomet/37.3-4.409}
#' @seealso [stpcp()] to locate a change, [rdloc()] for a jump at a
#'   threshold, [trndrr()] for a trend, [sndcmp()] for the seasonal parts.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' y <- c(52, 55, 49, 58, 54, 60, 57, 61, 59, 63, 62, 66,
#'        48, 45, 50, 47, 44, 46, 43, 45, 41, 44, 40, 42)
#' r <- itsreg(y, at = 12)
#' r
#' r$eff
#' # counts with an exposure, and Prais-Winsten for the same series
#' itsreg(y, at = 12, mthd = "poisson", expo = rep(1000, 24))$eff
#' itsreg(y, at = 12, mthd = "pw")$rho
#' op <- par(no.readonly = TRUE)
#' plot(r)
#' par(op)
#' @export
itsreg <- function(y, t = NULL, at = NULL, expo = NULL, seas = NULL, harm = 0,
                   per = NULL, ctl = NULL, cexpo = NULL,
                   mthd = c("ols", "pw", "poisson", "quasi"), lag = NULL,
                   k = NULL, level = 0.95) {
  fn <- "itsreg"
  mthd <- .ckmarg("mthd", fn)
  .eblev(level, fn)
  d <- .itdat(y, t, at, expo, ctl, cexpo, mthd, fn)
  s <- .itseas(d[["t"]], d[["at"]], seas, harm, per, fn)
  n <- length(d[["t"]])
  if (!is.null(lag)) lag <- .cknum(lag, "lag", fn, min = 0, max = n - 1,
                                   whole = TRUE)
  k <- if (is.null(k)) NULL else .cknum(k, "k", fn, scalar = FALSE, min = 0)
  o <- .Call(C_clab_r_svk, "itsreg", c(
    list(y = d[["y"]], t = d[["t"]], at = d[["at"]], ctl = d[["ctl"]],
         off = d[["off"]]), s,
    list(mthd = match(mthd, c("ols", "pw", "poisson", "quasi")) - 1L,
         lag = lag, k = k, level = level)
  ))
  if (o[["bad"]] >= 0) {
    .ckstop(fn, "the term `%s` is a linear combination of the others",
            o[["nm"]][o[["bad"]] + 1L])
  }
  if (isTRUE(o[["rho1"]])) {
    .ckstop(fn, paste("the autocorrelation of the residuals reached 1:",
                      "\"pw\" does not fit this series"))
  }
  if (!o[["conv"]]) {
    warning(fn, if (mthd == "pw") {
      ": the Prais-Winsten iterations did not converge."
    } else {
      ": the Poisson fit did not converge."
    }, call. = FALSE)
  }
  co <- data.frame(term = o[["nm"]], est = o[["b"]], se = o[["se"]],
                   stat = o[["st"]], p = o[["p"]], lo = o[["lo"]],
                   hi = o[["hi"]], stringsAsFactors = FALSE)
  v <- o[["v"]]
  dimnames(v) <- list(co[["term"]], co[["term"]])
  structure(
    list(coef = co, eff = o[["eff"]], fit = o[["fit"]], vcov = v,
         chk = o[["chk"]], acf = o[["acf"]], lag = o[["lag"]],
         rho = o[["rho"]], disp = o[["disp"]], conv = o[["conv"]], n = n,
         df = o[["df"]], at = d[["at"]], mthd = mthd, level = level),
    class = "itsreg"
  )
}

#' @export
print.itsreg <- function(x, ...) {
  cat("itsreg: ", x[["n"]], " periods, ",
      switch(x[["mthd"]], ols = "least squares, Newey-West",
             pw = "Prais-Winsten", poisson = "Poisson, Newey-West",
             quasi = "quasi-Poisson"),
      if (!is.na(x[["lag"]])) paste0(" (lag ", x[["lag"]], ")"),
      if (!is.na(x[["rho"]])) paste0(" (rho ", format(x[["rho"]],
                                                      digits = 3), ")"),
      "; interruption after ", toString(format(x[["at"]])), "\n", sep = "")
  d <- x[["coef"]]
  d[-1L] <- lapply(d[-1L], signif, 5)
  print(d, row.names = FALSE)
  e <- x[["eff"]]
  e[-(1:2)] <- lapply(e[-(1:2)], signif, 5)
  cat(if (x[["mthd"]] %in% c("poisson", "quasi")) {
    "rate ratio against the earlier trend, k periods after:\n"
  } else {
    "change against the earlier trend, k periods after:\n"
  })
  print(e, row.names = FALSE)
  k <- x[["chk"]]
  cat("residuals: Durbin-Watson ", format(k[["dw"]], digits = 4),
      ", Ljung-Box ", format(k[["lb"]], digits = 4), " on ", k[["df"]],
      " df, p ", format(k[["p"]], digits = 3), "\n", sep = "")
  invisible(x)
}

#' @rdname itsreg
#' @param x An `itsreg` result.
#' @param ... Passed to the base-graphics call that draws the frame.
#' @inheritParams plotlrnz
#' @details The plot draws the series, the fitted values and, after the
#'   first interruption, the counterfactual with its interval, with a
#'   vertical line at each interruption, and returns what it drew.
#' @export
plot.itsreg <- function(x, ..., main = NULL, col = NULL, pal = NULL) {
  .pck(x, "itsreg", "fit")
  d <- x[["fit"]]
  n <- nrow(d)
  po <- d[["t"]] > x[["at"]][1L]
  na <- rep(NA_real_, n)
  cf <- ifelse(po, d[["cf"]], NA_real_)
  .pgrp(rep(d[["t"]], 3L), c(d[["y"]], d[["fit"]], cf),
        rep(c("observed", "fitted", "counterfactual"), each = n),
        .pmain(main, "Interrupted time series"), "Period", "", col, pal,
        lo = c(na, na, ifelse(po, d[["cflo"]], NA_real_)),
        hi = c(na, na, ifelse(po, d[["cfhi"]], NA_real_)),
        vref = x[["at"]], where = "topleft", ...)
}

#' The series, periods, interruptions and exposures, checked.
#' @noRd
.itdat <- function(y, t, at, expo, ctl, cexpo, mthd, fn) {
  cnt <- mthd %in% c("poisson", "quasi")
  y <- .cknum(y, "y", fn, scalar = FALSE, min = if (cnt) 0 else -Inf)
  n <- length(y)
  t <- if (is.null(t)) seq_len(n) else .cknum(t, "t", fn, scalar = FALSE)
  if (length(t) != n || any(diff(t) <= 0)) {
    .ckstop(fn, "`t` must be strictly increasing, one period per value of `y`")
  }
  if (is.null(at)) .ckstop(fn, "`at` is missing: give the interruption")
  at <- sort(unique(.cknum(at, "at", fn, scalar = FALSE)))
  if (at[1L] < t[1L] || at[length(at)] >= t[n]) {
    .ckstop(fn, "`at` must lie within the periods, before the last")
  }
  if (any(tabulate(findInterval(t, at, left.open = TRUE) + 1L,
                   length(at) + 1L) < 3L)) {
    .ckstop(fn, paste("there must be three or more periods before, between",
                      "and after the interruptions"))
  }
  one <- function(v, what) {
    if (is.null(v)) return(NULL)
    v <- .cknum(v, what, fn, scalar = FALSE, positive = what != "ctl",
                min = if (cnt && what == "ctl") 0 else -Inf)
    if (length(v) != n) {
      .ckstop(fn, "`%s` must have one value per period, %d", what, n)
    }
    v
  }
  ctl <- one(ctl, "ctl")
  if (!cnt && !(is.null(expo) && is.null(cexpo))) {
    .ckstop(fn, "`expo` and `cexpo` go with \"poisson\" and \"quasi\"")
  }
  if (is.null(ctl) && !is.null(cexpo)) .ckstop(fn, "`cexpo` goes with `ctl`")
  if (mthd == "pw") {
    if (!is.null(ctl)) .ckstop(fn, "\"pw\" is not available with `ctl`")
    s <- diff(t)
    if (any(abs(s - s[1L]) > 1e-8 * abs(s[1L]))) {
      .ckstop(fn, "\"pw\" needs equally spaced periods")
    }
  }
  ex <- one(expo, "expo")
  cx <- one(cexpo, "cexpo")
  list(y = y, t = t, at = at, ctl = ctl,
       off = if (cnt) log(c(if (is.null(ex)) rep(1, n) else ex,
                            if (!is.null(ctl)) {
                              if (is.null(cx)) rep(1, n) else cx
                            })))
}

#' The seasons and harmonics, checked: the 0-based codes and the labels of
#' `seas` (with a warning where an interruption changes the seasons seen),
#' and the number `harm` of sine and cosine pairs of period `per`.
#' @noRd
.itseas <- function(t, at, seas, harm, per, fn) {
  n <- length(t)
  o <- list(harm = 0, per = 1)
  if (!is.null(seas)) {
    l <- .eblab(seas, "seas", fn, n)
    for (a in at) {
      if (!setequal(l[["code"]][t <= a], l[["code"]][t > a])) {
        warning(fn, ": the seasons before and after ", format(a),
                " differ.", call. = FALSE)
      }
    }
    o[["code"]] <- as.integer(l[["code"]]) - 1L
    o[["lev"]] <- as.character(l[["lev"]])
  }
  harm <- .cknum(harm, "harm", fn, min = 0, max = 50, whole = TRUE)
  if (harm > 0) {
    if (is.null(per)) .ckstop(fn, "`harm` needs the cycle length `per`")
    o[["per"]] <- .cknum(per, "per", fn, positive = TRUE)
  }
  o[["harm"]] <- harm
  o
}

#' The automatic lag of the Newey-West variance, for its test: the
#' computation is in src/its.h.
#' @noRd
.itlag <- function(h) {
  .Call(C_clab_r_svk, "itlag", list(h = as.numeric(h)))[["l"]]
}
