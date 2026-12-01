#' Trend in a series: rate ratio, Mann-Kendall and Theil-Sen
#'
#' Measures the trend in a short series of counts (admissions, incidents
#' or placements per year) three ways. The Poisson log-linear model
#' \deqn{\log \mu_t = b_0 + b_1 (x_t - \bar x) + \log e_t}{log mu_t = b0 +
#'   b1 (x_t - xbar) + log e_t}
#' gives the rate ratio per unit of `x`, \eqn{\exp(b_1)}{exp(b1)} (0.85: a
#' fall of 15% a period), with the exposure \eqn{e_t} (`expo`) as offset
#' so that the trend is in the rate. With the Pearson dispersion
#' \eqn{\hat\phi = \sum_t (y_t - \hat\mu_t)^2 / \hat\mu_t / (n - 2)}{phi =
#' sum (y_t - mu_t)^2 / mu_t / (n - 2)}, the interval is \eqn{\exp(b_1 \pm
#' q\, \mathrm{se})}{exp(b1 +/- q se)} with \eqn{q} the normal quantile of
#' the `level` and a normal p-value; when \eqn{\hat\phi > 1.5}{phi > 1.5}
#' they are the quasi-Poisson ones (\eqn{\mathrm{se}}{se} times
#' \eqn{\sqrt{\hat\phi}}{sqrt(phi)}, \eqn{q} and the p-value from Student's
#' \eqn{t} on \eqn{n - 2}). The fit takes the steps of [stats::glm()].
#'
#' Mann-Kendall's rank test and the Theil-Sen slope make no
#' distributional assumption. With \eqn{y_1, \dots, y_n}{y_1, ..., y_n} in
#' period order, \eqn{g_u} the size of the \eqn{u}-th group of tied values
#' and \eqn{m = n(n - 1)/2}{m = n (n - 1) / 2} pairs,
#' \deqn{S = \sum_{i < j} \mathrm{sign}(y_j - y_i), \quad \mathrm{Var}(S) =
#'   \frac{n(n - 1)(2n + 5) - \sum_u g_u (g_u - 1)(2 g_u + 5)}{18}, \quad
#'   \tau = \frac{S}{m}.}{S = sum_(i < j) sign(y_j - y_i), Var(S) = (n (n -
#'   1)(2n + 5) - sum_u g_u (g_u - 1)(2 g_u + 5)) / 18, tau = S / m.}
#' The p-value is exact over every ordering of the observed values up to 8
#' periods (ties kept) and otherwise normal with the continuity
#' correction, \eqn{Z = (S - \mathrm{sign}(S)) / \sqrt{\mathrm{Var}(S)}}{Z =
#' (S - sign(S)) / sqrt(Var(S))}. The Theil-Sen slope is the median of
#' the \eqn{m} pairwise slopes \eqn{(y_j - y_i) / (x_j - x_i)}, the
#' intercept the median of \eqn{y_t - \hat b x_t}{y_t - b x_t}, and Sen's
#' (1968) interval runs from the \eqn{M_1}-th to the \eqn{M_2}-th ordered
#' slope, \eqn{M_1 = \lfloor (m - C)/2 \rfloor}{M1 = floor((m - C) / 2)},
#' \eqn{M_2 = \lceil (m + C)/2 \rceil + 1}{M2 = ceiling((m + C) / 2) + 1},
#' \eqn{C = q \sqrt{\mathrm{Var}(S)}}{C = q sqrt(Var(S))}. Negating the
#' series negates \eqn{S}, so rises and falls are treated alike
#' (`proof("trndrr")`). The tests assume independent periods; a series
#' with autocorrelation gives p-values that are too small (Hamed and Rao
#' 1998).
#'
#' `yoy` holds the change on the period before. With `seas` the totals
#' \eqn{N_g} of the \eqn{G} seasons are tested for equality, \eqn{X^2 =
#' \sum_g (N_g - \bar N)^2 / \bar N}{X2 = sum_g (N_g - Nbar)^2 / Nbar} on
#' \eqn{G - 1} degrees of freedom, \eqn{\bar N}{Nbar} the mean total; so
#' give every season the same number of periods (and no exposure enters
#' this test). Given the counts of one cycle with each season once
#' (incidents by month of the year, by day of the week or by hour of the
#' day), that test is the one that the counts are spread evenly over the
#' cycle, as `chisq.test(y)`.
#'
#' When every count falls in the first or the last period the likelihood
#' rises without bound: the rate ratio is 0 or `Inf`, with `NA` for the
#' rest of its row, and a warning. Sen's interval needs enough periods:
#' `clamp` is `TRUE` when an end had to be the extreme slope.
#'
#' @details
#' \strong{Notation.} Periods \eqn{t = 1, \dots, n}{t = 1, ..., n} with
#' counts \eqn{y_t}, times \eqn{x_t} (1, 2, ... by default) and exposures
#' \eqn{e_t}; \eqn{\mu_t}{mu_t} the fitted mean.
#'
#' \strong{Algorithm.} The Poisson fit by iteratively reweighted least
#' squares, the steps and convergence rule of [stats::glm()]; the exact
#' Mann-Kendall law by enumerating the orderings (at most 8 periods);
#' the rest closed form.
#'
#' \strong{Assumptions.} Independent periods (see above); a log-linear
#' trend in the rate for the rate ratio; the quasi-Poisson switch at
#' \eqn{\hat\phi > 1.5}{phi > 1.5} is a rule of thumb, not a test.
#'
#' @param y The counts, in period order: numbers from 0, not all 0, at
#'   least 3.
#' @param x `NULL` for the periods 1, 2, ..., or the periods: strictly
#'   increasing numbers (years, say).
#' @param expo `NULL` (default; no offset, the trend in the counts) or the
#'   exposure of each period (population, person-days): positive numbers.
#' @param seas `NULL` (default; no test of the seasons) or the season of
#'   each count (month, day of week): labels, two or more.
#' @param alt The alternative of the Mann-Kendall test: `"both"`, `"up"`
#'   or `"down"` (default `"both"`).
#' @inheritParams kmrec
#' @return An object of class `trndrr`, a list: `rr`, the rate ratio row
#'   (`rr`, `lo`, `hi`, `p`, the log slope `b` and its `se`, the dispersion
#'   `disp`, `over` when the quasi-Poisson interval was used); `mk`
#'   (`s`, its variance `var`, `tau`, `p`, `exact`); `sen` (`slope`, `int`,
#'   `lo`, `hi`, `clamp`); `yoy` (`x`, `y`, the change `chg` and per cent
#'   change `pct` on the period before); `seas`, `NULL` or a list of `tab`
#'   (`season`, `n`, `expd`; one row per season, in numeric order for
#'   numbers, in the order of the levels for a factor, sorted for text),
#'   `stat`, `df` and `p`; `fitted`, the Poisson
#'   fitted counts; `n`, `alt` and `level`.
#' @references
#'   Sen, P. K. (1968). Estimates of the regression coefficient based on
#'   Kendall's tau. *Journal of the American Statistical Association*,
#'   63(324), 1379-1389. \doi{10.1080/01621459.1968.10480934}
#'
#'   Hamed, K. H. and Rao, A. R. (1998). A modified Mann-Kendall trend test
#'   for autocorrelated data. *Journal of Hydrology*, 204(1-4), 182-196.
#'   \doi{10.1016/S0022-1694(97)00125-X}
#' @seealso [stpcp()] for a step change, [xcser()] to correlate two series;
#'   [exptrnd()] for the Cochran-Armitage test of a trend in proportions
#'   across ordered groups.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' y <- c(402, 377, 390, 368, 331, 310, 305)
#' trndrr(y, 2017:2023)
#' # a rate: counts over a growing population
#' trndrr(c(20, 25, 30, 33), expo = c(1000, 1500, 2500, 2600))$rr
#' # equal totals by quarter?
#' trndrr(c(5, 9, 7, 4, 6, 10, 8, 5), seas = rep(1:4, 2))$seas
#' @export
trndrr <- function(
  y,
  x = NULL,
  expo = NULL,
  seas = NULL,
  alt = "both",
  level = 0.95
) {
  .Call(C_clab_r_trndrr, y, x, expo, seas, alt, level)
}

#' @export
print.trndrr <- function(x, ...) {
  r <- x[["rr"]]
  cat("trndrr: ", x[["n"]], " periods\nrate ratio per period ",
      format(r[["rr"]]), " (", format(100 * x[["level"]]), "% ",
      format(r[["lo"]]), " to ", format(r[["hi"]]), "), p ", format(r[["p"]]),
      if (isTRUE(r[["over"]])) "; overdispersed: quasi-Poisson interval",
      "\nMann-Kendall S ", format(x[["mk"]][["s"]]), ", p ",
      format(x[["mk"]][["p"]]), "; Theil-Sen slope ",
      format(x[["sen"]][["slope"]]), "\n", sep = "")
  if (!is.null(x[["seas"]])) {
    cat("seasons: chi-square ", format(x[["seas"]][["stat"]]), " on ",
        x[["seas"]][["df"]], " df, p ", format(x[["seas"]][["p"]]), "\n",
        sep = "")
  }
  invisible(x)
}

#' Change point: a step in a series and Pettitt's test
#'
#' Asks whether a series moved to a new level, and where. The step scan
#' takes every split after period `k` with at least `minseg` periods on
#' each side, and the largest between-segment sum of squares
#' \deqn{T = \max_k T_k, \qquad T_k = \frac{k (n - k)}{n} (\bar y_a - \bar
#'   y_b)^2,}{T = max_k T_k, T_k = k (n - k) / n (ybar_a - ybar_b)^2,}
#' with \eqn{\bar y_a}{ybar_a} and \eqn{\bar y_b}{ybar_b} the means before
#' and after the split. Its p-value comes from the same maximum over
#' reorderings of the series: every ordering when \eqn{n!} is at most
#' `nperm`, giving the exact share of orderings with \eqn{T^* \ge T}{T* >=
#' T}; otherwise `nperm` = \eqn{B} random ones, \eqn{p = (1 + \#\{T^* \ge
#' T\}) / (1 + B)}{p = (1 + #{T* >= T}) / (1 + B)}. So it is a test of a
#' step anywhere, not of the best split alone. Pettitt's rank test takes
#' the split with the largest \eqn{|U_t|}, with
#' \deqn{U_t = \sum_{i \le t} \sum_{j > t} \mathrm{sign}(y_j - y_i), \qquad
#'   K = \max_t |U_t|, \qquad p \approx 2 \exp\Big(\frac{-6 K^2}{n^3 +
#'   n^2}\Big)}{U_t = sum_(i <= t < j) sign(y_j - y_i), K = max_t |U_t|, p
#'   = 2 exp(-6 K^2 / (n^3 + n^2))}
#' (capped at 1; the approximation is for \eqn{p} below about 0.5).
#' Both assume exchangeable periods under no change: a steady trend can
#' read as a step. A step found is a change in level, not its cause.
#'
#' Errors: `y` not finite or with fewer than `2 * minseg` values; `minseg`
#' or `nperm` not a whole number from 1; `x` of another length.
#'
#' @details
#' \strong{Notation.} Values \eqn{y_1, \dots, y_n}{y_1, ..., y_n} in
#' period order; \eqn{k} the split; \eqn{K = \max_t |U_t|}{K = max |U_t|}.
#'
#' \strong{Algorithm.} One scan of the splits for \eqn{T} and for
#' \eqn{K}; the reorderings enumerated, or drawn at random from `seed`.
#'
#' \strong{Assumptions.} Exchangeable periods under no change (above);
#' one step at most; Pettitt's p-value is approximate.
#'
#' @param y The series, in period order: finite numbers.
#' @param x `NULL` (default; no `at` column), or the periods (any vector,
#'   one per value): `at` then
#'   names the last period before each change.
#' @param minseg The fewest periods on either side of a step: one whole
#'   number from 1 (default 2).
#' @param nperm The reorderings of the step scan's null: one whole number
#'   from 1 (default 9999).
#' @inheritParams hwksim
#' @return An object of class `stpcp`, a list: `tab`, one row for each
#'   test (`test`, `k`, the last period before the change, the means
#'   `before` and `after`, the statistic `stat` (T or K) and `p`, with `at`
#'   from `x`); `nperm`, the orderings used; `exact`; and `n`.
#' @references
#'   Pettitt, A. N. (1979). A non-parametric approach to the change-point
#'   problem. *Journal of the Royal Statistical Society, Series C*, 28(2),
#'   126-135. \doi{10.2307/2346729}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' stpcp(c(100, 104, 98, 60, 63, 58), x = 2018:2023)
#' stpcp(c(100, 104, 98, 101, 97, 60, 63, 58, 61, 59), nperm = 999, seed = 1)
#' @export
stpcp <- function(y, x = NULL, minseg = 2, nperm = 9999, seed = NULL) {
  r <- .Call(C_clab_r_stpcp, y, minseg, nperm, seed)
  if (!is.null(x)) {
    if (length(x) != r[["n"]]) {
      stop("stpcp: `x` must have one period per value, ", r[["n"]], ".",
           call. = FALSE)
    }
    r[["tab"]][["at"]] <- x[r[["tab"]][["k"]]]
  }
  r
}

#' @export
print.stpcp <- function(x, ...) {
  cat("stpcp: ", x[["n"]], " periods; step p-value ",
      if (x[["exact"]]) "exact over " else "from ", format(x[["nperm"]]),
      " orderings\n", sep = "")
  print(x[["tab"]], row.names = FALSE)
  invisible(x)
}

#' CUSUM surveillance of counts
#'
#' Watches a series of counts for a rise above what is expected: the
#' cumulative sum (Page 1954)
#' \deqn{s_t = \max(0, s_{t-1} + z_t - k), \qquad s_0 = 0,}{s_t = max(0,
#'   s_(t-1) + z_t - k), s_0 = 0,}
#' of the standardised excess \eqn{z_t} raises an alarm where \eqn{s_t \ge
#' h}{s_t >= h}. The expected counts \eqn{m_t} are given (`expd`), or are
#' the mean of the counts before `start`, the first period watched. With
#' \eqn{y_t} the count,
#' \deqn{z_t = \frac{y_t - m_t}{\sqrt{m_t}}, \quad z_t = \frac{y_t - 3 m_t +
#'   2 \sqrt{y_t m_t}}{2 \sqrt{m_t}}, \quad z_t = \frac{3}{2}\,
#'   \frac{y_t^{2/3} - m_t^{2/3}}{m_t^{1/6}}}{z = (y - m) / sqrt(m), z = (y
#'   - 3 m + 2 sqrt(y m)) / (2 sqrt(m)), z = 1.5 (y^(2/3) - m^(2/3)) /
#'   m^(1/6)}
#' for `"std"`, Rossi's transform (`"rossi"`, Rossi et al. 1999) and
#' Anscombe's (`"anscombe"`); `"none"` takes \eqn{z_t = y_t}{z_t = y_t},
#' for `k` and `h` on the count scale. With `reset` the sum starts again
#' from 0 after an alarm. Rossi's and Anscombe's transforms bring Poisson
#' counts nearer to normal when \eqn{m_t} is small, so the usual choices
#' of \eqn{k} (often 0.5) and \eqn{h} (4 or 5) on the normal scale apply.
#' An alarm is a signal to look at the counts, not a finding that
#' something changed.
#'
#' Errors: counts below 0 or not finite; `expd` not positive; neither
#' `expd` nor `start`; `start` beyond the counts; counts before `start`
#' all 0; `k` not finite; `h` not positive.
#'
#' @details
#' \strong{Notation.} Periods \eqn{t} watched from `start`, counts
#' \eqn{y_t}, expected counts \eqn{m_t}, reference value \eqn{k} and
#' decision interval \eqn{h}.
#'
#' \strong{Algorithm.} One pass, the recursion above.
#'
#' \strong{Assumptions.} Poisson counts with the expected means when
#' nothing has changed (the transforms are for Poisson counts);
#' independent periods; the in-control run length depends on \eqn{k}
#' and \eqn{h} and is not computed here.
#'
#' @inheritParams ecolrg
#' @param expd `NULL` (default; the mean of the counts before `start`), or
#'   the expected count of each period: positive numbers. With `expd`
#'   every period is watched and `start` is not used.
#' @param start Without `expd`, the first period watched: one whole number
#'   from 2. The default `NULL` needs `expd`.
#' @param k The reference value subtracted each period: one number
#'   (default 1.04).
#' @param h The decision limit: one positive number (default 2.26).
#' @param trans The standardisation: `"std"`, `"rossi"`, `"anscombe"` or
#'   `"none"` (default `"std"`).
#' @param reset `TRUE` to start again after each alarm (default `FALSE`).
#' @return A data frame, one row per period watched: `i`, its position;
#'   `y`; `expd`; `z`; the sum `s`; and `alarm`.
#' @references
#'   Page, E. S. (1954). Continuous inspection schemes. *Biometrika*,
#'   41(1-2), 100-115. \doi{10.1093/biomet/41.1-2.100}
#'
#'   Rossi, G., Lampugnani, L. and Marchi, M. (1999). An approximate CUSUM
#'   procedure for surveillance of health events. *Statistics in Medicine*,
#'   18(16), 2111-2122.
#'   \doi{10.1002/(SICI)1097-0258(19990830)18:16<2111::AID-SIM171>3.0.CO;2-Q}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' y <- c(10, 12, 9, 11, 10, 13, 19, 22, 25, 12)
#' cusrv(y, start = 6)
#' cusrv(y, expd = rep(11, 10), trans = "rossi", reset = TRUE)
#' @export
cusrv <- function(
  y,
  expd = NULL,
  start = NULL,
  k = 1.04,
  h = 2.26,
  trans = "std",
  reset = FALSE
) {
  .Call(C_clab_r_cusrv, y, expd, start, k, h, trans, reset)
}

#' Correlation of two series, at lags
#'
#' Correlates two series period by period: Pearson's r with Fisher's
#' interval and the t-test p-value of [stats::cor.test()], and the
#' cross-correlations at lags \eqn{-K, \dots, K}{-K, ..., K} as
#' [stats::ccf()] estimates them:
#' \deqn{r_k = \frac{\sum_t (x_{t + k} - \bar x)(y_t - \bar y)}{\sqrt{\sum_t
#'   (x_t - \bar x)^2 \sum_t (y_t - \bar y)^2}},}{r_k = sum_t (x_(t+k) -
#'   xbar)(y_t - ybar) / sqrt(sum (x_t - xbar)^2 sum (y_t - ybar)^2),}
#' the sum over the \eqn{n - |k|} pairs that exist, with the means and
#' sums of squares over all \eqn{n} periods (so \eqn{r_k} shrinks towards
#' 0 at long lags). The default \eqn{K} is `ccf()`'s,
#' \eqn{\lfloor 10 \log_{10}(n / 2) \rfloor}{floor(10 log10(n / 2))}, at
#' most \eqn{n - 1}. Fisher's interval is \eqn{\tanh(\mathrm{atanh}(r) \pm
#' z / \sqrt{n - 3})}{tanh(atanh(r) +/- z / sqrt(n - 3))}. Two named
#' series are matched by name (the periods both have, in the order of
#' `x`), so counts from two sources for the same years line up whatever years
#' each covers. With `dif` the changes from one period to the next are
#' correlated instead of the levels: two series that both trend correlate in
#' level whether or not they move together. Every correlation lies in \eqn{[-1,
#' 1]} (Cauchy-Schwarz, `proof("xcser")`). A correlation between two series,
#' even at a lag, does not show that one drives the other.
#'
#' Errors: series of different lengths without names; fewer than three
#' periods in common; a constant series; `lagmax` not below the periods.
#'
#' The changes and the lags are taken in the order of the values, so they
#' are per period only when the periods are consecutive. When the names
#' are numbers (years, say), `dif = TRUE` refuses common periods that are
#' not evenly spaced (2019, 2020, 2022): a change over a gap is not a
#' change from one period to the next. Unnamed series, and names that are
#' not numbers, are taken as consecutive.
#'
#' @details
#' \strong{Notation.} The matched periods \eqn{t = 1, \dots, n}{t = 1,
#' ..., n} with values \eqn{x_t}, \eqn{y_t} (their changes with `dif`).
#'
#' \strong{Algorithm.} Closed form; the t-test p-value of
#' \eqn{r \sqrt{(n - 2)/(1 - r^2)}}{r sqrt((n - 2) / (1 - r^2))} on
#' \eqn{n - 2} degrees of freedom.
#'
#' \strong{Assumptions.} Fisher's interval and the t-test assume
#' independent bivariate normal pairs; serial correlation in the series
#' makes both too narrow.
#'
#' @param x,y The series: finite numbers, of one length, or both named by
#'   period. A series whose values are all the same is refused: its
#'   correlation with anything, at every lag, is undefined (0 / 0;
#'   [stats::cor()] gives `NA` and [stats::ccf()] `NaN`).
#' @param lagmax `NULL` (default; the \eqn{K} of `ccf()` above) or the
#'   largest lag: one whole number from 0, below
#'   the number of periods.
#' @param dif `TRUE` to correlate the period-to-period changes
#'   (default `FALSE`).
#' @inheritParams kmrec
#' @return An object of class `xcser`, a list: `cor` (`r`, `lo`, `hi`, `p`,
#'   `n`); `ccf` (`lag`, `r`); `common`, the periods matched by name
#'   (`NULL` without names); and `level`.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' a <- c("2019" = 120, "2020" = 98, "2021" = 105, "2022" = 130, "2023" = 141)
#' b <- c("2018" = 50, "2019" = 61, "2020" = 44, "2021" = 52, "2022" = 66,
#'        "2023" = 70)
#' xcser(a, b)
#' xcser(a, b, dif = TRUE)$cor
#' @export
xcser <- function(x, y, lagmax = NULL, dif = FALSE, level = 0.95) {
  .Call(C_clab_r_xcser, x, y, lagmax, dif, level)
}

#' @export
print.xcser <- function(x, ...) {
  r <- x[["cor"]]
  cat("xcser: ", r[["n"]], " periods; r ", format(r[["r"]]), " (",
      format(100 * x[["level"]]), "% ", format(r[["lo"]]), " to ",
      format(r[["hi"]]), "), p ", format(r[["p"]]), "\n", sep = "")
  print(x[["ccf"]], row.names = FALSE)
  invisible(x)
}
