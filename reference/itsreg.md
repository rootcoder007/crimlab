# Interrupted time series: segmented regression

Estimates how the level and the slope of a series changed at one or more
known dates (a policy, a reform, the start of the pandemic), with the
counterfactual the earlier trend implies, by segmented regression
(Wagner et al. 2002; Bernal, Cummins and Gasparrini 2017): least squares
with Newey-West standard errors, Prais-Winsten regression for
first-order autocorrelation, or a log-linear Poisson model with an
exposure for counts. A control series turns it into a comparative
interrupted time series. It does not choose the date (see
[`stpcp()`](https://rootcoder007.github.io/crimlab/reference/stpcp.md)),
and it does not model autocorrelation beyond these two corrections (see
[`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)).

## Usage

``` r
itsreg(
  y,
  t = NULL,
  at = NULL,
  expo = NULL,
  seas = NULL,
  harm = 0,
  per = NULL,
  ctl = NULL,
  cexpo = NULL,
  mthd = c("ols", "pw", "poisson", "quasi"),
  lag = NULL,
  k = NULL,
  level = 0.95
)

# S3 method for class 'itsreg'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- y:

  The series, in period order: finite numbers; counts from 0 for
  `"poisson"` and `"quasi"`.

- t:

  `NULL` for the periods 1, 2, ..., or the periods: strictly increasing
  numbers.

- at:

  The interruptions: one or more values on the scale of `t`, each the
  last period before a change (a value between two periods does as
  well). `NULL`, the default, is refused.

- expo:

  `NULL`, or the exposure of each period for the count models
  (population, days): positive numbers.

- seas:

  `NULL`, or the season of each period (month, quarter): labels.

- harm:

  The number of pairs of sine and cosine terms: a whole number from 0;
  needs `per`. Default `0`.

- per:

  `NULL`, or the length of the seasonal cycle on the scale of `t`: one
  positive number.

- ctl:

  `NULL`, or a control series, one value per period.

- cexpo:

  `NULL`, or the exposure of the control series.

- mthd:

  `"ols"` (the default), `"pw"`, `"poisson"` or `"quasi"`.

- lag:

  `NULL` (the automatic lag), or the Newey-West lag of `"ols"` and
  `"poisson"`: a whole number from 0, below the number of periods.

- k:

  `NULL` (1 and the periods from each interruption to the end), or the
  horizons of `eff`: numbers from 0, in units of `t`.

- level:

  The confidence level of the intervals. Default `0.95`.

- x:

  An `itsreg` result.

- ...:

  Passed to the base-graphics call that draws the frame.

- main:

  `NULL` (a default title) or one string.

- col:

  `NULL` (the palette) or colours.

- pal:

  `NULL` (the session palette, see
  [`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md))
  or a palette name for
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

## Value

A list of class `itsreg`: `coef`, a data frame of the coefficients
(`term`, `est`, `se`, `stat`, `p`, `lo`, `hi`), named `(const)`,
`trend`, `level` and `slope` (numbered with several interruptions),
`seas:<label>`, `sin<h>`, `cos<h>`, and with `ctl` `grp` and
`grp:<term>`; `eff`, a data frame of the effects (`at`, `k`, `est`,
`se`, `lo`, `hi`, `p`; rate ratios for counts); `fit`, a data frame with
a row per period (`t`, `y`, `fit`, `lo`, `hi`, `cf`, `cflo`, `cfhi`);
`vcov`, the variance matrix of the coefficients; `chk`, a named vector
(`dw`, `lb`, `df`, `p`); `acf`, the residual autocorrelations at lags 1
to `df`; `lag` (`NA` when not used); `rho` (`NA` but for `"pw"`);
`disp`, the dispersion \\\hat\phi\\ of the count models, the residual
variance otherwise; `conv`; `n`, `df` (the residual degrees of freedom),
`at`, `mthd` and `level`.

## Details

The plot draws the series, the fitted values and, after the first
interruption, the counterfactual with its interval, with a vertical line
at each interruption, and returns what it drew.

## Setting, notation and model

For periods \\t_1 \< \dots \< t_n\\ with outcomes \\y_i\\, and
interruptions \\a_1 \< \dots \< a_m\\ (`at`, each the last period before
a change), let \\D\_{ij} = 1(t_i \> a_j)\\. The linear predictor is
\$\$\eta_i = \beta_0 + \beta_1 t_i + \sum\_{j=1}^m \\\delta_j D\_{ij} +
\gamma_j (t_i - a_j) D\_{ij}\\ + s_i' \theta,\$\$ with \\\delta_j\\ the
change in level at \\a_j\\ (`level`), \\\gamma_j\\ the change in slope
(`slope`), and \\s_i\\ the seasonal terms: an indicator for each label
of `seas` but the first in sorted order, and for `harm` \\= H\\ the
pairs \\\sin(2 \pi h t_i / P)\\, \\\cos(2 \pi h t_i / P)\\, \\h = 1,
\dots, H\\, \\P\\ = `per`. For `"ols"` and `"pw"`, \\E(y_i) = \eta_i\\;
for `"poisson"` and `"quasi"`, \\\log E(y_i) = \log e_i + \eta_i\\ with
\\e_i\\ = `expo` (1 without), so that \\\exp(\delta_j)\\ is a rate
ratio. The estimand is the difference between the series after \\a_j\\
and the continuation of its earlier trend, \\\delta_j + \gamma_j k\\ at
\\k\\ periods after \\a_j\\ (`eff`; on the log scale for counts, where
`eff` reports the rate ratio \\\exp(\delta_j + \gamma_j k)\\). The
counterfactual `cf` is \\\eta_i\\ with every \\D\_{ij}\\ set to 0.

With a control series \\c_i\\ (`ctl`) the two series are stacked, \\G =
1\\ for the series of interest and 0 for the control, and \$\$\eta\_{iG}
= x_i' \beta + G\\ x_i' \beta^G + s_i' \theta,\$\$ \\x_i = (1, t_i,
D\_{i1}, (t_i - a_1) D\_{i1}, \dots)\\: the terms `grp:level` and
`grp:slope` are the changes of the series beyond those of the control,
`eff` reports them, and the counterfactual of the series sets its own
\\G D\\ terms to 0, keeping the changes it shares with the control.

## Estimation

`"ols"`: \\\hat\beta = (X'X)^{-1} X'y\\, by a QR decomposition of the
design \\X\\ (rows \\x_i'\\). The variance is the heteroskedasticity and
autocorrelation consistent estimator of Newey and West (1987) with
Bartlett weights and the degrees-of-freedom factor: with residuals
\\\hat u_i\\, scores \\g_i = x_i \hat u_i\\ and lag \\L\\, \$\$\hat V =
\frac{n}{n - k} (X'X)^{-1} \Big\[\sum\_{i=1}^n g_i g_i' + \sum\_{l=1}^L
\Big(1 - \frac{l}{L + 1}\Big) \sum\_{i=l+1}^n (g_i g\_{i-l}' + g\_{i-l}
g_i')\Big\] (X'X)^{-1},\$\$ \\k\\ the number of coefficients; `lag = 0`
gives White's estimator. Lags count rows, so the periods should be
equally spaced. With `lag = NULL` the lag is the automatic one of Newey
and West (1994, their equations 2.2 and 3.8 to 3.10 for the Bartlett
kernel, without prewhitening): with \\h_i\\ the sum of the elements of
\\g_i\\ other than the constant's, \\\sigma_j = n^{-1} \sum\_{i\>j} h_i
h\_{i-j}\\, \\q = \lfloor 4 (n / 100)^{2/9} \rfloor\\, \\s_0 =
\sigma_0 + 2 \sum\_{j=1}^q \sigma_j\\ and \\s_1 = 2 \sum\_{j=1}^q j
\sigma_j\\, \$\$L = \lfloor 1.1447\\ \\(s_1 / s_0)^2\\^{1/3}\\ n^{1/3}
\rfloor.\$\$ This is
`sandwich::NeweyWest(lm(...), prewhite = FALSE, adjust = TRUE)`. With
`ctl` the scores of the two series at one period are added before the
sums (Driscoll and Kraay 1998), so the variance also allows the two
series to be correlated at each period; \\n\\ is then the number of
rows, twice the periods, in the factor and the number of periods in the
lag rule.

`"pw"`: Prais and Winsten's (1954) feasible generalised least squares
for \\u_i = \rho u\_{i-1} + \epsilon_i\\: the rows are transformed to
\\\sqrt{1 - \rho^2}\\(y_1, x_1)\\ and \\(y_i - \rho y\_{i-1}, x_i - \rho
x\_{i-1})\\, least squares on them gives \\\hat\beta\\, and \\\hat\rho =
\sum\_{i \ge 2} \hat u_i \hat u\_{i-1} / \sum\_{i \ge 2} \hat
u\_{i-1}^2\\ from the residuals \\\hat u = y - X \hat\beta\\; the two
steps are repeated from the least squares residuals until \\\rho\\
changes by less than \\10^{-10}\\ (at most 200 times; `conv` says
whether it did). The variance is \\\hat\sigma^2 (X^{\*\prime}
X^\*)^{-1}\\ of the transformed rows, \\\hat\sigma^2\\ their residual
sum of squares over \\n - k\\. The periods must be equally spaced; not
available with `ctl`.

`"poisson"` and `"quasi"`: the Poisson maximum likelihood estimate by
iteratively reweighted least squares from \\\mu_i = y_i + 0.1\\, until
the deviance changes by less than \\10^{-10}\\ relative to itself plus
0.1 (at most 100 iterations; `conv`). `"poisson"` reports the Newey-West
variance above with \\g_i = x_i (y_i - \hat\mu_i)\\ and \\(X' \hat W
X)^{-1}\\, \\\hat W = \mathrm{diag} (\hat\mu_i)\\, in place of
\\(X'X)^{-1}\\, which is robust to overdispersion and to autocorrelation
up to the lag. `"quasi"` reports the model variance scaled by the
dispersion, \\\hat\phi (X' \hat W X)^{-1}\\, \\\hat\phi = (n - k)^{-1}
\sum_i (y_i - \hat\mu_i)^2 / \hat\mu_i\\, as
`glm(family = quasipoisson)`, which allows overdispersion but not
autocorrelation.

## Intervals and tests

Each coefficient has `stat` \\= \hat\beta / se\\, tested against 0
two-sided, and the interval \\\hat\beta \pm q\\ se\\: Student's t on
\\n - k\\ degrees of freedom for `"ols"`, `"pw"` and `"quasi"`, the
standard normal for `"poisson"`. The same holds for a linear combination
\\c'\hat\beta\\ with standard error \\\sqrt{c' \hat V c}\\: the effects
of `eff` (\\c\\ picks \\\delta_j + k \gamma_j\\), the fitted values and
the counterfactual of `fit` (\\c = x_i\\); for counts the estimate and
the limits are exponentiated (and multiplied by the exposure in `fit`),
`se` staying on the log scale. The reference distributions are
asymptotic, and poor for short series.

`chk` describes the residuals \\r_i\\ (response residuals for `"ols"`,
the transformed rows' residuals for `"pw"`, Pearson residuals \\(y_i -
\hat\mu_i) / \sqrt{\hat\mu_i}\\ for counts; of the series of interest
with `ctl`): the Durbin-Watson statistic \\\sum\_{i \ge 2} (r_i -
r\_{i-1})^2 / \sum_i r_i^2\\ (near 2 without first-order
autocorrelation; no p-value is given), and the Ljung-Box statistic \\Q =
n (n + 2) \sum\_{l=1}^h \hat\rho_l^2 / (n - l)\\, with \\\hat\rho_l =
\sum\_{i\>l} (r_i - \bar r)(r\_{i-l} - \bar r) / \sum_i (r_i - \bar
r)^2\\ (`acf`), referred to chi-square on \\h = \min(10, \lfloor n / 5
\rfloor)\\ degrees of freedom (at least 1), which is approximate for
residuals.

## Assumptions

The changes are causal only if, without the interruption, the series
would have continued its earlier (linear, seasonal) course, nothing else
changed at the same date, and the date was fixed in advance and not
chosen from the data. A control series relaxes the first to: the two
series would have changed alike. Standard errors need the error process
to be stationary; few periods before or after an interruption make every
estimate fragile, whatever its interval says.

## Edge cases

Missing values are refused (a gap would shift the lags): fill or drop
them first. Fewer than three periods before the first interruption,
between two, or after the last is an error, as is an interruption
outside the periods and a term that is a linear combination of the
others (the error names it). A warning says when the seasons observed
before and after an interruption differ, the seasonal terms then resting
on one side only. A constant series is fitted exactly, with standard
errors of 0 and no tests.

## References

Wagner, A. K., Soumerai, S. B., Zhang, F. and Ross-Degnan, D. (2002).
Segmented regression analysis of interrupted time series studies in
medication use research. *Journal of Clinical Pharmacy and
Therapeutics*, 27(4), 299-309.
[doi:10.1046/j.1365-2710.2002.00430.x](https://doi.org/10.1046/j.1365-2710.2002.00430.x)

Bernal, J. L., Cummins, S. and Gasparrini, A. (2017). Interrupted time
series regression for the evaluation of public health interventions: a
tutorial. *International Journal of Epidemiology*, 46(1), 348-355.
[doi:10.1093/ije/dyw098](https://doi.org/10.1093/ije/dyw098)

Newey, W. K. and West, K. D. (1987). A simple, positive semi-definite,
heteroskedasticity and autocorrelation consistent covariance matrix.
*Econometrica*, 55(3), 703-708.
[doi:10.2307/1913610](https://doi.org/10.2307/1913610)

Newey, W. K. and West, K. D. (1994). Automatic lag selection in
covariance matrix estimation. *The Review of Economic Studies*, 61(4),
631-653. [doi:10.2307/2297912](https://doi.org/10.2307/2297912)

Driscoll, J. C. and Kraay, A. C. (1998). Consistent covariance matrix
estimation with spatially dependent panel data. *The Review of Economics
and Statistics*, 80(4), 549-560.
[doi:10.1162/003465398557825](https://doi.org/10.1162/003465398557825)

Prais, S. J. and Winsten, C. B. (1954). Trend estimators and serial
correlation. Cowles Commission Discussion Paper 383, Chicago.

Ljung, G. M. and Box, G. E. P. (1978). On a measure of lack of fit in
time series models. *Biometrika*, 65(2), 297-303.
[doi:10.1093/biomet/65.2.297](https://doi.org/10.1093/biomet/65.2.297)

Durbin, J. and Watson, G. S. (1950). Testing for serial correlation in
least squares regression: I. *Biometrika*, 37(3-4), 409-428.
[doi:10.1093/biomet/37.3-4.409](https://doi.org/10.1093/biomet/37.3-4.409)

## See also

[`stpcp()`](https://rootcoder007.github.io/crimlab/reference/stpcp.md)
to locate a change,
[`rdloc()`](https://rootcoder007.github.io/crimlab/reference/rdloc.md)
for a jump at a threshold,
[`trndrr()`](https://rootcoder007.github.io/crimlab/reference/trndrr.md)
for a trend,
[`sndcmp()`](https://rootcoder007.github.io/crimlab/reference/sndcmp.md)
for the seasonal parts.

## Examples

``` r
y <- c(52, 55, 49, 58, 54, 60, 57, 61, 59, 63, 62, 66,
       48, 45, 50, 47, 44, 46, 43, 45, 41, 44, 40, 42)
r <- itsreg(y, at = 12)
r
#> itsreg: 24 periods, least squares, Newey-West (lag 2); interruption after 12
#>     term      est      se    stat          p        lo       hi
#>  (const)  50.3180 0.93242  53.965 3.8515e-23  48.37300  52.2630
#>    trend   1.1818 0.10585  11.165 4.8066e-10   0.96103   1.4026
#>    level -15.7580 1.03010 -15.298 1.6738e-12 -17.90600 -13.6090
#>    slope  -1.8217 0.12108 -15.046 2.2757e-12  -2.07420  -1.5691
#> change against the earlier trend, k periods after:
#>  at  k     est     se      lo      hi          p
#>  12  1 -17.579 1.0309 -19.730 -15.429 2.2133e-13
#>  12 12 -37.618 1.7371 -41.241 -33.994 2.3552e-15
#> residuals: Durbin-Watson 3.473, Ljung-Box 25.2 on 4 df, p 4.59e-05
r$eff
#>   at  k       est       se        lo        hi            p
#> 1 12  1 -17.57925 1.030926 -19.72973 -15.42878 2.213285e-13
#> 2 12 12 -37.61772 1.737147 -41.24134 -33.99409 2.355209e-15
# counts with an exposure, and Prais-Winsten for the same series
itsreg(y, at = 12, mthd = "poisson", expo = rep(1000, 24))$eff
#>   at  k       est         se        lo        hi             p
#> 1 12  1 0.7294704 0.01897163 0.7028441 0.7571054  4.461558e-62
#> 2 12 12 0.4977037 0.02885075 0.4703413 0.5266580 3.213672e-129
itsreg(y, at = 12, mthd = "pw")$rho
#> [1] -0.7570061
op <- par(no.readonly = TRUE)
plot(r)

par(op)
```
