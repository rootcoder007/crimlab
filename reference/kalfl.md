# Kalman filter and smoother of a local level or local linear trend

Follows the underlying level of a noisy series (offences per month,
calls for service per week) with the local level model, or its level and
slope with the local linear trend model (Harvey 1990, section 2.3;
Durbin and Koopman 2012, sections 2.1 and 3.2): \$\$y_t = \mu_t +
\varepsilon_t, \quad \mu\_{t+1} = \mu_t + \nu_t + \eta_t, \quad
\nu\_{t+1} = \nu_t + \zeta_t,\$\$ with \\\varepsilon_t\\, \\\eta_t\\,
\\\zeta_t\\ independent and normal of variances
\\\sigma^2\_\varepsilon\\, \\\sigma^2\_\eta\\ and \\\sigma^2\_\zeta\\;
the local level has no slope (\\\nu_t = 0\\). A missing observation is
allowed: the filter predicts through it.

## Usage

``` r
kalfl(
  y,
  model = c("level", "trend"),
  var = NULL,
  h = 12,
  level = 0.95,
  init = c("exact", "approx")
)
```

## Arguments

- y:

  The series, in time order: numbers, `NA` for a missing one.

- model:

  `"level"` (the default) or `"trend"`.

- var:

  `NULL` (estimated), or the variances: for `"level"`
  \\\sigma^2\_\varepsilon\\ and \\\sigma^2\_\eta\\, for `"trend"` also
  \\\sigma^2\_\zeta\\.

- h:

  The periods to forecast: one whole number from 0. Default `12`.

- level:

  The confidence level of the forecast intervals. Default `0.95`.

- init:

  The start of the filter: `"exact"` (the default), the exact diffuse
  start, or `"approx"`, a start variance of \\10^6\\ times the variance
  of the series.

## Value

A list: `states`, a data frame with a row per time (`t`, `y`, `pred` the
one-step forecast of `y` and `predse` its standard error, `resid` the
standardised innovation \\v_t / \sqrt{F_t}\\ (`NA` where `y` is missing;
under `"exact"` these and the filtered columns are also `NA` where the
start leaves them undefined, as above), `filt` and `fse` the filtered
level and its standard error, `smo` and `sse` the smoothed level and its
standard error, and for `"trend"` `slope`, `slse`, `sslope` and `ssse`,
the filtered and smoothed slope); `fc`, a data frame of the forecasts
(`h`, `fc`, `se`, `lo`, `hi`); `par`, the variances (`eps`, `eta` and
for `"trend"` `zeta`); `loglik`; `aic`, \\-2 \log L + 2k\\ with \\k\\
the variances and under `"exact"` the \\d\\ diffuse elements; `ml`,
`TRUE` when they were estimated; and `model`.

## Details

The Kalman (1960) filter gives, for each \\t\\, the one-step forecast
\\a_t\\ of the state (level \\a\_{t,1}\\, slope \\a\_{t,2}\\) from the
observations before it and its variance \\P_t\\, the innovation \\v_t =
y_t - a\_{t,1}\\ with variance \\F_t = P\_{t,11} +
\sigma^2\_\varepsilon\\, and the filtered state (from the observations
up to \\t\\). The smoothed state, from the whole series, is that of the
fixed-interval smoother of Rauch, Tung and Striebel (1965), computed by
the backward recursion of Durbin and Koopman (2012, section 4.4), which
needs no inverse of a state variance.

The start, `init`. `"exact"`, the default, is the exact diffuse
initialisation (Durbin and Koopman 2012, chapter 5; Koopman 1997): the
first state has mean 0 and variance \\\kappa I\\ with \\\kappa \to
\infty\\, nothing known of the first level and slope. The variances are
then \\P_t = \kappa P\_{\infty,t} + P\_{\*,t}\\ and \\F_t = \kappa
F\_{\infty,t} + F\_{\*,t}\\, \\F\_{\infty,t} = P\_{\infty,t,11}\\, and
the filter of section 5.2 follows both parts until \\P\_\infty\\ of the
filtered state is 0: after the first value that is not missing for the
level, after the second for the trend (\\d = 1\\ or 2 values), later
when the first values are missing. The diffuse times are those up to
that value: there \\F\_{\infty,t} \> 0\\. After them the filter is the
usual one, and every filtered state is the exact mean and variance of
the state given the values up to \\t\\ under a flat prior on the first
state (de Jong 1991; for the level, the generalised least squares fit of
the level at \\t\\): at the first value the filtered level is that
value, with variance \\\sigma^2\_\varepsilon\\. The smoother runs on the
same filter (section 5.3), so its last state is the last filtered one.

Under `"exact"` some columns of `states` are `NA`, where the quantity
has no finite variance: `pred`, `predse` and `resid` at the diffuse
times (the variance of the prediction of \\y_t\\ grows as \\\kappa
F\_{\infty,t}\\); `filt` and `fse` at the times before the first value
and, for the trend, at the missing times between the first and the
second value (the level there moves with the unknown slope); `slope` and
`slse` at every time before the second value. With the first two values
observed: `pred` is `NA` at \\t = 1\\ (level) or \\t = 1, 2\\ (trend),
and `slope` at \\t = 1\\.

Its log-likelihood is the diffuse log-likelihood of Durbin and Koopman
(2012, section 7.2.2), over the \\m\\ values that are not missing,
\$\$\log L_d = -\frac{m}{2} \log 2\pi - \frac12 \sum\_{t \in D} \log
F\_{\infty,t} - \frac12 \sum\_{t \notin D} \left(\log F_t +
\frac{v_t^2}{F_t}\right),\$\$ \\D\\ the \\d\\ values of the diffuse
times (where \\F\_{\infty,t} \> 0\\); the constant counts all \\m\\. It
is the limit of \\\log L\_\kappa + \frac{d}{2} \log \kappa\\, with
\\L\_\kappa\\ the likelihood of the start of variance \\\kappa I\\, and
for the level it is the restricted likelihood of the \\m - 1\\
differences of successive values less \\\frac12 \log 2\pi\\.

`"approx"` starts the filter from the first value that is not missing,
with slope 0 and a variance of \\10^6\\ times the variance of the series
(\\10^6\\ when it is 0) on each state, with covariance 0: a large finite
start, of the kind
[`stats::StructTS()`](https://rdrr.io/r/stats/StructTS.html) uses (it
starts from the first value, or the mean when that is missing, and puts
\\10^4\\ times the variance of the series in every element of the first
state's variance, the covariances included). No column is `NA` but
`resid` at missing times. Its log-likelihood is \\-\frac12 \sum_t (\log
2\pi + \log F_t + v_t^2 / F_t)\\ over the values after the first \\d\\,
the approximate diffuse likelihood (Harvey 1990, section 3.4). Its
filtered states differ from the exact ones by about the variances over
the start variance. The smoother takes the exact diffuse start under
both: from the large finite variance the smoothed variances at the first
times would be the small difference of two large numbers, wrong in their
leading digits.

Without `var` the variances are estimated by maximising that
log-likelihood, with \\\sigma^2\_\varepsilon\\ concentrated out: for
ratios \\q\_\eta = \sigma^2\_\eta / \sigma^2\_\varepsilon\\ (and
\\q\_\zeta\\) the filter is run with \\\sigma^2\_\varepsilon = 1\\, and
\\\hat\sigma^2\_\varepsilon = \sum v_t^2 / F_t\\ over the \\m - d\\
values after the first \\d\\, divided by \\m - d\\ (Harvey 1990, section
3.4; \\F\_{\infty,t}\\ does not depend on the variances). The search is
over \\\log\_{10}\\ of the ratios from -6 to 3: a grid by 0.5, then a
compass search from its best point (each ratio moved up and down by a
step, halved when no move helps, from 0.25 down to \\10^{-7}\\), the
same steps in R and on the command line. A ratio at -6 is a level (or
slope) that does not move; at 3, one that follows the data. The AIC is
\\-2 \log L + 2k\\, of the log-likelihood of `init`, with \\k\\ the
variances (2 or 3) and, under `"exact"`, the \\d\\ diffuse elements of
the start, which Durbin and Koopman (2012, section 7.4) count with the
parameters.

The forecasts carry on the last predicted state \\a\_{n+1}\\,
\\P\_{n+1}\\ of the filter of `init` (under `"exact"` the exact mean and
variance of the state given the series): \\h\\ steps ahead the forecast
is \\a\_{n+1,1} + (h - 1) a\_{n+1,2}\\, with variance \\P\_{n+h,11} +
\sigma^2\_\varepsilon\\, where \$\$P\_{n+j+1} = T P\_{n+j} T' +
\mathrm{diag}(\sigma^2\_\eta, \sigma^2\_\zeta), \quad T =
\begin{pmatrix} 1 & 1 \\ 0 & 1 \end{pmatrix}\$\$ (the slope and
\\\sigma^2\_\zeta\\ 0 for the local level), and the interval is normal
at `level`.

When to use which:
[`arimfc()`](https://rootcoder007.github.io/crimlab/reference/arimfc.md)
fits an ARIMA(1,1,1) model and forecasts, with no smoothed level and no
gaps;
[`trndrr()`](https://rootcoder007.github.io/crimlab/reference/trndrr.md)
tests a trend in counts and gives its rate ratio; this function gives
the level (and slope) at every time, smoothed with the whole series,
with gaps allowed. The model is for a series on a continuous scale: for
small counts take their square roots or logs first.

Errors: `y` not numeric, with an infinite value, shorter than 3, or with
fewer than 3 (level) or 4 (trend) values that are not missing; with its
largest absolute value outside \\\[10^{-60}, 10^{60}\]\\ (other than all
0), where the squares of the series and the variances would under- or
overflow: the model is equivariant in scale (\\c y\\ has variances \\c^2
\sigma^2\\ and states \\c a_t\\), so rescale the series and scale the
results back; with all its values equal when `var` is estimated (the
likelihood then grows without bound as \\\sigma^2\_\varepsilon\\ goes to
0), or for the trend with its values on a straight line (each innovation
after the first two values is 0); `model` or `init` not one of the two;
`var` not 2 (level) or 3 (trend) numbers from 0 with the first above 0;
`h` not a whole number from 0 to 100000; `level` outside (0, 1).

## Setting and notation

Times \\t = 1, \dots, n\\; \\y_t\\ the series (\\m\\ of its values not
missing); the state \\\alpha_t = (\mu_t, \nu_t)'\\ (level and slope; the
level alone for `"level"`); \\a_t\\, \\P_t\\ its one-step prediction and
variance, \\v_t\\, \\F_t\\ the innovation and its variance, \\d\\ the
diffuse values and \\h\\ the forecast horizon. The disturbance variances
are fixed parameters, given or estimated; the states are random.

## Algorithm

The filter, the smoother and the forecasts are exact recursions, one
pass each over the series (\\O(n)\\). Only the variances are found by
search: the grid and compass search above, a fixed number of likelihood
evaluations, with no convergence test beyond the last step \\10^{-7}\\
in \\\log\_{10}\\ of the ratios.

## Assumptions

Gaussian, mutually independent disturbances with constant variances and
a series missing at random. Without normality the filter is still the
best linear predictor and the likelihood a quasi-likelihood; the
intervals then hold only approximately. A ratio estimated at a bound of
the search (\\10^{-6}\\ or \\10^3\\) is a boundary estimate.

## References

Kalman, R. E. (1960). A new approach to linear filtering and prediction
problems. *Journal of Basic Engineering*, 82(1), 35-45.
[doi:10.1115/1.3662552](https://doi.org/10.1115/1.3662552)

Rauch, H. E., Tung, F. and Striebel, C. T. (1965). Maximum likelihood
estimates of linear dynamic systems. *AIAA Journal*, 3(8), 1445-1450.
[doi:10.2514/3.3166](https://doi.org/10.2514/3.3166)

Durbin, J. and Koopman, S. J. (2012). *Time Series Analysis by State
Space Methods*, 2nd ed. Oxford University Press.
[doi:10.1093/acprof:oso/9780199641178.001.0001](https://doi.org/10.1093/acprof%3Aoso/9780199641178.001.0001)

Koopman, S. J. (1997). Exact initial Kalman filtering and smoothing for
nonstationary time series models. *Journal of the American Statistical
Association*, 92(440), 1630-1638.
[doi:10.1080/01621459.1997.10473685](https://doi.org/10.1080/01621459.1997.10473685)

Harvey, A. C. (1990). *Forecasting, Structural Time Series Models and
the Kalman Filter*. Cambridge University Press.
[doi:10.1017/CBO9781107049994](https://doi.org/10.1017/CBO9781107049994)

de Jong, P. (1991). The diffuse Kalman filter. *The Annals of
Statistics*, 19(2), 1073-1083.
[doi:10.1214/aos/1176348139](https://doi.org/10.1214/aos/1176348139)

## See also

[`arimfc()`](https://rootcoder007.github.io/crimlab/reference/arimfc.md)
for an ARIMA forecast;
[`trndrr()`](https://rootcoder007.github.io/crimlab/reference/trndrr.md)
for a test of trend;
[`stats::StructTS()`](https://rdrr.io/r/stats/StructTS.html) for the
same models in base R.

## Examples

``` r
# monthly burglaries, with two months missing
y <- c(52, 48, 55, 61, NA, 58, 63, 70, 66, NA, 74, 71, 78, 80)
k <- kalfl(y, h = 3)
k$par
#>       eps       eta 
#>  3.856923 19.212953 
head(k$states)
#>   t  y     pred   predse      resid     filt      fse      smo      sse
#> 1 1 52       NA       NA         NA 52.00000 1.963905 51.58265 1.814565
#> 2 2 48 52.00000 5.189104 -0.7708460 48.57295 1.817820 49.50366 1.697492
#> 3 3 55 48.57295 5.135596  1.2514713 54.06012 1.814634 54.91504 1.696005
#> 4 4 61 54.06012 5.134469  1.3516251 59.98468 1.814566 59.90321 1.746936
#> 5 5 NA 59.98468 5.134445         NA 59.98468 4.744007 59.42781 3.354519
#> 6 6 58 59.98468 6.750961 -0.2939852 58.16796 1.878969 58.95240 1.746935
k$fc
#>   h       fc       se       lo       hi
#> 1 1 79.56491 5.134445 69.50158 89.62824
#> 2 2 79.56491 6.750961 66.33327 92.79655
#> 3 3 79.56491 8.049126 63.78891 95.34091
kalfl(y, "trend", var = c(9, 1, 0.1), h = 3)$fc
#>   h       fc       se       lo       hi
#> 1 1 81.57766 3.992888 73.75174 89.40358
#> 2 2 83.85578 4.485663 75.06404 92.64752
#> 3 3 86.13390 5.069486 76.19789 96.06991
# a large finite start variance instead of the exact diffuse one
kalfl(y, h = 3, init = "approx")$par
#>       eps       eta 
#>  3.856923 19.212953 
try(kalfl(y, var = c(0, 1)))
#> Error : kalfl: `var` must be 2 numbers from 0, the first above 0.
```
