# Holt-Winters forecasts of calls and incidents, with intervals

Exponential smoothing of a seasonal count series (calls per hour with a
daily or weekly cycle, incidents per week with a yearly one) by the
additive or multiplicative Holt-Winters method, with its smoothing
parameters fixed or chosen to minimise the one-step squared error, and
forecasts with prediction intervals. The recursion, its start values and
the intervals are those of
[`stats::HoltWinters()`](https://rdrr.io/r/stats/HoltWinters.html) and
its `predict` method; the parameters are searched by a Nelder-Mead
simplex that this package runs the same way in every language.

## Usage

``` r
hwfc(
  y,
  per,
  type = c("additive", "multiplicative"),
  h = per,
  alpha = NULL,
  beta = NULL,
  gamma = NULL,
  trend = TRUE,
  level = 0.95,
  nsim = 2000,
  seed = 42
)
```

## Arguments

- y:

  The series: numbers, oldest first.

- per:

  The period of the season (24 for hours in a day, 168 for hours in a
  week, 52 for weeks in a year): one whole number from 2.

- type:

  `"additive"` (the default) or `"multiplicative"`.

- h:

  The steps to forecast: one whole number from 1, for `hwfc()`. Default
  `per`.

- alpha, beta, gamma:

  `NULL` (estimated) or the smoothing parameter of the level, trend and
  season: one number in \[0, 1\] (`alpha` above 0).

- trend:

  `TRUE` (the default) for a trend term, `FALSE` without.

- level:

  The level of the prediction intervals. Default `0.95`.

- nsim:

  The simulated paths of the multiplicative intervals: one whole number
  from 10 to 1e6. Default `2000`.

- seed:

  The seed of those paths: one whole number (R's generator; the caller's
  random stream is left as it was). Default `42`.

## Value

A list of class `hwfc`: `fc`, a data frame (`h`, `fit`, `lo`, `hi`);
`y`, the series; `fit` and `res`, the one-step forecasts and errors for
\\t = m + 1, \dots, n\\; `coef` (`a`, `b`, then the seasonal values `s1`
to `sm`); `par` (`alpha`, `beta`, `gamma`); `sse`; `sigma2`; `conv`;
`type`, `per`, `level`.

## Model and recursion

Series \\y_1, \dots, y_n\\ with period \\m\\ (`per`). Additive form, for
\\t \> m\\: \$\$\begin{aligned} \hat y_t &= \ell\_{t-1} + b\_{t-1} +
s\_{t-m},\\ \ell_t &= \alpha (y_t - s\_{t-m}) + (1 -
\alpha)(\ell\_{t-1} + b\_{t-1}),\\ b_t &= \beta(\ell_t - \ell\_{t-1}) +
(1 - \beta) b\_{t-1},\\ s_t &= \gamma (y_t - \ell_t) + (1 - \gamma)
s\_{t-m}; \end{aligned}\$\$ multiplicative form: \\\hat y_t =
(\ell\_{t-1} + b\_{t-1}) s\_{t-m}\\, with \\y_t / s\_{t-m}\\ and \\y_t /
\ell_t\\ in place of the differences. Without a trend (`trend = FALSE`)
\\b \equiv 0\\. Start values as
[`stats::HoltWinters()`](https://rdrr.io/r/stats/HoltWinters.html) takes
them: the classical decomposition
([`stats::decompose()`](https://rdrr.io/r/stats/decompose.html)) of the
first two periods gives the seasonal figure \\s_1, \dots, s_m\\ and a
centred moving-average trend, whose least-squares line on \\1, 2,
\dots\\ gives \\\ell_m\\ (intercept) and \\b_m\\ (slope); the recursion
runs from \\t = m + 1\\. The criterion is \\\mathrm{SSE} = \sum\_{t\>m}
(y_t - \hat y_t)^2\\.

## Estimation

Parameters given as numbers in \[0, 1\] are fixed; those left `NULL` are
found by minimising the SSE over \\(0, 1)\\ on the logit scale with the
Nelder-Mead simplex (reflection 1, expansion 2, contraction 1/2, shrink
1/2; start at \\(0.3, 0.1, 0.1)\\, initial steps of 1 on the logit
scale; stop when the SSE values of the simplex differ by less than
\\10^{-10}\\ relative, or after 2,000 evaluations, `conv` then `FALSE`).
The SSE surface can have several minima;
[`stats::HoltWinters()`](https://rdrr.io/r/stats/HoltWinters.html) uses
L-BFGS-B from the same start and may stop at a different one.

## Forecasts and intervals

From the last level \\a\\, trend \\b\\ and seasonal values the forecast
\\h\\ steps ahead is \\a + h b + s\_{n-m+1+(h-1) \bmod m}\\ (times the
seasonal value in the multiplicative form). With \\\hat\sigma^2\\ the
variance (denominator \\n - m - 1\\) of the one-step errors and \\\psi_j
= \alpha(1 + j\beta) + \gamma(1 - \alpha) 1\\j \bmod m = 0\\\\, the
additive interval is \$\$\hat y\_{n+h} \pm z\_{(1+\mathrm{level})/2}\\
\hat\sigma \sqrt{1 + \sum\_{j=1}^{h-1} \psi_j^2},\$\$ as
`predict.HoltWinters()` computes it (the variance of the additive model
in its error-correction form). The multiplicative form has no such
closed form (Hyndman and Athanasopoulos: "for a few ETS models, there
are no known formulas for prediction intervals", and their software
"uses simulated future sample paths and computes prediction intervals
from the percentiles of these simulated future paths"): its limits are
the \\(1 \mp \mathrm{level})/2\\ quantiles (type 7) of `nsim` paths
simulated from the fitted recursion itself, each step's value \\y\_{n+k}
= (\ell + b) s + \hat\sigma z_k\\ with \\z_k\\ independent standard
normal (drawn with R's generator from `seed`, path by path), the states
then updated by the recursion as for data. `predict.HoltWinters()` gives
an approximation there whose seasonal index is off by one place (it
divides by the trend coefficient where the season wraps), which is not
reproduced. Both intervals ignore the uncertainty of the estimated
parameters and start values and treat the errors as normal: for small
counts, prefer
[`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md)
or
[`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md).

## Assumptions

The smoothing recursion is taken as the model: one-step errors
independent, normal, with constant variance (additive form) and the
season of fixed length `per`. Counts of a few events an hour are not
normal; the intervals then misstate their level. Estimated parameters
and start values are treated as known.

Errors: `nsim` not a whole number from 10 to 1e6; `seed` not a whole
number; `y` not finite numbers, or (multiplicative) with a 0; `per` not
a whole number from 2; fewer than \\2m + 2\\ values; `h` not a whole
number from 1; `alpha` not in (0, 1\], `beta`, `gamma` not in \[0, 1\];
`level` outside (0, 1).

## References

Winters, P. R. (1960). Forecasting sales by exponentially weighted
moving averages. *Management Science*, 6(3), 324-342.
[doi:10.1287/mnsc.6.3.324](https://doi.org/10.1287/mnsc.6.3.324)

Hyndman, R. J. and Athanasopoulos, G. *Forecasting: Principles and
Practice*, 3rd edition. OTexts. <https://otexts.com/fpp3/>, section
"Forecasting with ETS models".

Holt, C. C. (2004). Forecasting seasonals and trends by exponentially
weighted moving averages. *International Journal of Forecasting*, 20(1),
5-10.
[doi:10.1016/j.ijforecast.2003.09.015](https://doi.org/10.1016/j.ijforecast.2003.09.015)

## See also

[`fcacc()`](https://rootcoder007.github.io/crimlab/reference/fcacc.md)
to score forecasts,
[`fcroll()`](https://rootcoder007.github.io/crimlab/reference/fcroll.md)
to backtest them,
[`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)
for seasonal ARIMA,
[`howprf()`](https://rootcoder007.github.io/crimlab/reference/howprf.md)
for the weekly profile.

## Examples

``` r
set.seed(4)
hr <- 1:(24 * 21)
y <- 30 + 12 * sin(2 * pi * hr / 24) + rnorm(length(hr), 0, 3)
f <- hwfc(y, per = 24, h = 24)
f$par
#>      alpha       beta      gamma 
#> 0.02484778 0.04136519 0.13851580 
head(f$fc)
#>   h      fit       lo       hi
#> 1 1 31.21591 24.93991 37.49191
#> 2 2 34.82231 28.54421 41.10042
#> 3 3 37.14227 30.86190 43.42264
#> 4 4 39.07662 32.79380 45.35944
#> 5 5 39.91129 33.62584 46.19673
#> 6 6 41.03330 34.74504 47.32156
```
