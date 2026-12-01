# Exponential smoothing state-space models with automatic selection

Fits the innovations state-space forms of exponential smoothing,
ETS(error, trend, season) with additive or multiplicative errors, no,
additive or damped trend and no, additive or multiplicative season, by
maximum likelihood, and picks the model with the least information
criterion, as in the automatic procedure of Hyndman and Khandakar
(2008); forecasts with simulated prediction intervals.

## Usage

``` r
etsfit(
  y,
  per = 1,
  model = "ZZZ",
  damped = NULL,
  ic = c("aicc", "aic", "bic"),
  h = 10,
  level = 0.95,
  nsim = 1000,
  seed = NULL
)

# S3 method for class 'etsfit'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- y:

  The series, oldest first: finite numbers, at least 4.

- per:

  The season length: one whole number from 1 (1: no season). Default
  `1`.

- model:

  `"ZZZ"` (default: choose every letter) or three letters, each of error
  `A`/`M`/`Z`, trend `N`/`A`/`Z` and season `N`/`A`/`M`/`Z` (`Z`
  chooses).

- damped:

  `NULL` (both), `TRUE` or `FALSE`: whether the trend is damped (only
  with a trend).

- ic:

  `"aicc"` (default), `"aic"` or `"bic"`.

- h:

  The steps to forecast: one whole number from 1. Default `10`.

- level:

  The level of the prediction intervals: one number in (0, 1). Default
  `0.95`.

- nsim:

  The simulated paths for the intervals: one whole number from 10.
  Default `1000`.

- seed:

  `NULL` (drawn) or the seed of the simulated paths.

- x:

  An `etsfit` result.

- ...:

  Graphical parameters passed to
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), for
  `plot.etsfit()`.

- main:

  The title (default the model name).

- col:

  Three colours: data, fit and forecast. `NULL` (the default) takes them
  from `pal`.

- pal:

  A palette name for the colours, for `plot.etsfit()`. `NULL` (the
  default) is the session palette.

## Value

A list of class `etsfit`: `model` the chosen name (as `"ETS(A,Ad,N)"`);
`par` (`alpha`, `beta`, `gamma`, `phi`, `NA` where absent); `init` (`l`,
`b`, then the seasonal starts); `fit`, `res` the one-step forecasts and
innovations; `sigma2`; `loglik`, `aic`, `aicc`, `bic`, `k`; `tab` the
criteria of every candidate fitted; `fc`, a data frame (`h`, `mean`,
`lo`, `hi`); `y`, `per`, `level`, `seed`, `ic`.

## Details

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
series with the one-step fit and the forecasts with their interval
shaded; it returns the forecasts.

## Setting and notation

Series \\y_1, \dots, y_n\\, season length \\m\\; states level
\\\ell_t\\, trend \\b_t\\, seasonal \\s_t\\; smoothing parameters
\\\alpha, \beta, \gamma\\, damping \\\phi\\ (1 without damping). Write
\\B = \ell\_{t-1} + \phi b\_{t-1}\\ (\\\ell\_{t-1}\\ without trend), \\S
= s\_{t-m}\\.

## Estimator

One-step forecast \\\mu_t = B\\, \\B + S\\ or \\BS\\ (no, additive,
multiplicative season). Additive error: \\\varepsilon_t = y_t - \mu_t\\;
multiplicative: \\\varepsilon_t = (y_t - \mu_t)/\mu_t\\. With \\r_t =
1\\ (additive error) or \\\mu_t\\ (multiplicative error) and, for the
level, \\q_t = 1\\, \\1\\ or \\1/S\\ (season none, additive,
multiplicative) under an additive error and \\B\\, \\B + S\\, \\B\\
under a multiplicative one, the updates are (Hyndman et al. 2008, Table
2.3) \$\$\ell_t = B + \alpha q_t \varepsilon_t,\quad b_t = \phi
b\_{t-1} + \beta q_t \varepsilon_t,\$\$ and \\s_t = S +
\gamma\varepsilon_t\\ (A, additive season), \\S +
\gamma\varepsilon_t/B\\ (A, multiplicative season), \\S + \gamma(B +
S)\varepsilon_t\\ (M, additive season), \\S(1 + \gamma\varepsilon_t)\\
(M, multiplicative season). The Gaussian log-likelihood with
\\\hat\sigma^2 = \sum \varepsilon_t^2/n\\ profiled out is \$\$-2\ell =
n\log(2\pi\hat\sigma^2) + n + 2\sum_t \log\|r_t\|,\$\$ maximised over
the smoothing parameters, \\\phi\\ and the starting level and trend;
with \\k\\ the number of those, plus \\m - 1\\ for the seasonal starts
and one for \\\sigma^2\\, \\AIC = -2\ell + 2k\\, \\AICc = AIC +
2k(k+1)/(n-k-1)\\, \\BIC = -2\ell + k\log n\\.

## Algorithm

Starting states: with a season, the classical decomposition of the first
two seasons that
[`hwfc()`](https://rootcoder007.github.io/crimlab/reference/hwfc.md)
uses (the seasonal starts are kept fixed, normalised to sum 0 or average
1); without, the level and trend of a least-squares line through the
first \\\min(10, n)\\ values (the level their mean without a trend). The
smoothing parameters are mapped to the usual region \\0 \< \alpha \<
1\\, \\0 \< \beta \< \alpha\\, \\0 \< \gamma \< 1 - \alpha\\, \\0.8 \le
\phi \le 0.98\\ by logistic transforms and, with the starting level and
trend, optimised by the Nelder-Mead search of
[`hwfc()`](https://rootcoder007.github.io/crimlab/reference/hwfc.md)
(deterministic, tolerance \\10^{-10}\\, at most 2000 evaluations). A
model whose recursion gives a non-positive \\\mu_t\\ or level under a
multiplicative component scores \\+\infty\\. Candidates: every
combination of error A/M, trend N/A/Ad and season N/A/M (season only
when \\m \> 1\\ and \\n \ge 2m\\), less the additive-error
multiplicative-season models (numerically unstable, as Hyndman and
Khandakar exclude them) and, for series with a value \\\le 0\\, every
multiplicative one. Forecasts: the mean path with \\\varepsilon = 0\\
(the exact mean for additive models, the usual point forecast otherwise)
and intervals from `nsim` simulated paths with normal innovations of
variance \\\hat\sigma^2\\ drawn from the package generator
([`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md),
from `seed`).

## Assumptions

Independent Gaussian innovations of constant variance (relative to the
level for multiplicative errors); a stable season of known length. The
information criteria compare models fitted to the same data; the choice
is a point estimate and its uncertainty is not in the intervals.

## Relation to other software

The model family, recursions, likelihood and selection of
`forecast::ets()`; `forecast::ets()` also optimises the seasonal starts
and uses its own starting heuristics, so its estimates and sometimes its
choice can differ. The Holt-Winters model fitted by least squares is
[`hwfc()`](https://rootcoder007.github.io/crimlab/reference/hwfc.md).

## References

Hyndman, R. J. and Khandakar, Y. (2008). Automatic time series
forecasting: the forecast package for R. *Journal of Statistical
Software* 27(3), 1-22.
[doi:10.18637/jss.v027.i03](https://doi.org/10.18637/jss.v027.i03)

Hyndman, R. J., Koehler, A. B., Ord, J. K. and Snyder, R. D. (2008).
*Forecasting with Exponential Smoothing: The State Space Approach*.
Springer, Berlin. Chapter 2 (Table 2.3) and Chapter 5.
[doi:10.1007/978-3-540-71918-2](https://doi.org/10.1007/978-3-540-71918-2)

Hyndman, R. J., Koehler, A. B., Snyder, R. D. and Grose, S. (2002). A
state space framework for automatic forecasting using exponential
smoothing methods. *International Journal of Forecasting* 18(3),
439-454.
[doi:10.1016/S0169-2070(01)00110-8](https://doi.org/10.1016/S0169-2070%2801%2900110-8)

## See also

[`hwfc()`](https://rootcoder007.github.io/crimlab/reference/hwfc.md),
[`fcacc()`](https://rootcoder007.github.io/crimlab/reference/fcacc.md),
[`fcroll()`](https://rootcoder007.github.io/crimlab/reference/fcroll.md).

## Examples

``` r
set.seed(1)
y <- 50 + 0.4 * (1:72) + 8 * sin(2 * pi * (1:72) / 12) + rnorm(72, 0, 2)
e <- etsfit(y, per = 12, h = 12, nsim = 200, seed = 1)
e
#> etsfit: ETS(A,A,A) chosen by aicc among 15 models; sigma2 = 4.59
#> alpha = 9.147e-11, beta = 9.144e-11, gamma = 3.269e-01, phi = 1.000e+00 
#>  h  mean    lo    hi
#>  1 84.55 80.65 89.07
#>  2 86.24 82.22 89.89
#>  3 89.28 84.91 93.53
#>  4 87.20 83.47 90.88
#>  5 84.41 80.41 87.74
#>  6 81.16 76.43 85.71
plot(e)
```
