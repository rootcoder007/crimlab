# ARIMA(1,1,1) forecast of a count series

Fits ARIMA(1,1,1) to a series of counts (monthly incidents, calls for
service, admissions) by exact maximum likelihood, the Kalman filter on
the state-space form with the conditional-sum-of-squares fit as its
start, as [`stats::arima()`](https://rdrr.io/r/stats/arima.html) does by
default, and forecasts `h` periods ahead with their standard errors. The
model, with \\B\\ the backshift operator and \\\varepsilon_t\\ white
noise of variance \\\sigma^2\\, is \$\$(1 - \phi B)(1 - B) y_t = (1 +
\theta B) \varepsilon_t,\$\$ with no mean (the series is differenced),
`ar1` \\= \phi\\ and `ma1` \\= \theta\\. AIC is \\-2 \log L + 2(k +
1)\\; BIC is \\\mathrm{AIC} + (k + 1)(\log n - 2)\\, that is \\-2 \log
L + (k + 1) \log n\\, with \\k\\ the ARMA coefficients. A forecast
interval \\\hat y \pm 1.96\\ \mathrm{se}\\ treats the counts as
Gaussian; for small counts it can run below 0, and it does not include
the error in the estimated coefficients.

## Usage

``` r
arimfc(y, h = 12)
```

## Arguments

- y:

  The counts, in time order, 24 at least.

- h:

  The periods to forecast, at most 67108864 (2^26). Default 12.

## Value

A list of class `arimfc`: `fc` and `se` (forecasts and their standard
errors), `coef` (ar1, ma1), `sigma2`, `aic`, `bic` and `n`.

## Details

Errors: `y` with fewer than 24 values or not finite; `h` not a whole
number from 1 to \\2^{26}\\; a series that is constant once differenced;
a fit that fails.

**Notation.** Counts \\y_1, \dots, y_n\\; \\\phi\\, \\\theta\\,
\\\sigma^2\\ as above; \\L\\ the exact Gaussian likelihood of the
differenced series.

**Algorithm.** A conditional-sum-of-squares fit gives the start; the
exact likelihood is then maximised with the Kalman filter on the
state-space form, as `stats::arima(method = "CSS-ML")`; forecasts and
their standard errors come from the filter's predictions.

**Assumptions.** A stationary, invertible ARMA(1,1) after one
difference, with Gaussian white noise; counts treated as continuous.

## References

Box, G. E. P. and Jenkins, G. M. (1970). *Time Series Analysis:
Forecasting and Control*. Holden-Day.

Gardner, G., Harvey, A. C. and Phillips, G. D. A. (1980). Algorithm AS
154: an algorithm for exact maximum likelihood estimation of
autoregressive-moving average models by means of Kalman filtering.
*Journal of the Royal Statistical Society C*, 29(3), 311-322.
[doi:10.2307/2346910](https://doi.org/10.2307/2346910)

## See also

Other counts over time:
[`catcor()`](https://rootcoder007.github.io/crimlab/reference/catcor.md),
[`fpdens()`](https://rootcoder007.github.io/crimlab/reference/fpdens.md),
[`lvfit()`](https://rootcoder007.github.io/crimlab/reference/lvfit.md),
[`ousim()`](https://rootcoder007.github.io/crimlab/reference/ousim.md),
[`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)

## Examples

``` r
# 48 simulated months of counts
set.seed(1)
y <- rpois(48, 50 + 10 * sin(1:48 / 6))
arimfc(y, h = 6)$fc
#> [1] 61.03613 61.69301 61.79991 61.81731 61.82014 61.82060
```
