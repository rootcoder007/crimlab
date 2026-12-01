# Accuracy of forecasts: errors, scaled errors, intervals and quantiles

How good a forecast of calls, incidents or traffic was once the actual
values are in: mean error (bias), mean absolute and root mean squared
error, the mean absolute percentage error, the mean absolute scaled
error against the seasonal naive forecast of the training series, the
coverage and interval score of prediction intervals, and the pinball
loss of quantile forecasts.

## Usage

``` r
fcacc(
  y,
  f,
  ins = NULL,
  per = 1,
  lo = NULL,
  hi = NULL,
  level = 0.95,
  q = NULL,
  tau = NULL
)
```

## Arguments

- y:

  The actual values: numbers.

- f:

  The point forecasts: numbers, one per value of `y`.

- ins:

  `NULL`, or the training series of the forecast, for MASE.

- per:

  The seasonal period of the naive scale: one whole number from 1.
  Default `1`.

- lo, hi:

  `NULL`, or the limits of prediction intervals.

- level:

  The nominal level of the intervals. Default `0.95`.

- q:

  `NULL`, or quantile forecasts: a matrix with a row per value of `y`
  and a column per `tau` (a vector for one `tau`).

- tau:

  The probabilities of the columns of `q`: numbers in (0, 1), required
  with `q`. `NULL`, the default, is read only without `q`.

## Value

A list of class `fcacc`: `acc`, a one-row data frame (`n`, `me`, `mae`,
`rmse`, `mape`, `nzero`, `mase`, `NA` without `ins`); with intervals
`int` (`level`, `cover`, `width`, `score`); with quantiles `pin` (`tau`,
`loss`); `scale`, the MASE denominator (`NA` without `ins`).

## Measures

Actual values \\y_1, \dots, y_n\\, point forecasts \\f_t\\, errors \\e_t
= y_t - f_t\\: \$\$\mathrm{ME} = \bar e, \quad \mathrm{MAE} =
\overline{\|e\|}, \quad \mathrm{RMSE} = \sqrt{\overline{e^2}}, \quad
\mathrm{MAPE} = 100\\ \overline{\|e_t / y_t\|}\_{y_t \ne 0},\$\$ (MAPE
leaves out the actual values of 0 and says how many, `nzero`). With a
training series \\x_1, \dots, x_N\\ (`ins`) and period \\m\\ (`per`; 1
for the naive forecast), \$\$\mathrm{MASE} = \mathrm{MAE} \Big/
\frac{1}{N - m} \sum\_{t=m+1}^{N} \|x_t - x\_{t-m}\|,\$\$ below 1 when
the forecast beats the in-sample seasonal naive forecast (Hyndman and
Koehler 2006). For intervals \\\[l_t, u_t\]\\ of nominal level \\1 -
\alpha\\ (`level`), the coverage is the share with \\l_t \le y_t \le
u_t\\ and the interval score is the mean of \$\$S\_\alpha = (u - l) +
\frac{2}{\alpha}(l - y) 1\\y \< l\\ + \frac{2}{\alpha}(y - u) 1\\y \>
u\\,\$\$ a proper scoring rule (Gneiting and Raftery 2007), lower being
better. For quantile forecasts \\q\_{t,\tau}\\ the pinball (check) loss
is the mean of \\(y_t - q\_{t,\tau})(\tau - 1\\y_t \< q\_{t,\tau}\\)\\,
the loss whose expectation the \\\tau\\ quantile minimises (Koenker and
Bassett 1978).

## Assumptions and use

Scores of one forecast origin are noisy;
[`fcroll()`](https://rootcoder007.github.io/crimlab/reference/fcroll.md)
collects them over many origins and horizons. Compare methods on the
same actual values. No test of a difference between methods is made
here.

Errors: `y` or `f` not finite numbers or of different lengths; `ins` not
finite numbers longer than `per`, or a constant series at lag `per` (a
scale of 0); `per` not a whole number from 1; `lo` and `hi` not both
given, of the length of `y`, with `lo` above `hi`; `q` not a matrix (or
vector) of one row per value of `y` and one column per `tau`; `tau` not
in (0, 1); `level` outside (0, 1).

## References

Hyndman, R. J. and Koehler, A. B. (2006). Another look at measures of
forecast accuracy. *International Journal of Forecasting*, 22(4),
679-688.
[doi:10.1016/j.ijforecast.2006.03.001](https://doi.org/10.1016/j.ijforecast.2006.03.001)

Gneiting, T. and Raftery, A. E. (2007). Strictly proper scoring rules,
prediction, and estimation. *Journal of the American Statistical
Association*, 102(477), 359-378.
[doi:10.1198/016214506000001437](https://doi.org/10.1198/016214506000001437)

Koenker, R. and Bassett, G. (1978). Regression quantiles.
*Econometrica*, 46(1), 33-50.
[doi:10.2307/1913643](https://doi.org/10.2307/1913643)

## See also

[`fcroll()`](https://rootcoder007.github.io/crimlab/reference/fcroll.md)
for backtests,
[`hwfc()`](https://rootcoder007.github.io/crimlab/reference/hwfc.md) and
[`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)
for forecasts.

## Examples

``` r
set.seed(6)
x <- 50 + 10 * sin(2 * pi * (1:96) / 24) + rnorm(96, 0, 3)
y <- x[73:96]
f <- x[49:72] # last day's values as the forecast
fcacc(y, f, ins = x[1:72], per = 24, lo = f - 6, hi = f + 6)
#> fcacc: accuracy of 24 forecasts
#>   n    me   mae  rmse  mape nzero  mase
#>  24 1.066 3.587 4.649 7.339     0 1.299
#>  level cover width score
#>   0.95 0.875    12 27.09
```
