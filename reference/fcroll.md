# Rolling-origin backtest of demand forecasts

How well simple forecasting methods would have done on a series of
calls, incidents or traffic counts: from each of a sequence of forecast
origins, forecasts 1 to `h` steps ahead are made from the data up to the
origin and scored against what followed, by method and horizon. The
methods are the benchmarks any operational forecast should beat: the
naive and seasonal naive forecasts, the seasonal mean, the drift and the
additive Holt-Winters forecast of
[`hwfc()`](https://rootcoder007.github.io/crimlab/reference/hwfc.md).

## Usage

``` r
fcroll(
  y,
  per,
  h = per,
  mthd = c("naive", "snaive", "smean", "drift", "hw"),
  n0 = NULL,
  step = 1
)
```

## Arguments

- y:

  The series: numbers, oldest first.

- per:

  The seasonal period: one whole number from 1.

- h:

  The largest horizon: one whole number from 1. Default `per`.

- mthd:

  The methods: any of `"naive"`, `"snaive"`, `"smean"`, `"drift"`,
  `"hw"`. Default all five.

- n0:

  `NULL` (\\2m + 2\\, or \\m + 1\\ without `"hw"`) or the first origin:
  one whole number.

- step:

  The step between origins: one whole number from 1. Default `1`.

## Value

A list of class `fcroll`: `tab`, a data frame with a row per method and
horizon (`mthd`, `h`, `n` origins scored, `me`, `mae`, `rmse`, `mase`);
`all`, one row per method over all horizons; `orig`, the origins; `per`.

## Design

Series \\y_1, \dots, y_n\\, period \\m\\ (`per`). Origins \\T = n_0,
n_0 + s, n_0 + 2s, \dots \< n\\ (`n0`, `step`); from origin \\T\\,
forecasts \\\hat y\_{T+k \mid T}\\ for \\k = 1, \dots, \min(h, n - T)\\,
each from \\y_1, \dots, y_T\\ only (Tashman 2000). The methods:

- `naive`:

  \\y_T\\.

- `snaive`:

  \\y\_{T + k - m\lceil k/m \rceil}\\, the value one season back.

- `smean`:

  the mean of \\y_t\\, \\t \le T\\, at the same position \\t \equiv T +
  k \pmod m\\ of the season.

- `drift`:

  \\y_T + k (y_T - y_1)/(T - 1)\\.

- `hw`:

  [`hwfc()`](https://rootcoder007.github.io/crimlab/reference/hwfc.md),
  additive, parameters estimated afresh at each origin (needs \\T \ge
  2m + 2\\).

For method \\M\\ and horizon \\k\\, over the origins with an actual
value at \\T + k\\, the scores are the mean error, MAE, RMSE and the
mean scaled absolute error \\\overline{\|e\| / d_T}\\ with \\d_T\\ the
mean absolute seasonal difference of the series up to \\T\\ (the MASE
scale of
[`fcacc()`](https://rootcoder007.github.io/crimlab/reference/fcacc.md)
at each origin; \\d_T = 0\\ leaves that origin out of `mase`). `all`
gives the same over all horizons.

## Assumptions

The scores describe this series over this period; they are averages over
overlapping windows (errors from neighbouring origins are correlated),
so no standard errors are given. The Holt-Winters method takes one
parameter search per origin: use `step` to keep the number of origins
modest on long hourly series.

Errors: `y` not finite numbers; `per`, `h`, `step` not whole numbers
from 1 (`per` from 2 with `"hw"`); `n0` not a whole number from 2 (from
\\2m + 2\\ with `"hw"`) below \\n\\; `mthd` not among the methods.

## References

Tashman, L. J. (2000). Out-of-sample tests of forecasting accuracy: an
analysis and review. *International Journal of Forecasting*, 16(4),
437-450.
[doi:10.1016/S0169-2070(00)00065-0](https://doi.org/10.1016/S0169-2070%2800%2900065-0)

Hyndman, R. J. and Koehler, A. B. (2006). Another look at measures of
forecast accuracy. *International Journal of Forecasting*, 22(4),
679-688.
[doi:10.1016/j.ijforecast.2006.03.001](https://doi.org/10.1016/j.ijforecast.2006.03.001)

## See also

[`fcacc()`](https://rootcoder007.github.io/crimlab/reference/fcacc.md)
for the scores of one forecast,
[`hwfc()`](https://rootcoder007.github.io/crimlab/reference/hwfc.md).

## Examples

``` r
set.seed(7)
y <- 50 + 10 * sin(2 * pi * (1:120) / 12) + rnorm(120, 0, 3)
b <- fcroll(y, per = 12, h = 6, mthd = c("naive", "snaive", "smean"))
b$all
#>     mthd  h   n         me      mae      rmse     mase
#> 1  naive NA 627 -0.4768205 8.905383 10.799575 7.343517
#> 2 snaive NA 627 -0.1039597 2.863343  3.723220 2.766343
#> 3  smean NA 627 -0.4675132 2.575942  3.221007 2.664149
```
