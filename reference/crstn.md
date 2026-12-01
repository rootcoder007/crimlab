# Intermittent-demand forecasts: Croston, SBA and TSB

Forecasts of a count series with many zeros (rare offences, calls of a
rare type, seizures of one drug at one station) by Croston's method, its
Syntetos-Boylan bias correction (SBA) and the Teunter-Syntetos-Babai
method (TSB), which also follows a falling chance of any demand.

## Usage

``` r
crstn(y, a = 0.1, b = a, type = c("croston", "sba", "tsb"), h = 1)
```

## Arguments

- y:

  The counts in time order: numbers from 0, at least one above.

- a:

  The smoothing constant of sizes and intervals: one number in (0, 1\]
  (default 0.1).

- b:

  The smoothing constant of the TSB probability: one number in (0, 1\]
  (default `a`).

- type:

  `"croston"` (default), `"sba"` or `"tsb"`.

- h:

  The periods ahead to forecast: one whole number from 1. Default `1`.

## Value

A list of class `crstn`: `fc` the forecast of the next `h` periods
(flat); `fit` the in-sample one-step forecasts; `z` the last smoothed
size, `p` the last smoothed interval (Croston, SBA) or `d` the last
smoothed chance of demand (TSB); `mse` (`NA` when no period has a
forecast); `type`, `a`, `b`.

## Setting and notation

Counts \\y_1, \dots, y_n\\ from 0, at least one positive; smoothing
constants \\\alpha\\ (sizes, intervals) and \\\beta\\ (TSB probability)
in (0, 1\].

## Estimator

Croston: at a period with \\y_t \> 0\\ and \\q\\ periods since the
previous positive one, \$\$z \leftarrow z + \alpha(y_t - z),\quad p
\leftarrow p + \alpha(q - p);\$\$ nothing changes at a zero. The
forecast of every later period is \\\hat y = z/p\\; SBA multiplies it by
\\1 - \alpha/2\\, which removes most of the bias of \\z/p\\ as an
estimate of \\E\[y\]\\. TSB updates at every period \$\$d \leftarrow d +
\beta(\mathbf{1}\[y_t \> 0\] - d),\$\$ \\z\\ as Croston at positive
periods, and forecasts \\\hat y = d z\\. Starting values: \\z\\ the
first positive count, \\p\\ its period number (the interval from the
start), \\d = 1/p\\; the recursions then run from the next period. The
in-sample forecast of period \\t\\ uses \\y_1, \dots, y\_{t-1}\\ (`NA`
up to the first positive count); `mse` is the mean squared one-step
error over the periods that have a forecast. Point forecasts only: no
interval.

## Algorithm

One pass, \\O(n)\\.

## Assumptions

Demand sizes and intervals stationary (Croston, SBA) or with a slowly
changing chance of demand (TSB). Croston's forecast is biased upwards;
SBA is the usual correction. A series with no positive count is refused
(the forecast would be 0 without information).

## Relation to other software

`type = "croston"` and `"sba"` run the recursions of
`tsintermittent::crost()` and `type = "tsb"` those of
`tsintermittent::tsb()`; their default starting values and their
optimised smoothing constants differ from the fixed ones here.

## References

Croston, J. D. (1972). Forecasting and stock control for intermittent
demands. *Operational Research Quarterly* 23(3), 289-303.
[doi:10.1057/jors.1972.50](https://doi.org/10.1057/jors.1972.50)

Syntetos, A. A. and Boylan, J. E. (2005). The accuracy of intermittent
demand estimates. *International Journal of Forecasting* 21(2), 303-314.
[doi:10.1016/j.ijforecast.2004.10.001](https://doi.org/10.1016/j.ijforecast.2004.10.001)

Teunter, R. H., Syntetos, A. A. and Babai, M. Z. (2011). Intermittent
demand: linking forecasting to inventory obsolescence. *European Journal
of Operational Research* 214(3), 606-615.
[doi:10.1016/j.ejor.2011.05.018](https://doi.org/10.1016/j.ejor.2011.05.018)

## See also

[`fcacc()`](https://rootcoder007.github.io/crimlab/reference/fcacc.md)
and
[`fcroll()`](https://rootcoder007.github.io/crimlab/reference/fcroll.md)
to score the forecasts.

## Examples

``` r
y <- c(0, 0, 3, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 4, 0, 0, 1, 0, 0, 0)
crstn(y, a = 0.2, type = "sba", h = 3)
#> crstn: sba forecast 0.6631 a period (3 ahead); a = 0.2; in-sample mse 1.17
crstn(y, a = 0.2, b = 0.1, type = "tsb")
#> crstn: tsb forecast 0.5787 a period (1 ahead); a = 0.2, b = 0.1; in-sample mse 1.285
```
