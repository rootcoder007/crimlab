# Traffic growth per station, and forecasts of its volume

The yearly growth of traffic at each counting station (or section), by a
log-linear trend with its interval and by the compound growth between
the first and last years, and the volume the trend projects for later
years with a prediction interval: exposure for enforcement plans and
collision rates of years not yet counted.

## Usage

``` r
trfgr(aadt, year, grp = NULL, h = NULL, level = 0.95)
```

## Arguments

- aadt:

  The volumes: numbers from 0 or `NA`.

- year:

  The year of each volume: whole numbers.

- grp:

  `NULL` (default; one station), or the station of each row: labels (the
  `key` of
  [`mtord()`](https://rootcoder007.github.io/crimlab/reference/mtord.md)).

- h:

  `NULL` (default; no forecasts), or the years to forecast: numbers.

- level:

  The level of the intervals. Default `0.95`.

## Value

A list of class `trfgr`: `tab`, a data frame with a row per station
(`grp`, `n`, `y0`, `y1`, `b`, `se`, `gr`, `lo`, `hi`, `cagr`, `miss`);
`dat`, the data used (`grp`, `year`, `aadt`); with `h`, `fc` (`grp`,
`year`, `fit`, `lo`, `hi`); `level`.

## Model

For station \\g\\ with volumes \\A\_{gt} \> 0\\ in years \\t\\ (missing
and zero volumes left out, and counted), \$\$\log A\_{gt} = a_g + b_g
t + \varepsilon\_{gt}, \quad \varepsilon\_{gt} \sim N(0,
\sigma_g^2),\$\$ fitted by least squares (\\n_g\\ years, \\\bar t\\,
\\S\_{tt} = \sum (t - \bar t)^2\\, \\s^2\\ the residual variance on
\\n_g - 2\\ degrees of freedom). The yearly growth is \\e^{b_g} - 1\\,
with the interval \\e^{b_g \pm t\_{n-2} s/\sqrt{S\_{tt}}} - 1\\; the
compound growth between the first and last years \\t_0\\, \\t_1\\ is
\\(A\_{t_1}/A\_{t_0})^{1/(t_1 - t_0)} - 1\\. The forecast for a year
\\h\\ is \\e^{a_g + b_g h}\\, the median of the log-normal model (its
mean is larger by \\e^{\sigma^2/2}\\), with the prediction interval
\\\exp(a + b h \pm t\_{n-2}\\ s \sqrt{1 + 1/n + (h - \bar
t)^2/S\_{tt}})\\.

## Assumptions

Growth constant in percentage terms over the years used, independent
normal errors on the log scale (years trended from neighbours by the
publisher are not independent observations: in the MTO file, keep the
counted years, `count` of
[`mtord()`](https://rootcoder007.github.io/crimlab/reference/mtord.md)).
With fewer than 3 years there is no interval (`NA`); with fewer than 2,
no fit.

Errors: `aadt` not numbers from 0 (or `NA`); `year` not whole numbers of
the same length; `grp` not one label per row; `h` not numbers; `level`
outside (0, 1); a year twice for one station.

## See also

[`mtord()`](https://rootcoder007.github.io/crimlab/reference/mtord.md),
[`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md),
[`trndrr()`](https://rootcoder007.github.io/crimlab/reference/trndrr.md)
for trend tests of counts.

## Examples

``` r
trfgr(c(19800, 20200, 22100, 23000, 23900), 1988:1992, h = 1995)
#> trfgr: growth of 1 stations
#>  grp n   y0   y1       b      se      gr      lo     hi    cagr miss
#>  all 5 1988 1992 0.05062 0.00556 0.05192 0.03347 0.0707 0.04817    0
```
