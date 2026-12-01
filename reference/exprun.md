# Runs of exposed days

Counts, for each place and day, how many days in a row the place has
been exposed (smoke present, pollution above a threshold), and makes the
indicators of the first, second, ... day of a run. `runfx()` fits a
model with them: the effect by day in the run, as Lee and Lee (2026,
equation 3, p. 12) estimate it, `Crime = b1 Day1 + b2 Day2 +`
`b3 Day3+ + ...`, which shows whether the effect fades as people adapt
(it rises on the first and second smoke days and falls from the third in
their 21 cities).

## Usage

``` r
exprun(data, var, unit, day, thr = 0, cap = 3, step = 1)

runfx(
  data,
  y,
  var,
  unit,
  day,
  thr = 0,
  cap = 3,
  step = 1,
  ctrl = NULL,
  est = ppmlfe,
  ...
)

# S3 method for class 'runfx'
print(x, ...)

# S3 method for class 'runfx'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- data:

  A data frame, one row per place and day.

- var:

  The name of the exposure column.

- unit, day:

  The names of the place and day columns (days numbers or dates).

- thr:

  A day is exposed when `var` is above `thr`. Default `0`.

- cap:

  The day of a run from which one indicator takes all, at most 67108864
  (2^26). Default `3`.

- step:

  The length of a day in the units of `day`. Default `1`.

- y:

  The name of the outcome column.

- ctrl:

  `NULL` or the names of other regressors.

- est:

  The estimator:
  [`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md)
  (the default) or
  [`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md)
  as least squares.

- ...:

  The other arguments of `est` (`fe`, `clus`, `se`, ...). For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), passed to
  the base-graphics call.

- x:

  An object of class `runfx`.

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

`exprun()`: a data frame with `run` (0 when not exposed) and the
indicators `run1`, ..., `run<cap>p`. `runfx()`: a list of class `runfx`,
`coef` (the rows of the indicators) and `fit`.

## Details

A run continues only to the next calendar day (`step`): a missing day or
an unexposed day ends it. `cap` sets the last indicator, which takes
that day and all later ones (3 in the paper: `run3p`). Lee and Lee use
Poisson pseudo-likelihood with ZIP-by-year, year-by-month, city-by-month
and weekend effects and errors clustered by city and day of the year (p.
11 and table 3);
[`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md)
absorbs one or two sets of effects, so give others as columns of `ctrl`.

With \\e\_{it} = 1\\x\_{it} \> thr\\\\ the exposure of place \\i\\ on
day \\t\\, the run is \$\$r\_{it} = e\_{it} \\ (1 +
r\_{i,t-\delta}),\$\$ \\\delta\\ the `step`, with \\r\_{i,t-\delta} =
0\\ when place \\i\\ has no row on day \\t - \delta\\. `runfx()` fits
\$\$\log E(y\_{it}) = \sum\_{k=1}^{c-1} \beta_k 1\\r\_{it} = k\\ +
\beta_c 1\\r\_{it} \ge c\\ + w\_{it}'\gamma + \mbox{effects}\$\$ with
\\c\\ the `cap` and \\w\\ the `ctrl` columns (the identity link with
[`ivfe()`](https://rootcoder007.github.io/crimlab/reference/ivfe.md));
\\\exp(\beta_k)\\ is the rate ratio of the \\k\\-th exposed day in a row
against an unexposed day. Missing exposures and two rows of one place on
one day are refused.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
effect of each day of a run with its interval (the last day standing for
that day and later), and returns the rows drawn.

## Setting and notation

Places \\i\\, days \\t\\ (numbers, or dates as day counts), \\x\_{it}\\
the exposure (`var`), \\e\_{it}\\, \\r\_{it}\\, \\c\\ and \\\delta\\ as
above; the indicators are \\1\\r\_{it} = k\\\\, \\k \< c\\, and
\\1\\r\_{it} \ge c\\\\.

## Algorithm

In the core, each row's run is the recursion above, with the run of the
row of the same place on day \\t - \delta\\ (0 when there is none),
taken in day order within each place; the indicators are then formed,
and `runfx()` fits them with `est` and the arguments in `...`, reporting
their rows (`rr` = \\e^{\hat\beta_k}\\ for
[`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md)).
\\O(n \log n)\\.

## Assumptions

The effect of an exposed day depends on how many exposed days came just
before, and on nothing longer ago; the indicators are compared with
unexposed days of the same place and period, so slow trends must be
absorbed by the effects. The day spacing must be regular: a gap in the
data is read as an unexposed day.

## References

Lee, G. and Lee, S. (2026). The impact of wildfire smoke exposure on
crime. *Environmental and Resource Economics*, 89, 5.
[doi:10.1007/s10640-025-01053-2](https://doi.org/10.1007/s10640-025-01053-2)

## See also

[`smkiv()`](https://rootcoder007.github.io/crimlab/reference/smkiv.md),
[`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md)

## Examples

``` r
d <- data.frame(area = 1, day = 1:8, smoke = c(0, 1, 1, 1, 1, 0, 1, 0))
cbind(d, exprun(d, "smoke", "area", "day"))
#>   area day smoke run run1 run2 run3p
#> 1    1   1     0   0    0    0     0
#> 2    1   2     1   1    1    0     0
#> 3    1   3     1   2    0    1     0
#> 4    1   4     1   3    0    0     1
#> 5    1   5     1   4    0    0     1
#> 6    1   6     0   0    0    0     0
#> 7    1   7     1   1    1    0     0
#> 8    1   8     0   0    0    0     0
# simulated: crime up on the first two smoke days
set.seed(7)
d <- expand.grid(day = 1:120, area = 1:12)
d$smoke <- rbinom(nrow(d), 1, 0.3)
r <- exprun(d, "smoke", "area", "day")
d$crimes <- rpois(nrow(d), exp(1 + 0.2 * r$run1 + 0.1 * r$run2))
f <- runfx(d, "crimes", "smoke", "area", "day", fe = c("area", "day"))
f
#> runfx: the effect by day of a run of exposed days
#>   term      est      se    stat         p       lo      hi     rr
#>   run1  0.19460 0.03834  5.0753 3.870e-07  0.11945 0.26975 1.2148
#>   run2  0.06225 0.05863  1.0617 2.884e-01 -0.05267 0.17717 1.0642
#>  run3p -0.03799 0.05251 -0.7234 4.694e-01 -0.14091 0.06493 0.9627
plot(f)
```
