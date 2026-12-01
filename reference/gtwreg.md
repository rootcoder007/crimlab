# Geographically and temporally weighted regression

The regression of Kuo and Putra (2021, eqs 4-9), after Huang, Wu and
Barry (2010): at each observation `i` the least-squares fit of all
observations weighted by a Gaussian kernel of their space-time distance,
so that the coefficients vary over places and periods. They relate
robbery, domestic violence and fraud in the local government areas of
New South Wales to the air quality index month by month.

## Usage

``` r
gtwreg(
  y,
  x,
  u,
  v,
  t = NULL,
  h,
  tau = 0,
  crit = "cv",
  lonlat = FALSE,
  cons = TRUE
)
```

## Arguments

- y:

  The outcome: finite numbers.

- x:

  The regressors: a numeric matrix or data frame, one row per value of
  `y` (columns named), or `NULL` for the constant alone.

- u, v:

  The coordinates of each observation.

- t:

  `NULL` (the default: geographically weighted regression, no time
  distance) or the time of each observation (numbers).

- h:

  The bandwidths tried: positive numbers.

- tau:

  The ratios of the time to the space scale tried: numbers from 0
  (default 0).

- crit:

  `"cv"` or `"aicc"`: how `h` and `tau` are chosen (default `"cv"`).

- lonlat:

  `TRUE` for longitude and latitude in degrees (default `FALSE`).

- cons:

  `TRUE` for a local constant (default `TRUE`).

## Value

An object of class `gtwreg`, a list: `coef` and `se`, matrices of the
local coefficients and their standard errors (one row per observation);
`fit`, `resid`, `hat` and `loo` (the leave-one-out residuals); `stat`, a
named vector (`h`, `tau`, `rss`, `trs`, `trss`, `sigma2`, `cv`, `aicc`,
`edf`, `r2`); and `grid`, the criteria of every pair tried.

## Details

With the spatial distance \\d_s\\ (planar, or kilometres on the sphere
with `lonlat`) and the time distance \\d_t\\ between observations \\i\\
and \\j\\, \$\$d\_{ij}^2 = d_s^2 + \tau d_t^2, \qquad w\_{ij} =
\exp(-d\_{ij}^2 / h^2), \qquad \hat\beta_i = (X^\top W_i X)^{-1} X^\top
W_i y\$\$ (eqs 5, 7 and 8, the spatial scale set to 1), with \\W_i =
\mathrm{diag}(w\_{i1}, \dots, w\_{in})\\. Without `t` (or with
`tau = 0`) it is geographically weighted regression. With \\S\\ the hat
matrix (row \\i\\ is \\x_i^\top (X^\top W_i X)^{-1} X^\top W_i\\) and
\\e_i\\ the residuals, the scores are \$\$\mathrm{CV} = \sum_i
\Big(\frac{e_i}{1 - S\_{ii}}\Big)^2, \qquad \mathrm{AICc} = n
\log\frac{\mathrm{RSS}}{n} + n \log(2\pi) + n \frac{n + \mathrm{tr}
S}{n - 2 - \mathrm{tr} S}\$\$ (the CV score is eq 9, the leave-one-out
residual from the fit at \\i\\ without observation \\i\\). Kuo and Putra
choose `tau` and the bandwidth `h` by cross-validation or by "the
corrected Akaike information criterion" without giving it; the `aicc`
here is the one of the GWR literature. Give several values of `h` and
`tau` and the pair with the smallest `crit` is fitted; all are in
`grid`. The local standard errors are the roots of the diagonal of
\$\$\hat\sigma^2 (X^\top W_i X)^{-1} X^\top W_i^2 X (X^\top W_i X)^{-1},
\qquad \hat\sigma^2 = \frac{\mathrm{RSS}}{n - 2\\ \mathrm{tr} S +
\mathrm{tr}(S^\top S)}.\$\$ They ignore the choice of the bandwidth, so
local tests from them are too optimistic; maps of local coefficients
describe the data and are not separate findings for each place.

**Notation.** Observations \\i, j = 1, \dots, n\\ at \\(u_i, v_i)\\ and
time \\t_i\\; \\d_s\\ the Euclidean distance of \\(u, v)\\ (the
haversine in km with `lonlat`), \\d_t = \|t_i - t_j\|\\; \\x_i\\ the row
of the regressors, an intercept first when `cons = TRUE`; \\p\\ its
length.

**Algorithm.** For each pair \\(h, \tau)\\ of the grid (all of `h`
crossed with all of `tau`), every local fit is made: \\A_i = X^\top W_i
X\\ inverted by Cholesky (a singular \\A_i\\ is refused), \\S\_{ii} =
x_i^\top A_i^{-1} x_i\\ (\\w\_{ii} = 1\\), the loo residual \\e_i / (1 -
S\_{ii})\\ (exactly the residual of the weighted fit at \\i\\ without
observation \\i\\), `trs` \\= \mathrm{tr} S\\, `trss` \\=
\mathrm{tr}(S^\top S)\\, `edf` \\= n - 2\\\mathrm{tr} S +
\mathrm{tr}(S^\top S)\\ and `sigma2` \\= \mathrm{RSS} / \mathrm{edf}\\;
`aicc` is `NaN` when \\n - 2 - \mathrm{tr} S \le 0\\. The pair with the
smallest `crit` (the first on ties) is refitted and returned; `r2` \\=
1 - \mathrm{RSS} / \sum_i (y_i - \bar y)^2\\. Cost \\O(n^2 p^2)\\ per
pair.

**Assumptions.** Independent errors with a common variance; the
coefficients vary smoothly over space and time at the scale of \\h\\;
the standard errors treat \\h\\ and \\\tau\\ as fixed and the local fits
as unbiased. No test of nonstationarity is made.

## References

Kuo, P.-F. and Putra, I. G. B. (2021). Analyzing the relationship
between air pollution and various types of crime. *PLoS ONE*, 16(8),
e0255653.
[doi:10.1371/journal.pone.0255653](https://doi.org/10.1371/journal.pone.0255653)

Huang, B., Wu, B. and Barry, M. (2010). Geographically and temporally
weighted regression for modeling spatio-temporal variation in house
prices. *International Journal of Geographical Information Science*,
24(3), 383-401.
[doi:10.1080/13658810802672469](https://doi.org/10.1080/13658810802672469)

## See also

[`sarml()`](https://rootcoder007.github.io/crimlab/reference/sarml.md),
[`gmoran()`](https://rootcoder007.github.io/crimlab/reference/gmoran.md)

## Examples

``` r
set.seed(4)
d <- expand.grid(u = 1:6, v = 1:6, t = 1:4)
d$aqi <- rnorm(nrow(d))
d$y <- 1 + (0.2 + 0.1 * d$u) * d$aqi + rnorm(nrow(d), 0, 0.3)
r <- gtwreg(d$y, d["aqi"], d$u, d$v, d$t, h = c(1.5, 3, 6),
            tau = c(0, 1))
r
#> gtwreg: geographically and temporally weighted regression, h = 1.5, tau = 0
#> CV 13.488, AICc 70.291, R2 0.796, effective parameters 13.35
#> local coefficients (quartiles):
#>                0%       25%       50%       75%      100%
#> (const) 0.9361268 0.9679731 0.9848207 0.9955117 1.0355406
#> aqi     0.2981053 0.4329041 0.5922378 0.6711381 0.7942628
r$grid
#>     h tau       cv     aicc
#> 1 1.5   0 13.48802 70.29134
#> 2 3.0   0 14.16615 75.47577
#> 3 6.0   0 15.53506 88.76016
#> 4 1.5   1 13.72343 74.63537
#> 5 3.0   1 14.16584 75.13253
#> 6 6.0   1 15.53053 88.64167
```
