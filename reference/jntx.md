# Two exposures together: their interaction and the surface of effects

Estimates how two exposures (heat and ozone, smoke and heat) act
together on a count, as a surface of rate ratios over both, the effect
of one at chosen levels of the other, and a test of the interaction.

## Usage

``` r
jntx(
  data,
  y,
  x1,
  x2,
  form = c("spline", "linear"),
  k1 = 5,
  k2 = 4,
  p1 = c(0.1, 0.9),
  p2 = c(0.05, 0.5, 0.95),
  ref = NULL,
  ngrid = 15,
  ctrl = NULL,
  est = ppmlfe,
  ...
)

# S3 method for class 'jntx'
print(x, ...)

# S3 method for class 'jntx'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- data:

  A data frame.

- y:

  The name of the count column.

- x1, x2:

  The names of the two exposures.

- form:

  `"spline"` or `"linear"`.

- k1, k2:

  The knots of the spline bases (3 to 7). Defaults `k1 = 5`, `k2 = 4`.

- p1:

  The two quantiles of `x1` compared (`cond`). Default `c(0.1, 0.9)`.

- p2:

  The quantiles of `x2` at which they are compared. Default
  `c(0.05, 0.5, 0.95)`.

- ref:

  `NULL` (the medians) or the reference point of the surface.

- ngrid:

  The points of the surface along each exposure, at most 8192 (`ngrid`
  times `ngrid` at most 2^26). Default `15`.

- ctrl:

  `NULL` or the names of other regressors.

- est:

  The estimator,
  [`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md)
  by default.

- ...:

  The other arguments of `est` (`fe`, `clus`, `se`, ...). For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), passed to
  the base-graphics call.

- x:

  An object of class `jntx`.

- main, col, pal:

  The title, colour and palette, as in
  [plotm](https://rootcoder007.github.io/crimlab/reference/plotm.md);
  `pal` shades the surface (by default `"diverging"`).

## Value

A list of class `jntx`: `cond`, the log rate ratio (and `rr`) of `x1` at
`p1[2]` against `p1[1]` at each quantile of `x2`, with `se`, `lo`, `hi`;
`surf`, the grid (`x1`, `x2`, `est`, `se`, `rr`) relative to `ref`;
`test`, the Wald test that every interaction term is 0; `fit`; `form`.

## Details

Heo, Berman and Bell (2026, p. 3) fit, for each city, a quasi-Poisson
model with a tensor-product smooth of the two-day moving averages
(lag01) of temperature and ozone, basis dimensions four and three, and
report the heat effect (the 90th against the 10th percentile of
temperature) at low, middle and high ozone (the 5th, 50th and 95th
percentiles), pooled over cities by a meta-analysis. The choices here:
`form = "spline"` (the default) uses the tensor product of two
restricted cubic spline bases (Harrell), `k1` and `k2` knots at fixed
quantiles (5 and 4 give the paper's dimensions four and three), without
the penalty of the paper's smooth, so the fit is that of a fixed basis,
not of 'mgcv'; `form = "linear"` uses `x1`, `x2` and `x1 x2`, the common
product-term model. The meta-analysis across cities is not done here:
fit each city and pool the `cond` rows. Berman et al. (2019) estimate
the risk of violent and property crime from daily PM2.5, ozone and
temperature in some 300 US counties with "a two-stage hierarchical time
series model", the counties' series pooled in the second stage, the same
pattern. Use
[`ccross()`](https://rootcoder007.github.io/crimlab/reference/ccross.md)'s
`ma` for the lag01 averages, and the fixed effects of
[`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md)
for the paper's spline of calendar time and day of week (or give them in
`...`).

The basis: with knots \\t_1 \< \dots \< t_k\\ at fixed quantiles of the
exposure (3 knots: 0.10, 0.50, 0.90; 4: 0.05, 0.35, 0.65, 0.95; 5: 0.05,
0.275, 0.5, 0.725, 0.95; Harrell 2015, sec. 2.4.6), the restricted cubic
spline of \\x\\ is \\x\\ and, for \\j = 1, \dots, k - 2\\, \$\$B_j(x) =
\frac{(x - t_j)\_+^3 - (x - t\_{k-1})\_+^3 \frac{t_k - t_j}{t_k -
t\_{k-1}} + (x - t_k)\_+^3 \frac{t\_{k-1} - t_j}{t_k - t\_{k-1}}}{(t_k -
t_1)^2},\$\$ \\u\_+ = \max(u, 0)\\, linear beyond the outer knots. With
\\a(x_1)\\ and \\c(x_2)\\ the two bases (\\k_1 - 1\\ and \\k_2 - 1\\
columns), the regressors are \\f(x_1, x_2) = (a, c, a \otimes c)\\,
every product of a column of one with a column of the other, and \\\log
E(y) = f(x_1, x_2)'\beta + \dots\\. Each reported effect is a change of
the linear predictor between two points, \$\$\hat\Delta = (f(u, w) -
f(u_0, w_0))'\hat\beta, \qquad se = \sqrt{d' V d}, \\ d = f(u, w) -
f(u_0, w_0),\$\$ with the interval \\\hat\Delta \pm 1.96 \\ se\\ and
`rr` \\= \exp(\hat\Delta)\\: in `cond`, \\u\\ and \\u_0\\ the `p1`
quantiles of \\x_1\\ and \\w = w_0\\ each `p2` quantile of \\x_2\\; in
`surf`, each grid point against `ref`. `test` is the Wald test that the
\\(k_1 - 1)(k_2 - 1)\\ product coefficients (one with `"linear"`) are
all 0; a small p-value says the effect of one exposure changes with the
level of the other.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the rate
ratio of `x1` (`p1[2]` against `p1[1]`) at each quantile of `x2` with
its interval on a log scale, and the surface of rate ratios against the
reference point; it returns a list of what it drew (`cond`, `surf`).

## Setting and notation

\\x_1, x_2\\ the two exposures, \\a(\cdot)\\ and \\c(\cdot)\\ their
bases, \\f\\ the regressors, \\\beta\\ their coefficients and \\V\\ the
covariance of the fit; quantiles are type 7
([`quantile()`](https://rdrr.io/r/stats/quantile.html)'s default) of the
rows used.

## Algorithm

The knots from the quantiles, the two bases and their products as
columns, one fit by `est` (with `...`), then each contrast \\d\\ and
\\\hat\Delta, \mathrm{se}\\ as above, and the Wald statistic
\\\hat\beta_I^\top V_I^{-1} \hat\beta_I\\ of the product block \\I\\
against \\\chi^2\\ on its size. The intervals use 1.96, whatever `level`
the fit had.

## Assumptions

The surface is a fixed regression spline: with few knots it can miss
sharp features, and it is not penalised, so with many knots it is noisy.
Effects far from the bulk of the joint distribution of \\(x_1, x_2)\\
are extrapolations. The interaction is on the log scale
(multiplicative): no interaction there is not the absence of interaction
on the additive scale.

## References

Heo, S., Berman, J. D. and Bell, M. L. (2026). Multi-city study of the
joint effects of ozone and temperature exposure on violent crime during
warm months in the United States. *Environmental Research*, 310, 125969.
[doi:10.1016/j.envres.2026.125969](https://doi.org/10.1016/j.envres.2026.125969)

Berman, J., Burkhardt, J., Bayham, J., Carter, E. and Wilson, A. (2019).
Acute air pollution exposure, temperature, and the risk of violent
behavior in the United States. Conference abstract, *Environmental
Epidemiology* (ISEE 2019 abstracts).
[doi:10.1097/ede.0000000000001085](https://doi.org/10.1097/ede.0000000000001085)

Harrell, F. E. (2015). *Regression Modeling Strategies*, 2nd ed.
Springer.
[doi:10.1007/978-3-319-19425-7](https://doi.org/10.1007/978-3-319-19425-7)

## See also

[`ccross()`](https://rootcoder007.github.io/crimlab/reference/ccross.md),
[`dosebin()`](https://rootcoder007.github.io/crimlab/reference/dosebin.md),
[`ppmlfe()`](https://rootcoder007.github.io/crimlab/reference/ppmlfe.md)

## Examples

``` r
set.seed(10)
d <- expand.grid(day = 1:150, city = 1:10)
d$temp <- rnorm(nrow(d), 25, 4)
d$o3 <- 0.6 * d$temp + rnorm(nrow(d), 30, 6)
d$crimes <- rpois(
  nrow(d),
  exp(1 + 0.02 * d$temp + 0.001 * d$temp * d$o3 / 10)
)
j <- jntx(d, "crimes", "temp", "o3", fe = "city")
#> Warning: jntx: the joint test of 12 restrictions is not computed: the covariance has rank 9 (too few clusters for it).
j
#> jntx: the effect of x1 (spline surface) at levels of x2
#>     x2   p2    est      se       lo     hi    rr
#>  34.36 0.05 0.4016 0.08776  0.22956 0.5736 1.494
#>  45.04 0.50 0.3180 0.02645  0.26611 0.3698 1.374
#>  55.19 0.95 0.1665 0.12481 -0.07812 0.4111 1.181
#> Wald test of no interaction: NA on 12 df, p = NA
plot(j)
```
