# Tests of spatial dependence after least squares

Whether the residuals of an ordinary least-squares fit to areal data
(census tracts, police precincts) are spatially dependent, and whether a
spatial lag of the outcome or a spatial error would account for it: the
diagnostics Laniyonu (2018) runs before fitting a spatial Durbin model
of stops in gentrifying neighbourhoods
([`sarml()`](https://rootcoder007.github.io/crimlab/reference/sarml.md)
fits that model).

## Usage

``` r
lmspd(y, x, w, int = TRUE)
```

## Arguments

- y:

  The outcome: finite numbers, one per unit.

- x:

  The covariates: a numeric vector, matrix or data frame, one row per
  unit (no intercept column when `int = TRUE`).

- w:

  The weights:
  [`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md)'s
  list, an spdep `listw` object, or an `n x n` matrix of weights from 0
  (zero diagonal).

- int:

  `TRUE` to add an intercept (default `TRUE`).

## Value

A list: `moran`, a named vector (`i`, `e`, `v`, `z`, `p`, the upper
normal tail of `z`); `lm`, a data frame of the five Lagrange multiplier
tests (`test`, `stat`, `df`, `p`, the upper chi-squared tail); `fit`
(`n`, `k`, `s2` the residual variance \\e'e/n\\, `s0` the sum of the
weights).

## Details

With \\e\\ the residuals of \\y\\ on \\X\\ (\\n\\ units, \\k\\ columns),
\\M = I - X(X'X)^{-1}X'\\, \\W\\ the weights and \\S_0\\ their sum,
Moran's I of the residuals is \\I = (n / S_0)\\ e'We / e'e\\, with its
exact mean and variance under independent normal errors (Cliff and Ord
1981, as `spdep::lm.morantest()`): \$\$\begin{aligned} E(I) &=
\frac{n}{S_0} \frac{tr(MW)}{n - k}, \\ Var(I) &=
\left(\frac{n}{S_0}\right)^2 \frac{tr(MWMW') + tr(MWMW) + tr(MW)^2}{(n -
k)(n - k + 2)} - E(I)^2, \end{aligned}\$\$ and \\z = (I - E(I)) /
\sqrt{Var(I)}\\ with its upper normal tail (residuals of neighbours
alike). These are not the moments of
[`gmoran()`](https://rootcoder007.github.io/crimlab/reference/gmoran.md),
which are those of a raw variable.

The Lagrange multiplier tests (Anselin 1988; Anselin, Bera, Florax and
Yoon 1996), with \\\sigma^2 = e'e / n\\, \\T = tr(W'W + W^2)\\, \\d_e =
e'We / \sigma^2\\, \\d_l = e'Wy / \sigma^2\\ and \\nJ =
\[(WX\hat\beta)'M(WX\hat\beta) + T\sigma^2\] / \sigma^2\\: `lmerr` \\=
d_e^2 / T\\, the test of a spatial error (Burridge 1980 showed it is the
score test that Moran's I approximates); `lmlag` \\= d_l^2 / nJ\\, of a
spatial lag; the robust forms, which allow for the other kind of
dependence, `rlmerr` \\= (d_e - T d_l / nJ)^2 / (T - T^2 / nJ)\\ and
`rlmlag` \\= (d_l - d_e)^2 / (nJ - T)\\, each on 1 degree of freedom;
and `sarma` \\=\\ `rlmlag` \\+\\ `lmerr`, on 2, of both at once. These
are the statistics of `spdep::lm.RStests()` (`RSerr`, `RSlag`,
`adjRSerr`, `adjRSlag`, `SARMA`). When both robust tests reject, as in
Laniyonu (2018), neither simple model suffices and a model with both
lags, such as the spatial Durbin model, is the usual next step.

The traces are computed from the weights' pairs without forming an \\n
\times n\\ matrix. The weights are used as given: row-standardise them
first
([`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md)'s
default) to test as most applied work does.

Errors: `y` or `x` not finite numbers; `x` with another number of rows
than `y` has values; fewer than \\k + 2\\ units; collinear columns; a
fit with no residual; weights as
[`gmoran()`](https://rootcoder007.github.io/crimlab/reference/gmoran.md)
refuses them, or with no positive weight.

## Setting and notation

Units \\i = 1, \dots, n\\, outcome \\y\\, design \\X\\ (\\k\\ columns),
weights \\W\\, least squares residuals, \\\sigma^2\\, \\T\\, \\M\\,
\\d_e\\, \\d_l\\ and \\nJ\\ as above.

## Algorithm

One least squares fit; \\T = \mathrm{tr}(W'W + W^2)\\ from the weights'
pairs; the five statistics in closed form, each referred to its
chi-square.

## Assumptions

The tests are score tests under normal, homoskedastic errors and the
given weights; they are large-sample, and each tests one alternative
(error or lag) of the weights used.

## References

Cliff, A. D. and Ord, J. K. (1981). *Spatial Processes: Models and
Applications*. Pion, London. ISBN 0-85086-081-4.

Anselin, L. (1988). Lagrange multiplier test diagnostics for spatial
dependence and spatial heterogeneity. *Geographical Analysis*, 20(1),
1-17.
[doi:10.1111/j.1538-4632.1988.tb00159.x](https://doi.org/10.1111/j.1538-4632.1988.tb00159.x)

Anselin, L., Bera, A. K., Florax, R. and Yoon, M. J. (1996). Simple
diagnostic tests for spatial dependence. *Regional Science and Urban
Economics*, 26(1), 77-104.
[doi:10.1016/0166-0462(95)02111-6](https://doi.org/10.1016/0166-0462%2895%2902111-6)

Burridge, P. (1980). On the Cliff-Ord test for spatial correlation.
*Journal of the Royal Statistical Society Series B*, 42(1), 107-108.
[doi:10.1111/j.2517-6161.1980.tb01108.x](https://doi.org/10.1111/j.2517-6161.1980.tb01108.x)

Laniyonu, A. (2018). Coffee shops and street stops: policing practices
in gentrifying neighborhoods. *Urban Affairs Review*, 54(5), 898-930.
[doi:10.1177/1078087416689728](https://doi.org/10.1177/1078087416689728)

## See also

[`gmoran()`](https://rootcoder007.github.io/crimlab/reference/gmoran.md)
for Moran's I of a variable;
[`sarml()`](https://rootcoder007.github.io/crimlab/reference/sarml.md)
and
[`spill()`](https://rootcoder007.github.io/crimlab/reference/spill.md)
for the spatial models;
[`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md) for
the weights.

## Examples

``` r
set.seed(2)
p <- cbind(x = runif(60), y = runif(60))
w <- spwt(p, k = 4)
x <- rnorm(60)
y <- 1 + x + 2 * p[, 1] + rnorm(60, sd = 0.3)
lmspd(y, x, w)
#> $moran
#>             i             e             v             z             p 
#>  7.221824e-01 -1.613778e-02  6.774981e-03  8.969964e+00  1.483060e-19 
#> 
#> $lm
#>     test      stat df            p
#> 1  lmerr 70.519082  1 4.558360e-17
#> 2  lmlag 47.274331  1 6.171515e-12
#> 3 rlmerr 28.047616  1 1.183669e-07
#> 4 rlmlag  4.802865  1 2.841246e-02
#> 5  sarma 75.321946  2 4.406027e-17
#> 
#> $fit
#>         n         k        s2        s0 
#> 60.000000  2.000000  0.471173 60.000000 
#> 
try(lmspd(y[-1], x, w))
#> Error : lmspd: `x` must have one row per value of `y`, 59.
```
