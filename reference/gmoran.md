# Global Moran's I with its inference

Moran's (1950) I of values on units with spatial weights \\w\_{ij}\\:
with \\z_i = x_i - \bar x\\ and \\S_0 = \sum\_{ij} w\_{ij}\\, \$\$I =
\frac{n}{S_0} \frac{\sum\_{ij} w\_{ij} z_i z_j}{\sum_i z_i^2},\$\$ its
expectation \\-1 / (n - 1)\\ and its variance under normality and under
randomisation (Cliff and Ord 1981), the z statistics and their upper
normal tails (positive autocorrelation: neighbours alike), and, with
`nsim > 0`, the permutation p-value \\(1 + \\\\I^\* \ge I\\) /
(\mathrm{nsim} + 1)\\, the values shuffled over the units from `seed`.
These are the statistics of `spdep::moran.test()` and
`spdep::moran.mc()`. Given a matrix or data frame, each column is tested
on the same weights: one row per category or year, a sweep of a variable
across a polygon surface.
[`lmorn()`](https://rootcoder007.github.io/crimlab/reference/lmorn.md)
gives the local statistics, which add up to `S0 I` with row-standardised
weights.

## Usage

``` r
gmoran(x, w, nsim = 0, seed = NULL)
```

## Arguments

- x:

  The values: finite numbers, one per unit; or a matrix or data frame
  with one column per variable.

- w:

  The weights:
  [`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md)'s
  list, an spdep `listw` object, or an `n x n` matrix of weights from 0
  (zero diagonal).

- nsim:

  The number of permutations: a whole number from 0. Default `0` (no
  permutations).

- seed:

  `NULL` to draw the simulations' seed from R's generator (so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes them), or one
  whole number from 0.

## Value

A data frame with one row per variable: `var` (its name), `i`, `e`, `vn`
and `vr`, `zn` and `zr`, `pn` and `pr`, `pperm` (`NaN` without
permutations) and `s0` (the sum of the weights); `NA` but `s0` for a
constant variable.

## Details

The variances, with \\S_1 = \tfrac12 \sum\_{ij} (w\_{ij} + w\_{ji})^2\\,
\\S_2 = \sum_i (w\_{i\cdot} + w\_{\cdot i})^2\\ and \\b_2 = n \sum_i
z_i^4 / (\sum_i z_i^2)^2\\, are \$\$V_N = \frac{n^2 S_1 - n S_2 + 3
S_0^2}{(n^2 - 1) S_0^2} - E^2,\$\$ \$\$V_R = \frac{n\\(n^2 - 3n + 3)
S_1 - n S_2 + 3 S_0^2\\ - b_2\\(n^2 - n) S_1 - 2 n S_2 + 6 S_0^2\\}{(n -
1)(n - 2)(n - 3) S_0^2} - E^2,\$\$ \\E = -1/(n-1)\\, \\z = (I - E) /
\sqrt V\\, \\p = 1 - \Phi(z)\\. Algorithm: sums over the nonzero
weights, one shuffle per permutation from `seed`. Assumptions: under the
null the values are exchangeable over the units (randomisation) or
independent normal.

The expectation, variances and permutations treat `x` as raw values.
Residuals of a regression are not: their null moments depend on the
design, and they are not exchangeable over the units. On residuals, `i`
is still Moran's I, but `e`, the variances, the z statistics and the
p-values (`pperm` included) are approximate;
[`lmspd()`](https://rootcoder007.github.io/crimlab/reference/lmspd.md)
tests the residuals of a least-squares fit with the moments of
regression residuals, and gives the Lagrange multiplier tests.

## References

Moran, P. A. P. (1950). Notes on continuous stochastic phenomena.
*Biometrika*, 37(1-2), 17-23.
[doi:10.2307/2332142](https://doi.org/10.2307/2332142)

Cliff, A. D. and Ord, J. K. (1981). *Spatial Processes: Models and
Applications*. Pion, London.

Bivand, R. S., Pebesma, E. and Gomez-Rubio, V. (2013). *Applied Spatial
Data Analysis with R*, 2nd ed., sec. 9.3. Springer.
[doi:10.1007/978-1-4614-7618-4](https://doi.org/10.1007/978-1-4614-7618-4)

Laniyonu, A. (2018). Coffee shops and street stops: policing practices
in gentrifying neighborhoods. *Urban Affairs Review*, 54(5), 898-930.
[doi:10.1177/1078087416689728](https://doi.org/10.1177/1078087416689728)
(Moran's I and robust Lagrange multiplier tests on the residuals of a
least-squares fit of stops by census tract, which lead to spatial Durbin
models).

## Examples

``` r
set.seed(1)
p <- cbind(x = runif(50), y = runif(50))
w <- spwt(p, k = 4)
gmoran(p[, 1] + rnorm(50, sd = 0.2), w, nsim = 99, seed = 1)
#>   var         i           e          vn          vr      zn       zr
#> 1   x 0.6251582 -0.02040816 0.007802795 0.007875543 7.30829 7.274458
#>             pn           pr pperm s0
#> 1 1.352813e-13 1.739075e-13  0.01 50
# a sweep over three yearly counts
gmoran(data.frame(y1 = rpois(50, 3), y2 = rpois(50, 3 + 4 * p[, 1]),
                  y3 = rpois(50, 9 * p[, 1])), w)
#>   var             i           e          vn          vr        zn        zr
#> 1  y1 -0.0008085382 -0.02040816 0.007802795 0.007858451 0.2218823 0.2210952
#> 2  y2  0.1023809524 -0.02040816 0.007802795 0.007581203 1.3900640 1.4102328
#> 3  y3  0.3831195986 -0.02040816 0.007802795 0.007584193 4.5682339 4.6336020
#>             pn           pr pperm s0
#> 1 4.122028e-01 4.125092e-01   NaN 50
#> 2 8.225473e-02 7.923548e-02   NaN 50
#> 3 2.459255e-06 1.796788e-06   NaN 50
```
