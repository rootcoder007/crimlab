# Geary's C

Geary's (1954) contiguity ratio of values on units with spatial weights
`w`, \$\$C = \frac{(n - 1) \sum\_{i,j} w\_{ij} (x_i - x_j)^2}{2 S_0
\sum_i (x_i - \bar x)^2}, \qquad S_0 = \sum\_{i,j} w\_{ij},\$\$ 1 under
no autocorrelation, below 1 when neighbours are alike. Its variance is
given under normality and under randomisation (Cliff and Ord 1981), with
z statistics `(1 - C) / sd` and their upper normal tails, and, with
`nsim > 0`, a permutation p-value against positive autocorrelation. That
C has expectation 1 under randomisation is proved in Lean: see
`proof("gearc")`.

## Usage

``` r
gearc(x, w, nsim = 0, seed = NULL)
```

## Arguments

- x:

  The values: finite numbers, one per unit.

- w:

  The weights:
  [`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md)'s
  list, or an spdep `listw` object, for as many units as `x`.

- nsim:

  The number of permutations: a whole number from 0. Default `0` (no
  permutations).

- seed:

  `NULL` to draw the simulations' seed from R's generator (so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes them), or one
  whole number from 0.

## Value

A named numeric vector: `c`, `vn` and `vr` (its variance under normality
and randomisation), `zn`, `zr`, `pn`, `pr`, `pperm`
(`(1 + #{C* <= C}) / (nsim + 1)`, `NaN` without permutations) and `s0`
(the sum of the weights).

## Details

**Notation.** Units \\i, j = 1, \dots, n\\, values \\x_i\\, weights
\\w\_{ij}\\ (\\w\_{ii} = 0\\) as
[`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md)
returns them, \\\bar x\\ the mean; \\S_0 = \sum\_{ij} w\_{ij}\\, \\S_1 =
\tfrac12 \sum\_{ij} (w\_{ij} + w\_{ji})^2\\, \\S_2 = \sum_i
(w\_{i\cdot} + w\_{\cdot i})^2\\ with row and column sums
\\w\_{i\cdot}\\, \\w\_{\cdot i}\\.

**Variances.** With \\m_2 = \sum_i (x_i - \bar x)^2\\ and the kurtosis
\\b_2 = n \sum_i (x_i - \bar x)^4 / m_2^2\\, \$\$V_N = \frac{(2 S_1 +
S_2)(n - 1) - 4 S_0^2}{2 (n + 1) S_0^2},\$\$ \$\$\begin{aligned} V_R =
\frac{1}{n (n - 2)(n - 3) S_0^2} \Big\[ &(n - 1) S_1 (n^2 - 3n + 3 -
(n - 1) b_2) \\ &- \tfrac14 (n - 1) S_2 (n^2 + 3n - 6 - (n^2 - n + 2)
b_2) \\ &+ S_0^2 (n^2 - 3 - (n - 1)^2 b_2) \Big\], \end{aligned}\$\$
`zn` \\= (1 - C) / \sqrt{V_N}\\, `zr` likewise with \\V_R\\, and `pn`,
`pr` their upper normal tails (a one-sided test against positive
autocorrelation, asymptotic).

**Algorithm.** Closed form over the sparse weights. The permutation
p-value shuffles \\x\\ over the units `nsim` times (Fisher-Yates, the
package's generator from `seed`) and counts \\C^\* \le C\\ with a
tolerance of \\10^{-12}\\ times the numerator.

**Assumptions.** Normality: \\x\\ independent normal with a common mean;
randomisation: every permutation of the observed values equally likely.
Neither covers a trend in the mean, which shows as autocorrelation. At
least 4 units, a non-constant `x` and \\S_0 \> 0\\ are needed.

## References

Geary, R. C. (1954). The contiguity ratio and statistical mapping. *The
Incorporated Statistician*, 5(3), 115-145.
[doi:10.2307/2986645](https://doi.org/10.2307/2986645)

Cliff, A. D. and Ord, J. K. (1981). *Spatial Processes: Models and
Applications*. Pion, London.

## Examples

``` r
set.seed(1)
p <- cbind(x = runif(50), y = runif(50))
gearc(p[, 1] + p[, 2] + rnorm(50, sd = 0.1), spwt(p, k = 4))
#>            c           vn           vr           zn           zr           pn 
#> 9.221870e-02 9.592157e-03 9.036261e-03 9.268791e+00 9.549637e+00 9.413378e-21 
#>           pr        pperm           s0 
#> 6.507588e-22          NaN 5.000000e+01 
```
