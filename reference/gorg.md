# The general G of Getis and Ord

The global concentration statistic of Getis and Ord (1992) for
non-negative values, \$\$G = \frac{\sum\_{i \ne j} w\_{ij} x_i
x_j}{\sum\_{i \ne j} x_i x_j}, \qquad E(G) = \frac{S_0}{n (n - 1)},\$\$
its expectation and variance under randomisation, the z statistic, its
upper normal tail (high values near high values) and, with `nsim > 0`, a
permutation p-value. Unlike Moran's I and Geary's C it tells high-value
clusters from low-value ones. Its expectation under randomisation is
proved in Lean: see `proof("gorg")`.

## Usage

``` r
gorg(x, w, nsim = 0, seed = NULL)
```

## Arguments

- x:

  The values: finite numbers from 0, at least two positive.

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

A named numeric vector: `g`, `e`, `v`, `z`, `p` and `pperm`
(`(1 + #{G* >= G}) / (nsim + 1)`).

## Details

**Notation.** Units \\i, j = 1, \dots, n\\, values \\x_i\\, weights
\\w\_{ij}\\ (\\w\_{ii} = 0\\) as
[`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md)
returns them, \\\bar x\\ the mean; \\S_0 = \sum\_{ij} w\_{ij}\\, \\S_1 =
\tfrac12 \sum\_{ij} (w\_{ij} + w\_{ji})^2\\, \\S_2 = \sum_i
(w\_{i\cdot} + w\_{\cdot i})^2\\ with row and column sums
\\w\_{i\cdot}\\, \\w\_{\cdot i}\\.

**Variance.** With \\m_k = \sum_i x_i^k\\ and \\n^{(4)} = n(n - 1)(n -
2)(n - 3)\\, Getis and Ord's (1992) second moment under randomisation is
\$\$E(G^2) = \frac{B_0 m_2^2 + B_1 m_4 + B_2 m_1^2 m_2 + B_3 m_1 m_3 +
B_4 m_1^4}{(m_1^2 - m_2)^2\\ n^{(4)}},\$\$ \\B_0 = (n^2 - 3n + 3) S_1 -
n S_2 + 3 S_0^2\\, \\B_1 = -\[(n^2 - n) S_1 - 2n S_2 + 6 S_0^2\]\\,
\\B_2 = -\[2n S_1 - (n + 3) S_2 + 6 S_0^2\]\\, \\B_3 = 4(n - 1) S_1 -
2(n + 1) S_2 + 8 S_0^2\\, \\B_4 = S_1 - S_2 + S_0^2\\; `v` \\= E(G^2) -
E(G)^2\\, `z` \\= (G - E(G)) / \sqrt v\\ and `p` its upper normal tail
(asymptotic).

**Algorithm.** Closed form; the permutation p-value shuffles \\x\\
`nsim` times and counts \\G^\* \ge G\\ (tolerance \\10^{-12}\\
relative).

**Assumptions.** Randomisation of the observed values over the units;
non-negative values on a ratio scale (G changes with a shift of \\x\\);
the normal reference is poor for skewed values and few units.

## References

Getis, A. and Ord, J. K. (1992). The analysis of spatial association by
use of distance statistics. *Geographical Analysis*, 24(3), 189-206.
[doi:10.1111/j.1538-4632.1992.tb00261.x](https://doi.org/10.1111/j.1538-4632.1992.tb00261.x)

## Examples

``` r
set.seed(1)
p <- cbind(x = runif(50), y = runif(50))
gorg(exp(3 * p[, 1]), spwt(p, type = "band", d = 0.2, style = "raw"))
#>            g            e            v            z            p        pperm 
#> 1.663958e-01 1.167347e-01 1.514881e-04 4.034852e+00 2.731842e-05          NaN 
```
