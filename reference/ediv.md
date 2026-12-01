# Multiple change points in distribution by energy statistics

The e-divisive method of Matteson and James (2014): a nonparametric
hierarchical search for changes in the whole distribution of a series
(mean, spread or shape; one or several columns), each new change kept
only while a permutation test finds it significant.

## Usage

``` r
ediv(x, sig = 0.05, nperm = 199, minseg = 30, alpha = 1, seed = NULL)

# S3 method for class 'ediv'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- x:

  The series: finite numbers in time order, or a matrix with a row per
  time. For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), an
  `ediv` result.

- sig:

  The significance level of each split: one number in (0, 1\]. Default
  `0.05`.

- nperm:

  The permutations of each test: one whole number from 1. Default `199`.

- minseg:

  The shortest segment: one whole number from 2. Default `30`.

- alpha:

  The distance index: one number in (0, 2\]. Default `1`.

- seed:

  `NULL` (the default: drawn from R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it) or the
  seed of the permutations: a whole number from 0 to 2147483647.

- ...:

  Graphical parameters passed to
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), for
  `plot.ediv()`.

- main:

  The title (default a description), for `plot.ediv()`.

- col:

  One colour per segment.

- pal:

  A palette name for the colours, for `plot.ediv()`.

## Value

A list of class `ediv`: `cpts` the last time of every segment but the
final one, in time order; `seg`, a data frame (`start`, `end`, `n`);
`found`, a data frame of the splits in the order found (`cpt`, `q`,
`p`), with the first split not kept as its last row (`cpt` `NA` when no
segment can be split); `x`; `seed` and the arguments.

## Details

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
series (the first column of a matrix) coloured by segment with the
changes as dotted lines; it returns the segments.

## Setting and notation

Observations \\Z_1, \dots, Z_T\\ in time order (numbers, or rows of a
matrix), \\\|\cdot\|\\ the Euclidean distance, an index \\\alpha \in (0,
2)\\. For samples \\X\\ of size \\n\\ and \\Y\\ of size \\m\\ \$\$\hat
E(X, Y; \alpha) = \frac{2}{nm}\sum\_{i,j}\|X_i - Y_j\|^\alpha -
\binom{n}{2}^{-1}\sum\_{i\<k}\|X_i - X_k\|^\alpha - \binom{m}{2}^{-1}
\sum\_{j\<k}\|Y_j - Y_k\|^\alpha,\$\$ an estimate of the energy
distance, which is 0 exactly when the two laws agree (for \\\alpha \<
2\\), and \\\hat Q = \frac{nm}{n+m} \hat E\\.

## Estimator

In a segment \\a..b\\ the best split maximises \\\hat Q\\ of \\X =
Z\_{a..\tau}\\ and \\Y = Z\_{\tau+1..\kappa}\\ over \\\tau\\ and
\\\kappa \le b\\, both segments at least `minseg` long. Among the
current segments the one with the largest \\\hat Q\\ is split at its
\\\hat\tau\\, provided the permutation p-value \\\hat p = (1 + \\\\r :
\hat Q^{(r)} \ge \hat Q\\)/(R + 1)\\ is at most `sig`, where \\\hat
Q^{(r)}\\ is the same maximum (over all segments) after the observations
are permuted within each current segment. The search stops at the first
split that is not significant.

## Algorithm

The distance matrix once (\\O(T^2)\\ memory), its column cumulative sums
for each permutation, and for each \\\tau\\ the sums over \\\kappa\\ as
cumulative sums, so one best split costs \\O(T^2)\\; \\O(kRT^2)\\ in all
for \\k\\ changes. Permutations come from the package generator
([`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md),
from `seed`): the same seed gives the same result in every language.

## Assumptions

Independent observations within segments (serial dependence inflates the
statistic and the number of changes); finite \\\alpha\\-th moments.
Change places are point estimates; the p-values are those of the
sequential tests.

## Relation to other software

The method of `ecp::e.divisive()` (defaults `sig.lvl = 0.05`, `R = 199`,
`min.size = 30`, `alpha = 1` there and here); results can differ through
the random permutations.

## References

Matteson, D. S. and James, N. A. (2014). A nonparametric approach for
multiple change point analysis of multivariate data. *Journal of the
American Statistical Association* 109(505), 334-345.
[doi:10.1080/01621459.2013.849605](https://doi.org/10.1080/01621459.2013.849605)

Szekely, G. J. and Rizzo, M. L. (2005). Hierarchical clustering via
joint between-within distances: extending Ward's minimum variance
method. *Journal of Classification* 22(2), 151-183.
[doi:10.1007/s00357-005-0012-9](https://doi.org/10.1007/s00357-005-0012-9)

## See also

[`cpelt()`](https://rootcoder007.github.io/crimlab/reference/cpelt.md)
for changes in mean with a penalty.

## Examples

``` r
set.seed(2)
x <- c(rnorm(60), rnorm(60, 0, 3), rnorm(60, 2))
e <- ediv(x, nperm = 99, seed = 1)
e
#> ediv: 2 changes in distribution (alpha = 1, 99 permutations, level 0.05, seed 1)
#>  start end  n
#>      1  60 60
#>     61 112 52
#>    113 180 68
plot(e)
```
