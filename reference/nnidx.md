# Nearest-neighbour index

The mean distance from each point to its k-th nearest neighbour, against
its expectation under complete spatial randomness (CSR) in the rectangle
`win`: the nearest-neighbour index of Clark and Evans (1954) and its
k-order extension (Thompson 1956), with Donnelly's (1978) edge-corrected
expectation for the first order and, when `nsim > 0`, a Monte Carlo test
against `nsim` patterns of as many uniform points in the rectangle. The
Monte Carlo p-values have exact size; the z statistics ignore that
nearest-neighbour distances are dependent and, uncorrected, the edge.
The index tests only the k-th neighbour distances, not complete spatial
randomness as a whole.

## Usage

``` r
nnidx(
  x,
  y = NULL,
  win,
  kmax = 1,
  nsim = 0,
  seed = NULL,
  dist = FALSE,
  metric = "euclid"
)

# S3 method for class 'nnidx'
print(x, ...)

# S3 method for class 'nnidx'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- x, y:

  The points in planar coordinates (project longitude and latitude with
  [`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
  first): `x` and `y` numeric vectors of equal length, or `x` a matrix
  or data frame with columns named `x` and `y` (an unnamed two-column
  matrix is read as `x` then `y`). At least two points, all inside
  `win`; no missing values.

- win:

  The study rectangle `c(xmin, xmax, ymin, ymax)`, in the unit of the
  coordinates. The intensity is the number of points over its area.

- kmax:

  The highest neighbour order: one whole number from 1 to the number of
  points less 1 (default 1).

- nsim:

  The number of simulated patterns for the Monte Carlo test: one whole
  number from 0 (no test). Default 0.

- seed:

  `NULL` to draw the simulations' seed from R's generator (so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes them), or one
  whole number from 0.

- dist:

  `TRUE` to return every point's neighbour distances (default `FALSE`).

- metric:

  The distance: `"euclid"` or `"manhattan"` (`|dx| + |dy|`, a street
  grid aligned with the axes), as in
  [`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md)
  and
  [`jtsurf()`](https://rootcoder007.github.io/crimlab/reference/jtsurf.md).
  Under Manhattan distance the expectations use the area of the
  Manhattan ball, `2 r^2`: the mean k-th distance is `sqrt(pi / 2)`
  times the Euclidean expectation and `E R_k^2 = k / (2 lambda)`; no
  edge-corrected (Donnelly) expectation is published for it, so `ce`
  holds `NaN` except `z`, about the uncorrected expectation with
  `Var R_1 = (4 - pi) / (8 lambda)`. The Monte Carlo test is unchanged.
  Default `"euclid"`.

- ...:

  Passed to the plotting of lines (as in
  [plotm](https://rootcoder007.github.io/crimlab/reference/plotm.md)) by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and to
  [`print()`](https://rdrr.io/r/base/print.html) by
  [`print()`](https://rdrr.io/r/base/print.html).

- main, col, pal:

  Title, colours and palette as in
  [plotm](https://rootcoder007.github.io/crimlab/reference/plotm.md).

## Value

A list. `order`, a data frame with one row per order `k`: `mean` (the
mean k-th neighbour distance), `exp` (its expectation under CSR without
edge effects, `c_k / sqrt(lambda)`), `ratio`, `pclu` and `preg` (the
Monte Carlo p-values against clustering and against regularity, `NaN`
without simulations) and `sd` (the standard deviation of one k-th
distance under CSR). `ce`, a named vector for the first order:
`donnelly` (the edge-corrected expectation), `ratio` (the index against
it), `z` (the Clark-Evans z statistic: the uncorrected expectation and
standard error) and `zc` (about Donnelly's expectation, with Donnelly's
standard error `se_D`). `dist`, `NULL` unless `dist = TRUE`, then a
matrix with one row per point (input order) and one column per order.
Distances are in the unit of the coordinates.

[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) take the result
of `nnidx()` as `x`; [`print()`](https://rdrr.io/r/base/print.html)
returns it invisibly.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html): the mean k-th
neighbour distance and its expectation under complete spatial
randomness, by order, invisibly the data drawn.

## Details

With \\n\\ points in a rectangle of area \\A\\ and perimeter \\P\\,
\\\lambda = n / A\\, and \\\bar r_k\\ the mean \\k\\-th neighbour
distance, \$\$E(r_k) = \frac{c_k}{\sqrt\lambda}, \quad c_1 = \frac12,
\quad c\_{k+1} = c_k \frac{2k + 1}{2k}, \qquad \mathrm{sd}(r_k) =
\sqrt{\frac{k}{\pi\lambda} - E(r_k)^2}\$\$ (Thompson 1956), `ratio` is
\\\bar r_k / E(r_k)\\ (below 1: clustered, above 1: regular), and for
the first order \$\$E_D = \frac{0.5}{\sqrt\lambda} + \Big(0.0514 +
\frac{0.0412}{\sqrt n}\Big) \frac{P}{n}, \qquad \mathrm{se} =
\sqrt{\frac{4 - \pi}{4 \pi \lambda n}}, \qquad \mathrm{se}\_D =
\sqrt{0.0703 \frac{A}{n^2} + 0.037 \frac{P A^{1/2}}{n^{5/2}}},\$\$ \$\$z
= \frac{\bar r_1 - E(r_1)}{\mathrm{se}}, \qquad z_c = \frac{\bar r_1 -
E_D}{\mathrm{se}\_D}\$\$ (Clark and Evans 1954; Donnelly's 1978
edge-corrected mean and variance of \\\bar r_1\\ as given in Dixon 2006,
eqs 6 and 7, p. 2; checked against Dixon 2013, eqs. 3-5, p. 2, and the
example on p. 5). Dixon prints the coefficient of \\P / n^{3/2}\\ as
0.041; the code keeps 0.0412, the constant of `clarkevans()` in the
spatstat.explore package; the two expectations differ by \\2 \times
10^{-4} P / n^{3/2}\\, and both give Dixon's (2013) worked examples (630
trees in a 200 m by 50 m plot: \\E_D\\ 2.034 m, standard error 0.044 m;
91 cypress trees: 5.55 m and 0.33 m) to their printed digits. The Monte
Carlo p-values are \\(1 + \\\\\bar r^\* \le \bar r\\) / (1 + B)\\
against clustering and \\(1 + \\\\\bar r^\* \ge \bar r\\) / (1 + B)\\
against regularity, over the \\B\\ = `nsim` simulated patterns.
Notation: \\r\_{ik}\\ the distance from point \\i\\ to its \\k\\-th
nearest other point. Algorithm: a grid search of neighbours; simulated
patterns are uniform in `win` from `seed`. Assumptions: under the null,
a homogeneous Poisson process in the rectangle; a study area that is not
a rectangle biases the expectation.

## References

Clark, P. J. and Evans, F. C. (1954). Distance to nearest neighbor as a
measure of spatial relationships in populations. *Ecology*, 35(4),
445-453. [doi:10.2307/1931034](https://doi.org/10.2307/1931034)

Thompson, H. R. (1956). Distribution of distance to nth neighbour in a
population of randomly distributed individuals. *Ecology*, 37(2),
391-394. [doi:10.2307/1933159](https://doi.org/10.2307/1933159)

Donnelly, K. P. (1978). Simulations to determine the variance and edge
effect of total nearest-neighbour distance. In I. Hodder (ed.),
*Simulation Studies in Archaeology*, 91-95. Cambridge University Press,
Cambridge. Not read here; as cited in Dixon (2013, ref. 20) and Dixon
(2006, ref. 31).

Dixon, P. M. (2006). Nearest neighbor methods. In *Encyclopedia of
Environmetrics*. John Wiley & Sons (first published 2002).
[doi:10.1002/9780470057339.van007](https://doi.org/10.1002/9780470057339.van007)

Dixon, P. M. (2013). Nearest neighbor methods. In *Encyclopedia of
Environmetrics*, 2nd ed. John Wiley & Sons.
[doi:10.1002/9780470057339.van007.pub2](https://doi.org/10.1002/9780470057339.van007.pub2)

## Examples

``` r
set.seed(1)
x <- runif(200)
y <- runif(200)
nnidx(x, y, win = c(0, 1, 0, 1), kmax = 3, nsim = 99)
#> $order
#>   k       mean        exp    ratio pclu preg         sd
#> 1 1 0.03753432 0.03535534 1.061631 0.84 0.17 0.01848106
#> 2 2 0.05462585 0.05303301 1.030035 0.44 0.57 0.01925094
#> 3 3 0.06778844 0.06629126 1.022585 0.19 0.82 0.01949659
#> 
#> $ce
#>  donnelly     ratio         z        zc 
#> 0.0364416 1.0299854 1.6674068 0.7689973 
#> 
#> $dist
#> NULL
#> 
```
