# Sample points, by local density or uniformly

Draws `size` of the points without replacement. With `dens = TRUE` each
draw picks a point with probability proportional to its local density
`sum_j exp(-(d_ij / b)^2)`, `b` the median distance between points
(great-circle distance for EPSG:4326), so that dense areas are sampled
more; otherwise every point is equally likely.

## Usage

``` r
spsamp(x, size, dens = TRUE, seed = NULL)
```

## Arguments

- x:

  A
  [`spobj()`](https://rootcoder007.github.io/crimlab/reference/spobj.md)
  object.

- size:

  The number of points: one whole number from 0 to the number of points.

- dens:

  `TRUE` to sample by local density. Default `TRUE`.

- seed:

  `NULL` (a seed drawn from R's generator, so that
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes the draws) or
  one whole number from 0.

## Value

An integer vector of row numbers, with the attribute `prob`, the
probability of each point at the first draw.

## Details

With \\d\_{ij}\\ the distance between points \\i\\ and \\j\\ (Euclidean
in the units of the coordinates; for EPSG:4326 the haversine distance on
a sphere of radius 6371008.8 m) and \\b\\ the median of the positive
\\d\_{ij}\\, the density weight and its normalised form are \$\$w_i =
\sum\_{j=1}^{n} \exp\\-(d\_{ij}/b)^2\\, \qquad p_i = \frac{w_i}{\sum_k
w_k},\$\$ the sum including \\j = i\\ (a term 1); `dens = FALSE` gives
\\p_i = 1/n\\. The draws are sequential without replacement: at draw
\\r\\, unit \\i\\ not yet drawn is chosen with probability \\p_i /
\sum\_{k \in U_r} p_k\\, \\U_r\\ the units left (successive sampling).
The attribute `prob` is \\p\\, the probability at the first draw only:
the inclusion probabilities of a sample of `size` \> 1 are not
proportional to \\p\\ and are not computed, so the sample is not a
probability-proportional-to-size design with known inclusion
probabilities. The draws come from the package's own generator seeded by
`seed`; they are the same on every platform for the same seed, and R's
random number state is used only to draw a seed when `seed` is `NULL`.
Points that all coincide (no positive distance) are refused; \\O(n^2)\\
time and memory. This is a heuristic of this package that combines a
Gaussian kernel density with sequential unequal-probability sampling; no
source defining this rule was found, and none is cited for it.

## Setting and notation

Points \\i = 1, \dots, n\\, distances \\d\_{ij}\\, \\b\\, \\w_i\\,
\\p_i\\ and the units left \\U_r\\ as above.

## Algorithm

The \\n\\ by \\n\\ distances (\\O(n^2)\\), the weights, then `size`
sequential draws, each from one uniform of the package's generator.

## Assumptions

None for the draw; the weights are a heuristic for density, with the
median distance as a fixed bandwidth, and the sample is not a design
with known inclusion probabilities (see above).

## See also

Other geostatistics:
[`bkrig()`](https://rootcoder007.github.io/crimlab/reference/bkrig.md),
[`crsof()`](https://rootcoder007.github.io/crimlab/reference/crsof.md),
[`krigcv()`](https://rootcoder007.github.io/crimlab/reference/krigcv.md),
[`lfspec()`](https://rootcoder007.github.io/crimlab/reference/lfspec.md),
[`okrge()`](https://rootcoder007.github.io/crimlab/reference/okrge.md),
[`sglmx()`](https://rootcoder007.github.io/crimlab/reference/sglmx.md),
[`smixm()`](https://rootcoder007.github.io/crimlab/reference/smixm.md),
[`spobj()`](https://rootcoder007.github.io/crimlab/reference/spobj.md),
[`spxy()`](https://rootcoder007.github.io/crimlab/reference/spxy.md),
[`trsurf()`](https://rootcoder007.github.io/crimlab/reference/trsurf.md),
[`vgemp()`](https://rootcoder007.github.io/crimlab/reference/vgemp.md),
[`vgfit()`](https://rootcoder007.github.io/crimlab/reference/vgfit.md)

## Examples

``` r
s <- spobj(expand.grid(lon = 1:5, lat = 1:5))
spsamp(s, 5, seed = 1)
#> [1]  8 20 10  6 18
#> attr(,"prob")
#>  [1] 0.02813274 0.03613227 0.03913468 0.03613227 0.02813274 0.03614678
#>  [7] 0.04642113 0.05027751 0.04642113 0.03614678 0.03916871 0.05029579
#> [13] 0.05447252 0.05029579 0.03916871 0.03618351 0.04645522 0.05031121
#> [19] 0.04645522 0.03618351 0.02818869 0.03618420 0.03918600 0.03618420
#> [25] 0.02818869
```
