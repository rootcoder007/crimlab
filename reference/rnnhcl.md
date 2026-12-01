# Risk-adjusted nearest-neighbour hierarchical clustering

Nearest-neighbour clustering (as
[`nnhclu()`](https://rootcoder007.github.io/crimlab/reference/nnhclu.md),
first order) with the threshold distance adjusted for a baseline
population at risk, so that incidents dense only because people are
dense there are not called a cluster. In
[`nnhclu()`](https://rootcoder007.github.io/crimlab/reference/nnhclu.md)
the threshold is the mean nearest-neighbour distance under complete
spatial randomness plus `z` standard errors, \\0.5 \sqrt{A / n} + z
\sqrt{(4 - \pi) A / (4 \pi)} / n\\, which is \\f / \sqrt\lambda\\ with
\\\lambda = n / A\\ and \\f = 0.5 + z \sqrt{(4 - \pi) / (4 \pi n)}\\.
Here the uniform intensity is replaced by the intensity the \\n\\
incidents would have if they followed the baseline: \$\$\lambda_i =
\frac{n\\ b(p_i)}{B}, \qquad b(p) = \sum_q \frac{s_q}{2 \pi h^2}
\exp\Big(-\frac{\\p - q\\^2}{2 h^2}\Big),\$\$ the normal-kernel density
of the baseline units \\q\\ with sizes \\s_q\\ (`bw`) and total \\B\\,
and two incidents \\i\\ and \\j\\ are linked when \$\$\\p_i - p_j\\ \<
\frac{f}{\sqrt{(\lambda_i + \lambda_j) / 2}}\$\$ (always, when both
intensities are 0: far from every baseline unit any pair counts as
close). Taking the mean of the two intensities is this function's
reading of "the threshold at the pair's baseline density" (the published
description does not say how the two ends combine); a uniform baseline
gives back
[`nnhclu()`](https://rootcoder007.github.io/crimlab/reference/nnhclu.md)'s
threshold. Grouping is
[`nnhclu()`](https://rootcoder007.github.io/crimlab/reference/nnhclu.md)'s
first order; higher orders are not formed.

## Usage

``` r
rnnhcl(
  x,
  y = NULL,
  base,
  bw = NULL,
  h,
  p = 0.5,
  minpts = 10,
  k = 1,
  c = 1,
  lonlat = FALSE
)
```

## Arguments

- x, y:

  The points: `x` and `y` numeric vectors of equal length; or `x` a
  matrix or data frame with columns named `x` and `y` (or `X` and `Y`,
  as `sf::st_coordinates()` names them, or `lon` and `lat` with
  `lonlat = TRUE`) and `y` `NULL`; or `x` an sf or sfc object of POINT
  geometries, whose coordinate reference system must agree with
  `lonlat`. An unnamed two-column matrix is read as `x` then `y`; other
  columns are never taken by position. Vectors given separately (`x`,
  `y`, and `w` or `t` where a function takes them) are matched by name
  when every one is named and no name repeats, as elsewhere in the
  package; otherwise by position. No missing or infinite values.

- base:

  The baseline units: coordinates as for `x` (zone centroids, or
  points), in the same system as `x` (degrees when `lonlat = TRUE`).

- bw:

  `NULL` for size 1 each, or the baseline sizes (populations), numbers
  from 0 with a positive sum.

- h:

  The bandwidth of the baseline's normal kernel, positive, in the unit
  of the coordinates (metres when `lonlat = TRUE`).

- p:

  The one-tailed probability that a pair is as close by chance: one
  number strictly between 0 and 1 (default 0.5).

- minpts:

  The fewest points a cluster keeps: a whole number from 2 (default 10).

- k:

  The divisor offset: 0, 1 or 2; the total weight must exceed it
  (default 1).

- c:

  The multiplier of each cluster's standard deviational ellipse (see
  [`sdell()`](https://rootcoder007.github.io/crimlab/reference/sdell.md)).
  Default 1.

- lonlat:

  `FALSE` (the default) when `x` and `y` are planar coordinates in one
  length unit; `TRUE` when they are longitude and latitude in degrees,
  which are then projected to metres by
  [`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
  about their own centre, and centres are returned in degrees. It is
  never guessed.

## Value

A list: `cl`, each point's cluster (a row of `clusters`) or `NA`;
`clusters`, a data frame of `points`, `mx`, `my`, `wx`, `wy`, `a`, `b`
and `angle` as in
[`nnhclu()`](https://rootcoder007.github.io/crimlab/reference/nnhclu.md);
`thr`, each point's own threshold `f / sqrt(lambda_i)`.

## Details

**Notation.** Incident locations \\p_i\\, \\i = 1, \dots, n\\; baseline
locations \\q\\ with sizes \\s_q \ge 0\\ (`bw`, 1 each when `NULL`) and
\\B = \sum_q s_q\\; \\h\\ the kernel bandwidth; \\z = \Phi^{-1}(p)\\ for
the argument `p` (so the default 0.5 gives \\z = 0\\, the threshold at
the expected mean distance).

**Algorithm.** (1) \\\lambda_i\\ by the kernel sum above for every
incident, and `thr` \\= f / \sqrt{\lambda_i}\\ (`Inf` when \\\lambda_i =
0\\). (2) Each unit's number of links, by a scan of all \\n(n-1)/2\\
pairs with the rule above. (3) The units are taken in decreasing number
of links (ties by row); each one with at least one link and not yet in a
group starts a group and takes every unit linked to it that is not yet
in a group (one pass, not a transitive closure). (4) Groups of at least
`minpts` units are kept and numbered by decreasing size (ties by the
order they were started); their centres, centres of minimum distance and
ellipses are those of
[`nnhclu()`](https://rootcoder007.github.io/crimlab/reference/nnhclu.md)
with `k` and `c`. Cost \\O(n^2 + n\\ m)\\ for \\m\\ baseline units.

**Assumptions.** The threshold is calibrated to the nearest-neighbour
distance of a Poisson process of intensity \\\lambda_i\\ without edge
correction (Clark and Evans 1954); the baseline must be in the same
coordinates as `x`, and the result depends on `h` as much as on the
incidents. No significance is attached to a cluster. `bw` with a zero
sum, a negative size, a non-positive `h`, and a `p` that makes \\f \le
0\\ are refused.

## References

Johnson, S. C. (1967). Hierarchical clustering schemes. *Psychometrika*,
32(3), 241-254.
[doi:10.1007/BF02289588](https://doi.org/10.1007/BF02289588)

Clark, P. J. and Evans, F. C. (1954). Distance to nearest neighbor as a
measure of spatial relationships in populations. *Ecology*, 35(4),
445-453. [doi:10.2307/1931034](https://doi.org/10.2307/1931034)

## Examples

``` r
set.seed(1)
town <- cbind(x = rnorm(400, 0, 1), y = rnorm(400, 0, 1))
inc <- rbind(town[1:60, ], cbind(x = rnorm(15, 3, 0.1),
                                 y = rnorm(15, 3, 0.1)))
r <- rnnhcl(inc, base = town, h = 0.5, minpts = 5)
r$clusters
#>   points       mx      my      wx       wy         a         b    angle
#> 1     15 2.973022 3.00705 2.97886 3.000247 0.1228748 0.1070088 1.886728
```
