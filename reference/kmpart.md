# K-means partition of points

Partitions the points into `k` groups by Lloyd's iterations: each point
joins its nearest centre (the lowest-numbered on ties), then each centre
moves to its points' mean (`upd = "mean"`, K-means, minimising the
within-group sum of squares) or to their centre of minimum distance
(`upd = "weber"`, a spatial K-medians minimising the sum of distances),
until no point changes group or after `maxit` moves. An emptied group
keeps its centre. The result depends on the start: k-means++ seeding
(Arthur and Vassilvitskii 2007), the centres of the busiest grid cells
at least a given distance apart, or centres given.

## Usage

``` r
kmpart(
  x,
  y = NULL,
  k,
  init = "pp",
  cell = NULL,
  upd = "mean",
  maxit = 100,
  seed = NULL,
  count = NULL,
  lonlat = FALSE
)

# S3 method for class 'kmpart'
print(x, ...)

# S3 method for class 'kmpart'
plot(x, pts = NULL, ..., main = NULL, col = NULL, pal = NULL)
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

- k:

  The number of groups: one whole number from 1 to the number of points.

- init:

  The start: `"pp"` (k-means++, drawn from `seed`), `"cells"` (square
  cells of side `cell[1]` from the lower-left corner of the points'
  bounding box, taken by decreasing count, a cell's centre becoming a
  seed when it is at least `cell[2]` from every earlier one), or the `k`
  starting centres as a matrix or data frame of coordinates (degrees
  when `lonlat = TRUE`). Default `"pp"`.

- cell:

  For `init = "cells"`: `c(side, separation)`, the side positive and the
  separation from 0, in the unit of the coordinates; otherwise not used
  (default `NULL`).

- upd:

  The centre update: `"mean"` or `"weber"` (default `"mean"`).

- maxit:

  The largest number of iterations: one whole number from 0 (default
  100).

- seed:

  `NULL` to draw the simulations' seed from R's generator (so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes them), or one
  whole number from 0.

- count:

  `NULL` for points, or for zones: one whole count from 0 per zone, the
  points `x`, `y` being the zones' centroids. A zone is taken as `count`
  incidents at its centroid, which these hot-spot rules treat exactly as
  coincident points. Zones with count 0 get `NA`.

- lonlat:

  `FALSE` (the default) when `x` and `y` are planar coordinates in one
  length unit; `TRUE` when they are longitude and latitude in degrees,
  which are then projected to metres by
  [`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
  about their own centre, and centres are returned in degrees. It is
  never guessed.

- ...:

  Passed to
  [`ptmap()`](https://rootcoder007.github.io/crimlab/reference/ptmap.md)
  by [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and to
  [`print()`](https://rdrr.io/r/base/print.html) by
  [`print()`](https://rdrr.io/r/base/print.html).

- pts:

  `NULL`, or the points that were grouped, drawn in the colour of their
  group.

- main, col, pal:

  Title, colours and palette as in
  [plotm](https://rootcoder007.github.io/crimlab/reference/plotm.md),
  for `plot.kmpart()`.

## Value

A list. `cl`, the group of each point (1 to `k`, input order). `cen`, a
data frame with one row per group: `x`, `y` (its centre, in degrees when
`lonlat = TRUE`), `n` (points), `ss` (sum of squared distances to the
centre) and `sd` (sum of distances). `fit`, a named vector: `ss` and
`sd` (totals), `iter` (moves made) and `conv` (1 if no point changed
group at the end).

[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) take the result
of `kmpart()` as `x`; [`print()`](https://rdrr.io/r/base/print.html)
returns it invisibly.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html): what
[`ptmap()`](https://rootcoder007.github.io/crimlab/reference/ptmap.md)
returns, invisibly: the points by group and the group centres.

## Details

**Objective.** For points \\p_i\\ (with `count`, zone centroids repeated
`count` times) and centres \\c_1, \dots, c_k\\, `upd = "mean"` decreases
\\\sum_i \min_j \lVert p_i - c_j \rVert^2\\ and `upd = "weber"`
decreases \\\sum_i \min_j \lVert p_i - c_j \rVert\\, each to a local
minimum.

**Iteration.** Each round assigns \\g_i = \arg\min_j \lVert p_i - c_j
\rVert^2\\ (the lowest \\j\\ on ties); if no \\g_i\\ changed the run has
converged (`conv = 1`); otherwise, unless `maxit` updates have been
made, every non-empty group's centre becomes \$\$c_j =
\frac{1}{n_j}\sum\_{g_i = j} p_i \quad\text{or}\quad c_j = \arg\min_c
\sum\_{g_i = j} \lVert p_i - c \rVert,\$\$ the second by
[`webpt()`](https://rootcoder007.github.io/crimlab/reference/webpt.md)'s
iteration (tolerance \\10^{-12}\\ relative to the group's root mean
squared spread, at most 1000 steps). `iter` counts the updates;
`maxit = 0` assigns the points to the starting centres only.

**Starts.** k-means++: the first centre is a point drawn uniformly, each
next a point drawn with probability \\D(p_i)^2 / \sum_l D(p_l)^2\\,
\\D\\ the distance to the nearest centre chosen (fewer than \\k\\
distinct points are refused), from the package's own generator seeded by
`seed`. `"cells"`: cell \\(a, b)\\ holds the points with \\\lfloor (x -
x\_{\min})/s \rfloor = a\\ and \\\lfloor (y - y\_{\min})/s \rfloor =
b\\; cells are taken by decreasing count (then cell number, \\x\\
fastest), a cell's centre becoming a seed when it is at least the
separation from every earlier seed; fewer than \\k\\ seeds is an error.
The summaries `ss` and `sd` are taken about the final centres. With
`lonlat = TRUE` everything is computed on the
[`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
projection and the centres are returned in degrees. The result is not
compared with [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html),
whose Hartigan-Wong default moves points one at a time and can reach
other optima; `kmeans(algorithm = "Lloyd")` from the same centres takes
the same steps. Notation: points \\p_i\\, groups \\g_i \in \\1, \dots,
k\\\\, centres \\c_j\\. Assumptions: the groups are a partition by
distance, not estimates of populations; the optimum is local (the result
depends on the start), and planar coordinates are assumed.

**The `"cells"` start and CrimeStat.** The K-means routine of CrimeStat
IV (Levine 2013, chapter 8, pp. 8.20-8.23 and endnote i, pp. 8.40-8.41)
seeds from a 100 by 100 grid over the points' bounding box: the cells
are taken by decreasing count, and a cell's centroid becomes a seed when
it is at least the separation \\t \cdot 0.5 \sqrt{A / N}\\ from every
earlier seed (\\A\\ the area of the region, \\N\\ the points, \\t\\
2.358 in the formula and 4 by default in the routine); then points go to
the nearest seed and each seed moves to its cluster's centre of minimum
distance until no point changes cluster; when fewer than \\K\\ seeds are
separated enough, CrimeStat keeps the ones found. `init = "cells"`
extends that rule: the cells are squares of side `cell[1]` from the
lower-left corner of the bounding box instead of the 100 by 100 grid,
the separation is `cell[2]` as given instead of the formula, ties in
count go to the lower cell number (row by row from the lower left), and
fewer than `k` seeds is an error. With `upd = "weber"`, a square
bounding box, `cell[1]` its side over 100 and `cell[2]` = \\t \cdot 0.5
\sqrt{A/N}\\, the result is CrimeStat's rule as the manual states it
(except that a point on a cell's upper edge, the points at the maximum
among them, falls in the next cell here, a 101st column or row; the
manual does not say how it bins them). It is a seeding heuristic like
the others Celebi, Kingravi and Vela (2013) compare, not one of them.

**The `"pp"` start** is k-means++ (Arthur and Vassilvitskii 2007): the
first centre one of the points drawn uniformly, each next one a point
drawn with probability proportional to its squared distance \\D(x)^2\\
to the nearest centre chosen so far.

## References

Lloyd, S. (1982). Least squares quantization in PCM. *IEEE Transactions
on Information Theory*, 28(2), 129-137.
[doi:10.1109/TIT.1982.1056489](https://doi.org/10.1109/TIT.1982.1056489)

Arthur, D. and Vassilvitskii, S. (2007). k-means++: the advantages of
careful seeding. *Proceedings of the Eighteenth Annual ACM-SIAM
Symposium on Discrete Algorithms*, 1027-1035.

Celebi, M. E., Kingravi, H. A. and Vela, P. A. (2013). A comparative
study of efficient initialization methods for the k-means clustering
algorithm. *Expert Systems with Applications*, 40(1), 200-210.
[doi:10.1016/j.eswa.2012.07.021](https://doi.org/10.1016/j.eswa.2012.07.021)

Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the
Analysis of Crime Incident Locations* (version 4.0). NCJ 242960. Ned
Levine & Associates, Houston, TX, and the National Institute of Justice,
Washington, DC.

## Examples

``` r
set.seed(1)
x <- c(rnorm(30, 0), rnorm(30, 5))
y <- c(rnorm(30, 0), rnorm(30, 5))
kmpart(x, y, k = 2, seed = 1)$cen
#>            x        y  n       ss       sd
#> 1 5.13277458 5.113333 30 40.91834 31.93770
#> 2 0.08245817 0.110278 30 51.51169 33.83318
```
