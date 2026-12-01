# Search-circle hot-spot areas

Hot-spot areas from search circles (Block and Block 1995): circles of
radius `r` are centred on the nodes of an `nx` by `ny` grid spanning the
rectangle `win` (corners included), the points in each are counted, the
circles holding at least two points are ranked by count and the first
`top` are kept; kept circles that share a point are merged, repeatedly,
and a hot-spot area is the set of points in a merged group, kept if it
has at least `minpts`. Descriptions differ on the circle's radius and on
the grid; both are the caller's choice here.

## Usage

``` r
stacel(
  x,
  y = NULL,
  win,
  nx = 20,
  ny = 20,
  r,
  top = 25,
  minpts = 5,
  k = 1,
  c = 1,
  count = NULL
)

# S3 method for class 'stacel'
print(x, ...)

# S3 method for class 'stacel'
plot(x, pts = NULL, ..., main = NULL, col = NULL, pal = NULL)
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

  The rectangle the grid spans, `c(xmin, xmax, ymin, ymax)`; points may
  lie outside it.

- nx, ny:

  The numbers of grid nodes across and up: whole numbers from 2 to 10000
  (default 20 each).

- r:

  The search radius, positive, in the unit of the coordinates.

- top:

  The number of busiest circles kept: one whole number from 1 (more than
  the cells of the grid keeps them all). Default 25.

- minpts:

  The fewest points a hot-spot area keeps: a whole number from 2
  (default 5).

- k:

  The divisor offset: 0, 1 or 2; the total weight must exceed it
  (default 1).

- c:

  The multiplier of each cluster's standard deviational ellipse (see
  [`sdell()`](https://rootcoder007.github.io/crimlab/reference/sdell.md)).
  Default 1.

- count:

  `NULL` for points, or for zones: one whole count from 0 per zone, the
  points `x`, `y` being the zones' centroids. A zone is taken as `count`
  incidents at its centroid, which these hot-spot rules treat exactly as
  coincident points. Zones with count 0 get `NA`; the random-expectation
  threshold counts incidents, not zones.

- ...:

  Passed to
  [`ptmap()`](https://rootcoder007.github.io/crimlab/reference/ptmap.md)
  by [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and to
  [`print()`](https://rdrr.io/r/base/print.html) by
  [`print()`](https://rdrr.io/r/base/print.html).

- pts:

  `NULL`, or the points searched, drawn under the ellipses.

- main, col, pal:

  Title, colours and palette as in
  [plotm](https://rootcoder007.github.io/crimlab/reference/plotm.md),
  for `plot.stacel()`.

## Value

A list. `cl`, the hot-spot area of each point (zone) (a row of
`clusters`) or `NA`, in input order. `clusters`, a data frame with one
row per area, by size: `points`, `mx`, `my` (mean centre), `wx`, `wy`
(centre of minimum distance), `a`, `b` and `angle` (the standard
deviational ellipse of its points).

[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) take the result
of `stacel()` as `x`; [`print()`](https://rdrr.io/r/base/print.html)
returns it invisibly.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html): what
[`ptmap()`](https://rootcoder007.github.io/crimlab/reference/ptmap.md)
returns, invisibly: the ellipse and the mean centre of every hot-spot
area.

## Details

The grid nodes are \\g\_{ab} = (x\_{\min} + a (x\_{\max} -
x\_{\min})/(n_x - 1),\\ y\_{\min} + b (y\_{\max} - y\_{\min})/(n_y -
1))\\, \\a = 0, \dots, n_x - 1\\, \\b = 0, \dots, n_y - 1\\, numbered
\\q = a + n_x b\\, and the circle of node \\q\\ holds \\S_q = \\i :
\lVert p_i - g_q \rVert \le r\\\\ (with `count`, a zone counts its
`count`). Circles are ranked by \\\|S_q\|\\ decreasing (then \\q\\
increasing); the first \\\min(\mathrm{top}, \\\\q : \|S_q\| \ge 2\\)\\
are kept. Two kept circles are joined when they share a point, and the
joining is closed transitively (union-find): a hot-spot area is the
union of the \\S_q\\ of one connected group of circles. Areas of fewer
than `minpts` points are dropped, the rest numbered by decreasing size
(then the rank of their best circle). For each area, `mx`, `my` is the
mean centre, `wx`, `wy` the centre of minimum distance of
[`webpt()`](https://rootcoder007.github.io/crimlab/reference/webpt.md)
(tolerance \\10^{-12}\\, at most 1000 steps), and `a`, `b`, `angle` the
axes \\c\sqrt{\lambda_1}\\, \\c\sqrt{\lambda_2}\\ and orientation of the
eigen-decomposition of the covariance matrix of its points with divisor
\\m - k\\, as
[`sdell()`](https://rootcoder007.github.io/crimlab/reference/sdell.md)
computes it (`NA` when \\m \le k\\). Planar coordinates only. No
significance is attached to an area: the counts are not compared with
what complete spatial randomness would give. Notation as above.
Algorithm: \\O(n_x n_y n)\\ counts, one sort, union-find. Assumption:
planar coordinates; the areas depend on `r`, the grid and `top`.

## References

Block, R. L. and Block, C. R. (1995). Space, place and crime: hot spot
areas and hot places of liquor-related crime. In J. E. Eck and D.
Weisburd (eds.), *Crime and Place*, Crime Prevention Studies 4, 145-183.
Criminal Justice Press.

## Examples

``` r
set.seed(1)
x <- c(rnorm(30, 2, 0.2), runif(60, 0, 10))
y <- c(rnorm(30, 2, 0.2), runif(60, 0, 10))
stacel(x, y, win = c(0, 10, 0, 10), r = 0.75, top = 5, minpts = 5)$clusters
#>   points       mx       my       wx       wy         a         b     angle
#> 1     35 2.027899 2.025648 2.055272 2.024903 0.3233517 0.2532551 0.1950933
```
