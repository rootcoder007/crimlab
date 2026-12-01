# Drawing geometry of a surface seen in perspective

Computes, in the package's C++ core, everything needed to draw the
surface \\z(x, y)\\ given on a grid as a perspective view with the
contour lines of \\z\\ on the floor of the box below it, the way the
surface figures of Groenen, Heiser and Meulman (1999) and Van Deun and
Groenen (2005) are drawn. Every binding (R, the command line, Python)
draws these same polygons, segments and labels;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of the result
draws them in R.

## Usage

``` r
srf3d(
  x,
  y,
  z,
  z2 = NULL,
  theta = -30,
  phi = 25,
  shade = TRUE,
  ltheta = -60,
  lphi = 20,
  expand = 0.6,
  levels = NULL,
  nlev = 10,
  floor = 0.5,
  px = NULL,
  py = NULL,
  zlim = NULL,
  grid = FALSE,
  box = TRUE
)
```

## Arguments

- x, y:

  Increasing grid values (at least two each).

- z:

  A `length(x)` by `length(y)` matrix, `z[i, j]` the height at
  `(x[i], y[j])`; `NA` cells are left out.

- z2:

  `NULL` (the default: one surface) or a second surface over the same
  grid, drawn with the first in one back-to-front order (a majoriser
  over a loss).

- theta, phi:

  Viewing angles in degrees: the turn about the vertical axis and the
  elevation above the floor (0 to 90). Defaults -30 and 25.

- shade:

  `TRUE` for grey facets lit from `ltheta`, `lphi`; `FALSE` for a white
  wireframe (default `TRUE`).

- ltheta, lphi:

  The light, in degrees, turned and raised from the direction of the
  viewer (defaults -60 and 20).

- expand:

  The height of the box relative to its width (default 0.6).

- levels:

  `NULL` (the default: about `nlev` round levels) or the contour levels
  for the floor.

- nlev:

  About how many round contour levels when `levels` is `NULL` (default
  10).

- floor:

  How far the floor lies below the lowest value, as a fraction of the
  range of the values (0: at the lowest value). Default 0.5.

- px, py:

  `NULL` (the default: none) or points marked on the floor (as stars).

- zlim:

  `NULL` (the default: the range of `z` and `z2`, nothing cut) or the
  range of heights of the box; cells with a corner outside it are left
  out (the surface is cut at the box).

- grid:

  `TRUE` for dotted grid lines on the back walls and floor (default
  `FALSE`).

- box:

  `TRUE` for the whole box; `FALSE` for the floor and the three far
  vertical edges (the look of Groenen, Heiser and Meulman 1999). Default
  `TRUE`.

## Value

A list of class `srf3d`: `fx`, `fy` (four page corners per facet, back
to front), `fs` (grey level per facet), `fk` (1 or 2: the surface),
`bx`, `by` (12 box edges, two points each), `bf` (1 for an edge drawn
over the surface), `gx`, `gy` (grid segments), `tx`, `ty` (tick
segments), `lx`, `ly`, `lab`, `lanc` (tick labels and their anchor: 0
left, 1 centre, 2 right), `ttx`, `tty` (places of the x, y and z
titles), `cx`, `cy`, `cl` (contour segments in data coordinates and
their level), `ux`, `uy` (the same on the floor, on the page), `mx`,
`my` (the marked points on the page) and `lim` (the page extent).

## Details

**Projection.** With \\(u, v, w)\\ the box coordinates, \\u = 2(x -
x\_{\min})/(x\_{\max} - x\_{\min}) - 1\\, \\v\\ likewise from \\y\\ and
\\w = e (2(z - z_0)/(z_1 - z_0) - 1)\\ (\\e\\ = `expand`, \\z_0\\ the
floor, \\z_1\\ the top), the page coordinates are, for \\\theta,
\varphi\\ the angles, \$\$a = u\cos\theta - v\sin\theta,\quad b =
u\sin\theta + v\cos\theta, \quad s_x = a,\quad s_y = w\cos\varphi +
b\sin\varphi\$\$ (an orthographic view) and the depth is \\\delta =
-b\cos\varphi + w\sin\varphi\\, larger nearer the viewer.

**Hidden surfaces.** The grid cells are drawn as quadrilaterals in
increasing order of the mean depth of their corners (the painter's
algorithm), after the floor contours and the back edges of the box and
before the three edges at the nearest top corner, so that the surface
hides what lies behind it. Exact for a surface over a grid seen from
\\\varphi \> 0\\ with cells small against its curvature; two surfaces
(`z2`) that cross are sorted cell by cell, which can misorder cells near
the crossing.

**Shading.** With \\n\\ the normal of a cell (the cross product of its
diagonals) and \\\ell\\ the unit light vector, the grey level is \\0.2 +
0.8\\\|n^\top\ell\|/\lVert n\rVert\\ (1 = white; Lambert's cosine law
with an ambient fifth; the absolute cosine lights both sides of the
surface).

**Contours.** Marching squares on each cell: the crossings of a level on
the four edges by linear interpolation; at a saddle (four crossings) the
pairs are joined by the side of the mean of the four corners. The levels
are `levels` or about `nlev` values at 1, 2 or 5 times a power of 10
within the range of `z`.

## References

Groenen, P. J. F., Heiser, W. J. and Meulman, J. J. (1999). Global
optimization in least-squares multidimensional scaling by distance
smoothing. Journal of Classification, 16(2), 225-254.
[doi:10.1007/s003579900055](https://doi.org/10.1007/s003579900055)

Van Deun, K. and Groenen, P. J. F. (2005). Majorization algorithms for
inspecting circles, ellipses, squares, rectangles, and rhombi.
Operations Research, 53(6), 957-967.
[doi:10.1287/opre.1050.0253](https://doi.org/10.1287/opre.1050.0253)

## See also

[`smxsrf()`](https://rootcoder007.github.io/crimlab/reference/smxsrf.md),
[`shpsrf()`](https://rootcoder007.github.io/crimlab/reference/shpsrf.md),
[`plot.srf3d()`](https://rootcoder007.github.io/crimlab/reference/plot.srf3d.md)

## Examples

``` r
g <- seq(-2, 2, length.out = 21)
s <- srf3d(g, g, outer(g, g, function(a, b) a^2 + b^2))
length(s$fs)
#> [1] 400
```
