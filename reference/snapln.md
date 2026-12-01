# Snap points to street segments and count them per segment

Joins each point (an incident) to the nearest line (a street segment of
a centreline file), with the distance to it and the place along it, and
counts the points of each line: the unit at which the law of crime
concentration is stated (Weisburd 2015). A point further than `maxd`
from every line is left unassigned.

## Usage

``` r
snapln(x, y = NULL, seg = NULL, maxd = Inf, lonlat = FALSE)
```

## Arguments

- x, y:

  The points: `x` and `y` numeric vectors, or `x` a matrix or data frame
  with columns named `x` and `y` (or `lon` and `lat`; an unnamed
  two-column matrix is read in that order) and `y` `NULL`.

- seg:

  The lines, in one of two forms: a data frame with a row per vertex, in
  order along each line, and columns `x`, `y` (or `lon`, `lat`) and `id`
  (the line's label; the lines are then in the sorted order of their
  labels), the form
  [`pinpl()`](https://rootcoder007.github.io/crimlab/reference/pinpl.md)
  takes for polygons; or a list with one two-column matrix of vertices
  per line, named by the lines' labels (numbered when unnamed; the lines
  are then in the order of the list). Required: the default `NULL` is
  refused.

- maxd:

  The greatest distance at which a point is assigned: one number from 0,
  `Inf` (the default) for no limit.

- lonlat:

  `FALSE` (planar coordinates) or `TRUE` (longitude and latitude in
  degrees). Default `FALSE`.

## Value

A list of class `snapln`: `pts`, a data frame with a row per point in
input order (`seg` the label of its line, `NA` beyond `maxd`; `dist`;
`pos`; `ties`; `fx` and `fy`, the foot on the line, in the planar
coordinates); `cnt`, a data frame with a row per line (`id`, `len` its
length, `n` its points and `rate`, the points per unit of length, `NA`
for a line of no length); `conc`, a named vector (`segs`, `n` the points
assigned, `half`, `quarter`, `zero`); `ties`, the points with more than
one nearest line; `out`, the points beyond `maxd`; and `miss`.

## Details

A line is a polyline of two or more vertices; its pieces are the
straight stretches between consecutive vertices. For a point \\p\\ and a
piece from \\a\\ to \\b\\, \$\$u = \min\Big(1, \max\Big(0, \frac{(p - a)
\cdot (b - a)}{\|b - a\|^2}\Big)\Big), \qquad q = a + u (b - a), \qquad
d = \|p - q\|,\$\$ (\\u = 0\\ for a piece of no length), and the point
goes to the line holding the piece of least \\d\\; `pos` is the length
of the line up to the foot \\q\\ over the length of the line. Ties:
distances within \\10^{-9}\\ of the least, relative to it, count as
equal, and the point goes to the first of the tied lines in the order of
`cnt` (and to its first tied piece); `ties` holds the number of lines
tied for each point, more than 1 for a point at an intersection or
geocoded to one, whose segment is then arbitrary.

The pieces are indexed on a uniform grid of about as many cells as there
are pieces, and each point looks through the cells around it in growing
squares until nothing unseen can be nearer than what it has found, which
is exact. For points and lines spread over the same extent the work
grows in proportion to the points plus the pieces (50,000 points on
50,000 segments take seconds); the worst case, every point far from
every line or every piece spanning the whole extent, is the product of
the two. A point more than 32 cells from its nearest line is compared
with every piece.

Coordinates are planar, in one unit (metres, say), and `dist`, `len` and
`maxd` are in that unit. With `lonlat = TRUE` the coordinates are
longitude and latitude in degrees and are projected by
[`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
about the centre of the lines' vertices, so that lengths are in metres
(right to 3.1e-5 relative within 100 km of the centre); columns named
`lon` and `lat` without `lonlat = TRUE` are refused, as degrees are not
a distance.

`conc` reports the concentration of the snapped points: `half` (and
`quarter`) is the smallest share of the lines that holds at least half
(a quarter) of them, the measure of Weisburd (2015), and `zero` the
share of lines without a point. `cconc(r$cnt$n)` gives the Gini
coefficient, the Lorenz curve and the comparison with chance, which
matters when there are fewer points than lines (Bernasco and Steenbeek
2017).

Notation: points \\p_i\\, lines \\\ell\\ with pieces \\(a, b)\\,
\\\|\cdot\|\\ the Euclidean norm; `rate` \\= n\_\ell /
\mathrm{len}\_\ell\\. Assumptions: a point belongs to the street segment
nearest to its recorded location (geocoding to the segment, not to a
building set back from it), and the centreline file covers the area;
counts per unit length assume events spread along a line.

Missing values: a point with a missing coordinate gets `NA` in every
column and is counted in `miss`; a missing coordinate or label in `seg`
is refused.

Errors: `x` and `y` not coordinates of one length; `seg` not a data
frame of `x`, `y` and `id` or a list of two-column matrices; a line with
fewer than two vertices; a coordinate of `seg` missing or not finite;
`maxd` not a number from 0; `lonlat` not `TRUE` or `FALSE`.

## References

Weisburd, D. (2015). The law of crime concentration and the criminology
of place. *Criminology*, 53(2), 133-157.
[doi:10.1111/1745-9125.12070](https://doi.org/10.1111/1745-9125.12070)

Weisburd, D., Bushway, S., Lum, C. and Yang, S.-M. (2004). Trajectories
of crime at places: a longitudinal study of street segments in the city
of Seattle. *Criminology*, 42(2), 283-322.
[doi:10.1111/j.1745-9125.2004.tb00521.x](https://doi.org/10.1111/j.1745-9125.2004.tb00521.x)

Bernasco, W. and Steenbeek, W. (2017). More places than crimes:
implications for evaluating the law of crime concentration at place.
*Journal of Quantitative Criminology*, 33(3), 451-467.
[doi:10.1007/s10940-016-9324-7](https://doi.org/10.1007/s10940-016-9324-7)

## See also

[`cconc()`](https://rootcoder007.github.io/crimlab/reference/cconc.md)
for the concentration of the counts,
[`pinpl()`](https://rootcoder007.github.io/crimlab/reference/pinpl.md)
for points in polygons,
[`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
for the projection.

## Examples

``` r
seg <- data.frame(id = c("s1", "s1", "s2", "s2"), x = c(0, 10, 10, 10),
                  y = c(0, 0, 0, 8))
r <- snapln(c(3, 9, 12, 5), c(2, 1, 4, -1), seg = seg)
r$pts
#>   seg dist pos ties fx fy
#> 1  s1    2 0.3    1  3  0
#> 2  s1    1 0.9    2  9  0
#> 3  s2    2 0.5    1 10  4
#> 4  s1    1 0.5    1  5  0
r$cnt
#>   id len n  rate
#> 1 s1  10 3 0.300
#> 2 s2   8 1 0.125
# the same lines as a list of matrices, and a cut-off
ln <- list(s1 = cbind(c(0, 10), c(0, 0)), s2 = cbind(c(10, 10), c(0, 8)))
snapln(cbind(c(3, 30), c(2, 2)), seg = ln, maxd = 5)$pts
#>    seg dist pos ties fx fy
#> 1   s1    2 0.3    1  3  0
#> 2 <NA>   20  NA   NA NA NA
```
