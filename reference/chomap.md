# Choropleth maps in base graphics

`chomap()` shades each area of a map by the class of its value, with no
spatial package: an area is a matrix of coordinates. The class breaks,
the class of each value and the bounding box are computed by the
compiled kernel; R only draws. Areas are drawn with
[`polypath()`](https://rdrr.io/r/graphics/polypath.html), so a ring
inside another is a hole.

## Usage

``` r
chomap(
  polys,
  v,
  brk = 5,
  mthd = "quantile",
  ...,
  main = NULL,
  col = NULL,
  pal = NULL
)
```

## Arguments

- polys:

  A list of areas, each a numeric matrix of two columns (x and y) with
  at least three points; the rings of one area are separated by a row of
  `NA` (rows of `NA` at the start or end are ignored). Names, when
  given, label the areas.

- v:

  Numbers, one per area.

- brk:

  The number of classes (a whole number from 1 to 9), or the breaks
  themselves (increasing numbers covering the finite values of `v`).
  Default 5.

- mthd:

  How a number of classes is cut: `"quantile"` (the default) or
  `"equal"`.

- ...:

  Passed to
  [`graphics::plot.window()`](https://rdrr.io/r/graphics/plot.window.html).

- main:

  `NULL` (a default title) or one string.

- col:

  `NULL` (the palette) or colours, recycled over the classes.

- pal:

  `NULL` (`"sequential"`) or a palette name for
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

## Value

Invisibly, a list: `areas`, a data frame with `area` (the label or the
position of each area), `v`, `cls` (its class from 1, `NA` when
unshaded) and `col` (its fill, `NA` when unshaded); `breaks`; and
`bbox`, the box drawn (`xmin`, `xmax`, `ymin`, `ymax`).

## Details

With `brk` a number of classes, `mthd = "quantile"` puts the breaks at
R's type-7 quantiles of the finite values (so the classes hold about
equal counts; breaks that repeat are merged, which leaves fewer classes)
and `mthd = "equal"` cuts their range into classes of equal width, as
`seq(min, max, length.out =` `brk + 1)`. A value falls in the class
whose interval holds it, intervals closed on the left and the last
closed on both sides, as `findInterval(v, breaks,`
`rightmost.closed = TRUE,` `all.inside = TRUE)` gives. When every finite
value is the same, the one class runs from 0.5 below it to 0.5 above.
Values that are missing or not finite are left unshaded.

In symbols, with \\K\\ the number of classes, \\m\\ the number of finite
values and \\v\_{(1)} \le \dots \le v\_{(m)}\\ those values sorted, the
equal-width breaks are \$\$b_k = v\_{(1)} + k \frac{v\_{(m)} -
v\_{(1)}}{K}, \quad k = 0, \dots, K,\$\$ and the quantile breaks are
\\b_k = Q(k / K)\\, with the type-7 sample quantile of Hyndman and Fan
(1996) \$\$Q(p) = v\_{(j)} + (h - j)\\(v\_{(j+1)} - v\_{(j)}), \quad h =
(m - 1)p + 1, \quad j = \lfloor h \rfloor.\$\$ Quantile classes suit
skewed counts and rates (each shade covers about as many areas);
equal-width classes keep the scale of the values, so one extreme area
can leave most others in the lowest class. A shade describes a value,
not the people of the area: a dark area is not a finding about anyone
who lives in it.

The colours are a sequential ramp (light for low classes, dark for
high), so the order of the classes reads in grey print too.

## Setting and notation

Areas \\a = 1, \dots, A\\ with values \\v_a\\; \\K\\ the classes, \\b_0
\< \dots \< b_K\\ the breaks, \\m\\ the finite values, \\v\_{(j)}\\
their order statistics, \\Q(p)\\ the type-7 quantile.

## Algorithm

The breaks and classes in closed form (a sort for the quantiles), the
bounding box over every vertex; then the drawing.

## Assumptions

None: the classes describe the values. Comparing shades between areas
assumes their values are on one scale (rates, not counts of areas of
different populations).

## References

Hyndman, R. J. and Fan, Y. (1996). Sample quantiles in statistical
packages. *The American Statistician*, 50(4), 361-365.
[doi:10.1080/00031305.1996.10473566](https://doi.org/10.1080/00031305.1996.10473566)

## See also

[`smmap()`](https://rootcoder007.github.io/crimlab/reference/smmap.md)
for one map per period,
[`prpmap()`](https://rootcoder007.github.io/crimlab/reference/prpmap.md)
for counts at points.

## Examples

``` r
sq <- function(x0, y0) cbind(x0 + c(0, 1, 1, 0), y0 + c(0, 0, 1, 1))
p <- list(a = sq(0, 0), b = sq(1, 0), c = sq(0, 1), d = sq(1, 1))
chomap(p, c(12, 3, 7, 25), brk = 2)

chomap(p, c(12, 3, 7, 25), brk = c(0, 5, 10, 30), main = "Rates")
```
