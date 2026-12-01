# A Gaussian-plume concentration field on a grid

Evaluates
[`gplume`](https://rootcoder007.github.io/crimlab/reference/pgsig.md) at
every point of an `x` by `y` ground-level grid (or at height `z`) and
returns the field as a matrix with the axes. It maps where the plume
from a single stack touches the ground, how far downwind the highest
concentration lies, and how wide the affected area is.

## Usage

``` r
plmfld(q, u, h, x, y, z = 0, stab = "D", set = "rural", mixh = NULL, nimg = 3)

# S3 method for class 'plmfld'
print(x, ...)
```

## Arguments

- q, u, h, stab, set, mixh, nimg:

  As in
  [`gplume`](https://rootcoder007.github.io/crimlab/reference/pgsig.md).

- x, y:

  Numeric vectors, strictly increasing: the downwind and crosswind
  coordinates of the grid, in metres from the source.

- z:

  Numeric scalar, the receptor height in metres; default `0` (ground
  level).

- ...:

  Not used here.

## Value

A list of class `plmfld`: `field` (a numeric matrix of concentrations,
rows along `x`, columns along `y`), `x`, `y`, `dx` and `dy` (median
spacings, `NA` for a single coordinate), `units` (`"concentration"`) and
`title`.

## Details

Every grid point \\(x_i, y_j, z)\\ is passed to
[`gplume`](https://rootcoder007.github.io/crimlab/reference/pgsig.md) in
one call, with the source at the origin and the wind along \\+x\\; the
field is therefore zero (or vanishingly small) upwind and at \\x \le
0\\. The concentration is in the mass unit of `q` per cubic metre (grams
per cubic metre for `q` in grams per second). `dx` and `dy` are the
median grid spacings. The cost is one plume evaluation per grid point.

Errors: `x` or `y` not numeric or not strictly increasing; `z` negative;
and every check of
[`gplume`](https://rootcoder007.github.io/crimlab/reference/pgsig.md).

## Setting and notation

Grid points \\x_1 \< \dots \< x_I\\ downwind and \\y_1 \< \dots \< y_J\\
crosswind at one height \\z\\; `field[i, j]` is \\C(x_i, y_j, z)\\, the
Gaussian-plume concentration of
[`gplume()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md),
\$\$C(x, y, z) = \frac{Q}{2 \pi u \sigma_y(x) \sigma_z(x)}
\exp\Big(-\frac{y^2}{2 \sigma_y(x)^2}\Big) V(x, z),\$\$ with the
vertical term \\V\\ of that page, 0 for \\x \le 0\\.

## Algorithm

The \\I J\\ receptors \\(x_i, y_j, z)\\ are put in one matrix, \\x\\
varying fastest, evaluated by
[`gplume()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md)
in one call and reshaped to \\I\\ by \\J\\. \\O(I J (1 + 4J\_{img}))\\.

## Assumptions

Those of
[`gplume()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md)
and
[`pgsig()`](https://rootcoder007.github.io/crimlab/reference/pgsig.md):
one source, steady wind along \\+x\\, flat terrain, a conserved
pollutant. The grid shows the steady field of a continuous release, not
an average over changing winds; for a long-term mean, average fields
over a wind rose.

## References

Turner, D. B. (1970). *Workbook of Atmospheric Dispersion Estimates*.
Publication AP-26. Cincinnati: US Environmental Protection Agency.

## See also

[`gplume`](https://rootcoder007.github.io/crimlab/reference/pgsig.md).

## Examples

``` r
f <- plmfld(100, 5, 50, x = seq(100, 3000, by = 100),
            y = seq(-500, 500, by = 50))
dim(f$field)
#> [1] 30 21
# where the ground-level maximum lies, downwind
f$x[which.max(apply(f$field, 1, max))]
#> [1] 800
# the coordinates must increase
try(plmfld(100, 5, 50, x = c(300, 100), y = c(-50, 0, 50)))
#> Error : plmfld: `x` and `y` must be strictly increasing receptor coordinates.
```
