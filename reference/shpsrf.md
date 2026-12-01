# Variance of l_p distances over the centre, and its majoriser

The loss \\L(x)/n\\ of
[`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md),
the variance of the \\l_p\\ distances from a centre \\x\\ to the points,
on a grid of centres (Van Deun and Groenen 2005, Figure 2); with `x0`,
also the quadratic majorising function at the supporting point `x0`
(their Figure 3). Computed in the core;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
surfaces.

## Usage

``` r
shpsrf(
  z,
  p = 2,
  rot = NULL,
  w = NULL,
  xlim = NULL,
  ylim = NULL,
  ngrid = 41,
  x0 = NULL
)
```

## Arguments

- z:

  An \\n \times 2\\ matrix of points.

- p:

  The Minkowski exponent \\p \ge 1\\ (`Inf` allowed). Default 2.

- rot, w:

  `NULL` (identity, weights 1) or the rotation \\T\\ and weights of a
  [`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md)
  result (its `T` and `w`): the distances are taken between \\W T^\top
  z_i\\ and \\W T^\top c\\.

- xlim, ylim:

  `NULL` (the range of `z` widened by a quarter of its width) or the
  range of the grid of centres.

- ngrid:

  Grid points per axis (at most 401). Default 41.

- x0:

  `NULL` (the default: no majoriser) or the supporting point of the
  majoriser.

## Value

A list of class `shpsrf`: `x`, `y`, `z` (`ngrid` by `ngrid`) and, with
`x0`, `z2`, `x0` and `L0` (\\L(x_0)/n\\).

## Details

**Loss.** \\L(x) = \sum_i d_i^2 - (\sum_i d_i)^2/n\\ (their eq. 4), `z`
the value \\L/n\\.

**Majoriser.** With \\u\_{is} = x_s - v\_{is}\\ and \\a\_{is}, b\_{is}\\
the coefficients of
[`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md)
at \\x_0\\ (their eqs. 7-13), \$\$g(x \mid x_0) = \sum\_{is} a\_{is}
u\_{is}^2 - 2\sum\_{is} u\_{is} b\_{is} + k, \quad k: g(x_0 \mid x_0) =
L(x_0),\$\$ and `z2` is \\g/n\\: \\g \ge L\\ everywhere, equal at
\\x_0\\ (the sandwich of their eq. 5). For \\p = 2\\ \\g(x \mid x_0) =
\sum_i d_i^2 - 2\bar d_0 \sum_i u_i^\top u\_{i0}/d\_{i0} + k\\.

## References

Van Deun, K. and Groenen, P. J. F. (2005). Majorization algorithms for
inspecting circles, ellipses, squares, rectangles, and rhombi.
Operations Research, 53(6), 957-967.
[doi:10.1287/opre.1050.0253](https://doi.org/10.1287/opre.1050.0253)

## See also

[`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md),
[`srf3d()`](https://rootcoder007.github.io/crimlab/reference/srf3d.md)

## Examples

``` r
z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
           c(2, -1, 10, -10, 9, -5, 7, -7, 1))
plot(shpsrf(z, xlim = c(-20, 20), ylim = c(-20, 20), ngrid = 31))
```
