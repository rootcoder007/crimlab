# Plot a shape fit

`which = "fit"` draws the points with the fitted circle, ellipse,
square, rectangle or rhombus and its centre (as in Figures 7 and 8 of
Van Deun and Groenen 2005); `"contour"` draws the contours of the
variance of the distances, \\L(x)/n\\, over the centre with the weights
and rotation held at the fit; `"surface"` the same as a shaded
perspective surface with the contours on the floor and the points as
stars (their Figure 2), and with `x0` also the quadratic majoriser at
`x0` (their Figure 3); both through
[`shpsrf()`](https://rootcoder007.github.io/crimlab/reference/shpsrf.md).

## Usage

``` r
# S3 method for class 'shpfit'
plot(
  x,
  z,
  which = c("fit", "contour", "surface"),
  ngrid = 61,
  ...,
  main = NULL,
  col = NULL,
  pal = NULL,
  x0 = NULL,
  xlim = NULL,
  ylim = NULL
)
```

## Arguments

- x:

  A
  [`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md)
  result.

- z:

  The points the shape was fitted to.

- which:

  `"fit"` (the default), `"contour"` or `"surface"`.

- ngrid:

  Grid points per axis for `"contour"` and `"surface"`. Default 61.

- ...:

  Passed to the plotting frame.

- main:

  Title, or `NULL` for the default.

- col, pal:

  Colours, as for the package's other plots.

- x0:

  `NULL` or a supporting point: `"surface"` adds the majoriser.

- xlim, ylim:

  `NULL` or the range of the grid of centres.

## Value

Invisibly, the shape outline (`"fit"`) or the grid and values (the
[`srf3d()`](https://rootcoder007.github.io/crimlab/reference/srf3d.md)
geometry for `"contour"` and `"surface"`).

## Examples

``` r
z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
           c(2, -1, 10, -10, 9, -5, 7, -7, 1))
plot(shpfit(z), z)
```
