# Plot a perspective surface

Draws the geometry of
[`srf3d()`](https://rootcoder007.github.io/crimlab/reference/srf3d.md)
(or, through the methods below, of the surfaces of
[`smxsrf()`](https://rootcoder007.github.io/crimlab/reference/smxsrf.md)
and
[`shpsrf()`](https://rootcoder007.github.io/crimlab/reference/shpsrf.md))
with base graphics: the same facets, edges, contours, ticks and labels
the command line's `plotsvg` draws. `type = "contour"` draws the contour
lines in the plane instead.

## Usage

``` r
# S3 method for class 'srf3d'
plot(x, ..., main = NULL)

# S3 method for class 'smxsrf'
plot(
  x,
  type = c("surface", "contour"),
  theta = -30,
  phi = 25,
  shade = FALSE,
  ...,
  main = NULL,
  col = NULL,
  pal = NULL
)

# S3 method for class 'shpsrf'
plot(
  x,
  type = c("surface", "contour"),
  theta = 40,
  phi = 25,
  shade = TRUE,
  ...,
  main = NULL,
  col = NULL,
  pal = NULL,
  zlim = NULL
)

# S3 method for class 'smxcrv'
plot(x, ..., main = NULL)
```

## Arguments

- x:

  A
  [`srf3d()`](https://rootcoder007.github.io/crimlab/reference/srf3d.md),
  [`smxsrf()`](https://rootcoder007.github.io/crimlab/reference/smxsrf.md),
  [`shpsrf()`](https://rootcoder007.github.io/crimlab/reference/shpsrf.md)
  or
  [`smxcrv()`](https://rootcoder007.github.io/crimlab/reference/smxcrv.md)
  result.

- ...:

  Not used.

- main:

  Title, or `NULL` for the default.

- type:

  `"surface"` (perspective) or `"contour"` (default `"surface"`).

- theta, phi, shade:

  Viewing angles and shading, as for
  [`srf3d()`](https://rootcoder007.github.io/crimlab/reference/srf3d.md)
  (defaults `theta = -30` and `shade = FALSE` for an
  [`smxsrf()`](https://rootcoder007.github.io/crimlab/reference/smxsrf.md)
  result, `theta = 40` and `shade = TRUE` for a
  [`shpsrf()`](https://rootcoder007.github.io/crimlab/reference/shpsrf.md)
  one; `phi = 25`).

- col, pal:

  Colours of the contour lines, as for the package's other plots.

- zlim:

  For `shpsrf`: `NULL` (the default: nothing cut) or the height range
  drawn (their Figure 3a cuts the majoriser at 80).

## Value

Invisibly, the geometry drawn (a list of
[`srf3d()`](https://rootcoder007.github.io/crimlab/reference/srf3d.md)
results for `smxsrf` with several smoothing values).

## Examples

``` r
g <- seq(-2, 2, length.out = 21)
plot(srf3d(g, g, outer(g, g, function(a, b) a^2 + b^2)))
```
