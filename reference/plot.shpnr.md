# Plot the circle-fit comparisons

`shpnr`: the final \\L/n\\ by start as two shaded surfaces,
Newton-Raphson above and majorisation below, the points as stars (Van
Deun and Groenen 2005, Figure 4). `shpsim`: per coverage angle, box
plots of the distance to the true centre by number of points on a log
scale, for one error level (their Figures 5 and 6).

## Usage

``` r
# S3 method for class 'shpnr'
plot(x, theta = 40, phi = 25, ..., main = NULL)

# S3 method for class 'shpsim'
plot(x, err = x$cells$err[1], ..., main = NULL)
```

## Arguments

- x:

  A
  [`shpnr()`](https://rootcoder007.github.io/crimlab/reference/shpnr.md)
  or
  [`shpsim()`](https://rootcoder007.github.io/crimlab/reference/shpsim.md)
  result.

- theta, phi:

  Viewing angles, as for
  [`srf3d()`](https://rootcoder007.github.io/crimlab/reference/srf3d.md)
  (defaults 40 and 25).

- ...:

  Not used.

- main:

  Title, or `NULL` for the default.

- err:

  For `shpsim`: the error level drawn (default `x$cells$err[1]`).

## Value

Invisibly, `x`.

## Examples

``` r
z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
           c(2, -1, 10, -10, 9, -5, 7, -7, 1))
plot(shpnr(z, step = 4, nstart = 50))
```
