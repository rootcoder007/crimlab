# Stress as one point moves, with and without distance smoothing

The (smoothed) raw Stress of a configuration as a function of the
location of point `k`, the other points fixed, on a grid: the surfaces
of Groenen, Heiser and Meulman (1999), Figures 1, 2, 4 and 5. Computed
in the C++ core;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws them as
perspective surfaces (`type = "surface"`) or contours.

## Usage

``` r
smxsrf(
  X,
  D,
  k = 1,
  j = NULL,
  eps = 0,
  p = 2,
  xlim = NULL,
  ylim = NULL,
  ngrid = 41,
  full = FALSE,
  root = FALSE
)
```

## Arguments

- X:

  An \\n \times 2\\ configuration.

- D:

  The \\n \times n\\ dissimilarities \\\delta\_{ij}\\.

- k:

  The point moved (default 1).

- j:

  `NULL` (the default: every pair with `k`), or one other point: only
  the error term of the pair \\(k, j)\\ (their Figures 1 and 4).

- eps:

  Smoothing values \\\varepsilon \ge 0\\, one surface each (0: no
  smoothing). Default 0.

- p:

  The Minkowski exponent \\q \ge 1\\ (`Inf` allowed). Default 2.

- xlim, ylim:

  `NULL` (the range of `X` widened by half its width) or the grid's
  range for the two coordinates of point `k`.

- ngrid:

  Grid points per axis (at most 401). Default 41.

- full:

  `FALSE`: the terms of the pairs with `k` (the part of Stress that
  varies, as the paper plots it); `TRUE`: all pairs (default `FALSE`).

- root:

  `TRUE` for the square root of the sum, \\\sigma\\ itself (their
  Figures 2 and 5 plot \\\sigma(x\_{41}, x\_{42})\\, whose square is the
  sum). Default `FALSE`.

## Value

A list of class `smxsrf`: `x`, `y` (the grid), `z` (an `ngrid` by
`ngrid` by `length(eps)` array) and `eps`; the inputs the plot needs in
the attribute `in`.

## Details

**Definition.** With \\h\_\varepsilon(t) = t^2/(2\varepsilon) +
\varepsilon/2\\ for \\\|t\| \< \varepsilon\\ and \\\|t\|\\ otherwise
(their eq. 5) and the smoothed distance \\d\_{ij}(X \mid \varepsilon) =
(\sum_s h\_\varepsilon(x\_{is} - x\_{js})^q)^{1/q}\\ (eq. 7; \\\max_s\\
for \\q = \infty\\; \\\varepsilon = 0\\ the Minkowski distance), the
value at \\(x\_{k1}, x\_{k2})\\ is \$\$\sigma\_\varepsilon(x\_{k1},
x\_{k2}) = \sum\_{j \ne k} (\delta\_{kj} - d\_{kj}(X \mid
\varepsilon))^2\$\$ (eq. 8 without weights, the terms not involving
\\k\\ dropped), over one pair with `j`, over all pairs \\i \< j\\ with
`full`; with `root` its square root. The paper's example (p. 227): \\n =
4\\, \\x_1 = (0, 0)\\, \\x_2 = (5, 0)\\, \\x_3 = (2, -1)\\,
\\\delta\_{14} = 5\\, \\\delta\_{24} = 3\\, \\\delta\_{34} = 2\\; see
the examples.

**Algorithm.** Direct evaluation on the \\n_g \times n_g\\ grid,
\\O(n_g^2 n)\\ per \\\varepsilon\\ (\\O(n_g^2 n^2)\\ with `full`).

## References

Groenen, P. J. F., Heiser, W. J. and Meulman, J. J. (1999). Global
optimization in least-squares multidimensional scaling by distance
smoothing. Journal of Classification, 16(2), 225-254.
[doi:10.1007/s003579900055](https://doi.org/10.1007/s003579900055)

## See also

[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md),
[`smxcrv()`](https://rootcoder007.github.io/crimlab/reference/smxcrv.md),
[`srf3d()`](https://rootcoder007.github.io/crimlab/reference/srf3d.md)

## Examples

``` r
X <- rbind(c(0, 0), c(5, 0), c(2, -1), c(3, 1))
D <- matrix(0, 4, 4)
D[4, 1:3] <- D[1:3, 4] <- c(5, 3, 2)
s <- smxsrf(X, D, k = 4, eps = c(2, 5), xlim = c(-2, 8),
            ylim = c(-4, 4), ngrid = 21, root = TRUE)
plot(s)
```
