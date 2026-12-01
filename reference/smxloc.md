# Local minima of SMACOF from random starts

Runs SMACOF from `nstart` random starts and groups the solutions into
distinct local minima, as Groenen and Heiser (1996, section 6 and Case
4) do: the number of local minima, how many starts end in each, and the
configuration of each (placed as their Figure 5). Computed in the C++
core.

## Usage

``` r
smxloc(
  D,
  ndim = 2,
  p = 2,
  nstart = 100,
  maxit = 1000,
  seed = 42,
  tol = 1e-07,
  anchor = NULL,
  w = NULL
)
```

## Arguments

- D, w, ndim, p, maxit, seed:

  As for
  [`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md).

- nstart:

  The number of random starts (standard normal coordinates; the paper
  does not state the distribution). Default 100.

- tol:

  Two solutions are one local minimum when the congruence of their
  distances exceeds `1 - tol` (\\10^{-7}\\ in the paper). Default 1e-7.

- anchor:

  `NULL` (the default: centred configurations), or up to three object
  numbers \\a, b, c\\ (two dimensions): \\a\\ is placed at the origin,
  \\b\\ on the positive first axis and \\c\\ on the positive side of the
  second (their Figure 5); otherwise the configurations are centred.

## Value

A list of class `smxloc`: `stress` and `class` (per start), `mstress`,
`count`, `pct` (per minimum, by increasing stress), `conf` (the
configurations stacked: rows \\(k-1)n + 1, \dots, kn\\ for minimum
\\k\\), `nmin` and `nbest` (starts in the lowest minimum).

## Details

Every start is iterated by SMACOF (the updates of
[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md),
the relaxed update when it is lower) until \\s = \sigma/\eta\_\delta^2\\
changes by less than \\10^{-10}\\ or `maxit` iterations. Two solutions
\\X_1, X_2\\ are the same minimum when Tucker's congruence of their
distances (their eq. 28) \$\$\frac{\sum\_{i\<j} w\_{ij} d\_{ij}(X_1)
d\_{ij}(X_2)}{(\sum\_{i\<j} w\_{ij} d\_{ij}^2(X_1))^{1/2} (\sum\_{i\<j}
w\_{ij} d\_{ij}^2(X_2))^{1/2}}\$\$ exceeds `1 - tol`; a solution joins
the first minimum (in order of discovery) it matches. Minima are
numbered by increasing stress; the stress of a minimum is the lowest of
its starts, its configuration the first. With few starts the count is a
lower bound and the best minimum need not be global.

## References

Groenen, P. J. F. and Heiser, W. J. (1996). The tunneling method for
global optimization in multidimensional scaling. Psychometrika, 61(3),
529-550. [doi:10.1007/BF02294553](https://doi.org/10.1007/BF02294553)
(eq. 28 cites Tucker 1951 for the congruence coefficient).

## See also

[`smxlsm()`](https://rootcoder007.github.io/crimlab/reference/smxlsm.md),
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md),
[`plot.smxloc()`](https://rootcoder007.github.io/crimlab/reference/plot.smxloc.md)

## Examples

``` r
set.seed(4)
D <- as.matrix(dist(matrix(runif(16), 8))) * exp(rnorm(64, sd = 0.3))
D <- (D + t(D)) / 2
r <- smxloc(D, nstart = 20, anchor = 1:3)
r
#> 1 local minima of 20 starts
#>        stress starts pct
#> 1 0.032618718     20 100
```
