# Iterations of a tunnelling step over pole strengths and widths

The tuning experiment of Groenen and Heiser (1996, section 5, Figure 3):
SMACOF from `X` gives a local minimum \\X^\*\\; for every pole strength
\\\lambda\\ and width \\\omega\\ one tunnelling step of
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)
is made from the same perturbed start (the generator restarted from
`seed` in every cell), and its iterations are counted (`tmax` when it
fails by iterations). Computed in the C++ core.

## Usage

``` r
smxtun(
  D,
  X,
  lambda = 1/seq(1.5, 10, by = 0.5),
  omega = c(0.5, 1:8),
  p = 2,
  maxit = 1000,
  seed = 42,
  relax = TRUE,
  tmax = 1000,
  npole = 10,
  w = NULL
)
```

## Arguments

- D, w, p, maxit, seed, relax, tmax, npole:

  As for
  [`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md).

- X:

  The start of the local search.

- lambda:

  Pole strengths in (0, 1\] (the paper: \\1/1.5, 1/2, \dots, 1/10\\).
  Default `1/seq(1.5, 10, by = 0.5)`.

- omega:

  Pole widths (the paper: .5, 1, 2, ..., 8), on the normalised scale of
  [`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)
  (default `c(0.5, 1:8)`).

## Value

A list of class `smxtun`: `x` (\\1/\lambda\\), `y` (\\\omega\\), `z`
(iterations, `lambda` by `omega`), `ok` (1 success, 0 failure), `poles`,
`send` (the stress where each step ended) and `sstar` (the stress of
\\X^\*\\).

## Details

The paper's data are the Mani collection (Robinson 1951; not printed in
the paper) and nine points on a regular 3 by 3 grid (Figure 3b; global
minimum stress 0, a local minimum .05670459); the grid is in the
examples. Each cell repeats the tunnelling step of
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)
exactly; see there for the update and the stopping rules.

## References

Groenen, P. J. F. and Heiser, W. J. (1996). The tunneling method for
global optimization in multidimensional scaling. Psychometrika, 61(3),
529-550. [doi:10.1007/BF02294553](https://doi.org/10.1007/BF02294553)

## See also

[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md),
[`plot.smxtun()`](https://rootcoder007.github.io/crimlab/reference/plot.smxtun.md)

## Examples

``` r
g <- as.matrix(expand.grid(1:3, 1:3))
D <- as.matrix(dist(g))
set.seed(3)
r <- smxtun(D, X = matrix(rnorm(18), 9), lambda = 1 / c(2, 3),
            omega = c(1, 2), tmax = 200)
r$z
#>      [,1] [,2]
#> [1,]   29   26
#> [2,]   37   36
```
