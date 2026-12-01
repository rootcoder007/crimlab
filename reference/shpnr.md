# Newton-Raphson against majorisation for the best-fitting circle

The comparison of Van Deun and Groenen (2005, section 3) for the circle
fit of
[`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md)
(`p = 2`): from every start of a grid, the final value of \\L/n\\
reached by a Newton-Raphson iteration and by the majorisation (their
Figure 4); from `nstart` starts uniform on the disc of radius `rad`
round the optimum, the smallest final value, the range of the final
values and the fewest and most iterations (their Table 2, without
computing times). Computed in the core.

## Usage

``` r
shpnr(
  z,
  lim = c(-20, 20),
  step = 2,
  tol = 1e-05,
  maxit = 1000,
  nstart = 1000,
  rad = 1,
  seed = 42
)
```

## Arguments

- z:

  An \\n \times 2\\ matrix of points.

- lim, step:

  The grid of starts for both coordinates (theirs and the defaults: -20
  to 20 by 2).

- tol:

  The convergence tolerance: on the change of \\L\\ for the grid, on the
  move of the centre for the disc starts (theirs: \\10^{-5}\\ each).
  Default 1e-5.

- maxit:

  The most iterations (default 1000).

- nstart, rad:

  The disc starts (theirs and the defaults: 1000 on radius 1).

- seed:

  The seed of the disc starts (default 42).

## Value

A list of class `shpnr`: `x`, `y` (the grid), `znr`, `zmaj` (the final
\\L/n\\ per start), `table` (`method`, `minfit`, `range`, `miniter`,
`maxiter`), `center` (the optimum) and `pts`.

## Details

**Newton-Raphson.** With \\u_i = x - z_i\\, \\d_i = \lVert u_i\rVert\\,
\\S = \sum_i d_i\\, \\a = \sum_i u_i/d_i\\ and \\Q = \sum_i (I/d_i - u_i
u_i^\top/d_i^3)\\, \$\$\nabla L = 2\sum_i u_i - \frac{2}{n} S a, \qquad
\nabla^2 L = 2nI - \frac{2}{n}(a a^\top + S Q),\$\$ and \\x \leftarrow
x - (\nabla^2 L)^{-1} \nabla L\\, full steps, no safeguard: a singular
Hessian, a non-finite value or an iterate farther from the centroid than
1000 times the spread of the points and the start (where \\L\\ flattens
towards its limit and the stop by `tol` would fall where rounding puts
it) gives `NA` (the gaps of their figure). Drezner, Steiner and
Wesolowsky (2002) apply Newton's method to the same criterion; the paper
does not give their safeguards, so this is the plain iteration.

**Majorisation.** \\x^+ = n^{-1}\sum_i (z_i + \bar d_0 u\_{i0} /
d\_{i0})\\ (their eq. 16), the relaxed step \\2x^+ - x_0\\ taken when it
does not raise \\L\\.

## References

Van Deun, K. and Groenen, P. J. F. (2005). Majorization algorithms for
inspecting circles, ellipses, squares, rectangles, and rhombi.
Operations Research, 53(6), 957-967.
[doi:10.1287/opre.1050.0253](https://doi.org/10.1287/opre.1050.0253)

## See also

[`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md),
[`shpsim()`](https://rootcoder007.github.io/crimlab/reference/shpsim.md)

## Examples

``` r
z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
           c(2, -1, 10, -10, 9, -5, 7, -7, 1))
r <- shpnr(z, step = 4, nstart = 50)
r$table
#> $method
#> [1] "newton" "major" 
#> 
#> $minfit
#> [1] 0.1988332 0.1988332
#> 
#> $range
#> [1] 5.828671e-16 5.988543e-13
#> 
#> $miniter
#> [1] 3 3
#> 
#> $maxiter
#> [1] 4 7
#> 
```
