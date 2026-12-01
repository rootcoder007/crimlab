# Dual kernel density: ratio, log ratio, difference or sum of two surfaces

Two kernel intensity surfaces, of incidents and of a second set of
points (population at zone centroids, incidents of another year, another
offence), estimated with the same kernel and bandwidth on the same grid
and combined cell by cell, as in the dual kernel density routine of
CrimeStat IV: the ratio of incidents to population is a risk surface.

## Usage

``` r
kdsurf2(
  x,
  y = NULL,
  x2,
  y2 = NULL,
  w = NULL,
  w2 = NULL,
  h = NULL,
  win = NULL,
  nx = 100,
  ny = nx,
  op = "ratio",
  rel = FALSE,
  edge = "none"
)

# S3 method for class 'kdsurf2'
plot(x, ..., main = NULL, pal = NULL)
```

## Arguments

- x, y:

  The first points: `x` and `y` vectors, or a two-column matrix in `x`
  with `y = NULL`; planar.

- x2, y2:

  The second points, in the same form.

- w, w2:

  `NULL`, or one weight from 0 per point of each set.

- h:

  `NULL`, or one or two positive standard deviations of the kernel, used
  for both sets.

- win:

  `NULL`, or the study rectangle `c(xmin, xmax, ymin, ymax)`.

- nx, ny:

  The grid's number of columns and rows: whole numbers from 2. Defaults
  `nx = 100`, `ny = nx`.

- op:

  `"ratio"`, `"logratio"`, `"diff"` or `"sum"`. Default `"ratio"`.

- rel:

  `TRUE` to divide each surface by its total weight first. Default
  `FALSE`.

- edge:

  `"none"`, `"uniform"` or `"diggle"`, as in
  [`kdsurf()`](https://rootcoder007.github.io/crimlab/reference/kdsurf.md).
  Default `"none"`.

- ...:

  Passed to the plotting layer.

- main, pal:

  Title and palette as in
  [plotm](https://rootcoder007.github.io/crimlab/reference/plotm.md).
  `NULL`, the defaults, give the default title and the session palette.

## Value

A list of class `kdsurf2`: `x`, `y` (the grid), `z` (the combined
surface, one row per `x` and one column per `y`), `z1`, `z2` (the two
surfaces, relative when `rel`), `h`, `op`, `rel`.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html): what the
surface plot returns, invisibly.

## Setting and notation

Points \\p_j\\, \\j = 1, \dots, n_1\\, with weights \\w_j\\, and points
\\q_l\\, \\l = 1, \dots, n_2\\, with weights \\w'\_l\\ (1 without `w`,
`w2`); \\\phi_h\\ is the normal density of standard deviation \\h\\. At
each grid node \\u\\, \$\$\hat\lambda_1(u) = \sum_j w_j
\phi\_{h_x}(u_x - p\_{jx}) \phi\_{h_y}(u_y - p\_{jy}), \qquad
\hat\lambda_2(u) = \sum_l w'\_l \phi\_{h_x}(u_x - q\_{lx})
\phi\_{h_y}(u_y - q\_{ly}),\$\$ the surfaces of
[`kdsurf()`](https://rootcoder007.github.io/crimlab/reference/kdsurf.md)
with one bandwidth for both (with `win` and an edge correction, each
divided as in
[`kdsurf()`](https://rootcoder007.github.io/crimlab/reference/kdsurf.md)).
With `rel = TRUE` each is divided by its total weight, \\\hat f_1 =
\hat\lambda_1 / \sum_j w_j\\, a probability density (the relative
densities of CrimeStat, per unit area of the coordinates). The result
is, with \\a, b\\ the two (relative) surfaces, \$\$\frac{a(u)}{b(u)},
\qquad \log\frac{a(u)}{b(u)}, \qquad a(u) - b(u), \qquad a(u) + b(u)\$\$
for `op` = `"ratio"`, `"logratio"`, `"diff"`, `"sum"`. With `rel = TRUE`
the log ratio is the log relative risk surface of Kelsall and Diggle
(1995), which is 0 where incidents follow the second set.

## Algorithm

Without `win` the grid spans both sets of points plus three bandwidths
on each side, `nx` by `ny` equally spaced nodes; with `win` it spans
`win`. The bandwidth `h` (one or two standard deviations) is used for
both surfaces; `NULL` takes the normal reference bandwidth of
[`kdsurf()`](https://rootcoder007.github.io/crimlab/reference/kdsurf.md)
computed on the first set, \\1.06 \min(s, IQR/1.34) n_1^{-1/5}\\ on each
axis. Each surface costs \\O((n_x + n_y) n + n_x n_y n)\\.

## Assumptions and failure cases

The ratio is a risk only if the second set measures the population at
risk where it lives; it is unstable where the denominator surface is
small (a small bandwidth makes spikes at sparse edges: CrimeStat warns
of the same). Ratios and log ratios are `NA` where the denominator is 0,
and log ratios also where the numerator is 0. No variance or tolerance
contour is computed (no Monte Carlo test of the risk surface); no
adaptive bandwidth and no kernel but the normal.

## Relation to other software

With `rel = TRUE`, `op = "ratio"` and a common bandwidth it is the ratio
of densities of `spatstat.explore::relrisk()` (which also offers
bandwidth selection and edge correction by its own rules).

## References

Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the
Analysis of Crime Incident Locations*, NCJ 242960 (program version
4.02), ch. 10, pp. 10.22-10.33. Ned Levine & Associates, Houston, and
the National Institute of Justice, Washington, DC.

Kelsall, J. E. and Diggle, P. J. (1995). Non-parametric estimation of
spatial variation in relative risk. *Statistics in Medicine*, 14(21-22),
2335-2342.
[doi:10.1002/sim.4780142106](https://doi.org/10.1002/sim.4780142106)

Bivand, R. S., Pebesma, E. and Gomez-Rubio, V. (2013). *Applied Spatial
Data Analysis with R*, 2nd ed., ch. 7. Springer.
[doi:10.1007/978-1-4614-7618-4](https://doi.org/10.1007/978-1-4614-7618-4)

## See also

[`kdsurf()`](https://rootcoder007.github.io/crimlab/reference/kdsurf.md)

## Examples

``` r
set.seed(1)
pop <- cbind(runif(300), runif(300))
inc <- pop[runif(300) < pop[, 1], ]
r <- kdsurf2(inc, x2 = pop, h = 0.15, nx = 30, rel = TRUE,
             op = "logratio", win = c(0, 1, 0, 1))
range(r$z, na.rm = TRUE)
#> [1] -1.4354572  0.7061566
plot(r)
```
