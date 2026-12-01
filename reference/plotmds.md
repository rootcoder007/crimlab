# Plot methods for scaling results

Pictures of the results of the scaling family, in the forms of Borg and
Groenen (2005) and Jacoby and Armstrong (2014). Each returns, invisibly,
the data it drew.

## Usage

``` r
# S3 method for class 'cmdsf'
plot(
  x,
  which = "config",
  D = NULL,
  dims = 1:2,
  kmax = 5,
  labels = NULL,
  ...,
  main = NULL,
  col = NULL,
  pal = NULL
)

# S3 method for class 'smacf'
plot(
  x,
  which = "config",
  D = NULL,
  dims = 1:2,
  kmax = 5,
  labels = NULL,
  ...,
  main = NULL,
  col = NULL,
  pal = NULL,
  k = 1,
  eps = c(0, 1),
  ngrid = 41
)

# S3 method for class 'nmdsf'
plot(
  x,
  which = "config",
  D = NULL,
  dims = 1:2,
  kmax = 5,
  labels = NULL,
  ...,
  main = NULL,
  col = NULL,
  pal = NULL
)

# S3 method for class 'procrs'
plot(
  x,
  target = NULL,
  dims = 1:2,
  labels = NULL,
  ...,
  main = NULL,
  col = NULL,
  pal = NULL
)

# S3 method for class 'indscl'
plot(
  x,
  which = "weights",
  dims = 1:2,
  labels = NULL,
  ...,
  main = NULL,
  col = NULL,
  pal = NULL
)

# S3 method for class 'gproc'
plot(x, dims = 1:2, labels = NULL, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'scboot'
plot(x, labels = NULL, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'mdsbt'
plot(
  x,
  dims = 1:2,
  reps = FALSE,
  labels = NULL,
  ...,
  main = NULL,
  col = NULL,
  pal = NULL
)

# S3 method for class 'corran'
plot(x, dims = 1:2, map = "rowprin", ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'webip'
plot(x, dims = 1:2, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'vecunf'
plot(x, dims = 1:2, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'udscl'
plot(x, labels = NULL, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'asymds'
plot(x, dims = 1:2, labels = NULL, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- x:

  A result of the function the method is for.

- which:

  For MDS fits `"config"` (the default), `"shepard"`, `"scree"` or
  `"spp"`, and for `smacf` also `"smooth"`, `"contour"`, `"surface"` or
  `"starts"`; for `indscl` `"weights"` (the default) or `"config"`.

- D:

  The dissimilarities the fit was made from (see Details).

- dims:

  The two dimensions drawn: `1:2` by default.

- kmax:

  The largest dimensionality of the scree: 5 by default.

- labels:

  `NULL` (row names, or numbers) or one label per point.

- ...:

  Passed to the base-graphics frame.

- main:

  The title, `NULL` for the default.

- col, pal:

  Colours, as for every plot of the package
  ([`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md)).

- k, eps, ngrid:

  For `smacf` `"surface"` and `"contour"`: the point moved (1 by
  default), the smoothing values (one panel each; `c(0, 1)` by default)
  and the grid points per axis (41 by default); `eps` also sets the
  curves of `"smooth"`.

- target:

  For `procrs`: the target configuration.

- reps:

  For `mdsbt`: `TRUE` to draw the aligned replicates.

- map:

  For `corran`: `"rowprin"` (the default), `"colprin"` or `"symmetric"`.

## Value

Invisibly, the data drawn (a data frame, or a list of them).

## Details

**MDS fits** (`cmdsf`, `smacf`, `nmdsf`), by `which`:

- `"config"`: the configuration (dimensions `dims`, equal units on both
  axes), points labelled by the row names of `D` or 1 to n.

- `"shepard"`: the Shepard diagram (Borg and Groenen 2005, section 3.3):
  each pair \\i \< j\\ at (\\\delta\_{ij}\\, \\d\_{ij}\\), with the
  d-hats as the line: \\\hat d = \delta\\ for metric fits, the monotone
  (pool-adjacent-violators) regression of \\d\\ on \\\delta\\ as a step
  line for `nmdsf`.

- `"scree"`: stress against the dimensionality \\1, \dots,\\ `kmax`
  (section 3.5), each refitted with the defaults of the same function;
  for `cmdsf` and `nmdsf` their own `stress`, for `smacf` the normalised
  \\(\sigma_r / \sum\_{i\<j} \delta\_{ij}^2)^{1/2}\\.

- `"spp"`: the configuration with a bubble per point whose radius grows
  with the fit per point, \\1 - \mathrm{SPP}\_i\\ (section 3.4): with
  \\e\_{ij} = f (\hat d\_{ij} - d\_{ij})\\, \\f\\ scaling the d-hats to
  \\\sum\_{i\<j} \hat d\_{ij}^2 = n(n-1)/2\\, \\\mathrm{SPP}\_i = (n -
  1)^{-1} \sum\_{j \ne i} e\_{ij}^2\\, whose mean is the normalised
  stress; radii run linearly from half the largest (worst point) to the
  largest (best point), as in Figure 3.5.

For `smacf` also (Groenen, Heiser and Meulman 1999): `"smooth"`, the
curves of \\\|t\|\\, Pliner's \\g\_\varepsilon(t)\\ and the smoother
\\h\_\varepsilon(t)\\ the fit uses, at \\\varepsilon\\ = the last of
`eps` (their Figure 3, two panels, through
[`smxcrv()`](https://rootcoder007.github.io/crimlab/reference/smxcrv.md));
`"contour"`, contours of the stress of the distances smoothed with each
of `eps` (0: unsmoothed) as point `k` moves and the others stay at the
solution, one panel per value (the stars are the other points);
`"surface"`, the same stress (the terms with point `k`) as perspective
wireframes with the contours on the floor, one panel per value stacked
(their Figures 1, 2, 4 and 5, through
[`smxsrf()`](https://rootcoder007.github.io/crimlab/reference/smxsrf.md));
`"starts"`, a box plot of the raw stress of each start (`nstart` above
1; their Figures 6-8 compare such distributions between methods).

`D` (the dissimilarities fitted) is needed by `"shepard"`, `"scree"` and
`"spp"` for `smacf` and `nmdsf`; `cmdsf` recovers it from its `B`,
\\\delta\_{ij}^2 = b\_{ii} + b\_{jj} - 2 b\_{ij}\\. Distances are
Minkowski with the `p` of the fit.

**Others.** `procrs`: the `target` (open circles) and the rotated
configuration (filled), each point joined to its target (section 20.3).
`indscl`: `"weights"`, the individuals' dimension weights as points with
a line from the origin (the subject space of section 22.1), or
`"config"`, the group stimulus space. `scboot`: each position with its
95% region (`elo`, `ehi`) or percentile interval (`lo`, `hi`) as a dot
chart. `mdsbt`: the configuration with the confidence ellipse of each
stimulus (Jacoby and Armstrong 2014, Figure 2), drawn from the
covariance of its replicates around its full-data point; `reps = TRUE`
adds the aligned replicates. `gproc`: the centroid configuration with
each fitted configuration's points joined to it (Figure 21.4). `corran`:
the map of rows and columns, `map = "rowprin"` (rows principal, columns
standard: Borg and Groenen's eq. 24.6), `"colprin"` or `"symmetric"`
(both principal). `webip`: rows in principal coordinates and the
variables as arrows in contribution coordinates (Greenacre and Groenen
2016, Figure 2). `vecunf`: objects as points, individuals as arrows
(scaled to the plot). `udscl`: the objects on a line. `asymds`: the
Gower diagram of bimension `dims` (`"gower"`), or the configuration with
the slide vector as an arrow from the origin (`"slide"`).

## References

Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional Scaling:
Theory and Applications*, 2nd ed. Springer, sections 3.3-3.5, 20.3,
21.3, 22.1, 23.3, 24.2.
[doi:10.1007/0-387-28981-X](https://doi.org/10.1007/0-387-28981-X)

Jacoby, W. G. and Armstrong, D. A., II (2014). Bootstrap confidence
regions for multidimensional scaling solutions. *American Journal of
Political Science*, 58(1), 264-278.
[doi:10.1111/ajps.12056](https://doi.org/10.1111/ajps.12056)

Greenacre, M. J. and Groenen, P. J. F. (2016). Weighted Euclidean
biplots. *Journal of Classification*, 33(3), 442-459.
[doi:10.1007/s00357-016-9213-7](https://doi.org/10.1007/s00357-016-9213-7)

## Examples

``` r
set.seed(1)
D <- as.matrix(dist(matrix(rnorm(30), 10)))
f <- smacf(D)
plot(f)

plot(f, "shepard", D = D)

plot(f, "spp", D = D)

plot(cmdsf(D), "scree")

plot(nmdsf(D, maxit = 50), "shepard", D = D)
```
