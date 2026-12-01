# Ordinary block kriging

Predicts the mean value over each block (an area such as a district) by
ordinary kriging with point-to-block covariances averaged over the
block, `C(s_i, B) = (1 / |B|) int_B` `C(s_i, u) du`, under the
exponential covariance `(sill - nugget) exp(-h / range)`, plus `nugget`
at distance 0 (Schabenberger and Gotway 2005, ch. 4). A block is a box,
given as a 2 x 2 matrix of its lower and upper corners (rows) and
integrated on a regular grid of `round(sqrt(nq))^2` points, or a matrix
of the points that discretise it.

## Usage

``` r
bkrig(x, y = NULL, v, blocks, nq = 25, nugget = 0, sill = 1, range = 1)
```

## Arguments

- x, y:

  The points: `x` and `y` numeric vectors of equal length; or `x` a
  matrix or data frame with columns named `x` and `y` (or `X` and `Y`,
  as `sf::st_coordinates()` names them, or `lon` and `lat` with
  `lonlat = TRUE`) and `y` `NULL`; or `x` an sf or sfc object of POINT
  geometries, whose coordinate reference system must agree with
  `lonlat`. An unnamed two-column matrix is read as `x` then `y`; other
  columns are never taken by position. Vectors given separately (`x`,
  `y`, and `w` or `t` where a function takes them) are matched by name
  when every one is named and no name repeats, as elsewhere in the
  package; otherwise by position. No missing or infinite values.

- v:

  The values: finite numbers, one per point.

- blocks:

  A list of blocks: each a 2 x 2 matrix (rows: lower and upper corner,
  columns: x and y), or a matrix of two columns of points.

- nq:

  The size of the grid of a box: one whole number from 1. A box is
  averaged over `round(sqrt(nq))^2` points (`nq` rounded to a square: 10
  gives 9). The points of all the blocks must be at most 67108864
  (2^26). Default `25`.

- nugget, sill, range:

  The covariance: `nugget` from 0, `sill` at least `nugget`, `range`
  positive. Defaults `sill = 1`, `range = 1`.

## Value

A data frame with one row per block: `est` (the kriged mean) and `se`
(its kriging standard error).

## Details

**Setting.** Values \\Z(s_1), \dots, Z(s_n)\\ at points \\s_i \in
\mathbb{R}^2\\ (planar coordinates, Euclidean distance \\h\\) follow
\\Z(s) = \mu + \varepsilon(s)\\ with \\\mu\\ an unknown constant and the
isotropic covariance, known and not estimated, \$\$C(h) = c_1 e^{-h/a} +
c_0 \mathbf{1}\\h = 0\\, \qquad c_0 = \mathrm{nugget},\\ c_1 =
\mathrm{sill} - \mathrm{nugget},\\ a = \mathrm{range},\$\$ so `sill` is
the total variance \\C(0)\\ and `range` a scale (the correlation falls
to \\e^{-1}\\ at \\h = a\\). A block \\B\\ is represented by points
\\u_1, \dots, u_M\\: for a box with corners \\(\ell_1, \ell_2)\\ and
\\(r_1, r_2)\\, the \\M = k^2\\ points of the grid \\\ell + (i -
\tfrac12)(r - \ell)/k\\, \\i = 1, \dots, k\\, on each axis: the centres
of \\k^2\\ equal cells (the midpoint rule), \\k\\ the nearest whole
number to \\\sqrt{nq}\\; for \\k = 1\\ the centre of the box alone,
which makes the result the ordinary kriging of that point. (Before 0.1.0
the grid was `seq(l, r, length.out = k)`, corners included and the lower
corner alone for \\k = 1\\: results for boxes differ from 0.0.4.) The
estimand is the discretised block mean \\Z(B) = M^{-1} \sum_m Z(u_m)\\.

**Predictor.** With \\\mathbf{C} = \[C(\lVert s_i - s_j
\rVert)\]\_{ij}\\, the point-to-block covariances \\c\_{B,i} = M^{-1}
\sum_m C(\lVert s_i - u_m \rVert)\\ and the block-to-block covariance
\\\bar C\_{BB} = M^{-2} \sum_m \sum_l C(\lVert u_m - u_l \rVert)\\ (the
nugget enters it through the \\M\\ terms \\m = l\\, and enters
\\c\_{B,i}\\ only where a data point coincides with a grid point), the
weights \\\lambda\\ and the Lagrange multiplier \\\kappa\\ solve
\$\$\begin{pmatrix} \mathbf{C} & \mathbf{1} \\ \mathbf{1}^\top & 0
\end{pmatrix} \begin{pmatrix} \lambda \\ \kappa \end{pmatrix} =
\begin{pmatrix} c_B \\ 1 \end{pmatrix},\$\$ and \$\$\hat Z(B) =
\lambda^\top Z, \qquad \sigma^2_B = \bar C\_{BB} - \lambda^\top c_B -
\kappa, \qquad \mathrm{se} = \sqrt{\max(\sigma^2_B, 0)}.\$\$
\\\sigma^2_B\\ is the minimised mean squared prediction error \\E\[(\hat
Z(B) - Z(B))^2\]\\ under the model; it leaves out the error of choosing
the covariance parameters. No interval is formed; under Gaussianity
\\\hat Z(B) \pm z\_{1-\alpha/2}\\\mathrm{se}\\ would be one.

**Algorithm.** One LU factorisation with partial pivoting of the
\\(n + 1) \times (n + 1)\\ system, solved for all blocks at once:
\\O(n^3 + n N + \sum_b M_b^2)\\ operations, \\N\\ the points of all
blocks. A singular system (two data points at the same place with
`nugget = 0`) is refused.

**Relation to other software.** With a box discretised by `nq = 16`, the
results equal those of `gstat::krige()` with a block given as the same
\\4 \times 4\\ grid of points relative to the centre of the box (tested
on grids given to both as points) and
`vgm(psill = sill - nugget, "Exp", range, nugget)`; gstat's `var1.var`
is `se^2`.

## Algorithm

The covariance matrix of the points and the ordinary kriging system
factorised once; for each block its point-to-block and block-to-block
averages over the \\M\\ points (\\O(n M + M^2)\\), then the predictor
and variance. No iteration.

## Assumptions

A second-order stationary, isotropic process with the given exponential
covariance (known, not estimated) and an unknown constant mean; the
block mean is that of the discretised block.

## References

Schabenberger, O. and Gotway, C. A. (2005). *Statistical Methods for
Spatial Data Analysis*. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9781315275086](https://doi.org/10.1201/9781315275086)

## See also

Other geostatistics:
[`crsof()`](https://rootcoder007.github.io/crimlab/reference/crsof.md),
[`krigcv()`](https://rootcoder007.github.io/crimlab/reference/krigcv.md),
[`lfspec()`](https://rootcoder007.github.io/crimlab/reference/lfspec.md),
[`okrge()`](https://rootcoder007.github.io/crimlab/reference/okrge.md),
[`sglmx()`](https://rootcoder007.github.io/crimlab/reference/sglmx.md),
[`smixm()`](https://rootcoder007.github.io/crimlab/reference/smixm.md),
[`spobj()`](https://rootcoder007.github.io/crimlab/reference/spobj.md),
[`spsamp()`](https://rootcoder007.github.io/crimlab/reference/spsamp.md),
[`spxy()`](https://rootcoder007.github.io/crimlab/reference/spxy.md),
[`trsurf()`](https://rootcoder007.github.io/crimlab/reference/trsurf.md),
[`vgemp()`](https://rootcoder007.github.io/crimlab/reference/vgemp.md),
[`vgfit()`](https://rootcoder007.github.io/crimlab/reference/vgfit.md)

## Examples

``` r
set.seed(1)
p <- cbind(x = runif(30), y = runif(30))
v <- p[, 1] + rnorm(30, sd = 0.1)
bkrig(p, v = v, blocks = list(rbind(c(0, 0), c(0.5, 0.5)),
                              rbind(c(0.5, 0.5), c(1, 1))),
      range = 0.3)
#>         est        se
#> 1 0.3144136 0.1899560
#> 2 0.7393122 0.2033575
```
