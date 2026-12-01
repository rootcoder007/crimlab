# Leave-one-out cross-validation of ordinary kriging

Predicts each value from all the others by ordinary kriging with the
exponential covariance of
[`bkrig()`](https://rootcoder007.github.io/crimlab/reference/bkrig.md),
and summarises the residuals by the mean squared prediction error
`MSPE = (1 / n) sum (Z(s_i) -` `Z_-i(s_i))^2`, its root and the mean
absolute error (Schabenberger and Gotway 2005, ch. 4). Comparing it
across covariance parameters chooses among them.

## Usage

``` r
krigcv(x, y = NULL, v, nugget = 0, sill = 1, range = 1)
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

- nugget, sill, range:

  The covariance: `nugget` from 0, `sill` at least `nugget`, `range`
  positive. Defaults `sill = 1`, `range = 1`.

## Value

A list of class `krigcv`: `mspe`, `rmspe`, `mae` and `resid` (the
leave-one-out residuals).

## Details

The model and the covariance \\C(h) = c_1 e^{-h/a} + c_0 \mathbf{1}\\h =
0\\\\ are those of
[`bkrig()`](https://rootcoder007.github.io/crimlab/reference/bkrig.md)
(\\c_0\\ = `nugget`, \\c_1\\ = `sill - nugget`, \\a\\ = `range`). For
each \\i\\, the ordinary kriging weights \\\lambda^{(-i)}\\ of the other
\\n - 1\\ points solve \$\$\begin{pmatrix} \mathbf{C}\_{-i} & \mathbf{1}
\\ \mathbf{1}^\top & 0 \end{pmatrix} \begin{pmatrix} \lambda^{(-i)} \\ m
\end{pmatrix} = \begin{pmatrix} c\_{-i}(s_i) \\ 1 \end{pmatrix},\$\$
\\\mathbf{C}\_{-i}\\ the covariance matrix of the other points and
\\c\_{-i}(s_i)\\ their covariances with \\s_i\\ (without the nugget
unless a point coincides with \\s_i\\). Then \$\$r_i = Z(s_i) - \sum\_{j
\ne i} \lambda^{(-i)}\_j Z(s_j), \quad \mathrm{mspe} = \frac{1}{n}\sum_i
r_i^2, \quad \mathrm{rmspe} = \sqrt{\mathrm{mspe}}, \quad \mathrm{mae} =
\frac{1}{n}\sum_i \|r_i\|.\$\$ Each of the \\n\\ systems is solved
afresh by LU with partial pivoting, \\O(n^4)\\ in all. The kriging
variances are not returned, so standardised residuals are not formed. At
least 3 points are needed; a singular system (two points at the same
place with `nugget = 0`) is refused. The residuals equal `residual` of
`gstat::krige.cv()` with
`vgm(psill = sill - nugget, "Exp", range, nugget)`.

## Setting and notation

As in
[`bkrig()`](https://rootcoder007.github.io/crimlab/reference/bkrig.md);
\\\hat Z\_{-i}(s_i)\\ the ordinary kriging prediction of \\v_i\\ from
the other \\n - 1\\ values, \\r_i = v_i - \hat Z\_{-i}(s_i)\\;
\\\mathrm{mspe} = n^{-1} \sum r_i^2\\, \\\mathrm{rmspe} =
\sqrt{\mathrm{mspe}}\\, \\\mathrm{mae} = n^{-1} \sum \|r_i\|\\.

## Algorithm

\\n\\ ordinary kriging fits, each leaving one point out.

## Assumptions

Those of
[`bkrig()`](https://rootcoder007.github.io/crimlab/reference/bkrig.md);
the criterion compares covariance parameters on the same data.

## References

Schabenberger, O. and Gotway, C. A. (2005). *Statistical Methods for
Spatial Data Analysis*. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9781315275086](https://doi.org/10.1201/9781315275086)

## See also

Other geostatistics:
[`bkrig()`](https://rootcoder007.github.io/crimlab/reference/bkrig.md),
[`crsof()`](https://rootcoder007.github.io/crimlab/reference/crsof.md),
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
krigcv(p, v = rnorm(30), range = 0.2)
#> krigcv: leave-one-out kriging of 30 values
#>      mspe     rmspe       mae 
#> 0.7067174 0.8406648 0.7098562 
```
