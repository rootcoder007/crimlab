# Spatial linear model by profile maximum likelihood

The Gaussian spatial linear model `v = Z beta + delta + e`, `delta` a
Gaussian process with covariance `sigma2 exp(-h / phi)`, without a
nugget (Schabenberger and Gotway 2005, ch. 5). The range `phi` is found
by maximising the profile likelihood with Brent's method on `log(phi)`
over `[log(max(h / 100, 0.001)),` `log(max(3 h, 1))]`, `h` the largest
distance, as R's [`optimize()`](https://rdrr.io/r/stats/optimize.html)
runs it; `beta` follows by generalised least squares. The standard
errors use `sigma2` estimated with `n - p` degrees of freedom.

## Usage

``` r
sglmx(v, z = NULL, x, y = NULL)
```

## Arguments

- v:

  The outcome: finite numbers, one per point.

- z:

  The design: `NULL` for an intercept alone, or a numeric matrix (or
  vector, or data frame) with one row per point; an intercept is not
  added.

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

## Value

A list of class `sglmx`: `coef`, `se`, `sigma2`, `phi`, `tau2` (the
nugget, 0) and `n`. [`summary()`](https://rdrr.io/r/base/summary.html)
gives the table of coefficients.

## Details

**Model.** \\v \sim N(Z\beta, \sigma^2 R\_\phi)\\ with \\(R\_\phi)\_{ij}
= \exp(-h\_{ij}/\phi) + 10^{-8} \mathbf{1}\\i = j\\\\, \\h\_{ij}\\ the
Euclidean distance between points \\i\\ and \\j\\ and \\Z\\ of rank \\p
\< n\\. The \\10^{-8}\\ keeps \\R\_\phi\\ positive definite; there is no
nugget otherwise.

**Estimator.** For fixed \\\phi\\, \$\$\hat\beta(\phi) = (Z^\top
R\_\phi^{-1} Z)^{-1} Z^\top R\_\phi^{-1} v, \quad Q(\phi) = (v -
Z\hat\beta)^\top R\_\phi^{-1} (v - Z\hat\beta),\$\$ and, with
\\\sigma^2\\ profiled out at \\Q/n\\, the negative profile
log-likelihood \$\$-\ell_p(\phi) = \tfrac{1}{2}\big\[n \log(2\pi
Q(\phi)/n) + \log \|R\_\phi\| + n\big\]\$\$ is minimised over \\\log\phi
\in \[\log \max(h\_{\max}/100, 10^{-3}), \log \max(3 h\_{\max}, 1)\]\\
by Brent's golden-section and parabolic search with tolerance
\\\epsilon^{1/4}\\ on \\\log\phi\\, \\\epsilon\\ the double precision
machine epsilon (the default of
[`optimize()`](https://rdrr.io/r/stats/optimize.html)). The search finds
a local minimum in that interval; a maximum outside it is returned at
the end point without warning. Each evaluation costs a Cholesky
factorisation, \\O(n^3)\\.

**Variance.** Returned are \\\hat\phi\\, \\\hat\beta =
\hat\beta(\hat\phi)\\, \$\$\hat\sigma^2 = \frac{Q(\hat\phi)}{n - p},
\qquad \mathrm{se}(\hat\beta_j) = \sqrt{\hat\sigma^2\\\[(Z^\top
R\_{\hat\phi}^{-1} Z)^{-1}\]\_{jj}},\$\$ so `sigma2` is not the maximum
likelihood value \\Q/n\\; the standard errors treat \\\phi\\ as known.
[`summary()`](https://rdrr.io/r/base/summary.html) gives the Wald ratio
`z = est / se`; no p-value or interval is returned (\\z\\ is
approximately standard normal for large \\n\\).

**Relation to other software.** The estimates of \\\beta\\ and \\\phi\\
agree with `geoR::likfit()` with the nugget fixed at 0 to the tolerance
of the two optimisers, and its \\\hat\sigma^2\\ is
`sigma2 * (n - p) / n`. For a nugget, use
[`smixm()`](https://rootcoder007.github.io/crimlab/reference/smixm.md).

## Setting and notation

Points \\i = 1, \dots, n\\ with outcome \\v_i\\, design rows \\z_i\\
(\\Z\\, rank \\p\\), distances \\h\_{ij}\\; \\\beta\\, \\\sigma^2\\,
\\\phi\\ as above.

## Assumptions

A Gaussian process with exponential covariance and no nugget, isotropic
and stationary; the standard errors treat \\\phi\\ as known and are
large-sample.

## References

Schabenberger, O. and Gotway, C. A. (2005). *Statistical Methods for
Spatial Data Analysis*. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9781315275086](https://doi.org/10.1201/9781315275086)

## See also

Other geostatistics:
[`bkrig()`](https://rootcoder007.github.io/crimlab/reference/bkrig.md),
[`crsof()`](https://rootcoder007.github.io/crimlab/reference/crsof.md),
[`krigcv()`](https://rootcoder007.github.io/crimlab/reference/krigcv.md),
[`lfspec()`](https://rootcoder007.github.io/crimlab/reference/lfspec.md),
[`okrge()`](https://rootcoder007.github.io/crimlab/reference/okrge.md),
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
p <- cbind(x = runif(40), y = runif(40))
z <- cbind(1, p[, 1])
sglmx(1 + 2 * p[, 1] + rnorm(40, sd = 0.2), z, p)
#> sglmx: spatial linear model, exponential covariance, 40 points
#>         z1         z2     sigma2        phi 
#> 0.97349153 2.09618531 0.03478370 0.01495528 
```
