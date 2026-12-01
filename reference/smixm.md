# Spatial linear mixed model by REML

The model `v = Z beta + delta + e`, `delta ~ N(0, sigma2 R_phi)` with
the exponential correlation `R_phi = exp(-h / phi)` and a nugget
`e ~ N(0, tau2 I)`, `tau2 = nu sigma2`, by restricted maximum likelihood
(Patterson and Thompson 1971; Schabenberger and Gotway 2005, ch. 5). The
search is R's Nelder-Mead
([`optim()`](https://rdrr.io/r/stats/optim.html), 400 evaluations,
relative tolerance `1e-6`) on `(log phi, log nu)` from
`(log(h / 3), log(0.1))`, `h` the largest distance (at least 1).

## Usage

``` r
smixm(v, z = NULL, x, y = NULL)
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

A list of class `smixm`: `coef`, `se`, `sigma2`, `tau2`, `phi`, `conv`
and `n`. [`summary()`](https://rdrr.io/r/base/summary.html) gives the
table of coefficients.

## Details

**Model.** \\v \sim N(Z\beta, \sigma^2 V\_\theta)\\, \\V\_\theta =
R\_\phi + \nu I\\, \\(R\_\phi)\_{ij} = \exp(-h\_{ij}/\phi)\\,
\\h\_{ij}\\ the Euclidean distance, \\\theta = (\phi, \nu)\\, \\Z\\ of
rank \\p \< n\\. So the partial sill is \\\sigma^2\\, the nugget
\\\tau^2 = \nu \sigma^2\\ and the total sill \\\sigma^2 + \tau^2\\;
`phi` is a scale, as in
[`sglmx()`](https://rootcoder007.github.io/crimlab/reference/sglmx.md).

**Estimator.** For fixed \\\theta\\, \\\hat\beta(\theta) = (Z^\top
V^{-1} Z)^{-1} Z^\top V^{-1} v\\, \\Q(\theta) = (v - Z\hat\beta)^\top
V^{-1} (v - Z\hat\beta)\\ and \\\hat\sigma^2(\theta) = Q/(n - p)\\, the
restricted (residual) maximum likelihood value. The objective is the
negative restricted log-likelihood with \\\sigma^2\\ profiled out, up to
the constant \\-\tfrac12 \log\|Z^\top Z\|\\: \$\$-\ell_R(\theta) =
\tfrac{1}{2}\big\[\log\|V\_\theta\| + \log\|Z^\top V\_\theta^{-1} Z\| +
(n - p)\log(2\pi\hat\sigma^2(\theta)) + (n - p)\big\].\$\$ It is
minimised over \\(\log\phi, \log\nu)\\ by the Nelder-Mead simplex of
[`optim()`](https://rdrr.io/r/stats/optim.html) (reflection 1,
contraction 0.5, expansion 2; first simplex step \\0.1 \max_j
\|\theta_j\|\\) from \\(\log(h\_{\max}/3), \log 0.1)\\, \\h\_{\max}\\
the largest distance or 1 if smaller. It stops when the spread of the
function values over the simplex is at most \\10^{-6}(\|f_0\| +
10^{-6})\\, \\f_0\\ the value at the start, as
[`optim()`](https://rdrr.io/r/stats/optim.html) does (`conv = TRUE`), or
after 400 evaluations or a shrink that fails to reduce the simplex
(`conv = FALSE`: the best point found is still returned). A \\\theta\\
at which \\V\\ is not numerically positive definite, or \\\hat\sigma^2
\le \sqrt{\epsilon}\max(1, \lVert L^{-1} v \rVert^2 / n)\\ (\\L\\ the
Cholesky factor of \\V\\), is given the value \\10^{12}\\. Each
evaluation is \\O(n^3)\\.

**Variance.** At \\\hat\theta\\, \$\$\mathrm{se}(\hat\beta_j) =
\sqrt{\hat\sigma^2 \[(Z^\top V\_{\hat\theta}^{-1} Z)^{-1}\]\_{jj}},\$\$
which treats \\\theta\\ as known (no Kenward-Roger or similar
correction). [`summary()`](https://rdrr.io/r/base/summary.html) gives
the Wald ratio `z = est / se`; no p-value, interval, likelihood or
standard error of \\\hat\theta\\ is returned.

**Relation to other software.** The estimates agree with the REML fit of
`geoR::likfit(lik.method = "REML")` with an exponential covariance and
an estimated nugget to the tolerance of the two optimisers
(`tau2 / sigma2` is geoR's relative nugget).

## Setting and notation

As in
[`sglmx()`](https://rootcoder007.github.io/crimlab/reference/sglmx.md),
with the nugget ratio \\\nu\\, \\\tau^2 = \nu \sigma^2\\ and \\\theta =
(\phi, \nu)\\.

## Assumptions

A Gaussian process with exponential covariance plus independent
measurement error, isotropic and stationary; REML treats \\\theta\\ as
known in the standard errors.

## References

Patterson, H. D. and Thompson, R. (1971). Recovery of inter-block
information when block sizes are unequal. *Biometrika*, 58(3), 545-554.
[doi:10.1093/biomet/58.3.545](https://doi.org/10.1093/biomet/58.3.545)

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
[`sglmx()`](https://rootcoder007.github.io/crimlab/reference/sglmx.md),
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
smixm(1 + 2 * p[, 1] + rnorm(40, sd = 0.3), cbind(1, p[, 1]), p)
#> smixm: spatial linear mixed model by REML, 40 points
#>         z1         z2     sigma2       tau2        phi 
#> 0.96148075 2.14380681 0.06465755 0.01544588 0.03247176 
```
