# Conditional simulation of a Gaussian random field

Draws realisations of a Gaussian random field at target locations that
honour the observed values, by conditioning an unconditional simulation
on the data through kriging (Schabenberger and Gotway 2005, sec. 7.2.2):
the spread of the draws shows the uncertainty a single kriged map hides,
and functions of the field (the area above a threshold) can be computed
on each draw.

## Usage

``` r
grfsim(
  x,
  y = NULL,
  v,
  at,
  vgm,
  nsim = 1,
  krig = "ordinary",
  mean = NULL,
  seed = 42
)
```

## Arguments

- x, y:

  Data locations: `x` and `y` vectors, or a two-column matrix in `x`
  with `y = NULL`; planar.

- v:

  The observed values, one per data location.

- at:

  The targets: a two-column matrix or data frame.

- vgm:

  The variogram: a
  [`vgfit()`](https://rootcoder007.github.io/crimlab/reference/vgfit.md)
  result or a list with `model`, `nugget`, `psill`, `range`.

- nsim:

  The number of draws, from 1. Default `1`.

- krig:

  `"ordinary"` or `"simple"`. Default `"ordinary"`.

- mean:

  The known mean for simple kriging. `NULL` (the default) is accepted
  with `krig = "ordinary"`, which does not read it; with
  `krig = "simple"` it must be one number.

- seed:

  The seed of the normal draws. Default `42`.

## Value

A list of class `grfsim`: `sim` (a matrix, one row per target and one
column per draw), `pred`, `var` (the kriging predictor and variance),
`krig`, `nsim`, and `at`.

## Setting and notation

Data \\Z(s_1), \dots, Z(s_n)\\ at locations \\s_i\\; targets \\s\_{n+1},
\dots, s\_{n+m}\\. The field is second-order stationary and isotropic
with covariance \\C(h) = c_1 \rho(h/a) + c_0 1\\h = 0\\\\ from the
variogram `vgm` of
[`vgfit()`](https://rootcoder007.github.io/crimlab/reference/vgfit.md)
(nugget \\c_0\\, partial sill \\c_1\\, range \\a\\): \\\rho(r) =
e^{-r}\\ (exponential), \\1 - 1.5 r + 0.5 r^3\\ for \\r \< 1\\ and 0
beyond (spherical), \\e^{-r^2}\\ (Gaussian). The nugget is put on the
diagonal only (a measurement error or micro-scale term attached to each
listed point).

## Estimator

Let \\K\\ be the covariance of all \\N = n + m\\ points and \\K = R^\top
R\\ its Cholesky factorisation. An unconditional draw is \\S = R^\top
e\\, \\e \sim N(0, I_N)\\ (sec. 7.1). With \\p(s_0; W)\\ the kriging
predictor of \\W(s_0)\\ from \\W(s_1), \dots, W(s_n)\\, the conditional
draw is (eq. 7.1) \$\$Z_c(s_0) = p(s_0; Z) + S(s_0) - p(s_0; S_n).\$\$
Simple kriging (`krig = "simple"`, known mean \\\mu\\): \\p(s_0; Z) =
\mu + \lambda^\top (Z - \mu 1)\\ with \\C_n \lambda = c_0\\ (and
\\p(s_0; S_n) = \lambda^\top S_n\\ for the zero-mean draw); then the
draws have exactly the conditional distribution of the field given the
data, mean \\p(s_0; Z)\\ and variance \\\sigma^2 - \lambda^\top c\\,
\\\sigma^2 = c_0 + c_1\\. Ordinary kriging (`krig = "ordinary"`, unknown
constant mean): \\\[C_n\\ 1; 1^\top\\ 0\]\[\lambda; \mu_L\] = \[c;
1\]\\, \\p = \lambda^\top Z\\, kriging variance \\\sigma^2 -
\lambda^\top c - \mu_L\\; the draws then also carry the uncertainty of
the mean. `pred` and `var` are the kriging predictor and variance at the
targets; the mean and variance of the draws approach them as `nsim`
grows.

## Algorithm

One Cholesky factorisation (\\O(N^3)\\, \\N \le 4000\\), one LU solve of
the kriging system for all targets, then per draw \\N\\ normal deviates
drawn as R's [`rnorm()`](https://rdrr.io/r/stats/Normal.html) draws them
after `set.seed(seed)`, and \\O(N^2 + nm)\\. The draws are reproducible
across languages for a given seed.

## Assumptions and failure cases

Gaussianity, stationarity and a known covariance: the variogram is taken
as true, so its estimation uncertainty is not in the draws (a Bayesian
treatment would add it). A target at a data location, or two coincident
data, with `nugget = 0` make the joint covariance \\K\\ singular, and
the call is refused ("coincident points make the covariance matrix
singular: they need a nugget"); with a nugget the draw at a data
location does not reproduce the datum. Sequential Gaussian simulation,
simulated annealing and non-Gaussian (e.g. indicator) simulation are not
done.

## Relation to other software

Same conditioning as `gstat::krige(..., nsim =)` with a fixed variogram
(which uses sequential simulation, so draws differ but their
distribution agrees).

## References

Schabenberger, O. and Gotway, C. A. (2005). *Statistical Methods for
Spatial Data Analysis*, sec. 7.1-7.2, pp. 405-409. Chapman & Hall/CRC,
Boca Raton. ISBN 978-1-58488-322-7.

Journel, A. G. and Huijbregts, C. J. (1978). *Mining Geostatistics*.
Academic Press, London.

## See also

[`vgfit()`](https://rootcoder007.github.io/crimlab/reference/vgfit.md),
[`okrge()`](https://rootcoder007.github.io/crimlab/reference/okrge.md)

## Examples

``` r
set.seed(1)
p <- cbind(runif(30), runif(30))
v <- sin(3 * p[, 1]) + rnorm(30, sd = 0.1)
vg <- list(model = "exponential", nugget = 0.01, psill = 0.5, range = 0.3)
g <- as.matrix(expand.grid(seq(0, 1, 0.25), seq(0, 1, 0.25)))
s <- grfsim(p, v = v, at = g, vgm = vg, nsim = 50, seed = 2)
cbind(pred = s$pred, simmean = rowMeans(s$sim))[1:5, ]
#>           pred   simmean
#> [1,] 0.4722191 0.4768013
#> [2,] 0.7961392 0.8245608
#> [3,] 0.9488250 0.9430265
#> [4,] 0.8034661 0.7769791
#> [5,] 0.5302448 0.5356515
```
