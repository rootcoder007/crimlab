# Spatial regression: lag, error and combined models

Fits the spatial lag model, the spatial error model, or both at once
(`"sac"`, one weights matrix \\W\\ for both), \$\$y = \rho W y + X
\beta + e, \qquad y = X \beta + u,\\ u = \lambda W u + e, \qquad y =
\rho W y + X \beta + u,\\ u = \lambda W u + e,\$\$ with \\e \sim N(0,
\sigma^2 I)\\, by maximum likelihood (Ord 1975; Anselin 1988): the
likelihood is concentrated in `rho` or `lambda` and maximised by Brent's
method on `(-1 / m, 1 / m)`, `m` the largest row sum of `W` (which
bounds its spectral radius), with `log |I - rho W|` from a dense LU
factorisation, so the cost grows as `n^3` per evaluation (at most 5000
units). The combined model is maximised over both parameters by Nelder
and Mead's simplex. Standard errors come from the inverse of the
expected information matrix (Anselin 1988, ch. 6); these are the
estimates of `spatialreg::lagsarlm()`, `errorsarlm()` and `sacsarlm()`.
`durbin = TRUE` adds the lags `W x` of the varying columns (the spatial
Durbin model, or the Durbin error model). `method = "2sls"` fits the lag
model by two-stage least squares with the instruments `W x` and `W^2 x`
(Kelejian and Prucha 1998), as `spatialreg::stsls()` does, without a
likelihood; its standard errors divide the residual sum of squares by
`n` less the coefficients.

## Usage

``` r
sarml(y, x, w, model = "lag", durbin = FALSE, method = "ml", int = TRUE)
```

## Arguments

- y:

  The outcome: finite numbers, one per unit.

- x:

  The covariates: a numeric vector, matrix or data frame with one row
  per unit (no intercept column when `int = TRUE`).

- w:

  `NULL` or inverse probability weights of the average effect, each
  above 1, in place of `ps`.

- model:

  `"lag"`, `"error"` or `"sac"` (default `"lag"`).

- durbin:

  `TRUE` to add the lagged covariates (default `FALSE`).

- method:

  `"ml"` or `"2sls"` (the lag model only). Default `"ml"`.

- int:

  `TRUE` to add an intercept (default `TRUE`).

## Value

A list of class `sarml`: `coef`, a data frame of `term` (the covariates,
`lag.` before a lagged one, then `rho` and/or `lambda`), `est`, `se`,
`z`, `p` (two-sided normal), `ols` and `olsse`; `fit`, a named vector:
`loglik` and `aic` (`NaN` for two-stage least squares), `s2` (the error
variance, the residual sum of squares over `n`), `llols` (the
log-likelihood of ordinary least squares) and `n`; `vcov`, the
covariance matrix of the coefficients, rows and columns for every
covariate, `rho` and `lambda` (`NaN` for the one not in the model);
`model`, `method`, `durbin`, `nlag` (the lagged covariates) and `w`.

## Details

Notation: units \\i = 1, \dots, n\\, \\X\\ the \\n \times p\\ design,
\\W\\ the weights. Algorithm: Brent's minimiser on \\(-1/m + 10^{-9},
1/m - 10^{-9})\\ to a tolerance of \\10^{-10}\\; the combined model's
simplex stops when its points are within \\10^{-11}\\ and their values
within \\10^{-12}\\ relative; a maximum on the boundary of the interval
is not an interior estimate. Assumptions: normal, homoskedastic errors;
\\W\\ known and exogenous; \\I - \rho W\\ invertible; the model's form
correct (a lag and an error process are hard to tell apart).

Next to each coefficient is ordinary least squares on the same columns
and its usual standard error: leaving out a real spatial lag biases
those coefficients, leaving out a spatial error leaves them unbiased but
their standard errors wrong. In a lag model a coefficient is not the
effect of its variable: see
[`spill()`](https://rootcoder007.github.io/crimlab/reference/spill.md).

## References

Anselin, L. (1988). *Spatial Econometrics: Methods and Models*. Kluwer,
Dordrecht.
[doi:10.1007/978-94-015-7799-1](https://doi.org/10.1007/978-94-015-7799-1)

Ord, K. (1975). Estimation methods for models of spatial interaction.
*Journal of the American Statistical Association*, 70(349), 120-126.
[doi:10.1080/01621459.1975.10480272](https://doi.org/10.1080/01621459.1975.10480272)

Kelejian, H. H. and Prucha, I. R. (1998). A generalized spatial
two-stage least squares procedure for estimating a spatial
autoregressive model with autoregressive disturbances. *Journal of Real
Estate Finance and Economics*, 17(1), 99-121.
[doi:10.1023/A:1007707430416](https://doi.org/10.1023/A%3A1007707430416)

## Examples

``` r
set.seed(1)
p <- cbind(x = runif(80), y = runif(80))
w <- spwt(p, k = 5)
W <- matrix(0, 80, 80)
W[cbind(w$i, w$j)] <- w$w
x <- rnorm(80)
y <- solve(diag(80) - 0.5 * W, 1 + 2 * x + rnorm(80))
f <- sarml(y, x, w)
f
#> sarml: lag model by ml, 80 units, log-likelihood -119.34 (OLS -128.625)
#>         term       est         se         z            p      ols     olsse
#>  (Intercept) 1.0772273 0.20235921  5.323342 1.018778e-07 1.973029 0.1375247
#>            x 1.9786039 0.12851286 15.396156 1.736932e-53 1.900068 0.1489361
#>          rho 0.4874943 0.08976277  5.430919 5.606463e-08      NaN       NaN
spill(f)
#>   term   direct indirect    total       sed       sei       set
#> 1    x 2.084212 1.776436 3.860648 0.1485669 0.6471067 0.7425332
```
