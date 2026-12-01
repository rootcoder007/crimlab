# Regression splines of several predictors

Fits \\y\\ by least squares on an additive regression spline of one or
more predictors: piecewise linear (`deg = 1`) or cubic (`deg = 3`) in
each column, with knots at given values or at quantiles (Berk 2016, ch.
2). The curve of each predictor bends only at its knots; the fitted
values come with their classical standard errors and intervals.

## Usage

``` r
rspfit(x, y, deg = 1, k = 3, knots = NULL, newx = NULL, level = 0.95)

# S3 method for class 'rspfit'
print(x, ...)

# S3 method for class 'rspfit'
plot(x, main = NULL, col = NULL, pal = NULL, ...)
```

## Arguments

- x:

  The predictors: a numeric vector or matrix (or data frame of numeric
  columns), no missing values, no constant column. For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), an `rspfit`
  object.

- y:

  The response: one number per row of `x`.

- deg:

  The degree: 1 (piecewise linear) or 3 (cubic). Default 1.

- k:

  The number of knots of each column at its quantiles, from 0 (a global
  polynomial), when `knots` is `NULL` (default 3).

- knots:

  `NULL` (the default) for `k` knots at the quantiles of each column, or
  a list of one vector of knots per column (a vector for one predictor).

- newx:

  `NULL` (the default; `pred` is then `NULL`), or points at which to
  predict, with the columns of `x`.

- level:

  The level of the intervals, between 0 and 1 (default 0.95).

- ...:

  Not used.

- main, col, pal:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): title,
  colour of the fit, palette.

## Value

An object of class `rspfit`, a list: `coef` and `se`; `fit`, a data
frame (`fit`, `se`, `lo`, `hi`) for the rows; `pred`, the same at `newx`
(or `NULL`); `sigma`; `df`, \\n - q\\; `rss`; `knots`, a list per
column; `shift` and `scale`, \\a_j\\ and \\s_j\\; `deg`, `level`, `x`,
`y`. [`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (the data and
the fit, one predictor) return their argument invisibly.

## Model and estimator

Rows \\i = 1, \dots, n\\, predictors \\x\_{ij}\\, \\j = 1, \dots, p\\,
with minimum \\a_j\\ and range \\s_j\\; scaled values \\z\_{ij} =
(x\_{ij} - a_j)/s_j\\ and knots \\\kappa\_{j1} \< \dots \<
\kappa\_{jK_j}\\ strictly inside the range (default: the quantiles
\\q/(k+1)\\, \\q = 1, \dots, k\\, type 7). The model is \$\$E\[y_i\] =
\beta_0 + \sum\_{j=1}^p \Big( \sum\_{d=1}^{D} \beta\_{jd} z\_{ij}^d +
\sum\_{l=1}^{K_j} \theta\_{jl} \big( (x\_{ij} - \kappa\_{jl})/s_j
\big)\_+^D \Big),\$\$ with \\D\\ = `deg` and \\(u)\_+ = \max(u, 0)\\:
the truncated-power basis, continuous with \\D - 1\\ continuous
derivatives at each knot. The coefficients are those of this scaled
basis (`coef`, in the order intercept, then for each column its powers
and its knots); the fitted values do not depend on the scaling. With the
basis matrix \\X\\ (\\q\\ columns), \\\hat\beta = (X'X)^{-1}X'y\\ by
Householder QR, \\\hat\sigma^2 = RSS/(n - q)\\,
\\\widehat{Var}(\hat\beta) = \hat\sigma^2 (X'X)^{-1}\\, and at a point
with basis row \\b\\ the fit \\b'\hat\beta\\ has standard error
\\\hat\sigma \sqrt{b'(X'X)^{-1}b}\\ and the interval \\b'\hat\beta \pm
t\_{n-q, (1+level)/2} \cdot se\\.

## Assumptions and what is not done

The intervals assume the additive spline is the true mean function with
independent errors of constant variance: Berk (2016, ch. 2) stresses
that with knots chosen by looking at the data they are too narrow and
that the fit is then a description, not a model (see
[`ssinf()`](https://rootcoder007.github.io/crimlab/reference/ssinf.md)
for inference after selection by sample splitting). No interactions
between predictors (see
[`tpsreg()`](https://rootcoder007.github.io/crimlab/reference/tpsreg.md)
for a surface in two predictors); outside the range of a column the
polynomial pieces are extrapolated, unlike the natural spline of
[`splfit()`](https://rootcoder007.github.io/crimlab/reference/splfit.md).
No missing values, no weights; knot choice is not automatic beyond
quantiles.

## References

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of
Statistical Learning*, 2nd ed. Springer, New York, ch. 5.
[doi:10.1007/978-0-387-84858-7](https://doi.org/10.1007/978-0-387-84858-7)

## See also

[`splfit()`](https://rootcoder007.github.io/crimlab/reference/splfit.md)
(natural, P- and smoothing splines of one predictor),
[`gamfit()`](https://rootcoder007.github.io/crimlab/reference/gamfit.md).

## Examples

``` r
set.seed(1)
age <- runif(200, 15, 60)
prior <- rpois(200, 3)
y <- pmax(30 - age, 0) / 5 + 0.4 * prior + rnorm(200)
f <- rspfit(cbind(age, prior), y, deg = 1, knots = list(c(25, 35), 3))
f
#> Regression spline, degree 1, knots per column: 2, 1; sigma 1.015 on 194 df
g <- rspfit(age, y, deg = 3, k = 3)
plot(g)
```
