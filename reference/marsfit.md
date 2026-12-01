# Multivariate adaptive regression splines (MARS)

Fits a numeric response by a sum of products of hinge functions chosen
from the data (Friedman 1991; Berk 2016, ch. 3): a piecewise-linear
regression whose knots, variables and (with `degree > 1`) interactions
are found by a forward search and pruned by generalised
cross-validation. A smooth relative of the regression tree.

## Usage

``` r
marsfit(
  x,
  y,
  degree = 1,
  nk = NULL,
  nknot = 50,
  thresh = 0.001,
  penalty = NULL,
  newx = NULL
)

# S3 method for class 'marsfit'
predict(object, newx, ...)

# S3 method for class 'marsfit'
print(x, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix or data frame, no missing values. For
  [`print()`](https://rdrr.io/r/base/print.html), a `marsfit` object.

- y:

  The response: one number per row of `x`.

- degree:

  The most factors in a term (1, the default: additive).

- nk:

  `NULL` (\\\min(200, \max(20, 2p)) + 1\\, as 'earth'), or the most
  terms of the forward pass, from 3.

- nknot:

  The most knots tried per variable and parent. Default 50.

- thresh:

  The forward pass stops when the best fall in RSS is below `thresh`
  times the RSS: from 0 to 1. Default 0.001.

- penalty:

  `NULL`, or \\d\\ of the GCV, from 0.

- newx:

  `NULL`, or rows at which to predict.

- object:

  A `marsfit` object.

- ...:

  Not used.

## Value

An object of class `marsfit`, a list: `coef` (named by the terms);
`terms`, a data frame of the hinges of the kept terms (`term`, `var`,
`knot`, `sign`); `fit`; `pred` (or `NULL`); `rss`; `gcv`; `rsq`; `nfwd`,
the terms of the forward pass; `path`, a data frame (`size`, `rss`,
`gcv`) of the backward pass; `nm`.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns \\\hat f\\
at `newx`; [`print()`](https://rdrr.io/r/base/print.html) its argument
invisibly.

## Model

Rows \\i = 1, \dots, n\\, \\x_i \in R^p\\, \\y_i\\. A hinge is \\h(x) =
\max(0, s(x_v - t))\\, \\s = \pm 1\\; a term \\B_m\\ is the intercept or
a product of hinges in distinct variables (at most `degree` of them);
the fit is \\\hat f(x) = \sum\_{m \in S} \hat\beta_m B_m(x)\\ with
least-squares \\\hat\beta\\.

## Algorithm

Forward pass (Friedman 1991, Algorithm 2): from \\\\1\\\\, repeatedly
add the pair \\B_m(x)\max(0, x_v - t)\\ and \\B_m(x)\max(0, t - x_v)\\
over parents \\B_m\\ of fewer than `degree` factors, variables \\v\\ not
in \\B_m\\ and knots \\t\\ among the distinct values of \\x_v\\ where
\\B_m \> 0\\ (the largest left out; when more than `nknot` remain,
`nknot` of them evenly spaced in rank, the first and last included) that
lowers the residual sum of squares most; a member of the pair that is a
linear combination of the current terms is not added. Each candidate is
scored exactly, by the projection of the residual on the pair
orthogonalised against the current terms (Gram-Schmidt, twice): \\O(n
M)\\ per candidate. Stop at `nk` terms, or when the best fall in RSS is
below `thresh` times the current RSS. Backward pass: from the \\M\\
forward terms, remove one at a time (never the intercept) the term whose
removal raises the RSS least (each subset refitted by least squares);
among the \\M\\ nested subsets keep the one of least \$\$GCV =
\frac{RSS/n}{(1 - C/n)^2}, \quad C = \|S\| + d \frac{\|S\| - 1}{2},\$\$
\\d\\ = `penalty` (default 2 for `degree = 1`, else 3), the criterion of
Friedman (1991) as 'earth' computes it. Nothing random.

## Relation to earth and what is not done

`earth::earth(x, y, degree =, nk =, thresh =, penalty =, pmethod = "backward")`
runs the same search, but with Friedman's fast updating, minimum spans
between knots (`minspan`, `endspan`) and its own knot set, so knots and
terms can differ slightly; on a hinge-shaped test function both find the
same variables and knots near the true one, this RSS no larger (tested).
No standard errors (Berk: they ignore the search), no generalised
(logistic) MARS, no linear-only predictors, no variable importance;
categorical columns must be coded as numbers. Time of the forward pass
about \\O(nk^3 \\ p \\ nknot \\ n)\\.

## References

Friedman, J. H. (1991). Multivariate adaptive regression splines. *The
Annals of Statistics*, 19(1), 1-67.
[doi:10.1214/aos/1176347963](https://doi.org/10.1214/aos/1176347963)

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 3, pp. 129-186.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

## See also

[`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md),
[`rspfit()`](https://rootcoder007.github.io/crimlab/reference/rspfit.md),
[`gamfit()`](https://rootcoder007.github.io/crimlab/reference/gamfit.md).

## Examples

``` r
set.seed(2)
x <- cbind(age = runif(150, 15, 60), prior = rpois(150, 3))
y <- 2 * pmax(30 - x[, 1], 0) / 10 + 0.5 * x[, 2] + rnorm(150, sd = 0.5)
f <- marsfit(x, y)
f
#> MARS: 5 of 21 terms kept; GCV 0.2844, R-squared 0.8763
#>    (Intercept)     h(prior-5)     h(5-prior) h(age-29.0246) h(age-18.3741) 
#>         5.0793         0.4449        -0.5606         0.2159        -0.2186 
predict(f, cbind(c(20, 40), c(1, 5)))
#> [1] 2.481275 2.721204
```
