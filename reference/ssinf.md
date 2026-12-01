# Inference after model selection by sample splitting

Chooses predictors by forward stepwise least squares on one random part
of the data and tests and estimates the chosen model on the other part
(Berk 2016, ch. 2). Intervals and tests computed on the same data that
chose the model are not valid: they ignore the search, and are too
narrow and too often significant. On held-out rows they keep their
stated level for the coefficients of the chosen model, because those
rows took no part in choosing it. The naive intervals (the chosen model
refitted on all rows) are returned beside them for comparison.

## Usage

``` r
ssinf(
  x,
  y,
  frac = 0.5,
  crit = c("aic", "bic"),
  maxp = NULL,
  level = 0.95,
  seed = 1
)

# S3 method for class 'ssinf'
print(x, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix or data frame, no missing values. For
  [`print()`](https://rdrr.io/r/base/print.html), an `ssinf` object.

- y:

  The response: one number per row of `x`.

- frac:

  The share of the rows that selects: from 0 to 1, leaving at least 3
  rows on each side (default 0.5).

- crit:

  `"aic"` or `"bic"` (default `"aic"`).

- maxp:

  `NULL` (the default: \\\min(p, n_A - 2, n_B - 2)\\), or the most
  predictors to choose: one whole number from 0, capped at that bound.

- level:

  The level of the intervals, between 0 and 1 (default 0.95).

- seed:

  The seed of the split: one whole number from 0 to 2147483647 (default
  1).

- ...:

  Not used.

## Value

An object of class `ssinf`, a list: `sel`, the chosen columns in the
order they entered (names when `x` has them); `crit`, \\C\\ after each
step (the first for the intercept alone); `split` and `naive`, data
frames (`est`, `se`, `t`, `p`, `lo`, `hi`) for the intercept and the
chosen columns, on \\B\\ and on all rows, with their degrees of freedom
in attribute `df`; `rowsa`, the rows of \\A\\; `level`.
[`print()`](https://rdrr.io/r/base/print.html) returns its argument
invisibly.

## Setting and procedure

Rows \\i = 1, \dots, n\\, predictors \\x\_{ij}\\, \\j = 1, \dots, p\\,
response \\y_i\\. A random set \\A\\ of \\n_A = \lfloor frac \cdot n +
1/2 \rfloor\\ rows (the first \\n_A\\ of the order `sample.int(n)` draws
after `set.seed(seed)`, R's default generator;
[`tvtspl()`](https://rootcoder007.github.io/crimlab/reference/tvtspl.md)
draws the same) selects, the other \\n_B = n - n_A\\ rows \\B\\ infer.

Selection on \\A\\: start from the intercept; at each step add the
predictor that most reduces the residual sum of squares, and keep it
when it lowers \$\$C(M) = n_A \log(RSS_A(M)/n_A) + k \\ \|M\|,\$\$
\\\|M\|\\ the coefficients (intercept included), \\k = 2\\ (AIC) or
\\\log n_A\\ (BIC)
([`extractAIC()`](https://rdrr.io/r/stats/extractAIC.html) of R's `lm`);
stop otherwise, or after `maxp` predictors.

Inference on \\B\\: with \\X_B\\ the intercept and the chosen columns at
the rows of \\B\\ (\\q\\ columns), \\\hat\beta =
(X_B'X_B)^{-1}X_B'y_B\\, \\\hat\sigma^2 = RSS_B/(n_B - q)\\, \\se_j =
\hat\sigma \sqrt{\[(X_B'X_B)^{-1}\]\_{jj}}\\, the interval \\\hat\beta_j
\pm t\_{n_B - q, (1+level)/2} \\ se_j\\ and the two-sided p-value of
\\H_0: \beta_j = 0\\ from \\t = \hat\beta_j/se_j\\ on \\n_B - q\\
degrees of freedom. Exact under a normal linear model for \\y\\ given
the chosen columns; otherwise (Berk's view) they are intervals for the
best linear approximation within the chosen columns, valid in large
samples only with a sandwich variance, which is not done here.

## Assumptions and what is not done

The guarantee is conditional on the model chosen on \\A\\ and holds
because \\A\\ and \\B\\ are independent: rows that are not independent
(repeat offenders) must be split by person beforehand. The price is half
the data for each task, and another split gives another model. The
simultaneous intervals of Berk, Brown, Buja, Zhang and Zhao (2013,
PoSI), valid for any selection on all the data, and the exact
conditional (selective) inference of Lee, Sun, Sun and Taylor (2016) are
not computed: the help of their R packages (`PoSI`,
`selectiveInference`) describes them. Numeric predictors, no missing
values; ties in the reduction go to the first column.

## References

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

Berk, R., Brown, L., Buja, A., Zhang, K. and Zhao, L. (2013). Valid
post-selection inference. *The Annals of Statistics*, 41(2), 802-837.
[doi:10.1214/12-AOS1077](https://doi.org/10.1214/12-AOS1077)

Lee, J. D., Sun, D. L., Sun, Y. and Taylor, J. E. (2016). Exact
post-selection inference, with application to the lasso. *The Annals of
Statistics*, 44(3), 907-927.
[doi:10.1214/15-AOS1371](https://doi.org/10.1214/15-AOS1371)

## See also

[`tvtspl()`](https://rootcoder007.github.io/crimlab/reference/tvtspl.md),
[`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md).

## Examples

``` r
set.seed(11)
x <- matrix(rnorm(300), 60, dimnames = list(NULL, paste0("v", 1:5)))
y <- 1 + 2 * x[, 2] - x[, 4] + rnorm(60)
s <- ssinf(x, y, seed = 3)
s
#> Chosen on 30 rows: v2, v4, v5
#> Inference on the other rows (26 df):
#>                 est     se       t         p      lo      hi
#> (Intercept)  0.7590 0.1879  4.0403 4.209e-04  0.3728  1.1451
#> v2           1.9637 0.1943 10.1052 1.704e-10  1.5642  2.3631
#> v4          -1.1368 0.2244 -5.0658 2.825e-05 -1.5981 -0.6755
#> v5          -0.1455 0.1674 -0.8689 3.929e-01 -0.4896  0.1987
#> Naive, on all rows (ignores the selection):
#>                  est     se       t         p      lo      hi
#> (Intercept)  0.88579 0.1304  6.7940 7.575e-09  0.6246  1.1470
#> v2           2.02477 0.1320 15.3402 1.041e-21  1.7604  2.2892
#> v4          -1.03814 0.1384 -7.5017 5.128e-10 -1.3154 -0.7609
#> v5           0.04519 0.1325  0.3409 7.344e-01 -0.2203  0.3107
```
