# k-nearest-neighbour classification and regression

Forecasts each row from the `k` rows of `x` nearest to it: the vote
shares of the classes among them, or their mean outcome. The rows of `x`
themselves are forecast leaving each row out of its own neighbourhood. A
baseline for forests and boosting (James et al. 2021, chs. 2 and 4).

## Usage

``` r
knnfit(x, y, k = 5, scale = TRUE, newx = NULL, task = NULL)

# S3 method for class 'knnfit'
predict(object, newx, ...)

# S3 method for class 'knnfit'
print(x, digits = 4L, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix (or a data frame of numeric columns),
  at least two rows, no missing values.

- y:

  The outcome: numbers (regression) or classes (a factor, text or
  logical values).

- k:

  The number of neighbours: one whole number from 1 to the rows of `x`
  less one. Default `5`.

- scale:

  `TRUE` to standardise each column by the mean and standard deviation
  of `x` before the distances (a constant column is left out). Default
  `TRUE`.

- newx:

  `NULL` (the default) for no forecasts, or rows to forecast: a matrix
  with the columns of `x`.

- task:

  `NULL` (the default) to take classes for a factor, text or logical `y`
  and numbers otherwise; `"class"` to take a numeric `y` as class labels
  (as the command line and Python do by default for codes); or
  `"numeric"` (which needs a numeric `y`).

- object:

  A `knnfit` object.

- ...:

  Not used.

- digits:

  Significant digits printed. Default `4`.

## Value

An object of class `knnfit`, a list: `task` (`"class"` or `"numeric"`),
`k`; for classes `prob` (leave-one-out vote shares of the rows of `x`)
and `class`, and `conf`, the table of classes and forecasts; for numbers
`fit` and `mse`, the leave-one-out mean squared error; with `newx`,
`pprob` and `pred` (or `pred` alone); `x`, `y`, `ctr`, `scl` (`Inf` for
a column left out), `lev`; and `mdl`, the kept model (format "crimlab
model", kind "knnfit": `k`, `K` (0 for numbers), `ctr`, `scl` (0 for a
column left out), `x`, `y` (class codes from 0), `lev`), from which
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md),
the command line and Python forecast by the same kernel.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns the
forecasts at `newx` (a list of `class` and `prob` for classes);
[`print()`](https://rdrr.io/r/base/print.html) returns the object
invisibly.

## Estimator

With \\d(u, v) = \lVert u - v \rVert_2\\ on the (standardised) columns
and \\N_k(u)\\ the rows of `x` whose distance to \\u\\ is at most the
\\k\\-th smallest distance (so every row tied with the \\k\\-th is
included, as `class::knn(use.all = TRUE)`), the forecast is \$\$\hat P(Y
= c \mid u) = \frac{1}{\|N_k(u)\|} \sum\_{i \in N_k(u)} 1\\y_i = c\\\$\$
for classes (the class of largest share, the first in level order among
ties: [`class::knn()`](https://rdrr.io/pkg/class/man/knn.html) breaks
them at random) and \\\|N_k(u)\|^{-1} \sum\_{i \in N_k(u)} y_i\\ for
numbers. For a row of `x`, the row itself is left out of the candidates
(leave-one-out forecasts).

## Algorithm, assumptions and what is not done

All distances are computed: \\O(n m p)\\ time for \\m\\ rows forecast,
one row at a time. Squared distances within \\10^{-12}\\ (relative, for
squares above 1) of the \\k\\-th count as tied. The method assumes the
outcome changes smoothly with the predictors on the scale used; with
many columns the nearest rows are not near (the curse of dimensionality,
Hastie et al. 2009, ch. 2). No weighting of neighbours by distance, no
categorical predictors, no search tree.

## References

James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An
Introduction to Statistical Learning with Applications in R*, 2nd ed.
Springer, New York, sec. 2.2.3, 3.5 and 4.7.6.
[doi:10.1007/978-1-0716-1418-1](https://doi.org/10.1007/978-1-0716-1418-1)

Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of
Statistical Learning*, 2nd ed. Springer, New York, ch. 2, pp. 9-41, and
ch. 13, pp. 459-483.
[doi:10.1007/978-0-387-84858-7](https://doi.org/10.1007/978-0-387-84858-7)

Cover, T. M. and Hart, P. E. (1967). Nearest neighbor pattern
classification. *IEEE Transactions on Information Theory*, 13(1), 21-27.
[doi:10.1109/TIT.1967.1053964](https://doi.org/10.1109/TIT.1967.1053964)

## See also

[`ldafit()`](https://rootcoder007.github.io/crimlab/reference/ldafit.md),
[`nbfit()`](https://rootcoder007.github.io/crimlab/reference/nbfit.md),
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md).

## Examples

``` r
set.seed(1)
x <- cbind(a = runif(200), b = runif(200))
y <- factor(ifelse(x[, 1] > x[, 2], "yes", "no"))
f <- knnfit(x, y, k = 7)
f
#> Nearest neighbours: k = 7 of 200 rows
#> Leave-one-out error: 0.02 
#>       forecast
#> actual  no yes
#>    no   87   3
#>    yes   1 109
predict(f, cbind(a = c(0.9, 0.1), b = 0.5))$prob
#>      no yes
#> [1,]  0   1
#> [2,]  1   0
```
