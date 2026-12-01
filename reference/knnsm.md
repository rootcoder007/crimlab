# Nearest-neighbour smoother

Smooths \\y\\ on one or more predictors by the mean of \\y\\ over the
\\k\\ nearest rows (Berk 2016, ch. 2): a running mean whose window holds
a fixed number of neighbours rather than a fixed width, so that it
widens where the data are sparse.

## Usage

``` r
knnsm(x, y, k = NULL, span = 0.25, newx = NULL)

# S3 method for class 'knnsm'
print(x, ...)

# S3 method for class 'knnsm'
plot(x, main = NULL, col = NULL, pal = NULL, ...)
```

## Arguments

- x:

  The predictors: a numeric vector or matrix, no missing values.

- y:

  The response: one number per row of `x`.

- k:

  `NULL` (the default) to set it from `span`, or the number of
  neighbours: one whole number from 1 to \\n\\.

- span:

  Used when `k` is `NULL`: the share of the rows in each neighbourhood,
  from 0 to 1. Default `0.25`.

- newx:

  `NULL` (the default) for no predictions, or points at which to smooth:
  a vector (one predictor) or a matrix with the columns of `x`.

- ...:

  Not used.

- main, col, pal:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): title,
  colour of the smooth, palette.

## Value

An object of class `knnsm`, a list: `fit`, \\\hat f(x_i)\\; `nn`,
\\\|N_k(x_i)\|\\; `pred`, \\\hat f\\ at `newx` (or `NULL`); `k`; `df`;
`rss`; `gcv`; `x`, `y`. [`print()`](https://rdrr.io/r/base/print.html)
and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (one
predictor: the data and the smooth) return their argument invisibly.

## Setting and estimator

Rows \\i = 1, \dots, n\\ with predictors \\x_i \in R^p\\ (one column: a
scatterplot smoother) and response \\y_i\\. For a point \\z\\ let
\\d_i(z) = \lVert x_i - z \rVert\\ (Euclidean, on the scales given) and
\\d\_{(k)}(z)\\ the \\k\\-th smallest of them. The neighbourhood is
\\N_k(z) = \\i : d_i(z) \le d\_{(k)}(z)\\\\ (rows tied at the \\k\\-th
distance are all kept, so it may hold more than \\k\\ rows) and \$\$\hat
f(z) = \frac{1}{\|N_k(z)\|} \sum\_{i \in N_k(z)} y_i,\$\$ an estimate of
\\f(z) = E\[Y \mid X = z\]\\. Without `k`, \\k = \max(1, \lfloor span
\cdot n + 1/2 \rfloor)\\.

## Degrees of freedom and GCV

The fit at the data is \\\hat y = S y\\ with \\S\_{ij} =
1/\|N_k(x_i)\|\\ for \\j \in N_k(x_i)\\; each row is its own neighbour
(distance 0), so the effective degrees of freedom (Hastie and Tibshirani
1990, sec. 3.5) are \$\$df = \operatorname{tr} S = \sum_i
\frac{1}{\|N_k(x_i)\|},\$\$ and with \\RSS = \sum_i (y_i - \hat
y_i)^2\\, \\GCV = n \\ RSS / (n - df)^2\\ (Craven and Wahba 1978), a
criterion for choosing \\k\\. No standard errors: \\S\\ is not symmetric
and the bias is not estimated.

## Algorithm

For each point all \\n\\ squared distances, the \\k\\-th smallest by
selection (`std::nth_element`): time \\O(n (n + n_z) p)\\, memory
\\O(n)\\. Nothing random.

## Assumptions and what is not done

The smoother is consistent for a continuous \\f\\ when \\k \to \infty\\
and \\k/n \to 0\\. Its bias is largest at the edges of the data, where
every neighbour lies on one side (Berk's caution). Columns are used on
the scales given: scale them first when they are not comparable. No
missing values; no weights; no local slopes (see
[`lwss()`](https://rootcoder007.github.io/crimlab/reference/lwss.md) for
local regression).

## References

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

Hastie, T. J. and Tibshirani, R. J. (1990). *Generalized Additive
Models*. Chapman and Hall, London, secs. 2.3, 3.5.

Craven, P. and Wahba, G. (1978). Smoothing noisy data with spline
functions. *Numerische Mathematik*, 31(4), 377-403.
[doi:10.1007/BF01404567](https://doi.org/10.1007/BF01404567)

## See also

[`lwss()`](https://rootcoder007.github.io/crimlab/reference/lwss.md),
[`splfit()`](https://rootcoder007.github.io/crimlab/reference/splfit.md),
[`knnfit()`](https://rootcoder007.github.io/crimlab/reference/knnfit.md)
for classification.

## Examples

``` r
set.seed(2)
age <- sort(runif(80, 15, 60))
y <- 10 * exp(-(age - 22)^2 / 60) + rnorm(80)
s <- knnsm(age, y, k = 9, newx = c(20, 40))
s$pred
#> [1]  9.5730353 -0.4005595
plot(s)
```
