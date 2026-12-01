# Linear and quadratic discriminant analysis

Classifies rows by the Gaussian model of each class: linear discriminant
analysis (one covariance matrix shared by the classes) or quadratic (one
per class), with posterior class probabilities, the canonical (Fisher)
discriminant variates for LDA, and forecasts at new rows. A baseline to
compare forests and boosting with (James et al. 2021, ch. 4).

## Usage

``` r
ldafit(x, y, type = c("lda", "qda"), prior = NULL, newx = NULL)

# S3 method for class 'ldafit'
predict(object, newx, ...)

# S3 method for class 'ldafit'
print(x, digits = 4L, ...)

# S3 method for class 'ldafit'
plot(x, main = NULL, col = NULL, pal = NULL, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix (or a data frame of numeric columns),
  no missing values. For the methods, a `ldafit` object.

- y:

  The class of each row: a factor (its levels in their order), or text,
  logical or numeric values (sorted).

- type:

  `"lda"` or `"qda"`. Default `"lda"`.

- prior:

  `NULL` (the default) for the class shares of `y`, or one probability
  per class (by name when named), positive and summing to 1.

- newx:

  `NULL` (the default) for no forecasts, or rows to forecast: a matrix
  with the columns of `x`.

- object:

  A `ldafit` object (for
  [`predict()`](https://rdrr.io/r/stats/predict.html)).

- ...:

  Not used.

- digits:

  Significant digits printed. Default `4`.

- main, col, pal:

  Title, colours and palette of the plot, for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

An object of class `ldafit`, a list: `type`; `lev`, the classes;
`prior`; `means`, a matrix (classes by columns); `cov`, the pooled
covariance (LDA) or a list of one per class (QDA); `post`, the posterior
probabilities of the rows of `x`; `class`, their forecasts (a factor);
`conf`, the table of classes and forecasts; for LDA `scaling` (the
directions, columns), `scores` and `eig` (the eigenvalues); `act`, the
class of each row (from 1); `ch`, `nm` and `xi`, the parts
[`predict()`](https://rdrr.io/r/stats/predict.html) uses; with `newx`,
`ppost` and `pred`; `mdl`, the kept model (format "crimlab model", kind
"ldafit": `type`, `prior`, `means`, `ch` the upper Cholesky factors side
by side, `lev`), from which
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md),
the command line and Python forecast without a refit, by the same kernel
in every language. [`predict()`](https://rdrr.io/r/stats/predict.html)
returns a list of `class` and `post` at `newx`;
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (LDA: the first
two canonical variates by class, or the histogram of the first when
there is one; QDA: the posterior of the forecast class by class) return
the object invisibly.

## Model and estimator

Rows \\i = 1, \dots, n\\ in classes \\k = 1, \dots, K\\ with \\n_k\\
rows; \\X \mid Y = k \sim N_p(\mu_k, \Sigma_k)\\ and \\P(Y = k) =
\pi_k\\. Estimates: \\\hat\mu_k\\ the class means; for LDA \\\Sigma_k =
\Sigma\\ estimated by the pooled \$\$\hat\Sigma = \frac{1}{n - K} \sum_k
\sum\_{i : y_i = k} (x_i - \hat\mu_k)(x_i - \hat\mu_k)^\top\$\$ and for
QDA \\\hat\Sigma_k\\ with divisor \\n_k - 1\\ (as
[`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html) and
[`MASS::qda()`](https://rdrr.io/pkg/MASS/man/qda.html)). The
discriminant score is \$\$\delta_k(x) = \log \pi_k - \tfrac12 \log
\|\hat\Sigma_k\| - \tfrac12 (x - \hat\mu_k)^\top \hat\Sigma_k^{-1} (x -
\hat\mu_k)\$\$ and the posterior \\P(Y = k \mid x) = e^{\delta_k(x)} /
\sum_l e^{\delta_l(x)}\\, computed after subtracting the largest score.
The forecast class is the one of largest posterior (the first among
ties).

## Canonical variates (LDA)

With \\\hat\Sigma_B = \sum_k n_k (\hat\mu_k - \bar x)(\hat\mu_k - \bar
x)^\top / (K - 1)\\, the discriminant directions \\a_1, a_2, \dots\\ are
the eigenvectors of \\\hat\Sigma^{-1} \hat\Sigma_B\\, scaled to \\a^\top
\hat\Sigma a = 1\\, by decreasing eigenvalue, at most \\\min(p, K - 1)\\
of them; `scores` are \\(x_i - \bar x)^\top a_j\\. Their signs are
arbitrary (here the first nonzero element of each is positive) and
[`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html) scales the same
way.

## Algorithm, assumptions and failure cases

Covariances by cross-products, inverses and determinants by the Cholesky
factor (\\O(n p^2 + K p^3)\\). A covariance matrix that is not positive
definite (collinear or constant columns, or for QDA a class with no more
rows than columns; in numbers, a column whose \\R^2\\ on the columns
before it exceeds \\1 - 10^{-12}\\) is refused: regularised discriminant
analysis is not done. The Gaussian model is an assumption: the posterior
probabilities are only as good as it is; the forecasts on the rows of
`x` are in-sample (resubstitution), so their error is optimistic.

## References

James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An
Introduction to Statistical Learning with Applications in R*, 2nd ed.
Springer, New York, ch. 4.
[doi:10.1007/978-1-0716-1418-1](https://doi.org/10.1007/978-1-0716-1418-1)

Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of
Statistical Learning*, 2nd ed. Springer, New York, ch. 4.
[doi:10.1007/978-0-387-84858-7](https://doi.org/10.1007/978-0-387-84858-7)

Fisher, R. A. (1936). The use of multiple measurements in taxonomic
problems. *Annals of Eugenics*, 7(2), 179-188.
[doi:10.1111/j.1469-1809.1936.tb02137.x](https://doi.org/10.1111/j.1469-1809.1936.tb02137.x)

## See also

[`knnfit()`](https://rootcoder007.github.io/crimlab/reference/knnfit.md),
[`nbfit()`](https://rootcoder007.github.io/crimlab/reference/nbfit.md),
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md),
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md).

## Examples

``` r
set.seed(1)
x <- cbind(a = rnorm(150), b = rnorm(150))
y <- factor(ifelse(x[, 1] + x[, 2] + rnorm(150) > 0, "yes", "no"))
f <- ldafit(x, y)
f
#> Linear discriminant analysis: 2 classes, 2 columns
#> Priors:
#>     no    yes 
#> 0.4867 0.5133 
#> Class means:
#>           a       b
#> no  -0.3405 -0.4034
#> yes  0.3653  0.4709
#> Resubstitution error: 0.2533 
#>       forecast
#> actual no yes
#>    no  51  22
#>    yes 16  61
predict(f, cbind(a = c(-1, 1), b = 0))$post
#>             no       yes
#> [1,] 0.7977129 0.2022871
#> [2,] 0.2048262 0.7951738
ldafit(x, y, "qda")$conf
#>       forecast
#> actual no yes
#>    no  50  23
#>    yes 16  61
```
