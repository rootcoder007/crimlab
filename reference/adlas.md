# Adaptive lasso and lasso with penalty factors

The lasso path of a numeric response with a weight on the penalty of
each coefficient: the adaptive lasso of Zou (2006), whose weights come
from initial estimates so that large effects are shrunk less, or any
penalty factors (0 to keep a predictor unpenalised, for instance prior
record in a model that must keep it). Berk (2016, ch. 2 and its
penalised fits) treats the lasso as a selection device whose
coefficients are not to be read as effects; the weights make its
selection consistent under conditions Zou gives.

## Usage

``` r
adlas(
  x,
  y,
  gamma = 1,
  init = NULL,
  pf = NULL,
  lambda = NULL,
  nlam = 100,
  lmr = 0.001,
  fold = 10,
  seed = 1,
  tol = 1e-10,
  maxit = 1e+05
)

# S3 method for class 'adlas'
coef(object, s = "min", ...)

# S3 method for class 'adlas'
predict(object, newx, s = "min", ...)

# S3 method for class 'adlas'
print(x, ...)

# S3 method for class 'adlas'
plot(x, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix or data frame, no missing values. For
  [`print()`](https://rdrr.io/r/base/print.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), an `adlas`
  object (`object` for [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html)).

- y:

  The response: one number per row of `x`.

- gamma:

  The power \\\gamma\\ of the adaptive weights: one number from 0 (0:
  the plain lasso on these scales). Default `1`.

- init:

  `NULL` (least squares), or initial estimates, one per column.

- pf:

  `NULL` (the adaptive weights), or penalty factors, one per column,
  from 0 (used instead of the adaptive weights).

- lambda:

  `NULL` (a path of `nlam` values from \\\lambda\_{max}\\, see
  Algorithm), or a decreasing path of penalties from 0.

- nlam, lmr:

  The length of a path chosen here and the ratio of its last to its
  first value (above 0). Defaults `nlam = 100`, `lmr = 0.001`.

- fold:

  0, or the folds of cross-validation: from 2 to \\n\\. Default `10`.

- seed:

  The seed of the folds: one whole number from 0. Default `1`.

- tol, maxit:

  The convergence threshold and the most passes. Defaults `tol = 1e-10`,
  `maxit = 1e5`.

- object:

  An `adlas` object.

- s:

  The penalty for [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html): `"min"` or
  `"1se"` (with cross-validation), or the index of a `lambda` of the
  path. Default `"min"`.

- ...:

  Not used.

- newx:

  Rows at which to predict, with the columns of `x`.

## Value

An object of class `adlas`, a list: `lambda`, `a0`, `beta` (\\p\\ by
`length(lambda)`), `df` (non-zero coefficients), `cvm`, `cvse`, `best`
(empty without folds), `w` (the weights; `Inf` for a column kept at 0),
`init`, `conv`. [`coef()`](https://rdrr.io/r/stats/coef.html) returns
the intercept and coefficients at `s`,
[`predict()`](https://rdrr.io/r/stats/predict.html) the fitted values at
`newx`; [`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (the
coefficient paths against \\\log\lambda\\) return their argument
invisibly.

## Estimator

Rows \\i = 1, \dots, n\\, predictors \\x_i \in R^p\\ on their own scales
(not standardised), response \\y_i\\. For each \\\lambda\\ of a
decreasing path, \$\$(\hat a_0, \hat b) = \arg\min\_{a_0, b}
\frac{1}{2n} \sum_i (y_i - a_0 - x_i' b)^2 + \lambda \sum_j w_j
\|b_j\|,\$\$ with \\w_j\\ = `pf` when given, else \\w_j = \|\tilde
b_j\|^{-\gamma}\\, \\\tilde b\\ = `init` or, by default, the
least-squares coefficients (Zou 2006). \\w_j = 0\\: \\b_j\\ is not
penalised; \\\tilde b_j = 0\\ (\\w_j = \infty\\): \\b_j = 0\\. The
solution satisfies, with \\r = y - \hat a_0 - X \hat b\\, \\x_j' r / n =
\lambda w_j \operatorname{sign}(\hat b_j)\\ when \\\hat b_j \ne 0\\ and
\\\|x_j' r\| / n \le \lambda w_j\\ otherwise (tested).

## Assumptions

Zou (2006, Section 2, p. 1419) assumes \\y_i = x_i'\beta^\* +
\epsilon_i\\ with iid errors of mean 0 and variance \\\sigma^2\\, and
\\X'X/n \to C\\ positive definite; \\\tilde b\\ root-\\n\\ consistent
(the least-squares default is) and \\\gamma \> 0\\. His Theorem 2 (p.
1420), in his scale \\\lambda_n = 2n\lambda\\: if \\\lambda_n/\sqrt n
\to 0\\ and \\\lambda_n n^{(\gamma - 1)/2} \to \infty\\, the set of
nonzero coefficients is selected with probability tending to 1 and the
nonzero coefficients are \\\sqrt n\\-asymptotically normal with
covariance \\\sigma^2 C\_{11}^{-1}\\, as if the true model were known.
Both are limits as \\n\\ grows with \\p\\ fixed; a \\\lambda\\ chosen by
cross-validation on one sample is not shown to satisfy them.

## Algorithm

Cyclical coordinate descent on centred columns (Friedman, Hastie and
Tibshirani 2010): \\b_j \leftarrow S(g_j + s_j b_j, \lambda w_j) /
s_j\\, \\g_j\\ the inner product of the centred column with the residual
over \\n\\, \\s_j\\ its mean square, \\S(u, t) =
\operatorname{sign}(u)(\|u\| - t)\_+\\; passes until no move \\s_j
\Delta_j^2\\ reaches `tol` (at most `maxit` passes in all, else `conv`
is `FALSE`), warm starts along the path. Without `lambda` the path has
`nlam` values from \\\lambda\_{max} = \max_j \|x_j' (y - \bar y)\| / (n
w_j)\\ (which zeroes every penalised coefficient when none is
unpenalised) down to `lmr` times it, evenly on the log scale. With
`fold` \\K \ge 2\\ the rows are dealt into folds (position \\q\\ of
`sample.int(n)` after `set.seed(seed)` goes to fold \\q \bmod K\\);
`cvm` is the mean over folds of the held-out mean squared error at each
\\\lambda\\, `cvse` their standard deviation over \\\sqrt K\\; `best`
the index of the minimum and of the largest \\\lambda\\ within one
standard error of it. The weights are computed once on all rows (not
within folds), as Zou's procedure is usually run: the cross-validated
error is then somewhat optimistic.

## Relation to glmnet and what is not done

`glmnet::glmnet(x, y, penalty.factor = w, standardize = FALSE)` solves
the same problem with its \\\lambda\\ equal to \\\lambda \sum_j w_j /
p\\ here (glmnet rescales the factors to sum to \\p\\); tested to
\\10^{-6}\\. Gaussian loss only; no standard errors (Berk: none are
valid after the lasso selects, see
[`ssinf()`](https://rootcoder007.github.io/crimlab/reference/ssinf.md));
no group or fused penalties; columns are not scaled (scale them first
for a scale-free lasso, or use
[`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md)).

## References

Zou, H. (2006). The adaptive lasso and its oracle properties. *Journal
of the American Statistical Association*, 101(476), 1418-1429.
[doi:10.1198/016214506000000735](https://doi.org/10.1198/016214506000000735)

Friedman, J., Hastie, T. and Tibshirani, R. (2010). Regularization paths
for generalized linear models via coordinate descent. *Journal of
Statistical Software*, 33(1), 1-22.
[doi:10.18637/jss.v033.i01](https://doi.org/10.18637/jss.v033.i01)

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

## See also

[`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md),
[`ssinf()`](https://rootcoder007.github.io/crimlab/reference/ssinf.md).

## Examples

``` r
set.seed(5)
x <- matrix(rnorm(400), 100, dimnames = list(NULL, paste0("v", 1:4)))
y <- 1 + 2 * x[, 1] - x[, 3] + rnorm(100)
f <- adlas(x, y, fold = 5)
coef(f, "1se")
#> (Intercept)          v1          v2          v3          v4 
#>   0.9722050   1.6957092   0.0000000  -0.6676066   0.0000000 
plot(f)
```
