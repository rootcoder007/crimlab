# Support vector regression

Fits a numeric response by \\\epsilon\\-insensitive support vector
regression (Berk 2016, ch. 7): errors smaller than \\\epsilon\\ cost
nothing, larger ones cost linearly, and the fit is a kernel expansion
over the rows whose residuals reach the edge of the tube (the support
vectors). A robust alternative to least squares for counts of calls,
days in custody, response times.

## Usage

``` r
svrfit(
  x,
  y,
  kern = c("radial", "linear", "polynomial"),
  cost = 1,
  epsilon = 0.1,
  gamma = NULL,
  coef0 = 0,
  degree = 3,
  eps = 0.001,
  maxit = 1e+06,
  newx = NULL
)

# S3 method for class 'svrfit'
predict(object, newx, ...)

# S3 method for class 'svrfit'
print(x, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix or data frame, no missing values. For
  [`print()`](https://rdrr.io/r/base/print.html), an `svrfit` object.

- y:

  The response: one number per row of `x`.

- kern:

  `"radial"`, `"linear"` or `"polynomial"` (default `"radial"`).

- cost:

  The bound \\C\\: one positive number. Default `1`.

- epsilon:

  The half width of the insensitive tube: one number from 0 (default
  0.1).

- gamma:

  `NULL` (\\1/p\\) or one positive number.

- coef0, degree:

  \\c_0\\ and \\d\\ of the polynomial kernel (`degree` default 3).

- eps:

  The stopping tolerance: one positive number. Default `0.001`.

- maxit:

  The most iterations, for `svrfit()` (default 1e6).

- newx:

  `NULL` (the default: `pred` is `NULL`), or rows at which to predict,
  for `svrfit()`.

- object:

  An `svrfit` object.

- ...:

  Not used.

## Value

An object of class `svrfit`, a list: `fit`, `pred` (or `NULL`), `coef`
(\\\alpha_i - \alpha_i^\*\\, one per row), `sv` (the rows with a
non-zero coefficient), `b`, `obj` (the dual objective), `iter`, `conv`,
and the settings and data
[`predict()`](https://rdrr.io/r/stats/predict.html) reads.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns \\\hat f\\
at `newx`.

## Model and estimator

Rows \\i = 1, \dots, n\\, \\x_i \in R^p\\, \\y_i\\; kernel \\K\\: radial
\\\exp(-\gamma \lVert u - v \rVert^2)\\, linear \\u'v\\, polynomial
\\(\gamma u'v + c_0)^d\\. The primal problem (Vapnik 1995; Smola and
Schoelkopf 2004) is \\\min \frac12 \lVert w \rVert^2 + C \sum_i \|y_i -
f(x_i)\|\_\epsilon\\ with \\\|r\|\_\epsilon = \max(0, \|r\| -
\epsilon)\\; its dual is \$\$\min\_{\alpha, \alpha^\*} \frac12 (\alpha -
\alpha^\*)' K (\alpha - \alpha^\*) + \epsilon \sum_i (\alpha_i +
\alpha_i^\*) - \sum_i y_i (\alpha_i - \alpha_i^\*)\$\$ subject to \\0
\le \alpha_i, \alpha_i^\* \le C\\, \\\sum_i (\alpha_i - \alpha_i^\*) =
0\\, and \\\hat f(x) = \sum_i (\alpha_i - \alpha_i^\*) K(x_i, x) + b\\.

## Algorithm

The dual in \\2n\\ variables with labels \\\pm 1\\, as LIBSVM writes it
(Chang and Lin 2011), solved by sequential minimal optimisation: the
pair of maximal violation with the second-order choice of Fan, Chen and
Lin (2005), moved to its optimum in the box; stop when the violation
\\m(\alpha) - M(\alpha) \<\\ `eps` (LIBSVM's criterion) or after `maxit`
iterations (`conv` is then `FALSE`, with a warning). \\b = -\rho\\,
\\\rho\\ the mean of \\y_t G_t\\ over free variables (LIBSVM's rule
otherwise). Kernel columns are recomputed: \\O(n p)\\ per iteration, no
cache. Nothing random.

## Relation to e1071 and what is not done

`e1071::svm(x, y, type = "eps-regression", scale = FALSE, kernel =, gamma =, cost =, epsilon =, tolerance = eps)`
solves the same problem; fitted values, \\b\\ and the support vectors
agree to about `eps` (tested at \\10^{-8}\\). Columns are not scaled
here (e1071 scales by default). No \\\nu\\-regression, no intervals, no
tuning of \\C\\, \\\epsilon\\, \\\gamma\\ (use
[`tvtspl()`](https://rootcoder007.github.io/crimlab/reference/tvtspl.md)
evaluation data).

## References

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 7, pp. 291-310.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

Smola, A. J. and Schoelkopf, B. (2004). A tutorial on support vector
regression. *Statistics and Computing*, 14(3), 199-222.
[doi:10.1023/B:STCO.0000035301.49549.88](https://doi.org/10.1023/B%3ASTCO.0000035301.49549.88)

Fan, R.-E., Chen, P.-H. and Lin, C.-J. (2005). Working set selection
using second order information for training support vector machines.
*Journal of Machine Learning Research*, 6, 1889-1918.

Chang, C.-C. and Lin, C.-J. (2011). LIBSVM: a library for support vector
machines. *ACM Transactions on Intelligent Systems and Technology*,
2(3), 27.
[doi:10.1145/1961189.1961199](https://doi.org/10.1145/1961189.1961199)

## See also

[`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md),
[`svmkr()`](https://rootcoder007.github.io/crimlab/reference/svmkr.md),
[`krrfit()`](https://rootcoder007.github.io/crimlab/reference/krrfit.md).

## Examples

``` r
set.seed(1)
x <- cbind(a = runif(80), b = runif(80))
y <- sin(4 * x[, 1]) + x[, 2] + rnorm(80, sd = 0.1)
f <- svrfit(x, y, cost = 2, gamma = 0.5)
f
#> Support vector regression, radial kernel: cost 2, epsilon 0.1, 51 support vectors
predict(f, rbind(c(0.2, 0.5), c(0.8, 0.5)))
#> [1] 1.3662599 0.5330852
```
