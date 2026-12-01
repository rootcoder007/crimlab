# Kernelised regression with radial and ANOVA kernels

Fits \\y\\ as a smooth function of several predictors by kernel ridge
regression (Berk 2016, ch. 2): the predictors are mapped by a kernel
into a space of many (for the radial kernel, infinitely many) functions,
and a ridge penalty keeps the fit from interpolating. The ANOVA kernel
favours sums of low-order interactions, the radial kernel allows any
smooth surface; the linear kernel gives ridge regression.

## Usage

``` r
krrfit(
  x,
  y,
  kern = c("radial", "anova", "linear"),
  sigma = NULL,
  degree = 1,
  lambda = NULL,
  df = NULL,
  newx = NULL
)

# S3 method for class 'krrfit'
predict(object, newx, ...)

# S3 method for class 'krrfit'
print(x, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix or data frame, no missing values. For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html), a `krrfit`
  object.

- y:

  The response: one number per row of `x`.

- kern:

  The kernel: `"radial"`, `"anova"` or `"linear"`. Default `"radial"`.

- sigma:

  `NULL` (the default, \\1/p\\), or the kernel's \\\sigma\\: one
  positive number.

- degree:

  The ANOVA kernel's \\D\\: one whole number from 1. Default `1`.

- lambda:

  `NULL` (the default), or the penalty: one positive number. With
  `lambda` and `df` both `NULL`, \\\lambda\\ is chosen by GCV.

- df:

  `NULL` (the default), or the degrees of freedom to fit, above 1 and
  below \\n\\ (instead of `lambda`).

- newx:

  `NULL` (the default) for no predictions, or rows at which to predict,
  with the columns of `x`.

- object:

  A `krrfit` object.

- ...:

  Not used.

## Value

An object of class `krrfit`, a list: `fit`, `pred` (at `newx`, or
`NULL`), `alpha`, `b`, `lambda`, `df`, `rss`, `sigma` (\\\sqrt{RSS/(n -
df)}\\), `gcv`, `grid` (the GCV grid, or `NULL`), `kern`, `ksig` (the
kernel's \\\sigma\\), `degree`, `x`, `y`.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns \\\hat f\\
at `newx`; [`print()`](https://rdrr.io/r/base/print.html) its argument
invisibly.

## Model and estimator

Rows \\i = 1, \dots, n\\, predictors \\x_i \in R^p\\, response \\y_i\\;
kernel \\k\\: radial \\k(u, v) = \exp(-\sigma \lVert u - v \rVert^2)\\;
ANOVA \\k(u, v) = (\sum\_{j=1}^p \exp(-\sigma (u_j - v_j)^2))^D\\ (\\D\\
= `degree`, as `kernlab::anovadot`); linear \\k(u, v) = u'v\\. With
\\K\_{ij} = k(x_i, x_j)\\, the estimate is \\\hat f(x) = b + \sum_i
\alpha_i k(x, x_i)\\, the minimiser of \$\$\lVert y - K\alpha - b 1
\rVert^2 + \lambda \alpha' K \alpha,\$\$ the penalty being the squared
norm of the kernel part in the reproducing-kernel Hilbert space of \\k\\
(Wahba 1990, ch. 1; Hastie, Tibshirani and Friedman 2009, ch. 5); the
intercept is not penalised. It solves \\(K + \lambda I)\alpha + b 1 =
y\\, \\1'\alpha = 0\\. The fitted values are \\\hat y = H y\\ with \\df
= tr H = n - \lambda \\ tr (Q_2' K Q_2 + \lambda I)^{-1}\\, \\Q_2\\ an
orthonormal basis of the vectors orthogonal to \\1\\.

## Algorithm

As
[`tpsreg()`](https://rootcoder007.github.io/crimlab/reference/tpsreg.md)
(with \\T = 1\\): Householder reduction of \\T\\, one tridiagonal
reduction of \\Q_2' K Q_2\\ (\\O(n^3)\\), then \\O(n)\\ per \\\lambda\\.
`lambda` given: that value; `df` given: bisection on \\\log\lambda\\;
neither: GCV \\n\\RSS/(n - df)^2\\ on a grid refined by golden section.
At most 3000 rows.

## Assumptions and what is not done

\\\sigma\\ is not tuned (default \\1/p\\); columns enter on their scales
(standardise them first unless comparable). The fit is a description of
\\E\[Y \mid X\]\\; Berk stresses that with \\\lambda\\ chosen on the
same data the fit is optimistic and should be judged on test data
([`tvtspl()`](https://rootcoder007.github.io/crimlab/reference/tvtspl.md)).
No standard errors; no classification (see
[`svmkr()`](https://rootcoder007.github.io/crimlab/reference/svmkr.md));
no missing values. With the linear kernel the fit equals ridge
regression of \\y\\ on the centred columns with penalty \\\lambda\\
(tested).

## References

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of
Statistical Learning*, 2nd ed. Springer, New York, ch. 5.
[doi:10.1007/978-0-387-84858-7](https://doi.org/10.1007/978-0-387-84858-7)

Wahba, G. (1990). *Spline Models for Observational Data*. SIAM,
Philadelphia.
[doi:10.1137/1.9781611970128](https://doi.org/10.1137/1.9781611970128)

Karatzoglou, A., Smola, A., Hornik, K. and Zeileis, A. (2004). kernlab:
an S4 package for kernel methods in R. *Journal of Statistical
Software*, 11(9), 1-20.
[doi:10.18637/jss.v011.i09](https://doi.org/10.18637/jss.v011.i09)

## See also

[`tpsreg()`](https://rootcoder007.github.io/crimlab/reference/tpsreg.md),
[`svmkr()`](https://rootcoder007.github.io/crimlab/reference/svmkr.md),
[`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md).

## Examples

``` r
set.seed(3)
x <- cbind(age = runif(120, 15, 60), prior = rpois(120, 3))
y <- sin(x[, 1] / 8) + 0.3 * x[, 2] + rnorm(120, sd = 0.3)
z <- scale(x)
f <- krrfit(z, y, "anova", degree = 2)
f
#> Kernel ridge regression, anova kernel: df 16, lambda 1.145, sigma 0.3207
predict(f, z[1:3, ])
#> [1] 1.447337 1.463140 1.004139
```
