# Support vector machine with the radial kernel

Fits a support vector machine for two classes with the radial (Gaussian)
kernel by C-classification (Cortes and Vapnik 1995), with a bound for
each class (`cw`) or row (`w`) so that the two kinds of error can cost
differently, as Zeng, Ustun and Rudin (2017) fit it among their
learners. The result keeps its support vectors:
[`predict()`](https://rdrr.io/r/stats/predict.html) forecasts new rows.

## Usage

``` r
svmfit(
  x,
  y,
  cost = 1,
  gamma = NULL,
  cw = NULL,
  w = NULL,
  eps = 0.001,
  maxit = 1e+06,
  newx = NULL
)

# S3 method for class 'svmfit'
predict(object, newx, type = c("class", "dec"), ...)

# S3 method for class 'svmfit'
print(x, digits = 4L, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix (or a data frame of numeric columns),
  at least two rows, no missing values. For
  [`print()`](https://rdrr.io/r/base/print.html), an `svmfit` object.

- y:

  The class of each row, two classes: a factor (its levels in order), or
  text, logical or numeric values (sorted).

- cost:

  The bound \\C\\: one positive number. Default `1`.

- gamma:

  The kernel's \\\gamma\\: `NULL` for \\1/p\\, or one positive number.

- cw:

  `NULL` for 1, or one positive weight per class (named by the classes
  or in their order), multiplying the bound of its rows.

- w:

  `NULL`, or one weight per row, none negative, multiplying the bound of
  the row; rows of weight 0 are left out.

- eps:

  The stopping tolerance: one positive number. Default `0.001`.

- maxit:

  The most iterations: one whole number. Default `1e6`.

- newx:

  The rows to forecast in `pred`: `NULL` for the rows of `x`, or a
  matrix with the columns of `x`.

- object:

  An `svmfit` object.

- type:

  For [`predict()`](https://rdrr.io/r/stats/predict.html): `"class"` (a
  factor) or `"dec"`, the decision values.

- ...:

  Not used here.

- digits:

  The significant digits printed. Default `4`.

## Value

An object of class `svmfit`, a list: `dec`, \\f(x_i)\\; `class`, the
forecasts at `x`; `conf`, their table against `y` (on the rows fitted:
optimistic); `pred`, the forecasts at `newx`; `sv`, the rows of `x` that
are support vectors; `coef`, \\y_i \alpha_i\\ at them; `rho`; `obj`;
`iter`; `conv`; `cost`, `gamma`, `cw`, `lev`; `xi` and `mdl`, what
[`predict()`](https://rdrr.io/r/stats/predict.html) reads: the support
vectors in the portable form of
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
(which forecasts from it here and outside R).
[`predict()`](https://rdrr.io/r/stats/predict.html) returns the
forecasts or decision values at `newx`;
[`print()`](https://rdrr.io/r/base/print.html) returns the object
invisibly.

## Notation, model and estimator

Rows \\i = 1, \dots, n\\ have predictors \\x_i \in R^p\\ and a class
coded \\y_i = +1\\ (the second class of `y`) or \\-1\\ (the first). With
the kernel \\K(u, v) = \exp(-\gamma \lVert u - v \rVert^2)\\ and the
bounds \\C_i = cost \cdot cw\_{c(i)} \cdot w_i\\, the coefficients solve
the dual problem \$\$\min\_\alpha \frac12 \sum\_{i,j} \alpha_i \alpha_j
y_i y_j K(x_i, x_j) - \sum_i \alpha_i \quad \text{subject to} \quad 0
\le \alpha_i \le C_i, \quad \sum_i y_i \alpha_i = 0,\$\$ the dual of
minimising \\\frac12 \lVert f \rVert^2_K + \sum_i C_i \max(0, 1 - y_i
f(x_i))\\ (the hinge loss). The decision value is \$\$f(x) = \sum_i y_i
\alpha_i K(x_i, x) - \rho,\$\$ and the forecast is the second class when
\\f(x) \> 0\\. With \\G_i = y_i \sum_j y_j \alpha_j K(x_i, x_j) - 1\\,
\\\rho\\ is the mean of \\y_i G_i\\ over the rows with \\0 \< \alpha_i
\< C_i\\, or, when there is none, the middle of the interval the other
rows allow. `obj` is the dual objective at the solution.

## Algorithm

Sequential minimal optimisation: from \\\alpha = 0\\, each iteration
picks \\i\\, the row of largest \\-y_i G_i\\ among those whose
\\\alpha_i\\ may move up in \\y_i \alpha_i\\, and \\j\\, among those
that may move down with \\b\_{ij} = -y_i G_i + y_j G_j \> 0\\, the row
minimising \\-b\_{ij}^2 / (2 - 2K(x_i, x_j))\\ (the second-order choice
of Fan, Chen and Lin 2005); the two coefficients are moved to the
optimum of the problem in them alone, clipped to the box. It stops when
\\\max\_{up} -y_i G_i + \max\_{low} y_j G_j \< eps\\, the criterion of
LIBSVM, or after `maxit` iterations (with a warning). Kernel values are
recomputed when needed: each iteration costs \\O(n p)\\. One thread;
nothing random.

## Costs, assumptions and what is not done

A larger bound for a class makes its errors dearer in the hinge loss:
`cw = c(none = 1, fail = 5)` is the usual way to make a missed failure
five times as costly. The decision value is not a probability (no Platt
scaling here) and its size is not a measure of risk. The columns are not
scaled: put them on comparable scales first when they are not (the
kernel uses squared distances). Two classes only; numeric columns only;
no regression or one-class machines, no other kernels, no kernel cache
(memory O(n p), time grows with \\n^2\\ and more).

## Relation to e1071

`e1071::svm(x, y, scale = FALSE, kernel = "radial", gamma =, cost =, class.weights = cw, tolerance = eps)`
solves the same problem (LIBSVM); the decision values, `rho` and the
support vectors agree to about the tolerance (tested at `eps = 1e-8`:
\\10^{-6}\\). 'e1071' scales the columns by default; here they are used
as given.

## References

Cortes, C. and Vapnik, V. (1995). Support-vector networks. *Machine
Learning*, 20(3), 273-297.
[doi:10.1007/BF00994018](https://doi.org/10.1007/BF00994018)

Fan, R.-E., Chen, P.-H. and Lin, C.-J. (2005). Working set selection
using second order information for training support vector machines.
*Journal of Machine Learning Research*, 6, 1889-1918.

Chang, C.-C. and Lin, C.-J. (2011). LIBSVM: a library for support vector
machines. *ACM Transactions on Intelligent Systems and Technology*,
2(3), 27.
[doi:10.1145/1961189.1961199](https://doi.org/10.1145/1961189.1961199)

Zeng, J., Ustun, B. and Rudin, C. (2017). Interpretable classification
models for recidivism prediction. *Journal of the Royal Statistical
Society: Series A*, 180(3), 689-722.
[doi:10.1111/rssa.12227](https://doi.org/10.1111/rssa.12227)

## See also

[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md),
[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md),
[`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md).

## Examples

``` r
set.seed(1)
x <- cbind(a = rnorm(200), b = rnorm(200))
y <- factor(ifelse(x[, 1]^2 + x[, 2]^2 > 1.4, "fail", "none"),
            levels = c("none", "fail"))
f <- svmfit(x, y, cost = 2, cw = c(none = 1, fail = 3))
f
#> Support vector machine, radial kernel: cost 2, gamma 0.5, 41 support vectors
#>       forecast
#> actual none fail
#>   none   98    8
#>   fail    0   94
predict(f, cbind(a = c(0, 2), b = c(0, 0)))
#> [1] none fail
#> Levels: none fail
```
