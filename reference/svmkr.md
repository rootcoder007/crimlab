# Support vector machines with a choice of kernel and several classes

C-classification (Cortes and Vapnik 1995) with the linear, polynomial,
radial or sigmoid kernel, for two or more classes (one machine per pair
of classes and a vote, as LIBSVM does). It extends
[`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md),
which is compiled but has the radial kernel and two classes only (James
et al. 2021, ch. 9; Hastie et al. 2009, ch. 12).

## Usage

``` r
svmkr(
  x,
  y,
  kernel = c("radial", "linear", "polynomial", "sigmoid"),
  cost = 1,
  gamma = NULL,
  coef0 = 0,
  degree = 3,
  eps = 0.001,
  maxit = 1e+05,
  newx = NULL
)

# S3 method for class 'svmkr'
predict(object, newx, type = c("class", "dec"), ...)

# S3 method for class 'svmkr'
print(x, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix (or data frame of numeric columns),
  no missing values.

- y:

  The classes: a factor, text, logical or numeric values.

- kernel:

  `"radial"`, `"linear"`, `"polynomial"` or `"sigmoid"` (default
  `"radial"`).

- cost:

  The bound \\C\\: one positive number. Default `1`.

- gamma, coef0, degree:

  The kernel's parameters: `gamma` `NULL` for \\1/p\\, `coef0` a number,
  `degree` a whole number from 1 (default 3).

- eps:

  The tolerance of the optimality conditions (default 0.001).

- maxit:

  The most iterations of each machine (default 1e5).

- newx:

  `NULL` (the default: no `pred`), or rows to forecast.

- object:

  A `svmkr` object (for
  [`predict()`](https://rdrr.io/r/stats/predict.html); `x` of
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) is one too).

- type:

  For [`predict()`](https://rdrr.io/r/stats/predict.html): `"class"` or
  `"dec"` (the decision values, one column per pair). Default `"class"`.

- ...:

  Ignored.

## Value

An object of class `svmkr`, a list: `class` (forecasts at the rows of
`x`), `conf`, `pairs` (a data frame of the pairs of classes and, for
each, `nsv`, `rho`, `iter` and `conv`), `mdl` (per pair the support
vectors and their \\\alpha_i y_i\\), `kernel`, `cost`, `gamma`, `coef0`,
`degree`, `lev`, `nsv`, `svrow`, `ay`, `rho`, `iter`, `conv` (per pair
the support vectors' count and rows, their \\\alpha_i y_i\\, as the
command line gives them), `port` (the kept model, "crimlab model" kind
`"svmkr"`, for
[`lrmdl()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
and
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md));
with `newx`, `pred`. [`predict()`](https://rdrr.io/r/stats/predict.html)
returns the classes or decision values at `newx`;
[`print()`](https://rdrr.io/r/base/print.html) returns the object
invisibly.

## Kernels and estimator

\\K(u, v)\\ is \\u^\top v\\ (linear), \\(\gamma u^\top v + c_0)^d\\
(polynomial), \\\exp(-\gamma \lVert u - v \rVert^2)\\ (radial) or
\\\tanh(\gamma u^\top v + c_0)\\ (sigmoid, not positive semi-definite
for every parameter). For a pair of classes, coded \\y_i = +1\\ (the
later class) and \\-1\\, the coefficients solve \$\$\min\_\alpha
\tfrac12 \sum\_{i,j} \alpha_i \alpha_j y_i y_j K(x_i, x_j) - \sum_i
\alpha_i, \quad 0 \le \alpha_i \le C, \\ \sum_i y_i \alpha_i = 0\$\$ and
the decision value is \\f(x) = \sum_i \alpha_i y_i K(x_i, x) - \rho\\:
positive for the later class. Each row's class is that of most pairwise
wins, the first in level order among ties (LIBSVM's rule).

## Algorithm, assumptions and what is not done

Sequential minimal optimisation with the second-order working-set
selection of Fan, Chen and Lin (2005): the pair \\(i, j)\\ of largest
violation and largest second-order decrease is updated in closed form, a
non-positive curvature replaced by \\10^{-12}\\, until the maximal
violation is below `eps`; \\\rho\\ is the mean of \\y_i \nabla_i\\ over
the free coefficients (the midpoint of the bounds when none is free).
The machines are fitted in the compiled core (the solver of
[`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md),
kernel columns computed when needed: \\O(np)\\ work per iteration, no
kernel matrix held), so R, the command line and Python give the same
machines. No probabilities (Platt scaling: use
[`rcalib()`](https://rootcoder007.github.io/crimlab/reference/rcalib.md)
on the decision values), no class weights, no regression (SVR), no
scaling of `x`: standardise it first. With `kernel = "radial"` and two
classes it solves the problem
[`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md)
solves.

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

James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An
Introduction to Statistical Learning with Applications in R*, 2nd ed.
Springer, New York, ch. 9.
[doi:10.1007/978-1-0716-1418-1](https://doi.org/10.1007/978-1-0716-1418-1)

## See also

[`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md),
[`rcalib()`](https://rootcoder007.github.io/crimlab/reference/rcalib.md).

## Examples

``` r
set.seed(1)
x <- cbind(a = rnorm(120), b = rnorm(120))
y <- ifelse(x[, 1] > 0, "east", "west")
y[x[, 1]^2 + x[, 2]^2 > 1.5] <- "far"
y <- factor(y)
f <- svmkr(x, y, "polynomial", degree = 2, cost = 5)
f$conf
#>       forecast
#> actual east far west
#>   east    0   2   28
#>   far     0  53    1
#>   west    0   2   34
```
