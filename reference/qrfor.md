# Quantile regression forests

Conditional quantiles of a numeric outcome (counts, response times,
sentence lengths) from a regression forest
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md):
the forest's leaves weight the training outcomes, and the weighted
distribution of those outcomes estimates the conditional distribution at
each new row (Meinshausen 2006). Gives forecast intervals and medians,
not only the conditional mean.

## Usage

``` r
qrfor(x, y, newx = x, tau = c(0.1, 0.5, 0.9), ntree = 500, seed = 1, ...)

# S3 method for class 'qrfor'
predict(object, newx, ...)

# S3 method for class 'qrfor'
plot(x, main = NULL, col = NULL, pal = NULL, ...)
```

## Arguments

- x, y:

  The predictors (numeric matrix) and the numeric outcome, as for
  [`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md).

- newx:

  The rows at which to estimate the quantiles; by default `x`
  (in-sample, so too narrow for honest intervals).

- tau:

  The probabilities of the quantiles: numbers strictly between 0 and 1.
  Default `c(0.1, 0.5, 0.9)`.

- ntree, seed, ...:

  The trees (500 by default), the seed (1 by default) and further
  arguments of
  [`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md)
  (`mtry`, `minnode`, `frac`, `repl`, `hon`, `imb`, `w`).

- object:

  A `qrfor` object (for
  [`predict()`](https://rdrr.io/r/stats/predict.html); `x` of
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) is one too).

- main, col, pal:

  Title, colours and palette of the plot.

## Value

An object of class `qrfor`, a list: `q`, a matrix of the quantiles (rows
of `newx` by `tau`); `mean`, the weighted means; `tau`; `forest`, the
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md) fit
(kept); `y`; `inb`, the bag counts (rows of `x` by trees); `lx`, the
leaves of the rows of `x`; `mdl`, the kept model (format "crimlab
model", kind "qrfor": `tau`, the trees as in
[`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)
(`off`, `var`, `cut`, `lft`, `rgt`, `val`), `y`, `lx`, `inb`), from
which [`predict()`](https://rdrr.io/r/stats/predict.html),
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md),
the command line and Python forecast by the same kernel.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns the matrix
of quantiles at new rows;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws, for the
rows ordered by their middle quantile, the outer quantiles as an
interval and the middle one as a point, and returns the object
invisibly.

## Estimator

With \\\ell_b(x)\\ the leaf of tree \\b\\ reached by \\x\\, \\c\_{bi}\\
the times row \\i\\ is in tree \\b\\'s bag (with `hon = TRUE`, in the
half that sets the leaf means) and \\N_b(x) = \sum_j c\_{bj}
1\\\ell_b(x_j) = \ell_b(x)\\\\, \$\$w_i(x) = \frac{1}{B'} \sum\_{b :
N_b(x) \> 0} \frac{c\_{bi}\\ 1\\\ell_b(x_i) = \ell_b(x)\\}{N_b(x)},
\quad \hat F(y \mid x) = \sum_i w_i(x) 1\\y_i \le y\\\$\$ over the
\\B'\\ trees with \\N_b(x) \> 0\\ (all of them without `hon`), and the
quantile is \\\hat Q\_\tau(x) = \inf\\y : \hat F(y \mid x) \ge \tau\\\\
(a value of `y`; \\\hat F\\ is compared with \\\tau - 10^{-12}\\ against
rounding). Only the rows of each tree's bag weigh in its leaves, so
without `hon` and without `w` the weighted mean `mean`, \\\sum_i w_i(x)
y_i\\, is the forecast of
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md) (up
to rounding).

## Algorithm, assumptions and what is not done

One forest by the kernel of
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md)
(the same trees for the same settings and seed), which also returns each
tree's bag counts (`inb`) and the leaves of the training rows (`lx`);
the weights take \\O(m n B)\\ time for \\m\\ new rows, in the portable
core, so R, the command line and Python agree. Meinshausen (2006) shows
consistency of \\\hat F\\ under conditions on the trees (leaves that
shrink while holding more and more rows); in finite samples the
intervals have no coverage guarantee: calibrate them with
[`cnfprd()`](https://rootcoder007.github.io/crimlab/reference/cnfprd.md)
on held-out rows when coverage matters. In-sample quantiles (`newx = x`)
are too narrow. No out-of-bag quantiles, no interpolation between
outcome values.

## References

Meinshausen, N. (2006). Quantile regression forests. *Journal of Machine
Learning Research*, 7, 983-999.

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 5, pp. 205-258.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

## See also

[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md),
[`cnfprd()`](https://rootcoder007.github.io/crimlab/reference/cnfprd.md).

## Examples

``` r
set.seed(1)
x <- matrix(runif(300 * 2), 300)
y <- rpois(300, exp(1 + 2 * x[, 1]))
f <- qrfor(x, y, newx = cbind(c(0.1, 0.9), 0.5), ntree = 100)
f$q
#>      0.1 0.5 0.9
#> [1,]   2   3   7
#> [2,]  12  19  20
```
