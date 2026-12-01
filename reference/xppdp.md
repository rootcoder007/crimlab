# Partial dependence of a prediction function on one input

The average prediction when one input is set to a value for every row
and the others keep their values (Friedman 2001, sec. 8.2): at each
value `g` of a grid, the mean of the predictions with column `v` set to
`g` in every row. It is the effect of the input averaged over the data,
as a risk tool's user would read it; where the input is correlated with
the others it averages over combinations the data never hold, which
[`xpale()`](https://rootcoder007.github.io/crimlab/reference/xpale.md)
avoids: \$\$pd(g) = \frac{1}{n} \sum\_{i=1}^n \hat f(x\_{i,-v}, x_v =
g).\$\$

## Usage

``` r
xppdp(
  x,
  f,
  v,
  y = NULL,
  grid = 20,
  gtype = c("even", "quant"),
  lctl = list(),
  scale = c("resp", "clogit")
)

# S3 method for class 'xppdp'
print(x, ...)
```

## Arguments

- x:

  The rows at which to predict: a numeric matrix, its column names those
  `f` sees, no missing values; for
  [`print()`](https://rdrr.io/r/base/print.html), a result of `xppdp()`.

- f:

  The prediction function: a function of a numeric matrix returning one
  finite number per row, or the names of learners of
  [`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md)
  (`"glm"`, `"lasso"`, `"ridge"`, `"enet"`, `"forest"`).

- v:

  The input: the name or the number of one column of `x`.

- y:

  The outcome at the rows of `x`, needed only to fit the learners named
  in `f` (default `NULL`).

- grid:

  The number of grid points, one whole number from 2, or the values of
  the grid (at least two). Default 20.

- gtype:

  `"even"` for points evenly spaced over the column's range, `"quant"`
  for its quantiles (default `"even"`).

- lctl:

  The settings of the learners named in `f`: a list named by arguments
  of
  [`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md)
  (`fam`, `nfold`, `fold`, `disc`, `alpha`, `nlam`, `nfin`, `ntree`,
  `mtry`, `seed`); empty for a function (default
  [`list()`](https://rdrr.io/r/base/list.html)).

- scale:

  `"resp"`, the predictions as they are, or `"clogit"`, probabilities of
  one of two classes on the centred logit scale (default `"resp"`).

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html).

## Value

An object of class `xppdp`, a list: `pd`, a data frame with the grid
(`grid`) and the partial dependence there (`pd`); `term`, the input's
name; `n`, the rows averaged; and `scale`.

## Details

The grid is `grid` values of the column, evenly spaced from its minimum
to its maximum (`gtype = "even"`) or at its quantiles
(`gtype = "quant"`,
[`quantile()`](https://rdrr.io/r/stats/quantile.html)'s default type 7,
repeated values dropped), or the values given. The rows are written in
the compiled core; `f` is called once on all of them.

With `scale = "clogit"`, `f` returns the probability \\p\\ of one of two
classes and each prediction is put on the centred logit scale of Berk
(2019, sec. 5.5.3) and of `randomForest::partialPlot()` before the
average: \\\log p - (\log p + \log(1 - p)) / 2 = \mathrm{logit}(p) /
2\\, with \\p\\ kept within the machine epsilon of 0 and 1, so \$\$pd(g)
= \frac{1}{n} \sum\_{i=1}^n \frac{1}{2} \mathrm{logit}\\\hat
f(x\_{i,-v}, x_v = g).\$\$ More than two classes (the centring over all
\\K\\ logits) need the vote shares of
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md):
`predict(fit, z, "clogit")` gives that scale for each class, and a
function returning one column of it can be given as `f` with the default
`scale`.

Berk (2019, sec. 5.5.3, eq. 5.6) draws the partial response of a
classification forest from the shares \\p_k\\ of rows assigned to each
of \\K\\ classes, on the centred-logit scale \\f_k = \log p_k - K^{-1}
\sum_l \log p_l\\, and warns that with no model there is no causal
reading.

**Notation.** Input \\v\\, grid values \\g\\, the other inputs
\\x\_{i,-v}\\ of row \\i\\.

**Algorithm.** One call of `f` on the \\n\\ rows with \\x_v = g\\, for
each grid value; the mean of the predictions (on the centred-logit scale
with `"clogit"`).

**Assumptions.** The explanation describes the prediction function `f`
on these rows, not the world: it is not causal, and where inputs are
correlated, setting one while holding the others makes rows the data
never contain.

## References

Friedman, J. H. (2001). Greedy function approximation: a gradient
boosting machine. *Annals of Statistics*, 29(5), 1189-1232.
[doi:10.1214/aos/1013203451](https://doi.org/10.1214/aos/1013203451)

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer, Cham.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

## See also

[`xpcp()`](https://rootcoder007.github.io/crimlab/reference/xpcp.md) for
the same curve for single rows,
[`xpale()`](https://rootcoder007.github.io/crimlab/reference/xpale.md).

## Examples

``` r
set.seed(2)
x <- cbind(prior = rpois(100, 2), age = runif(100, 18, 60))
f <- function(m) plogis(-1 + 0.5 * m[, "prior"] - 0.03 * m[, "age"])
xppdp(x, f, "age", grid = 5)
#> xppdp: partial dependence on age, averaged over 100 rows
#>      grid        pd
#>  18.57225 0.3701719
#>  28.72549 0.3092730
#>  38.87872 0.2541271
#>  49.03196 0.2055543
#>  59.18520 0.1638529
```
