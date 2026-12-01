# Stochastic gradient boosting of regression trees

Fits an additive model of small regression trees by stochastic gradient
boosting (Friedman 2001, 2002) for a numeric outcome, a count or two
classes, under one of six losses; with `fold`, chooses the number of
trees, the shrinkage and the size of the trees by K-fold
cross-validation and refits on all rows, as Kleinberg et al. (2018, sec.
III.A) chose them. The result is a stored model:
[`predict()`](https://rdrr.io/r/stats/predict.html) forecasts new rows
without refitting. Berk (2019, sec. 5.6) describes the method and how
case weights carry unequal costs of errors.

## Usage

``` r
# S3 method for class 'adbm1'
predict(object, newx, type = c("class", "votes"), ...)

# S3 method for class 'adbm1'
print(x, ...)

sgbst(
  x,
  y,
  fam = c("binomial", "gaussian", "poisson", "laplace", "quantile", "adaboost",
    "multinom", "adam1"),
  alpha = 0.5,
  w = NULL,
  ntree = 100,
  shr = 0.1,
  nsplit = 1,
  bag = 0.5,
  minnode = 10,
  fold = NULL,
  newx = NULL,
  seed = 1
)

# S3 method for class 'sgbst'
predict(object, newx, type = c("response", "link", "class"), ntree = NULL, ...)

# S3 method for class 'sgbst'
print(x, digits = 4L, ...)

# S3 method for class 'sgbst'
plot(x, ...)
```

## Arguments

- object:

  An `sgbst` (or `adbm1`) object.

- newx:

  The rows to forecast in `pred`: `NULL` for the rows of `x`, or a
  matrix or data frame with the columns of `x`.

- type:

  For [`predict()`](https://rdrr.io/r/stats/predict.html): `"response"`
  (the forecast on the scale of \\y\\), `"link"` (\\F\\) or `"class"`
  (two classes only: a factor); for an `adbm1` object `"class"` or
  `"votes"`.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), passed
  to [`graphics::matplot()`](https://rdrr.io/r/graphics/matplot.html);
  otherwise not used.

- x:

  The predictors, at least two rows, no missing values: a numeric
  matrix, or a data frame whose numeric columns are numbers (an ordered
  factor counts as the ranks of its levels) and whose factor, text and
  logical columns are categories.

- y:

  The outcome, one value per row, no missing values: two classes for
  `"binomial"` and `"adaboost"` (a factor, its second level the class 1;
  or text, logical or numeric values, the larger sorted value the class
  1); counts for `"poisson"`; numbers otherwise.

- fam:

  The loss: `"binomial"`, `"gaussian"`, `"poisson"`, `"laplace"`,
  `"quantile"`, `"adaboost"` or `"multinom"` (\\K \ge 2\\ classes:
  Friedman 2001, algorithm 6; each round grows one tree per class on
  \\y\_{ik} - p_k(x_i)\\, the softmax \\p_k = e^{F_k} / \sum_l
  e^{F_l}\\, each leaf \\\frac{K - 1}{K} \sum w r / \sum w \|r\| (1 -
  \|r\|)\\ times `shr`, the start \\F_k = \log \hat\pi_k\\, the loss
  \\-\log p\_{y}\\; `fit` and the `"link"` forecasts are then matrices
  of the \\F_k\\, `"response"` of the probabilities, `"class"` the
  largest; its kept model holds the \\K\\ tree sequences one after
  another, for
  [`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md));
  or `"adam1"`, discrete AdaBoost.M1 (see its section). Default
  `"binomial"`.

- alpha:

  For `"quantile"`, the quantile: one number strictly between 0 and 1.
  Default `0.5`.

- w:

  Case weights: `NULL` for 1, or one number per row, none negative, at
  least two positive.

- ntree:

  The number of trees \\M\\, or with `fold` the most: one whole number,
  at least 1. Default `100`.

- shr:

  The shrinkage \\\nu\\: one positive number, or with `fold` several to
  choose from. Default `0.1`.

- nsplit:

  The splits of each tree (`interaction.depth` of 'gbm'; 1 for stumps):
  one whole number from 1 to 30, or with `fold` several to choose from.
  Default `1`.

- bag:

  The share of the rows of positive weight drawn for each tree: one
  number in (0, 1\]. Default `0.5`.

- minnode:

  The fewest rows of the bag in a child: one whole number, at least 1.
  Default `10`.

- fold:

  `NULL` (the default) for no cross-validation: one `shr` and one
  `nsplit`, `ntree` trees; one whole number \\K \ge 2\\ to deal the rows
  of positive weight into \\K\\ folds from `seed`; or the fold of each
  row (whole numbers from 1).

- seed:

  The seed of the bags and folds: one whole number from 0 to 4294967295.
  Default `1`.

- digits:

  The significant digits printed. Default `4`.

## Value

An object of class `sgbst`, a list: `f0`, \\F_0\\; `fit`, \\F_M(x_i)\\
at the rows of `x`; `pred`, the forecasts (`"response"`) at `newx`;
`dev`, the mean training loss after each tree; `cvtab`, with `fold` a
data frame (`nsplit`, `shr`, `ntree`, `err`) and `cvpath`, the matrix of
\\CV(m)\\ (one column per setting), both `NULL` without; `ntree`, `shr`,
`nsplit`, as used; `fam`, `alpha`; `lev`, the two classes (`NULL`
otherwise); `infl`, the relative influence of each column; `xi`, the
names and levels of the columns; `mdl`, the trees in the portable form
of
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
(which forecasts from it here and outside R).
[`predict()`](https://rdrr.io/r/stats/predict.html) returns the
forecasts of the first `ntree` trees (default: all) at `newx`;
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (the loss
against the number of trees) return the object invisibly.

## Notation and model

Rows \\i = 1, \dots, n\\ have predictors \\x_i\\, an outcome \\y_i\\ and
a case weight \\w_i \ge 0\\ (rows of weight 0 are left out of the fit
and still get fitted values). The model is \$\$F_M(x) = F_0 + \nu
\sum\_{m=1}^{M} T_m(x),\$\$ \\\nu\\ the shrinkage `shr`, \\M\\ the
number of trees `ntree` and \\T_m\\ a regression tree with at most
`nsplit` splits. With the loss \\\ell(y, F)\\ of `fam`, \\F\\ estimates
the minimiser over functions of \\E\\\ell(Y, F(X))\\\\:

|  |  |  |
|----|----|----|
| `fam` | \\\ell(y, F)\\ | \\F\\ estimates |
| `"gaussian"` | \\(y - F)^2\\ | \\E(Y \mid x)\\ |
| `"binomial"` | \\-2\\yF - \log(1 + e^F)\\\\ | \\\mathrm{logit}\\ P(Y = 1 \mid x)\\ |
| `"poisson"` | \\-2(yF - e^F)\\ | \\\log E(Y \mid x)\\ |
| `"laplace"` | \\\|y - F\|\\ | the median of \\Y\\ given \\x\\ |
| `"quantile"` | \\\alpha (y - F)\\ if \\y \> F\\, else \\(1 - \alpha)(F - y)\\ | the \\\alpha\\-quantile of \\Y\\ given \\x\\ |
| `"adaboost"` | \\\exp\\-(2y - 1) F\\\\ | \\\frac12 \mathrm{logit}\\ P(Y = 1 \mid x)\\ |

For `"binomial"` and `"adaboost"` the second class of `y` is \\y = 1\\.
The forecast (`type = "response"`) is \\F\\ for `"gaussian"`,
`"laplace"` and `"quantile"`, \\1 / (1 + e^{-F})\\ for `"binomial"`,
\\e^F\\ for `"poisson"` and \\1 / (1 + e^{-2F})\\ for `"adaboost"`.

## Algorithm

1.  \\F_0 = \arg\min_c \sum_i w_i \ell(y_i, c)\\: the weighted mean of
    \\y\\ (`"gaussian"`); \\\log(\sum w_i y_i / \sum w_i (1 - y_i))\\
    (`"binomial"`; half of it for `"adaboost"`); \\\log(\sum w_i y_i /
    \sum w_i)\\ (`"poisson"`); the weighted median or
    \\\alpha\\-quantile of \\y\\ (below).

2.  For \\m = 1, \dots, M\\: draw the bag \\S_m\\, \\\lfloor bag \cdot N
    \rfloor\\ of the \\N\\ rows of positive weight without replacement,
    each set of that size equally likely (all rows when `bag = 1`);
    compute the negative gradient \$\$r_i = -\frac{\partial \ell(y_i,
    F)}{\partial F}\Big\|\_{F = F\_{m-1}(x_i)},\$\$ taken as \\y_i -
    F\\, \\y_i - 1 / (1 + e^{-F})\\, \\y_i - e^F\\,
    \\\mathrm{sign}(y_i - F)\\ (\\-1\\ at 0), \\\alpha\\ if \\y_i \> F\\
    else \\-(1 - \alpha)\\, and \\(2y_i - 1) e^{-(2y_i - 1)F}\\ (the
    first three up to a constant factor, which changes no split).

3.  Grow \\T_m\\ on \\S_m\\ by weighted least squares of \\r\\ best
    first: starting from the root, the leaf whose best split gives the
    largest decrease of \\\sum w_i (r_i - \bar r)^2\\, \$\$\Delta =
    \frac{W_L W_R}{W_L + W_R} (\bar r_L - \bar r_R)^2,\$\$ \\W\\ the
    weight and \\\bar r\\ the weighted mean of \\r\\ in each child, is
    split, until the tree has `nsplit` splits or no leaf can be split. A
    split must leave at least `minnode` rows of the bag in each child
    and have \\\Delta \> 10^{-10}\\ times the node's sum of squares.
    Numeric columns are cut at the midpoints of neighbouring distinct
    values when a column has at most 256 of them and at 255 of its order
    statistics otherwise (rows with \\x \le s\\ go left); a categorical
    column is split into two sets of levels ordered by their mean of
    \\r\\, which finds the best of all divisions (Fisher 1958). Of equal
    gains the first leaf, the first column and the lowest cut are kept.

4.  Each leaf \\R\_{jm}\\ gets the value \\\gamma\_{jm}\\ of one Newton
    step from \\F\_{m-1}\\ over its rows in the bag: \\\sum w_i r_i /
    \sum w_i\\ (`"gaussian"`), \\\sum w_i r_i / \sum w_i p_i (1 - p_i)\\
    (`"binomial"`, \\p_i = 1 / (1 + e^{-F\_{m-1}(x_i)})\\), \\\sum w_i
    r_i / \sum w_i e^{-(2y_i - 1)F\_{m-1}(x_i)}\\ (`"adaboost"`); and
    the exact minimiser \\\log(\sum w_i y_i / \sum w_i
    e^{F\_{m-1}(x_i)})\\ (`"poisson"`; \\-19\\ when the leaf has no
    count, and in any case cut back so that \\F\_{m-1}(x_i) + \gamma\\
    stays within \\\[-19, 19\]\\ at the leaf's rows), the weighted
    median (`"laplace"`) or \\\alpha\\-quantile (`"quantile"`) of
    \\y_i - F\_{m-1}(x_i)\\. A Newton step with a zero denominator gives
    0.

5.  \\F_m(x) = F\_{m-1}(x) + \nu \sum_j \gamma\_{jm} 1\\x \in
    R\_{jm}\\\\.

The weighted \\a\\-quantile of values \\v\\ with weights \\w\\ is, for
`"quantile"`, the least \\v\\ whose values \\\le v\\ carry more than \\a
\sum w\\; for `"laplace"` (\\a = 1/2\\) the least \\v\\ whose values
carry at least half the weight, averaged with the next value when they
carry exactly half (the median of R for equal weights). `dev[m]` is the
weighted mean loss \\\sum_i w_i \ell(y_i, F_m(x_i)) / \sum_i w_i\\ over
all rows of positive weight, in the bag or not; it falls on the rows
used and says nothing of new rows. The work is of order \\M\\ p\\ N \log
N\\; the bags come from the package's own generator, seeded from `seed`
and the number of the tree, so the same `seed` gives the same model on
every platform. One thread.

## Choice by cross-validation

With `fold`, for every pair of `shr` and `nsplit` given (all pairs), a
model of `ntree` trees is grown on the rows outside each fold \\k\\ (its
bags from another stream of the generator) and \$\$CV(m) = \frac{\sum_k
\sum\_{i \in k} w_i \ell(y_i, F_m^{(-k)}(x_i))}{\sum_i w_i}\$\$ is
recorded for \\m = 1, \dots, M\\; `cvtab` gives for each pair the \\m\\
of least \\CV(m)\\ (the first on ties) and that value, and the pair and
\\m\\ of least value overall (the first in `cvtab` on ties) are refitted
on all rows. The chosen \\CV\\ is biased down as an estimate of the loss
on new rows, since it is the least of many; judge the final model on
rows not used here. Folds of whole numbers are dealt from `seed` as in
[`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md).

## Costs and classes

For two classes the loss counts both errors alike. Unequal costs (Berk
2019, sec. 5.3 and 5.6) enter through `w`: weights \\C_1\\ for the rows
of class 1 and \\C_0\\ for those of class 0 make a missed 1 \\C_1 /
C_0\\ times as costly in the fit, and the fitted probabilities are then
those of a population with the classes reweighted, not of the data. Read
the resulting ratio of false negatives to false positives off a table of
`predict(fit, x, "class")` on rows not used for the fit and change the
weights until it is the ratio wanted. `type = "class"` forecasts class 1
when \\F \> 0\\.

## Discrete AdaBoost.M1 (fam = "adam1")

The reweighting algorithm itself (Freund and Schapire 1997; Berk 2016,
ch. 6; Hastie, Tibshirani and Friedman 2009, ch. 10), not its
exponential-loss gradient form above. With \\K \ge 2\\ classes, weights
\\v_i = w_i / \sum w\\; for \\m = 1, \dots, M\\ (`ntree`): grow a
classification tree \\G_m\\ on the weights \\v\\ (weighted Gini, depth
at most `nsplit`, at least `minnode` rows in a leaf, the leaf
forecasting its class of largest weight), \\err_m = \sum_i v_i I(y_i \ne
G_m(x_i))\\, \\\alpha_m = \log((1 - err_m)/err_m)\\, then \\v_i
\leftarrow v_i e^{\alpha_m I(y_i \ne G_m(x_i))}\\, renormalised. The
forecast is \\\arg\max_k \sum_m \alpha_m I(G_m(x) = k)\\ (ties: the
first class). Boosting stops early when \\err_m \ge 1/2\\ (that tree is
dropped; for \\K \> 2\\ M1 needs each tree better than one half) or
\\err_m = 0\\ (that tree is kept with \\err = 10^{-10}\\). No shrinkage,
bagging, folds or `alpha`; numeric columns only. The result has class
`adbm1`: `alpha`, `err`, `votes` (the sum of \\\alpha\\ for each class
at each row), `class`, `conf` (on the rows fitted: optimistic), `pred`,
`ntree`, `depth`, `lev`, `xi`, `trees`;
[`predict()`](https://rdrr.io/r/stats/predict.html) gives the classes or
(`type = "votes"`) the votes at `newx`. A test reproduces the algorithm
with stumps written independently in R.

## Relation to gbm

`gbm::gbm()` with `distribution` `"gaussian"`, `"bernoulli"`,
`"poisson"`, `"laplace"`, `list(name = "quantile", alpha =)` or
`"adaboost"`, `interaction.depth = nsplit`, `n.minobsinnode = minnode`,
`shrinkage = shr`, `bag.fraction = 1` and the same `weights` gives the
same \\F_0\\, trees and fitted values to rounding (tested), as long as
no two splits tie and each column has at most 256 distinct values; with
`bag < 1` the bags differ, since 'gbm' draws them with R's generator.
'gbm' scales the weights to a mean of 1, so for `"laplace"` and
`"quantile"` with weights that are not all equal its test for exactly
half of the weight is subject to rounding and its medians can differ
from those above. For `"poisson"`, 'gbm' 2.3.1 gives a leaf without
counts the value \\-1\\, not \\-19\\, and the fits part from that tree
on. The `train.error` of 'gbm' is computed on the bag; `dev` here on all
rows.

## What is not done

Missing values are refused (no surrogate or missing-value branch). More
than two classes need `fam = "multinom"` (or `"adam1"`). No offset, no
monotone constraints, no early stop on rows held out other than through
`fold`. The relative influence `infl` (Friedman 2001, sec. 8.1) sums the
gains \\\Delta\\ of the splits on each column, in per cent of their
total; it describes this fit, falls on columns with many cut points, and
is not a test or a causal effect.

## Assumptions

None for the fit, an algorithm defined for any data. Its forecasts
assume new rows drawn like the training rows; the cross-validation error
estimates that, with folds assumed independent. The trees' variable
importances and partial effects are not causal effects.

## References

Freund, Y. and Schapire, R. E. (1997). A decision-theoretic
generalization of on-line learning and an application to boosting.
*Journal of Computer and System Sciences*, 55(1), 119-139.
[doi:10.1006/jcss.1997.1504](https://doi.org/10.1006/jcss.1997.1504)

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 6, pp. 259-289.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

Friedman, J. H. (2001). Greedy function approximation: a gradient
boosting machine. *The Annals of Statistics*, 29(5), 1189-1232.
[doi:10.1214/aos/1013203451](https://doi.org/10.1214/aos/1013203451)

Friedman, J. H. (2002). Stochastic gradient boosting. *Computational
Statistics and Data Analysis*, 38(4), 367-378.
[doi:10.1016/S0167-9473(01)00065-2](https://doi.org/10.1016/S0167-9473%2801%2900065-2)

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer, Cham.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

Fisher, W. D. (1958). On grouping for maximum homogeneity. *Journal of
the American Statistical Association*, 53(284), 789-798.
[doi:10.1080/01621459.1958.10501479](https://doi.org/10.1080/01621459.1958.10501479)

Ridgeway, G. (2007). Generalized boosted models: a guide to the gbm
package. Vignette of the R package 'gbm'.

## See also

[`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md)
for one tree,
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
for forests;
[`xpimp()`](https://rootcoder007.github.io/crimlab/reference/xpimp.md)
and
[`xppdp()`](https://rootcoder007.github.io/crimlab/reference/xppdp.md),
which take `function(z) predict(fit, z)` as their prediction function.

## Examples

``` r
set.seed(1)
x <- cbind(age = round(runif(400, 18, 60)), prior = rpois(400, 2))
y <- factor(ifelse(runif(400) < plogis(1 - 0.06 * x[, 1] + 0.5 * x[, 2]),
                   "fail", "none"), levels = c("none", "fail"))
# a missed failure five times as costly as a false alarm
w <- ifelse(y == "fail", 5, 1)
f <- sgbst(x, y, w = w, ntree = 100, nsplit = 2, fold = 5)
f
#> Stochastic gradient boosting, binomial: 23 trees of 2 splits, shrinkage 0.1
#> Mean training loss: 0.8193 
#> Cross-validated loss by setting (least over the trees):
#>  nsplit shr ntree    err
#>       2 0.1    23 0.8711
#> Relative influence (%):
#>   age prior 
#> 68.19 31.81 
table(y, predict(f, x, "class"))
#>       
#> y      none fail
#>   none   39  170
#>   fail    5  186
predict(f, cbind(age = c(20, 50), prior = c(4, 0)))
#> [1] 0.9230535 0.4344347
```
