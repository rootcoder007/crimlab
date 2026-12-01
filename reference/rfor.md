# Random forest for regression and probabilities

Grows a random forest (Breiman 2001) on `x` and `y` and returns its mean
prediction at the rows of `newx` and its out-of-bag prediction at each
row of `x`. Each tree is grown on a bag of rows drawn from `x`, as deep
as `minnode` allows, choosing at each node the best of `mtry` columns
drawn at random by the reduction in the sum of squares; for a 0/1
outcome this is the Gini split, and the forest's mean is a probability,
as in a probability forest of 'ranger'.

## Usage

``` r
rfor(
  x,
  y,
  newx = x,
  ntree = 500,
  mtry = NULL,
  minnode = 5,
  frac = 1,
  repl = TRUE,
  hon = FALSE,
  imb = 0,
  seed = 1,
  w = NULL,
  keep = FALSE,
  ijv = FALSE
)

# S3 method for class 'rfor'
predict(object, newx, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix with at least two rows, no missing
  values.

- y:

  The outcome: one finite number per row of `x`; 0 or 1 for a
  probability.

- newx:

  The rows to predict: a numeric matrix with the columns of `x`. Default
  `x`.

- ntree:

  The number of trees: one whole number, at least 1. Default `500`.

- mtry:

  The columns tried at each split: `NULL` for
  `min(ceiling( sqrt(p) + 20), p)`, `p` the number of columns (the rule
  of 'grf'), or a whole number from 1 to the number of columns.

- minnode:

  Nodes of at most this many rows are not split: one whole number, at
  least 1. Default 5, the default of 'ranger' for regression (10 for
  probabilities).

- frac:

  The size of each bag as a share of the rows of `x`: above 0, at
  most 1. Default 1.

- repl:

  `TRUE` (the default) to draw bags with replacement, `FALSE` without.

- hon:

  `TRUE` for honest trees (Wager and Athey 2018): each bag is shuffled,
  its first half places the splits and its second half sets the leaf
  means (a leaf without such rows takes the mean of its deepest ancestor
  that has some). Needs bags of at least two rows.

- imb:

  Each child of a split must hold at least this share of its node's rows
  (and one row): one number from 0 to below 0.5. Default 0 ('grf' uses
  0.05).

- seed:

  The seed of the draws: one number, at least 0. The same seed and data
  give the same forest. Default 1.

- w:

  `NULL` (every row 1), or the case weight of each row: positive finite
  numbers (see the section on case weights).

- keep:

  `TRUE` to keep the trees in the result (`mdl`, class `rfor`) for
  [`predict()`](https://rdrr.io/r/stats/predict.html).

- ijv:

  `TRUE` to add `var` and `se`, the infinitesimal-jackknife variance of
  each prediction at `newx` and its square root (needs `w = NULL`; see
  its section).

- object:

  An `rfor` result fitted with `keep = TRUE`.

- ...:

  Not used here.

## Value

A list: `pred`, the predictions at the rows of `newx`, and `oob`, the
out-of-bag prediction at each row of `x` (`NaN` for a row that every
tree's bag holds); with `keep = TRUE` also `mdl`, the trees (`off`, the
first node of each tree and one past the last; `var`, the column of each
node from 0, -1 for a leaf; `cut`; `lft` and `rgt`, the children from 0;
`val`, the leaf values; `p`, the columns; and first `fmt`, `ver` and
`kind`, as
[`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)
documents them); kept or not, the class `rfor`.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns the
forecasts at the rows of `newx`, one number per row.

## Details

Each column is cut once, at its own order statistics, into at most 256
bins: every split between neighbouring values when a column has at most
256 distinct values (as an exact search finds), and splits at 255
quantiles otherwise. A node's best split then comes from one pass over
its rows, and the forest depends on each column only through the order
of its values: a strictly increasing transform of a column changes
nothing. The forest is not bit-for-bit that of 'ranger' (it draws its
own random numbers and uses quantile bins on columns of many values);
tests compare their errors on known functions instead.

For forecasts whose errors have unequal costs Berk (2019, sec. 5.5)
builds the costs into a classification forest by drawing each tree's
sample stratified by class. Here case weights with `repl = TRUE`, larger
for the costlier class, shift the class mix of the bags in expectation;
or the probabilities are cut: by his eq. 4.3 the class of least expected
cost is failure when the probability exceeds \\R\_{fp} / (R\_{fp} +
R\_{fn})\\, \\R\_{fp}\\ and \\R\_{fn}\\ the costs of a false positive
and a false negative.

Berk and Hyatt (2015, sec. IV) describe the classification forest used
for sentencing forecasts, which classifies by the plurality of the
trees' votes and uses each row's out-of-bag trees as test data; `rfor()`
averages the trees instead (for a 0/1 outcome, a probability) and
returns the out-of-bag average as `oob`.

## Setting, notation and algorithm

Rows \\i = 1, \dots, n\\ with \\x_i \in \mathbb{R}^p\\ and \\y_i\\;
trees \\b = 1, \dots, B\\ (`ntree`), each grown on a bag \\S_b\\;
\\L_b(x)\\ the leaf of tree \\b\\ holding \\x\\ and \\\bar y\_{L}\\ its
mean (over the honest half when `hon`). The prediction is \$\$\hat f(x)
= \frac{1}{B} \sum_b \bar y\_{L_b(x)},\$\$ and the out-of-bag prediction
of row \\i\\ the same mean over the trees with \\i \notin S_b\\. A node
is split when it holds more than `minnode` rows, at the best of `mtry`
columns drawn at random, by the binned search above (one pass per
column, \\O(m \cdot 256)\\ per node of \\m\\ rows); the draws come from
the package's generator at `seed`. Nothing is iterated to convergence.
The estimand is \\E\[y \mid x\]\\ (for 0/1 outcomes \\P(y = 1 \mid
x)\\); no standard error or interval is returned.

## Assumptions

The rows are exchangeable draws from the population the predictions are
for; the out-of-bag error estimates the error on new rows only then. The
forest is consistent under conditions on the tree growth (subsampling,
honesty, regular splits; Wager and Athey 2018) that the defaults do not
all meet: read the predictions as a fitted function, not as estimates
with known error.

## Case weights

Case weights \\w_i \> 0\\ (`w`) enter in one of two ways, so that the
forest is grown for the population in which row \\i\\ counts \\w_i\\
times, and the weights are never applied twice. With `repl = TRUE` each
of the \\m = \mathrm{round}(f n)\\ draws of a bag (\\f\\ = `frac`) is
row \\i\\ with probability \\w_i / \sum_k w_k\\, as the `case.weights`
of 'ranger', and each draw then counts once in the tree. With
`repl = FALSE` the bag is drawn as without weights (all the rows when
`frac = 1`), and the rows of a node \\N\\ carry their weights: its value
is \\\bar y_N = \sum\_{i \in N} w_i y_i / \sum\_{i \in N} w_i\\, and the
split of \\N\\ into \\L\\ and \\R\\ maximises \$\$\frac{(\sum\_{i \in L}
w_i y_i)^2}{\sum\_{i \in L} w_i} + \frac{(\sum\_{i \in R} w_i
y_i)^2}{\sum\_{i \in R} w_i},\$\$ which is to minimise the weighted sum
of squares \\\sum\_{c \in \\L, R\\} \sum\_{i \in c} w_i (y_i - \bar
y_c)^2\\; the honest leaf means are weighted alike. A split must improve
on no split by more than a relative 1e-12, and the first such best split
in the order of columns tried and of cut points is kept. `minnode` and
`imb` count rows, not weights, and the out-of-bag prediction is the
unweighted mean over the trees that left the row out. Whole-number
weights: with `repl = FALSE`, `frac = 1`, `minnode = 1` and `imb = 0`
the trees predict the rows of `x` as the trees grown on the rows written
out \\w_i\\ times (tests); with `repl = TRUE` the bags have the
distribution of bags of the same size drawn from those copies, so the
two forests agree in distribution, not draw for draw (tests: the mean of
a forest of unsplit trees is the weighted mean of `y` within its Monte
Carlo error, and forests with splits agree within theirs). Without `w`
every row weighs 1 and the forest is the unweighted one, draw for draw.
The weights are not a sampling design: no variance is computed from
them.

## Kept forest

With `keep = TRUE` the result also holds `mdl`, the trees, so that
`predict(f, newx)` forecasts new rows (Berk 2019, ch. 8, forecasts in
production) without growing the forest again. A tree's node \\k\\ with
column \\j_k \ge 0\\ sends a row \\x\\ to its left child when \\x\_{j_k}
\le c_k\\, \\c_k\\ the cut point of the bin the split was found at; a
leaf carries its value \\v_k\\ (with `hon = TRUE`, the estimation mean
of its deepest ancestor, itself included, that holds estimation rows).
The forecast is \$\$\hat f(x) = \frac{1}{B} \sum\_{b = 1}^{B}
v\_{\ell_b(x)},\$\$ \\\ell_b(x)\\ the leaf of tree \\b\\ that \\x\\
reaches and \\B\\ = `ntree`; since a row's bin is at most \\b\\ exactly
when the row is at most the \\b\\-th cut point, this is `pred` of a fit
with the same arguments and that `newx`, to the last bit (tests). A tree
has at most \\2m + 1\\ nodes, \\m\\ the rows of a bag, so the kept
forest takes up to `ntree` \\(2m + 1)\\ times 28 bytes while it is
grown. No out-of-bag quantity is computed for new rows, and the training
data are not kept.
[`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)
forecasts from the kept forest in every language, and
[`frmdl()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)
writes it as JSON and reads it back.

## Variance of a prediction (ijv = TRUE)

The infinitesimal jackknife of Wager, Hastie and Efron (2014), as Berk
(2016, ch. 5) presents inference for forests. With \\N\_{bi}\\ the times
row \\i\\ is in the bag of tree \\b\\ (replayed from the forest's own
draws), \\t_b(x)\\ the tree's prediction and \\B\\ = `ntree`, \$\$C_i(x)
= \frac{1}{B} \sum_b (N\_{bi} - \bar N_i)(t_b(x) - \bar t(x)).\$\$ With
bags drawn with replacement, `var` is the bias-corrected \\\hat
V\_{IJ-U} = \sum_i C_i^2 - \frac{n}{B^2} \sum_b (t_b(x) - \bar t(x))^2\\
(their eq. 7; derived for bags of \\n\\ rows, `frac = 1`); without
replacement (subsamples of \\s\\ rows) it is \\\frac{n-1}{n}
(\frac{n}{n-s})^2 \sum_i C_i^2\\ (Wager and Athey 2018, eq. 8). `se` is
the square root of `var` cut at 0 (the corrected estimate can be
negative when `ntree` is small: Wager, Hastie and Efron advise \\B\\ of
the order of \\n\\). It estimates the variance of the forest's
prediction over samples, not its bias, so an interval \\\hat f(x) \pm
z\\ se\\ covers the forest's expectation, not \\E\[Y \mid X = x\]\\,
unless the trees are honest and the subsamples small (Wager and Athey
2018). Time \\O(n B n_x)\\.

## Defaults

The defaults were chosen by test error against the true function over
four data-generating functions (a sparse linear one, Friedman's, a
step-and-curve one and a probability), p = 20 and 200, ten seeds each
(`dev/rftune.R`). Like for like (the same trees, `mtry`, node size,
half-samples without replacement, `imb = 0.05`, honest or not), `rfor()`
and 'grf' have test errors within 1 to 3 per cent of each other, inside
two standard errors in almost every cell. The one setting that mattered
was `mtry`: the rule of 'grf' lowers the error against the square root
of `p` by 30 to 50 per cent on the sparse and step functions, so it is
the default. Bags of all rows drawn with replacement gave the lowest
error with that `mtry` in most cells; honest trees and half-samples
raised the error of the predictions (honesty serves inference, not
prediction), so both are options, off by default. Nodes of 5 rows are
left unsplit, as both packages do.

## References

Breiman, L. (2001). Random forests. *Machine Learning*, 45(1), 5-32.
[doi:10.1023/A:1010933404324](https://doi.org/10.1023/A%3A1010933404324)

Wager, S. and Athey, S. (2018). Estimation and inference of
heterogeneous treatment effects using random forests. *Journal of the
American Statistical Association*, 113(523), 1228-1242.
[doi:10.1080/01621459.2017.1319839](https://doi.org/10.1080/01621459.2017.1319839)

Wager, S., Hastie, T. and Efron, B. (2014). Confidence intervals for
random forests: the jackknife and the infinitesimal jackknife. *Journal
of Machine Learning Research*, 15, 1625-1651.

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 5, pp. 205-258.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer, Cham.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Berk, R. A. and Hyatt, J. M. (2015). Machine learning forecasts of risk
to inform sentencing decisions. *Federal Sentencing Reporter*, 27(4),
222-228.
[doi:10.1525/fsr.2015.27.4.222](https://doi.org/10.1525/fsr.2015.27.4.222)

## Examples

``` r
set.seed(1)
x <- matrix(rnorm(400 * 4), 400)
y <- sin(2 * x[, 1]) + x[, 2] + rnorm(400, sd = 0.3)
f <- rfor(x, y, ntree = 100)
mean((f$oob - y)^2)
#> [1] 0.184494
# a kept forest forecasts new rows without growing it again
k <- rfor(x, y, ntree = 100, keep = TRUE)
predict(k, x[1:3, ])
#> [1]  0.1330782  2.1420844 -1.7904042
```
