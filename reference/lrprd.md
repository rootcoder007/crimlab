# Forecasts from a kept learner, in R and outside it

`lrprd()` forecasts new rows from the model a learner keeps: the `mdl`
of a
[`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md),
[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md),
[`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md),
[`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md),
[`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md)
or
[`ctrhon()`](https://rootcoder007.github.io/crimlab/reference/ctrhon.md)
result (or the result itself), or that model as JSON text or a JSON
file. The command line, Python and the other bindings have the same
function on the same model (`crimlab lrprd`), and the forecasts are
those of [`predict()`](https://rdrr.io/r/stats/predict.html) on the
fitted object, to the last bit. A kept forest of
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md) or
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
is passed on to
[`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md).
The `port` of an
[`rsfor()`](https://rootcoder007.github.io/crimlab/reference/rsfor.md),
[`xgbst()`](https://rootcoder007.github.io/crimlab/reference/xgbst.md),
[`dnnfit()`](https://rootcoder007.github.io/crimlab/reference/dnnfit.md)
or
[`svmkr()`](https://rootcoder007.github.io/crimlab/reference/svmkr.md)
result (kinds of the same name) is read and forecast by the compiled
core alone, the path their
[`predict()`](https://rdrr.io/r/stats/predict.html) methods take.
`lrmdl()` writes the model as JSON (to `file`, when given) and reads
JSON back into a result that
[`predict()`](https://rdrr.io/r/stats/predict.html) and `lrprd()` take.

## Usage

``` r
lrprd(mdl, newx, type = NULL)

lrmdl(x, file = NULL)
```

## Arguments

- mdl:

  A kept model: a result of one of the learners above, its `mdl`, or
  that model as JSON text or the path of a JSON file (or a kept forest,
  for
  [`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)).

- newx:

  The rows to forecast: a numeric matrix with the columns of `x` (for a
  model with categories, a data frame, as `x` was).

- type:

  `NULL` (the learner's default) or the `type` of the learner's
  [`predict()`](https://rdrr.io/r/stats/predict.html) method: for
  [`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md)
  `"class"`, `"prob"` or `"node"`; for
  [`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)
  `"response"`, `"link"` or `"class"`; for
  [`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md)
  `"class"` or `"dec"`; for
  [`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md)
  `"response"` or `"class"`; none for
  [`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md)
  and
  [`ctrhon()`](https://rootcoder007.github.io/crimlab/reference/ctrhon.md);
  for a forest as in
  [`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md);
  for
  [`rsfor()`](https://rootcoder007.github.io/crimlab/reference/rsfor.md)
  `"surv"`, `"chf"` or `"mort"`; for
  [`xgbst()`](https://rootcoder007.github.io/crimlab/reference/xgbst.md)
  `"response"` or `"link"`; for
  [`dnnfit()`](https://rootcoder007.github.io/crimlab/reference/dnnfit.md)
  `"response"` or `"class"`; for
  [`svmkr()`](https://rootcoder007.github.io/crimlab/reference/svmkr.md)
  `"class"` or `"dec"`.

- x:

  For `lrmdl()`: a kept model (a result or its `mdl`) to write, or JSON
  text or a file path to read.

- file:

  For `lrmdl()` writing: `NULL` (return the text) or a file to write it
  to.

## Value

`lrprd()`: a list with `pred`, the forecasts (one value per row, or for
`type = "prob"` a matrix with one column per class), and for a model
with classes `lev`, the classes; for a forest, the result of
[`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md).
`lrmdl()` writing: the JSON text (invisibly the file, with `file`);
reading: for
[`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md),
[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md),
[`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md),
[`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md),
[`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md)
and
[`ctrhon()`](https://rootcoder007.github.io/crimlab/reference/ctrhon.md)
a result of the learner's class holding `mdl` and what its
[`predict()`](https://rdrr.io/r/stats/predict.html) method reads; for a
forest of
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md) or
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
the forest, as
[`frmdl()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)
reads it; for the other kinds
([`rsfor()`](https://rootcoder007.github.io/crimlab/reference/rsfor.md),
[`xgbst()`](https://rootcoder007.github.io/crimlab/reference/xgbst.md),
[`dnnfit()`](https://rootcoder007.github.io/crimlab/reference/dnnfit.md),
[`svmkr()`](https://rootcoder007.github.io/crimlab/reference/svmkr.md),
[`ldafit()`](https://rootcoder007.github.io/crimlab/reference/ldafit.md),
[`knnfit()`](https://rootcoder007.github.io/crimlab/reference/knnfit.md),
[`nbfit()`](https://rootcoder007.github.io/crimlab/reference/nbfit.md),
[`qrfor()`](https://rootcoder007.github.io/crimlab/reference/qrfor.md),
[`gamfit()`](https://rootcoder007.github.io/crimlab/reference/gamfit.md))
the model itself, a list with `fmt` (`"crimlab model"`), `kind` and the
fitted values that `lrprd()` reads.

## Setting and notation

The model of a learner fitted to \\n\\ rows of \\p\\ predictors \\x =
(x_1, \dots, x_p)\\ is a function \\\hat f\\ of a new row alone; nothing
of the training rows other than what \\\hat f\\ needs is kept. The six
forms, with the quantities of the learners' help pages:

- [`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md):
  a binary tree, node \\k\\ (from 0, depth-first, the left child of a
  split at \\k + 1\\) a split on column \\j_k\\ (\\j_k = -1\\: a leaf)
  with cut point \\c_k\\, or for a column of \\L\\ categories the set of
  levels sent left (the entry `cs[cat_k + l + 1]` is 1 for level \\l\\
  from 0, and \\l = -1\\ for a level the tree did not see). A row stops
  at the first node \\t\\ on its path that is a leaf or whose complexity
  is \\g(t) / R(\mathrm{root}) \le \mathrm{cp}\\ (`cmpl`), so the
  subtree pruned at the `cp` chosen by the fit is walked. The forecast
  is \\\bar y_t\\ (`yval`), for classes the class of largest
  loss-weighted share; `type = "prob"` gives \\p(k \mid t)\\ (`prob`),
  `type = "node"` the node number (`id`).

- [`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md):
  \\F_M(x) = F_0 + \sum\_{m = 1}^{M} \nu\\ h_m(x)\\, the shrinkage
  \\\nu\\ already in the leaf values `val` of the \\M\\ = `ntree` trees
  (laid out as in
  [`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md),
  `lft` and `rgt` explicit); the response is \\F\\,
  \\\mathrm{logit}^{-1}(F)\\ (binomial), \\e^F\\ (poisson) or
  \\\mathrm{logit}^{-1}(2F)\\ (adaboost); `type = "link"` gives \\F\\,
  `type = "class"` the second class where \\F \> 0\\.

- [`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md):
  \\f(x) = \sum\_{s} \beta_s K(x_s, x) - \rho\\ with \\K(u, v) =
  \exp(-\gamma \lVert u - v \rVert^2)\\, over the support vectors
  \\x_s\\ (rows of `x`) and \\\beta_s = y_s \alpha_s\\ (`coef`); the
  class is the second where \\f(x) \> 0\\; `type = "dec"` gives
  \\f(x)\\.

- [`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md):
  one hidden layer of \\H\\ = `size` logistic units, the weights `wts`
  in the order of
  [`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md)'s
  help (\\H (p + 2) + 1\\ values); the output is linear (gaussian) or
  logistic (binomial, the second class where it exceeds 0.5 with
  `type = "class"`).

- [`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md),
  [`ctrhon()`](https://rootcoder007.github.io/crimlab/reference/ctrhon.md):
  a tree, node \\k\\ (from 0) sending a row left when \\x\_{j_k} \le
  c_k\\, its children `lft` and `rgt` (-1 at a leaf); the forecast is
  the action of the leaf (`act`, from 1) or its estimated effect (`est`,
  `NA` for a leaf without estimation rows).

The kept models of
[`ldafit()`](https://rootcoder007.github.io/crimlab/reference/ldafit.md),
[`knnfit()`](https://rootcoder007.github.io/crimlab/reference/knnfit.md),
[`nbfit()`](https://rootcoder007.github.io/crimlab/reference/nbfit.md),
[`qrfor()`](https://rootcoder007.github.io/crimlab/reference/qrfor.md)
and
[`gamfit()`](https://rootcoder007.github.io/crimlab/reference/gamfit.md)
(their `mdl`, the fit itself, or JSON of either from `lrmdl()`) are
forecast by their own kernels: classes and probabilities (`pred`,
`prob`, `lev`), quantiles (`pred`, `mean`), or responses (`pred`); their
fields are listed on their help pages. The forecasts are computed by the
kernels [`predict()`](https://rdrr.io/r/stats/predict.html) calls, on
the same numbers, so they agree to the last bit with
[`predict()`](https://rdrr.io/r/stats/predict.html) on the fitted
object, in R and in every other language.

## The portable form (format "crimlab model", version 1)

One JSON object (in R a list, the `mdl` of the result), with the fields
in this order: `fmt`, the text "crimlab model"; `ver`, 1; `kind`, the
learner; `p`, the number of columns; `nm`, their names; then by kind

- cartr:

  `ncat` (the categories of each column, 0 for a numeric one), `xlev`
  (their labels), `lev` (the classes; empty for a regression tree),
  `cp`, and per node `id`, `var` (\\j_k\\), `cut`, `cat` (-1 or the
  start of the node's block in `cs`), `cs`, `rgt` (the right child, -1
  at a leaf), `cmpl`, `yval` (the class from 0, or the mean), `n`, `wt`,
  `risk`, `gain` and, for classes, `prob` (a matrix, a row per node and
  a column per class).

- sgbst:

  `ncat`, `xlev`, `fam`, `lev` (the two classes of "binomial" and
  "adaboost", else empty), `f0`, `ntree`, then `off` (\\M + 1\\
  offsets), `var`, `cut`, `cat`, `cs`, `lft`, `rgt`, `val`.

- svmfit:

  `lev`, `gamma`, `rho`, `coef`, `x` (the support vectors, a matrix of
  one row each).

- mlpfit:

  `fam`, `size`, `lev` (two classes for "binomial", else empty), `wts`.

- poltr, ctrhon:

  per node `var`, `cut` (0 at a leaf), `lft`, `rgt`, and `act` (0 at a
  split) or `est` (0 at a split).

A matrix is an array of its rows; a one-value vector may be written as
that value; `NA` is `null`. Doubles are written with the shortest digits
that read back the same, in R as on the command line, and read as the
nearest double, without the C library, so a model reads back exactly on
every system. Every field is checked when a model is read, in the same
words in R and on the command line: types, lengths and ranges; each
child lies after its node and inside the tree (so a walk ends); a
category block lies inside `cs`; every leaf has a class, an action or a
value as its kind needs. A model that fails a check is refused, not
walked; a later version of the form is refused with its number.

## What it does not do

Nothing is refitted and nothing about the training rows is kept beyond
what the forecasts need:
[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)'s
cross-validation table, the support vector machine's dual objective, the
honest tree's standard errors and the policy tree's score totals are not
in the model. A
[`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md)
model forecasts from the subtree at its `cp` only (refit or use
[`predict()`](https://rdrr.io/r/stats/predict.html) with `cp =` for
another), an
[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)
model from all its trees. The command line fits
[`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md)
and
[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)
on numeric columns only, but forecasts from a model with categories that
R wrote (`newx` as an object of columns, text in the columns of
categories).

## References

Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C. J. (1984).
*Classification and Regression Trees*. Wadsworth, Belmont, CA.

Friedman, J. H. (2001). Greedy function approximation: a gradient
boosting machine. *The Annals of Statistics*, 29(5), 1189-1232.
[doi:10.1214/aos/1013203451](https://doi.org/10.1214/aos/1013203451)

## See also

[`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md),
[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md),
[`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md),
[`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md),
[`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md),
[`ctrhon()`](https://rootcoder007.github.io/crimlab/reference/ctrhon.md),
[`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)
for forests.

## Examples

``` r
set.seed(1)
x <- matrix(rnorm(300), 100)
y <- ifelse(x[, 1] + rnorm(100) > 0, "yes", "no")
f <- cartr(x, y)
j <- lrmdl(f)
identical(lrprd(j, x[1:3, ])$pred, predict(f, x[1:3, ]))
#> [1] TRUE
```
