# Classification forest with bags stratified by class

Grows a random forest of classification trees (Breiman 2001) for an
outcome of two or more classes and returns, for each training row, the
votes of the trees that did not use it (its out-of-bag votes), the class
forecast from them, the vote margin and the confusion table of those
forecasts; on request the importance of each column for each class and
the forest itself, from which
[`predict()`](https://rdrr.io/r/stats/predict.html) forecasts new rows
without refitting. The rows of each tree can be drawn from each class
separately (`nbag`), which is how Berk (2019, sec. 5.5 and 7.1) builds
the relative costs of false negatives and false positives into the
forest.

## Usage

``` r
rfcls(
  x,
  y,
  w = NULL,
  nbag = NULL,
  repl = TRUE,
  ntree = 500,
  mtry = NULL,
  minnode = 1,
  maxcat = 10,
  imp = FALSE,
  keep = FALSE,
  newx = NULL,
  seed = 1,
  prox = FALSE,
  gini = FALSE
)

# S3 method for class 'rfcls'
predict(object, newx, type = c("class", "vote", "clogit"), ...)

# S3 method for class 'rfcls'
print(x, digits = 3L, ...)

# S3 method for class 'rfcls'
plot(x, ...)
```

## Arguments

- x:

  The predictors, at least two rows, no missing values: a numeric
  matrix, or a data frame whose numeric columns are numbers (an ordered
  factor counts as the ranks of its levels) and whose factor, text and
  logical columns are categories.

- y:

  The class of each row, no missing values: a factor (its levels in
  their order), or text, logical or numeric values (sorted).

- w:

  `NULL` for equal chances, or one number per row, none negative: the
  chance of a row to be drawn into a bag, relative to the other rows of
  its stratum. A row of weight 0 is never in a bag, so every tree votes
  on it.

- nbag:

  `NULL` for bags of as many rows as `x` has (of positive weight), drawn
  from all rows; or the rows to draw from each class, whole numbers in
  the order of the classes or named by them.

- repl:

  `TRUE` to draw with replacement, `FALSE` without (a stratum then needs
  as many rows as are drawn from it). Default `TRUE`.

- ntree:

  The number of trees: one whole number, at least 1. Default `500`.

- mtry:

  The columns tried at each split: `NULL` for the whole part of
  \\\sqrt{p}\\, \\p\\ the number of columns, or one whole number from 1
  to \\p\\.

- minnode:

  A node with at most this many bagged rows is not split: one whole
  number, at least 1. Default `1`.

- maxcat:

  With more than two classes, the most levels of a categorical column
  for which every division into two sets is tried (see
  [`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md)):
  one whole number from 2 to 15. Default `10`.

- imp:

  `TRUE` to compute the importance of each column. Default `FALSE`.

- keep:

  `TRUE` to keep the forest in the result, for
  [`predict()`](https://rdrr.io/r/stats/predict.html). Default `FALSE`.

- newx:

  `NULL` (the default) for no forecasts, or rows to forecast now: a
  numeric matrix with the columns of `x` (a data frame when some are
  categories).

- seed:

  The seed of the draws: one whole number from 0 to 4294967295. The same
  seed and data give the same forest on every platform. Default `1`.

- prox:

  `TRUE` for the proximities of the rows of `x`. Default `FALSE`.

- gini:

  `TRUE` for the Gini importance of each column. Default `FALSE`.

- object:

  An `rfcls` object.

- type:

  For [`predict()`](https://rdrr.io/r/stats/predict.html): `"class"`,
  the class of most votes (a factor); `"vote"`, the vote shares, one
  column per class; `"clogit"`, the centred logits \\\log v_k - K^{-1}
  \sum_l \log v_l\\ of the shares (a share of 0 counts as the machine
  epsilon), the scale of the partial response plots of Berk (2019, sec.
  5.5.3).

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), passed
  to [`graphics::hist()`](https://rdrr.io/r/graphics/hist.html);
  otherwise not used.

- digits:

  The significant digits printed. Default `4`.

## Value

An object of class `rfcls`, a list: `vote`, the out-of-bag vote shares
(one row per row of `x`, one column per class); `class`, the out-of-bag
forecasts (a factor); `margin`, the margins; `noob`, the number of trees
that left each row out; `conf`, the confusion table of `class` (true
class in rows); `err`, a data frame (`class`, `cerr`, `ferr`); `imp`,
with `imp = TRUE` a matrix of importances (one row per column of `x`,
one column per class and `all`); `pred` and `pvote`, with `newx` its
forecasts (a factor) and vote shares; `lev`, the classes; `nbag`,
`ntree`, `mtry` as used; `xi`, the names and levels of the columns; and
`mdl`, with `keep = TRUE` the forest in the portable form of
[`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)
(which also forecasts from it outside R;
[`frmdl()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)
writes it as JSON); with `prox = TRUE`, `prox`, the \\n \times n\\
proximities; with `gini = TRUE`, `gini`, the Gini importance of each
column (named); with either, `inb`, the bag counts (rows by trees).
[`predict()`](https://rdrr.io/r/stats/predict.html) returns the
forecasts of a kept forest at `newx`;
[`print()`](https://rdrr.io/r/base/print.html) shows the out-of-bag
table and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) the
histogram of the margins, both returning the object invisibly.

## Notation and algorithm

Rows \\i = 1, \dots, n\\ have predictors \\x_i\\ and a class \\c_i \in
\\1, \dots, K\\\\; \\n_k\\ rows are of class \\k\\. For each tree \\b =
1, \dots, B\\ (`ntree`):

1.  A bag is drawn. With `nbag = NULL`, \\n\\ rows from all rows (the
    bootstrap sample of Breiman 2001). With `nbag`, \\m_k\\ rows from
    the rows of class \\k\\, for each class. Draws are with replacement,
    each row of its stratum equally likely or, with `w`, with chance
    \\w_i / \sum w\\ over the stratum; or without replacement
    (`repl = FALSE`; with `w` by the keys \\\log(u_i) / w_i\\, \\u_i\\
    uniform, the largest keys drawn: Efraimidis and Spirakis 2006).

2.  A tree is grown on the bag, a row drawn \\r\\ times counting \\r\\
    times. A node \\t\\ with class counts \\N_k(t)\\, \\N(t) = \sum_k
    N_k(t)\\, is a leaf when \\N(t) \le minnode\\ or all its rows are of
    one class. Otherwise `mtry` columns are drawn without replacement
    and the node is split on the column and cut that give the largest
    decrease of the Gini mass \$\$\begin{aligned} \Delta &= I(t) -
    I(t_L) - I(t_R), \\ I(t) &= N(t) - \frac{\sum_k N_k(t)^2}{N(t)} =
    N(t) \sum_k q_k (1 - q_k), \\ q_k &= \frac{N_k(t)}{N(t)},
    \end{aligned}\$\$ over the cuts between neighbouring values of a
    numeric column held by the node (rows with \\x \le s\\ go left) and
    the divisions of the levels of a categorical column into two sets,
    as in
    [`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md).
    A node none of whose drawn columns has a split with \\\Delta \>
    10^{-10} I(t)\\ is a leaf. Trees are not pruned.

3.  A leaf votes for its largest class \\\arg\max_k N_k(t)\\ (the lowest
    class on ties).

A numeric column with more than 256 distinct values is cut at 255 of its
order statistics only, as in
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md);
with at most 256 every cut is tried, and a forest of one tree on all
rows without replacement and `mtry` equal to the number of columns is
the unpruned tree of
[`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md)
(tested).

## Votes, margins and the confusion table

Let \\O_i\\ be the trees whose bag does not hold row \\i\\ (`noob` is
their number) and \\T_b(x)\\ the class tree \\b\\ votes for at \\x\\.
The out-of-bag vote share, the forecast and the margin (Breiman 2001) of
row \\i\\ are \$\$\begin{aligned} v\_{ik} &= \frac{\\\\b \in O_i :
T_b(x_i) = k\\}{\\ O_i}, \\ \hat c_i &= \arg\max_k v\_{ik}, \\ m_i &=
v\_{i c_i} - \max\_{k \ne c_i} v\_{ik} \end{aligned}\$\$ (the lowest
class on ties; `NA` for a row in every bag). A row is forecast correctly
exactly when \\m_i \> 0\\ or it ties in favour of its class; with two
classes \\m_i = 2 v\_{i c_i} - 1\\. For a new row the shares are taken
over all \\B\\ trees. `conf` crosses the true class (rows) with \\\hat
c_i\\ (columns), \\n\_{kj}\\ rows of class \\k\\ forecast as \\j\\;
`err` gives for each class the classification error \\1 - n\_{kk} /
\sum_j n\_{kj}\\ (`cerr`, read along a row: how often a true \\k\\ is
missed) and the forecasting error \\1 - n\_{kk} / \sum_j n\_{jk}\\
(`ferr`, read down a column: how often a forecast of \\k\\ is wrong), as
Berk (2019, sec. 5.4) reads the table. Because no tree votes on a row it
was grown on, the table estimates the errors on new rows from the same
population; it carries no interval (see
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md) for
intervals on a two-class table).

A vote share is not a probability of the class (Berk 2019, sec. 5.5): it
measures how far the trees agree, and with stratified bags it is shifted
by design. Use the shares and the margins as a measure of the
reliability of a forecast (the histogram
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws), not as
risk.

## Costs through the bags

In a bag with \\m_k\\ rows of class \\k\\ the classes have the shares
\\m_k / \sum_l m_l\\ in place of \\n_k / n\\. Growing trees under a
prior \\\pi'\\ with equal costs is, for two classes, growing them under
the prior \\\pi\\ with costs \\C_k\\ of missing class \\k\\ such that
\\C_1 \pi_1 : C_2 \pi_2 = \pi'\_1 : \pi'\_2\\ (Breiman et al. 1984, sec.
4.4), so the bags imply the relative cost \$\$\frac{C_1}{C_2} =
\frac{m_1 / n_1}{m_2 / n_2}.\$\$ This is a starting value only. What the
forest delivers is read from `conf`: the ratio of false negatives to
false positives there should be near the ratio of their costs agreed for
the decision, and `nbag` is changed until it is (Berk 2019, sec. 7.1).
Raising the share of a class in the bags lowers its classification error
and raises that of the others (tested).

## Importance

With `imp`, for tree \\b\\ let \\A\_{bk}\\ be the rows of class \\k\\
out of its bag, \\r\_{bk}\\ the number of them the tree votes right and
\\r\_{bk}^{(j)}\\ that number after the values of column \\j\\ are
shuffled among all the rows out of the bag. The importance of column
\\j\\ for class \\k\\ is the mean fall in the share voted right,
\$\$imp\_{jk} = \frac{1}{B} \sum\_{b=1}^{B} \frac{r\_{bk} -
r\_{bk}^{(j)}}{\\ A\_{bk}},\$\$ a tree with no such row adding 0; column
`all` is the same over the rows of all classes. These are differences of
proportions, not divided by their standard deviation over trees (Berk
2019, sec. 5.5.2, argues for this form; it is
`importance(scale = FALSE)` of 'randomForest'). A column no tree splits
on has importance exactly 0. The measure says how much the forecasts of
this forest lean on a column given the others; correlated columns share
their importance, and it is not a causal effect.

## Proximities and Gini importance

With \\\ell_b(i)\\ the leaf of tree \\b\\ that row \\i\\ of `x` reaches
and \\c\_{bi}\\ the times row \\i\\ is in tree \\b\\'s bag, the
proximity of rows \\i \ne j\\ is \$\$P\_{ij} = \frac{\sum_b 1\\c\_{bi} =
c\_{bj} = 0\\\\ 1\\\ell_b(i) = \ell_b(j)\\}{\sum_b 1\\c\_{bi} = c\_{bj}
= 0\\}\$\$ over the trees that left both rows out of their bag (Breiman
2001; Berk 2016, ch. 5; `randomForest`'s `oob.prox`), 0 for a pair never
out together, and \\P\_{ii} = 1\\. Gini importance: for a split node
\\t\\ with children \\t_L, t_R\\, \\W_t\\ the number of bag draws that
reach it (each row counted \\c\_{bi}\\ times, as the tree was grown on
them) and \\G_t = 1 - \sum_c p\_{tc}^2\\ the Gini index of their class
shares, \$\$I_j = \frac{1}{B\\W} \sum_b \sum\_{t \text{ splits on } j}
(W_t G_t - W\_{t_L} G\_{t_L} - W\_{t_R} G\_{t_R})\$\$ with \\W\\ the
draws of the first tree's bag. The bag counts are returned as `inb`
(rows by trees). `randomForest`'s `MeanDecreaseGini` is not scaled by
\\W\\; the ranking of columns is usually the same. Gini importance
favours columns with many distinct values (Strobl et al. 2007); the
permutation importance (`imp = TRUE`) does not. Proximities take \\O(n^2
B)\\ time and \\n^2\\ numbers of memory.

## What is not done

Missing values are refused (see
[`rfimp()`](https://rootcoder007.github.io/crimlab/reference/rfimp.md)).
No regression forest (see
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md)),
no class weights inside the Gini index: costs enter through `nbag`, or
through `w`. The result depends on the order of the rows (the draws go
by position) unless every row is in every bag. One thread; the work is
of order `ntree` times `mtry` times \\m \log m\\ for bags of \\m\\ rows
grown to purity, and a kept forest holds about two nodes per distinct
bagged row and tree.

## Assumptions

None for the forest as an algorithm. The out-of-bag error estimates the
error on new rows drawn like the training rows; stratified bags change
the implied costs and hence the forecasts, by design.

## References

Breiman, L. (2001). Random forests. *Machine Learning*, 45(1), 5-32.
[doi:10.1023/A:1010933404324](https://doi.org/10.1023/A%3A1010933404324)

Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C. J. (1984).
*Classification and Regression Trees*. Wadsworth, Belmont, CA.

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer, Cham.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Strobl, C., Boulesteix, A.-L., Zeileis, A. and Hothorn, T. (2007). Bias
in random forest variable importance measures: illustrations, sources
and a solution. *BMC Bioinformatics*, 8, 25.
[doi:10.1186/1471-2105-8-25](https://doi.org/10.1186/1471-2105-8-25)

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 5, pp. 205-258.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

Efraimidis, P. S. and Spirakis, P. G. (2006). Weighted random sampling
with a reservoir. *Information Processing Letters*, 97(5), 181-185.
[doi:10.1016/j.ipl.2005.11.003](https://doi.org/10.1016/j.ipl.2005.11.003)

## See also

[`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md)
for one tree,
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md) for
regression and probability forests,
[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)
for boosted trees;
[`xpimp()`](https://rootcoder007.github.io/crimlab/reference/xpimp.md),
[`xppdp()`](https://rootcoder007.github.io/crimlab/reference/xppdp.md),
[`xpale()`](https://rootcoder007.github.io/crimlab/reference/xpale.md)
and
[`xpshap()`](https://rootcoder007.github.io/crimlab/reference/xpshap.md),
which take `function(z) predict(fit, z, "vote")[, 2]` as their
prediction function.

## Examples

``` r
set.seed(1)
x <- cbind(age = round(runif(400, 18, 60)), prior = rpois(400, 2))
y <- factor(ifelse(runif(400) < plogis(-0.06 * x[, 1] + 0.5 * x[, 2]),
                   "fail", "none"))
table(y)
#> y
#> fail none 
#>  110  290 
# more failures in each bag: fewer missed failures, more false alarms
f <- rfcls(x, y, nbag = c(fail = 80, none = 60), ntree = 100, imp = TRUE,
           keep = TRUE)
f
#> Classification forest: 100 trees, 1 columns tried at a split; bags of 80, 60 rows by class
#> Out of bag (400 of 400 rows): error 0.392
#>       forecast
#> actual fail none
#>   fail   78   32
#>   none  125  165
#>  class  cerr  ferr
#>   fail 0.291 0.616
#>   none 0.431 0.162
f$imp
#>             fail       none        all
#> age   0.10727758 0.03048466 0.04473137
#> prior 0.01474875 0.01014586 0.01095383
predict(f, cbind(age = c(20, 50), prior = c(4, 0)), "vote")
#>      fail none
#> [1,] 0.98 0.02
#> [2,] 0.17 0.83
```
