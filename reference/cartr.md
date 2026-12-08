# Classification and regression tree

Grows a binary tree on the columns of `x` by recursive partitioning
(Breiman, Friedman, Olshen and Stone 1984): for classes, splits that
most reduce the Gini index or the entropy, with priors and a loss
matrix; for a numeric outcome, splits that most reduce the sum of
squares. The tree is then pruned by cost-complexity, the penalty chosen
by `cp` or, with `fold`, by cross-validation. The result is a stored
model: [`predict()`](https://rdrr.io/r/stats/predict.html) forecasts new
rows without refitting. Berk (2019, sec. 3.3 to 3.7 and 5.2) uses such
trees to introduce the forests of
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md);
one tree alone is easy to read and unstable, so a small change of the
data can change its splits.

## Usage

``` r
cartr(
  x,
  y,
  w = NULL,
  prior = NULL,
  loss = NULL,
  crit = c("gini", "entropy"),
  minsplit = 20,
  minbkt = round(minsplit/3),
  maxdepth = 30,
  cp = 0.01,
  maxcat = 10,
  fold = NULL,
  rule = c("min", "1se"),
  newx = NULL,
  seed = 1,
  sur = 0
)

# S3 method for class 'cartr'
predict(object, newx, type = c("class", "prob", "node"), cp = NULL, ...)

# S3 method for class 'cartr'
print(x, digits = 4L, ...)

# S3 method for class 'cartr'
plot(x, digits = 3L, ...)
```

## Arguments

- x:

  The predictors, at least two rows, no missing values: a numeric
  matrix, or a data frame whose numeric columns are numbers (an ordered
  factor counts as the ranks of its levels) and whose factor, text and
  logical columns are categories, never read as numbers. Columns without
  a name are called `x1`, `x2`, ...

- y:

  The outcome, one value per row of `x`, no missing values: a factor,
  text or logical vector for classes (a factor keeps the order of its
  levels, other values are sorted), or numbers for a regression tree.

- w:

  Case weights: `NULL` for 1, or one number per row, none negative. Rows
  of weight 0 are left out. Weights count in every sum above; `minsplit`
  and `minbkt` count rows.

- prior:

  The prior probability of each class, positive and summing to 1, in the
  order of the classes or named by them; `NULL` for the weighted shares
  of the classes. Classes only.

- loss:

  The loss matrix, `K` by `K`: `loss[k, j]` is the loss of forecasting
  class `j` for a row of class `k`, 0 on the diagonal and positive
  elsewhere, in the order of the classes or with both dimnames set to
  them; `NULL` for 1 off the diagonal. A ratio of `loss[2, 1]` to
  `loss[1, 2]` of 5 makes a missed class 2 five times as costly as a
  false one (Berk 2019, sec. 5.3). Classes only.

- crit:

  The impurity of the splits for classes: `"gini"` or `"entropy"`.
  Default `"gini"`.

- minsplit:

  A node with fewer rows is not split: one whole number, at least 1.
  Default `20`.

- minbkt:

  The fewest rows of a child: one whole number, at least 1. Default
  `round(minsplit/3)`.

- maxdepth:

  The most splits between the root and a leaf: one whole number from 0
  to 30. Default `30`.

- cp:

  The complexity below which a split is not kept, as a share of the risk
  of the root: one number, at least 0. Default `0.01`.

- maxcat:

  With more than two classes, the most levels of a categorical column
  for which every division into two sets is tried: one whole number from
  2 to 15. Default `10`.

- fold:

  `NULL` for no cross-validation; one whole number, at least 2, to deal
  the rows of positive weight into that many folds from `seed` (as
  [`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md)
  deals its folds); or the fold of each row, whole numbers from 1.

- rule:

  With `fold`, the subtree kept: `"min"` or `"1se"`. Default `"min"`.

- newx:

  The rows to forecast in `pred`: `NULL` for the rows of `x`, or a
  numeric matrix with the columns of `x` (a data frame when some of them
  are categories).

- seed:

  The seed of the folds: one whole number from 0 to 4294967295. The same
  seed and data give the same folds on every platform. Default `1`.

- sur:

  The most surrogate splits kept per split: one whole number from 0 to
  100 (0, the default, for none), or `TRUE` for 5 and `FALSE` for 0.
  With `sur > 0`, `x` may have missing values (`NA`), and rows with a
  missing `y` are dropped with a message. The split of a node on a
  column is then searched on the rows that column observes, and its
  decrease of impurity is that of those rows in units of weight, not
  scaled by the share of the node they hold (as rpart's code computes
  its improvement; Therneau and Atkinson, "An Introduction to Recursive
  Partitioning Using the RPART Routines", sec. 5); `minbkt` counts the
  rows observed. Each split keeps, among the other columns, the splits
  that best mimic it (CART's surrogate splits): a cut of a numeric
  column, or the best two-way partition of a categorical column's
  levels, each level going to the side to which the split sends most of
  its weight. They are computed on the rows observed on both columns,
  kept when they agree more than the majority rule on those rows, and
  ranked by the agreeing weight over the weight observed on the primary
  column. A row missing the chosen column goes down by the first
  surrogate whose column it has, else the majority way (rpart's
  `usesurrogate = 2`), and counts in the children.
  [`predict()`](https://rdrr.io/r/stats/predict.html), `newx` and
  [`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
  accept rows with missing values by the same rule.

- object:

  A `cartr` object.

- type:

  For [`predict()`](https://rdrr.io/r/stats/predict.html): `"class"`,
  the forecast class (a factor; for a numeric outcome the node mean,
  whatever `type`); `"prob"`, the class shares \\p(k \mid t)\\ of the
  leaf, one column per class; `"node"`, the number of the leaf.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), passed
  to [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html);
  otherwise not used.

- digits:

  The significant digits printed. Default `4`.

## Value

An object of class `cartr`, a list: `tree`, a data frame of the nodes of
the subtree kept, in depth-first order (`node`, numbered 1 for the root
and `2 m`, `2 m + 1` for the children of node `m`; `var`, the column
split on or `"<leaf>"`; `cut`, the cut point \\s\\; `left`, for a
categorical split the levels that go left; `n`, its rows; `wt`, their
weight; `risk`, \\R(t)\\; `cmpl`, \\g(t) / R(root)\\; `gain`,
\\\Delta\\; `yval`, the forecast; and for classes one column of shares
\\p(k \mid t)\\ per class); `cptab`, the table of nested subtrees (`cp`,
`nsplit`, `relerr`, `xerr`, `xstd`; the last two `NA` without `fold`);
`cp`, the complexity of the subtree kept; `pred`, the forecasts at
`newx` (classes: a factor); `type`, `"class"` or `"reg"`; and `mdl`, the
whole tree grown at `cp`, which
[`predict()`](https://rdrr.io/r/stats/predict.html) reads, in the
portable form of
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
(which forecasts from it here and outside R; the form keeps the `cp`
chosen). [`predict()`](https://rdrr.io/r/stats/predict.html) returns the
forecasts at the rows of `newx` from the subtree kept at its `cp`
(default: the one chosen);
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) show the
subtree kept and return the object invisibly.

## Notation

Rows \\i = 1, \dots, n\\ have predictors \\x_i\\, a case weight \\w_i
\ge 0\\ (rows of weight 0 are left out) and either a class \\c_i \in
\\1, \dots, K\\\\ or a number \\y_i\\. A node \\t\\ is a set of rows;
\\N_k(t) = \sum\_{i \in t, c_i = k} w_i\\, \\N_k\\ is that sum over all
rows and \\W = \sum_i w_i\\. The priors are \\\pi_k\\ (default \\N_k /
W\\) and the loss of forecasting class \\j\\ for a row of class \\k\\ is
\\L(k, j)\\ (default 1 for \\j \ne k\\, 0 for \\j = k\\). Every row of
class \\k\\ carries the factor \\f_k = \pi_k W / N_k\\, which is 1 under
the default priors.

The class shares of a node, its risk and its forecast are
\$\$\begin{aligned} p(k \mid t) &= \frac{f_k N_k(t)}{\sum_l f_l N_l(t)},
\\ R(t) &= \min_j \sum_k L(k, j) f_k N_k(t), \\ \hat c(t) &= \arg\min_j
\sum_k L(k, j) f_k N_k(t) \end{aligned}\$\$ (the lowest class on ties);
with the defaults \\R(t)\\ is the weight of the rows of \\t\\ outside
its largest class. For a numeric outcome \$\$\bar y(t) = \frac{\sum\_{i
\in t} w_i y_i}{\sum\_{i \in t} w_i}, \qquad R(t) = \sum\_{i \in t} w_i
\\y_i - \bar y(t)\\^2.\$\$

## Splits

A node is split on one column at the midpoint \\s\\ of two neighbouring
distinct values of that column among its rows; rows with \\x\_{ij} \le
s\\ go to the left child \\t_L\\, the rest to the right child \\t_R\\,
and each child must hold at least `minbkt` rows. Splits are judged with
altered priors (Breiman et al. 1984, sec. 4.4): with \\L_k = \sum_j L(k,
j)\\ and \\\tilde\pi_k = \pi_k L_k / \sum_l \pi_l L_l\\, a row of class
\\k\\ weighs \\v_i = w_i \tilde\pi_k W / N_k\\, \\V_k(t)\\ is the sum of
\\v_i\\ over the rows of \\t\\ in class \\k\\ and \\V(t) = \sum_k
V_k(t)\\. The impurity of a node is \$\$\begin{aligned} I(t) &= V(t) -
\frac{\sum_k V_k(t)^2}{V(t)} && \text{(Gini)}, \\ I(t) &= -\sum_k V_k(t)
\log \frac{V_k(t)}{V(t)} && \text{(entropy)}, \\ I(t) &= R(t) &&
\text{(numeric)}, \end{aligned}\$\$ that is, \\V(t)\\ times the Gini
index \\\sum_k q_k (1 - q_k)\\ or the entropy \\-\sum_k q_k \log q_k\\
of the shares \\q_k = V_k(t) / V(t)\\. The split chosen has the largest
gain \$\$\Delta = I(t) - I(t_L) - I(t_R),\$\$ reported as `gain`, and
must have \\\Delta \> 10^{-10} I(t)\\; of splits whose gains differ by
less than that, the first column and the lowest cut are kept. With two
classes the altered priors carry the loss matrix exactly; with more,
only its row sums enter the splits, while the whole matrix enters
\\R(t)\\ and the forecast.

A categorical column is split into two sets of its levels. For a numeric
outcome the levels held by the node are ordered by their mean \\\bar y\\
and each cut of that order is tried, which finds the best of all
divisions (Fisher 1958); for two classes they are ordered by the share
\\V_2 / V\\ and cut likewise, again the best of all divisions (Breiman
et al. 1984). For more than two classes every one of the \\2^{m-1} - 1\\
divisions of the \\m\\ levels held by the node is tried when \\m \le
maxcat\\; with more levels a heuristic is used, which can miss the best
division: the levels are ordered by the share of each class in turn and
every cut of each order is tried. A level the node does not hold when it
is split, and a level of `newx` that `x` did not have, goes to the child
that received more rows (the left one on ties).

A node is left unsplit when it has fewer than `minsplit` rows, lies
`maxdepth` splits below the root, has \\R(t) \le cp \cdot R(root)\\, or
has no split as above.

## Pruning

For a penalty \\\alpha \ge 0\\ the cost-complexity of a tree \\T\\ is
\\R\_\alpha(T) = \sum\_{t \in leaves(T)} R(t) + \alpha \|T\|\\,
\\\|T\|\\ its number of splits. Each split node gets a complexity
\\g(t)\\, computed from the leaves upwards as 'rpart' does: with \\s_L,
s_R\\ the splits and \\r_L, r_R\\ the summed leaf risks of its two
branches, \$\$g(t) = \frac{R(t) - r_L - r_R}{s_L + s_R + 1},\$\$ where a
branch whose own complexity is below \\g(t)\\ counts as a leaf (\\s =
0\\, \\r\\ its node's risk; the branch of lower complexity is tried
first and \\g(t)\\ recomputed). A node of \\g(t) \le \alpha\\, \\\alpha
= cp \cdot R(root)\\, becomes a leaf; afterwards no node keeps a
complexity above its parent's. The subtree kept at a penalty \\\alpha\\
consists of the nodes all of whose ancestors have \\g \> \alpha\\; the
subtrees are nested. `cptab` lists them: `cp`, the distinct values \\g /
R(root)\\ in decreasing order and `cp` itself last; `nsplit`, the splits
of the subtree kept at that value; `relerr`, its \\\sum R(t) /
R(root)\\. In the weakest-link pruning of Breiman et al. (1984, ch. 3)
the threshold of a node is \\\\R(t) - R(T_t)\\ / (\|leaves(T_t)\| - 1)\\
over the branch \\T_t\\ still standing, recomputed after every pruning.
The recursion above gives the same value except when a branch holds a
sub-branch weaker than its parent and stronger than the node itself: the
sub-branch is then left out of \\g(t)\\, which comes out lower than the
exact threshold. The tests show a tree with the same nested subtrees as
exact weakest-link pruning and two of thirteen thresholds lower. This is
the table 'rpart' prints, kept so that results can be compared with it.

## Cross-validation

With `fold`, row \\r\\ of `cptab` is judged at the penalty \\\beta_r =
\sqrt{cp\_{r-1} cp_r}\\ (\\\beta_1 = 10\\ cp_1\\), the geometric mean of
the range over which its subtree is the best. For each fold a tree is
grown on the other rows, of weight \\W_f\\, with the factors \\f_k\\ of
the whole sample and every penalty multiplied by \\W_f / W\\; each row
\\i\\ of the fold runs down that tree's subtree at \\\beta_r\\ to a
forecast and an error \\e\_{ir} = f\_{c_i} L(c_i, \hat c)\\ or \\(y_i -
\bar y)^2\\. Then \$\$xerr_r = \frac{\sum_i w_i e\_{ir}}{R(root)},
\qquad xstd_r = \frac{1}{R(root)} \sqrt{\sum_i w_i e\_{ir}^2 -
\frac{(\sum_i w_i e\_{ir})^2}{W}}.\$\$ `rule = "min"` keeps the subtree
of least `xerr` (the first on ties); `"1se"` keeps the smallest subtree
whose `xerr` is within one `xstd` of that minimum (Breiman et al. 1984,
sec. 3.4.3). `xerr` estimates the risk on new rows from the same
population relative to no split; it is itself noisy (different folds
give different choices), and `xstd` treats the rows as independent.

## What is not done

With `sur = 0` (the default) missing values are refused: rows with a
missing predictor must be dropped, imputed (see
[`mipmm()`](https://rootcoder007.github.io/crimlab/reference/mipmm.md))
or given an indicator column before the call, or `sur` set above 0. No
splits on linear combinations of columns, no Poisson or survival trees.

## Relation to rpart

With `maxsurrogate = 0`,
[`rpart::rpart()`](https://rdrr.io/pkg/rpart/man/rpart.html) with
`method = "class"` (`parms = list(prior, loss, split)`) or `"anova"`,
the same `weights`, `minsplit`, `minbucket`, `maxdepth`, `cp` and `xval`
equal to the fold of each row gives the same partitions, cut points,
`cptable`, `xerror` and `xstd`, with factors too (tested). The
differences: here the rows with \\x \le s\\ always go left, while
'rpart' puts the child of lower mean first, so its node numbers can be
mirrored; of splits with equal gain 'rpart' may keep another; with the
entropy and weights that are not whole numbers 'rpart' can pass over a
split in which a class is used up on one side; and with a loss matrix
that is not symmetric the `xerror` of 'rpart' 4.1 differs from the
\\L(c_i, \hat c)\\ above (it agrees with the transposed matrix).

The work is of order \\p\\ n \log n\\ for each level of the tree and the
memory of order \\n p\\; with `fold`, once more for each fold.

## Algorithm

Greedy recursive partitioning: at each node every column and every split
point between distinct values is tried, the best by the criterion kept,
until the stopping rules; then the cost-complexity sequence of subtrees
of Breiman et al. (1984) and the subtree of the chosen penalty (with
`fold`, the cross-validated one).

## Assumptions

None for the tree as a fitted rule. Its error estimates assume new rows
like the training rows; the splits are unstable and are not effects.

## References

Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C. J. (1984).
*Classification and Regression Trees*. Wadsworth, Belmont, CA.

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer, Cham.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Fisher, W. D. (1958). On grouping for maximum homogeneity. *Journal of
the American Statistical Association*, 53(284), 789-798.
[doi:10.1080/01621459.1958.10501479](https://doi.org/10.1080/01621459.1958.10501479)

Therneau, T. M. and Atkinson, E. J. (2023). An introduction to recursive
partitioning using the RPART routines. Vignette of the R package
'rpart'.

## See also

[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
for forests of such trees and
[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)
for boosted trees;
[`xpimp()`](https://rootcoder007.github.io/crimlab/reference/xpimp.md)
and
[`xppdp()`](https://rootcoder007.github.io/crimlab/reference/xppdp.md),
which take `function(z) predict(fit, z, "prob")[, 2]` as their
prediction function.

## Examples

``` r
set.seed(1)
x <- cbind(age = round(runif(300, 18, 60)), prior = rpois(300, 2))
y <- factor(ifelse(runif(300) < plogis(1 - 0.06 * x[, 1] + 0.5 * x[, 2]),
                   "fail", "none"))
# a missed failure five times as costly as a false alarm
L <- matrix(c(0, 1, 5, 0), 2, dimnames = list(levels(y), levels(y)))
f <- cartr(x, y, loss = L, fold = 5)
f
#> Classification tree: 8 leaves, cp 0.01 
#> node) split, n, risk, forecast (class shares) 
#> 1) root, 300, 175, fail (0.417 0.583)
#>   2) age <= 29.5, 83, 22, fail (0.735 0.265) *
#>   3) age > 29.5, 217, 153, fail (0.295 0.705)
#>     6) prior <= 1.5, 86, 35, none (0.0814 0.9186)
#>       12) age <= 47.5, 54, 35, none (0.13 0.87)
#>         24) age <= 34.5, 21, 5, none (0.0476 0.9524) *
#>         25) age > 34.5, 33, 27, fail (0.182 0.818)
#>           50) age <= 41.5, 20, 15, fail (0.25 0.75) *
#>           51) age > 41.5, 13, 5, none (0.0769 0.9231) *
#>       13) age > 47.5, 32, 0, none (0 1) *
#>     7) prior > 1.5, 131, 74, fail (0.435 0.565)
#>       14) age <= 51.5, 98, 49, fail (0.5 0.5) *
#>       15) age > 51.5, 33, 25, fail (0.242 0.758)
#>         30) age <= 55.5, 13, 5, none (0.0769 0.9231) *
#>         31) age > 55.5, 20, 13, fail (0.35 0.65) *
f$cptab
#>           cp nsplit    relerr      xerr       xstd
#> 1 0.12571429      0 1.0000000 1.0000000 0.04879500
#> 2 0.02000000      2 0.7485714 0.8571429 0.08759834
#> 3 0.01904762      4 0.7085714 0.8400000 0.08759275
#> 4 0.01000000      7 0.6514286 0.8342857 0.08758840
table(y, predict(f, x))
#>       
#> y      fail none
#>   fail  122    3
#>   none   99   76
```
