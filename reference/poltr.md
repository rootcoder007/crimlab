# Policy tree

Finds the shallow decision tree (depth 1 or 2) that assigns each row one
of two or more actions so as to maximise the sum of the doubly robust
(AIPW) scores of the assigned actions (Athey and Wager 2021; Zhou, Athey
and Wager 2023), by exhaustive search over the splits, as 'policytree'
does. Costs are subtracted from the scores first.

## Usage

``` r
poltr(
  x,
  y = NULL,
  d = NULL,
  m1 = NULL,
  m0 = NULL,
  ps = NULL,
  score = NULL,
  cost = 0,
  depth = 2,
  minnode = 1,
  bins = 256
)

# S3 method for class 'poltr'
predict(object, newx, ...)

# S3 method for class 'poltr'
print(x, ...)
```

## Arguments

- x:

  The covariates: a numeric matrix or a data frame of numeric columns,
  one row per observation. For
  [`print()`](https://rdrr.io/r/base/print.html), a result of `poltr()`.

- y:

  The outcome: one finite number per row. Not needed with `score`.

- d:

  The treatment received: 0 or 1 per row. Not needed with `score`.

- m1:

  The predicted outcome of each row if treated.

- m0:

  The predicted outcome of each row if untreated.

- ps:

  The probability of treatment of each row (one number for a trial),
  above 0 and below 1.

- score:

  `NULL`, or the matrix of doubly robust scores, one row per observation
  and one column per action (untreated then treated for two), or the
  result of
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  with `arm = TRUE` (its `score`).

- cost:

  The cost of treatment in units of the outcome: one number or one per
  row; with more than two actions one per action or a matrix as `score`.
  Default 0.

- depth:

  The depth of the tree: 1 or 2 (the default).

- minnode:

  The fewest rows in a leaf: a whole number, at least 1. Default 1.

- bins:

  The most cut points tried per covariate: a whole number, at least 2;
  `Inf` for every distinct value. Default 256.

- object:

  A result of `poltr()`; for
  [`predict()`](https://rdrr.io/r/stats/predict.html), `newx` is then
  the covariates of the rows to assign.

- newx:

  The rows to assign an action: a matrix or data frame with the columns
  of the `x` of the fit, in its order.

- ...:

  Not used here.

## Value

An object of class `poltr`, a list: `tree`, a data frame with a row per
node, the root first: `node`, `var` and `col` (the covariate split on
and its column; `NA` for a leaf), `cut` (rows with a value at most `cut`
go to `left`, the others to `right`), `left`, `right` (node numbers),
`action` (leaves: the action, from 1), `n` (rows) and `total` (the score
sum of the node under the tree below it); `pred`, the action of each
row; `total`, the score sum of the tree; `value`, `total` over the rows;
`base`, the score sum of the best single action; `depth`; `exact`,
`FALSE` when some covariate was cut at quantiles; `names`, the
covariates; `mdl`, the tree in the portable form of
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
(which forecasts from it here and outside R).

[`predict()`](https://rdrr.io/r/stats/predict.html) returns the action
of each row of `newx`.

## Details

The value reported is that of the tree on the rows it was found on and
is optimistic: learn on one part of the data and evaluate
[`predict()`](https://rdrr.io/r/stats/predict.html) of the other part
with
[`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md).
The function does not fit the nuisances, grows no tree deeper than 2,
and does not prune by cross-validation.

## Setting, notation and objective

Row \\i = 1, \dots, n\\ has covariates \\X_i \in R^p\\ and scores
\\\Gamma\_{ia}\\, \\a = 1, \dots, A\\, whose expectation given \\X_i\\
is the mean potential outcome \\E\[Y_i(a) \mid X_i\]\\ (for two actions
the AIPW scores \\\Gamma\_{i0}, \Gamma\_{i1}\\ of
[`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md),
action 1 untreated and action 2 treated; valid under SUTVA,
unconfoundedness and overlap with cross-fitted nuisances). With costs
\\c\_{ia}\\ and \\\Pi_L\\ the trees of depth at most \\L\\ whose nodes
split on one covariate, \\x_j \le c\\ to the left, and whose leaves each
name one action, \$\$\hat\pi = \operatorname{arg\\max}\_{\pi \in \Pi_L}
\sum\_{i = 1}^n \\\Gamma\_{i \pi(X_i)} - c\_{i \pi(X_i)}\\.\$\$ The
population counterpart is the policy of the class with the largest value
\\V(\pi)\\ of
[`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md);
the regret of \\\hat\pi\\ against it falls at the rate \\n^{-1/2}\\
(Athey and Wager 2021; Zhou et al. 2023).

## Algorithm

Each covariate is cut between neighbouring distinct values; a covariate
with more than `bins` distinct values is cut at `bins` quantiles (type
1, so every cut is a data value) and the tree is then the best over
those cuts only (`exact` is `FALSE`). A leaf takes the action of largest
score sum (the first of equals). Depth 1: for each covariate, the score
sums by bin and their running sums give the value of every cut, \\\max_a
\sum\_{x\_{ij} \le c} \Gamma\_{ia} + \max_a \sum\_{x\_{ij} \> c}
\Gamma\_{ia}\\, in \\O(n + A B)\\ with \\B\\ bins. Depth 2: for each
pair of covariates \\(j, h)\\ the \\B \times B\\ table of score sums by
bin of both gives, by running sums over the bins of \\j\\, the best
split on \\h\\ of each side of every cut of \\j\\; the root cut
maximises the sum of its two sides' best values, each side being a leaf
when no split of it does better. Cost \\O(p^2 (n + A B^2))\\; the search
is exhaustive and the optimum global over the cuts considered. A split
is made only where it strictly improves the sum; among equal splits the
first covariate and smallest cut win; a split whose two leaves take the
same action is removed. Each leaf holds at least `minnode` rows.

## Assumptions

The tree maximises the scores it is given; it estimates the best policy
of the class only when the scores are unbiased for \\E\[Y_i(a) \mid
X_i\]\\, which for the AIPW scores assumes SUTVA, unconfoundedness given
\\X_i\\, overlap (\\\hat e\\ away from 0 and 1) and cross-fitted
nuisances (Athey and Wager 2021). No standard error is attached to
`value`; it is an in-sample, optimistic value.

## Edge cases

Missing values are refused. A constant covariate offers no split. With
no improving split the tree is one leaf: the best single action. The
tree does not depend on the order of the rows, and depends on each
covariate only through the order of its values (the reported cuts are
data values).

## References

Athey, S. and Wager, S. (2021). Policy learning with observational data.
*Econometrica*, 89(1), 133-161.
[doi:10.3982/ECTA15732](https://doi.org/10.3982/ECTA15732)

Zhou, Z., Athey, S. and Wager, S. (2023). Offline multi-action policy
learning: generalization and optimization. *Operations Research*, 71(1),
148-183.
[doi:10.1287/opre.2022.2271](https://doi.org/10.1287/opre.2022.2271)

## See also

[`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md)
to evaluate the policy on held-out rows,
[`cstcrv()`](https://rootcoder007.github.io/crimlab/reference/cstcrv.md)
for budgets,
[`ctrhon()`](https://rootcoder007.github.io/crimlab/reference/ctrhon.md)
for a tree of effects.

## Examples

``` r
set.seed(6)
n <- 300
x <- matrix(runif(n * 3), n, dimnames = list(NULL, c("a", "b", "c")))
d <- rbinom(n, 1, 0.5)
y <- (x[, 2] - 0.5) * d + rnorm(n, sd = 0.1)
tr <- seq_len(n) <= 200
f <- poltr(x[tr, ], y[tr], d[tr], m1 = 0, m0 = 0, ps = 0.5, depth = 1)
f
#> poltr: policy tree of depth 1, 200 rows; value 0.1071
#> b <= 0.3950697
#>   action 1 (73 rows)
#> b > 0.3950697
#>   action 2 (127 rows)
polval(y[!tr], d[!tr], pol = predict(f, x[!tr, ]) == 2)
#> polval: value of a policy by sample means, 100 rows
#>   term     est      se      lo     hi
#>  value 0.08936 0.02267 0.04493 0.1338
```
