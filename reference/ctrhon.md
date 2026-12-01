# Honest causal tree

Grows a regression tree of the doubly robust effect scores \\\Gamma_i\\
on covariates with the honest criterion of Athey and Imbens (2016) on
one part of the rows (the training rows), and estimates the average
effect in each leaf, with a standard error and interval, from the other
part (the estimation rows) only. No row both places a split and
estimates a leaf's effect, so the leaf estimates and their intervals are
valid conditional on the tree.

## Usage

``` r
ctrhon(
  x,
  y = NULL,
  d = NULL,
  m1 = NULL,
  m0 = NULL,
  ps = NULL,
  score = NULL,
  split = NULL,
  frac = 0.5,
  depth = 3,
  minnode = 10,
  seed = 1,
  level = 0.95
)

# S3 method for class 'ctrhon'
predict(object, newx, ...)

# S3 method for class 'ctrhon'
print(x, ...)
```

## Arguments

- x:

  The covariates: a numeric matrix or data frame of numeric columns, one
  row per observation. For
  [`print()`](https://rdrr.io/r/base/print.html), a result of
  `ctrhon()`.

- y:

  The outcome; not needed with `score`.

- d:

  The treatment, 0 or 1; not needed with `score`.

- m1:

  `NULL` (only with `score`), or the predicted outcome of each row if
  treated.

- m0:

  `NULL` (only with `score`), or the predicted outcome of each row if
  untreated.

- ps:

  `NULL` (only with `score`), or the probability of treatment of each
  row (one number for a trial), above 0 and below 1.

- score:

  `NULL` (scores from `y`, `d`, `m1`, `m0` and `ps`), or the doubly
  robust scores: an n x 2 matrix (untreated, treated), a vector of
  effect scores, or the result of
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  with `arm = TRUE` (its `score`).

- split:

  `NULL` (a random share `frac`), or `TRUE` for each training row and
  `FALSE` for each estimation row.

- frac:

  Without `split`, the share of rows drawn at random for training, above
  0 and below 1. Default `0.5`.

- depth:

  The largest depth, a whole number from 0 (one leaf). Default `3`.

- minnode:

  The fewest training rows of a leaf, at least 2. Default `10`.

- seed:

  The seed of the draw of the training rows; R's random state is
  restored afterwards. Default `1`.

- level:

  The confidence level of each interval. Default 0.95.

- object:

  A result of `ctrhon()`.

- newx:

  A matrix or data frame with the columns of the fit.

- ...:

  Not used here.

## Value

An object of class `ctrhon`, a list: `tree`, a data frame of nodes
(children after their parent) with `node`, `var`, `col`, `cut` (a row
goes `left` when its value is at most `cut`), `left`, `right`, `n`
(training rows), `gain` (the increase of \\Q\\ by the split), `nest`
(estimation rows), and for leaves `est`, `se`, `lo`, `hi`; `tau`, the
estimate of each row's leaf; `leaf`, the leaf of each row; `split`, the
training rows; `crit`, \\Q\\ of the tree; `names`; `level`; `mdl`, the
tree in the portable form of
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
(which forecasts from it here and outside R).
[`predict()`](https://rdrr.io/r/stats/predict.html) gives the estimated
effect of the leaf of each row of `newx`.

## Details

The scores come from the nuisances (`m1`, `m0`, `ps`), cross-fitted
elsewhere (the `pred` of
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md) or
[`cfrst()`](https://rootcoder007.github.io/crimlab/reference/cfrst.md)),
or are given. In a trial with known probability \\p\\ of treatment,
`m1 = 0`, `m0 = 0`, `ps = p` gives the transformed outcome \\Y_i (D_i -
p) / \\p (1 - p)\\\\ of Athey and Imbens (2016, sect. 3.4). The tree is
not pruned by cross-validation as in Athey and Imbens (2016): only
`depth`, `minnode` and the variance term of the criterion limit it, and
on data without heterogeneity the greedy search still splits (the
largest of many cut gains exceeds the variance charge); the honest
estimates stay valid, the leaves then showing similar effects. The
splits are greedy, one at a time; it is one tree, so its splits are
unstable across samples
([`cfrst()`](https://rootcoder007.github.io/crimlab/reference/cfrst.md)
averages many). It does not use the within-leaf treated and control
variances of the "CT" criterion of 'causalTree': the criterion is that
of an honest regression tree on the scores.

## Setting and notation

Rows \\i = 1, \dots, n\\ carry covariates \\X_i \in \mathbb{R}^p\\ and
an effect score \\\Gamma_i = \Gamma\_{i1} - \Gamma\_{i0}\\ with
\\E\[\Gamma_i \mid X_i\] = \tau(X_i)\\, the conditional average
treatment effect, when the nuisances are right (the scores of
[`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md):
unconfoundedness and overlap). A tree \\\Pi\\ is a partition of the
covariate space into leaves \\\ell\\; its estimand in leaf \\\ell\\ is
\\\tau\_\ell = E\[\Gamma_i \mid X_i \in \ell\]\\, the average effect
there. The rows are split into training rows \\S^{tr}\\ (\\N^{tr}\\ of
them; `split`, or a random share `frac`) and estimation rows \\S^{est}\\
(\\N^{est}\\).

## Criterion and algorithm

For a partition \\\Pi\\ with, over the training rows of leaf \\\ell\\,
\\n\_\ell\\ rows, mean \\\bar\Gamma\_\ell\\ and variance \\S^2\_\ell\\
(divisor \\n\_\ell - 1\\), the honest criterion of Athey and Imbens
(2016) is \$\$Q(\Pi) = -\widehat{\mathrm{EMSE}}(\Pi) = \frac{1}{N^{tr}}
\sum\_\ell n\_\ell \bar\Gamma\_\ell^2 - \left(\frac{1}{N^{tr}} +
\frac{1}{N^{est}}\right) \sum\_\ell S^2\_\ell,\$\$ an estimate, unbiased
up to a term that does not depend on \\\Pi\\, of minus the expected
squared error of the honest leaf means as estimates of \\\tau(X_i)\\:
the first term rewards leaves whose means differ, the second charges the
variance of estimating each leaf on the estimation rows. Starting from
one leaf, each leaf at depth below `depth` is split at the cut
\\x\_{\cdot j} \le c\\ (\\c\\ a value of column \\j\\ among the leaf's
training rows, below its largest) that most increases \\Q\\, among cuts
leaving at least `minnode` training rows on each side; it is split only
when the increase is positive. Ties go to the first column and the
smallest cut. The estimation rows play no part. The cost is \\O(p\\ n
\log n)\\ per level.

## Estimates, variance and intervals

In leaf \\\ell\\ with \\m\_\ell\\ estimation rows, \$\$\hat\tau\_\ell =
\frac{1}{m\_\ell} \sum\_{i \in S^{est}, X_i \in \ell} \Gamma_i, \quad
\widehat{se}\_\ell = \frac{s\_\ell}{ \sqrt{m\_\ell}},\$\$ \\s\_\ell\\
their standard deviation (divisor \\m\_\ell - 1\\), and the interval
\\\hat\tau\_\ell \pm z\_{1 - (1 - level)/2} \widehat{se}\_\ell\\.
Conditional on the training rows the tree is fixed, so with independent
rows the estimate is unbiased for the leaf mean of the scores and the
interval is asymptotically valid; the scores' nuisances are treated as
known (cross-fitted, they add a term of smaller order). A leaf with no
estimation row has `NA`, with one an `NA` standard error. The intervals
are not adjusted for the number of leaves.

## Assumptions

The scores have conditional mean \\\tau(X_i)\\ (unconfoundedness,
overlap, nuisances fitted without the rows' outcomes), the rows are
independent, and the split between training and estimation rows is
random. The leaf estimands are defined by the fitted tree: they are
averages over leaves chosen by the data, not effects of the covariates
that define them.

## References

Athey, S. and Imbens, G. (2016). Recursive partitioning for
heterogeneous causal effects. *Proceedings of the National Academy of
Sciences*, 113(27), 7353-7360.
[doi:10.1073/pnas.1510489113](https://doi.org/10.1073/pnas.1510489113)

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## See also

[`cfrst()`](https://rootcoder007.github.io/crimlab/reference/cfrst.md)
for a forest,
[`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md)
for a tree of actions,
[`cateq()`](https://rootcoder007.github.io/crimlab/reference/cateq.md)
for effects by ranked prediction,
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md) for
nuisances.

## Examples

``` r
set.seed(1)
n <- 2000
x <- matrix(runif(n * 3), n)
d <- rbinom(n, 1, 0.5)
y <- x[, 1] + d * (x[, 2] > 0.5) + rnorm(n, sd = 0.5)
f <- ctrhon(x, y, d, m1 = 0, m0 = 0, ps = 0.5, depth = 2,
            minnode = 50)
f
#> ctrhon: honest causal tree, 1000 training and 1000 estimation rows, 4 leaves
#> x2 <= 0.5050743
#>   x2 <= 0.4195763
#>     effect -0.01615 (se 0.071, 450 estimation rows)
#>   x2 > 0.4195763
#>     effect 0.2752 (se 0.194, 74 estimation rows)
#> x2 > 0.5050743
#>   x2 <= 0.5572437
#>     effect 1.322 (se 0.357, 44 estimation rows)
#>   x2 > 0.5572437
#>     effect 1.053 (se 0.11, 432 estimation rows)
```
