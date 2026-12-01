# Causal forest with cross-fitted effects

Estimates the conditional average treatment effect \\\tau(x)\\ of a 0/1
treatment at every row, out of fold, with a variance for each, by an
honest causal forest grown on residualised outcomes and treatments (the
R-learner forest of generalized random forests, Athey, Tibshirani and
Wager 2019); or, given a matrix of doubly robust scores, by an honest
regression forest of the effect scores (the doubly robust learner,
Kennedy 2023). Every row's effect comes from forests grown without the
rows of its fold, so it can rank rows for
[`cateq()`](https://rootcoder007.github.io/crimlab/reference/cateq.md),
[`ratetc()`](https://rootcoder007.github.io/crimlab/reference/ratetc.md),
[`cstcrv()`](https://rootcoder007.github.io/crimlab/reference/cstcrv.md)
and
[`catcal()`](https://rootcoder007.github.io/crimlab/reference/catcal.md).
Also returns the average effect from AIPW scores, the scores and a
variable importance.

## Usage

``` r
cfrst(
  y = NULL,
  d = NULL,
  x,
  fold,
  m = NULL,
  ps = NULL,
  score = NULL,
  newx = NULL,
  ntree = 500,
  mtry = NULL,
  minnode = 5,
  frac = 0.5,
  hon = TRUE,
  imb = 0.05,
  trim = 0.01,
  seed = 1,
  level = 0.95
)

# S3 method for class 'cfrst'
print(x, ...)
```

## Arguments

- y:

  The outcome, one finite number per row. Not needed with `score`.

- d:

  The treatment, 0 or 1 per row, both present. Not needed with `score`.

- x:

  The covariates: a numeric matrix or data frame of numeric columns, one
  row per observation. For
  [`print()`](https://rdrr.io/r/base/print.html), a result of `cfrst()`.

- fold:

  The fold of each row (numbers, or labels), at least two folds.

- m:

  `NULL` (random forests estimate both nuisances), or the predicted
  outcome \\\hat m(X_i)\\ of each row (out of fold); with `ps`.

- ps:

  `NULL` (estimated with `m`), or the propensity of each row, above 0
  and below 1; with `m`.

- score:

  `NULL` (the R-learner forest on `y` and `d`), or doubly robust scores:
  an n x 2 matrix (untreated, treated), a vector of effect scores, or
  the result of
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  with `arm = TRUE` (its `score`); `y`, `d`, `m` and `ps` are then not
  used.

- newx:

  `NULL` (no `new` in the result), or a matrix with the columns of `x`:
  effects there from the mean of the fold forests.

- ntree:

  Trees per forest, at least 2 (rounded up to even). Default `500`.

- mtry:

  Columns tried at each split; `NULL` is
  `min(ceiling(sqrt(p) + 20), p)`.

- minnode:

  The smallest number of rows of a child (and of rows on each side of
  the mean treatment residual in it). Default `5`.

- frac:

  The share \\f\\ of the training rows in each tree, above 0 and at most
  0.5. Default `0.5`.

- hon:

  `TRUE` for honest trees. Default `TRUE`.

- imb:

  The smallest share of a node each child must hold, at least 0 and
  below 0.5. Default `0.05`.

- trim:

  The clipping of the forest propensities, at least 0 and below 0.5 (not
  applied to `ps`). Default `0.01`.

- seed:

  A whole number: the seeds of the nuisance forests are `seed + k` and
  of the causal forests `seed + 1000 + k`. The forests draw from their
  own generator: R's random state is not used. Default `1`.

- level:

  The confidence level of each interval. Default 0.95.

- ...:

  Not used here.

## Value

An object of class `cfrst`, a list: `tau`, `var`, `lo`, `hi` (the
out-of-fold effect of each row, its variance and interval); `ate`, a
one-row data frame (`term`, `est`, `se`, `lo`, `hi`); `score`, the n x 2
AIPW scores (`g0`, `g1`) or the scores given (a one-column matrix `g`
for a vector); `pred`, the out-of-fold `m` and `ps` (`NULL` with
`score`); `imp`, the variable importance, named by column; `fold`;
`mthd`, `"rlearner"` or `"drlearner"`; `level`; and with `newx`, `new`,
a data frame of `tau` and `var`.

## Details

It is a compact implementation of the method, not a port of 'grf': the
effects agree with `grf::causal_forest()` in distribution, not digit for
digit (cut points at no more than 256 quantiles per column, its own
random numbers, no local linear correction, no tuning, no clusters or
sample weights, and an empty honest leaf is replaced by its deepest
ancestor holding estimation rows). It does not choose a policy
([`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md)
does) and does not test calibration
([`catcal()`](https://rootcoder007.github.io/crimlab/reference/catcal.md)
does).

## Setting and notation

Rows \\i = 1, \dots, n\\ are independent draws of \\(X_i, D_i, Y_i)\\,
\\X_i \in \mathbb{R}^p\\, \\D_i \in \\0, 1\\\\, \\Y_i = Y_i(D_i)\\
(SUTVA). The estimand is \$\$\tau(x) = E\[Y_i(1) - Y_i(0) \mid X_i =
x\].\$\$ With \\m(x) = E\[Y_i \mid X_i = x\]\\ and \\e(x) = P(D_i = 1
\mid X_i = x)\\, unconfoundedness gives Robinson's form \\Y_i - m(X_i) =
\tau(X_i)\\D_i - e(X_i)\\ + \varepsilon_i\\, \\E\[\varepsilon_i \mid
X_i, D_i\] = 0\\.

## Cross-fitting and nuisances

The rows are split by `fold` into \\K \ge 2\\ folds. For fold \\k\\
every forest is grown on the rows outside fold \\k\\ (the training rows
\\T_k\\) and predicts at the rows of fold \\k\\; the effect of row \\i\\
therefore depends on no outcome of its own fold. Unless `m` and `ps` are
given, \\\hat m\\ and \\\hat e\\ are random forests
([`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md),
`ntree` trees, `mtry` columns, seed `seed + k`) of \\Y\\ and of \\D\\ on
\\X\\ over \\T_k\\: out-of-bag predictions at the training rows,
ordinary predictions at fold \\k\\; \\\hat e\\ is clipped to \\\[t, 1 -
t\]\\ with \\t\\ = `trim`. Given `m` and `ps`, they are used as they are
at every row. The residuals are \\\tilde Y_i = Y_i - \hat m(X_i)\\ and
\\\tilde D_i = D_i - \hat e(X_i)\\.

## Trees

Each forest has \\B\\ trees (`ntree`, rounded up to an even number) in
\\B/2\\ little bags. A little bag is a draw without replacement of
\\\lfloor N/2 \rfloor\\ of the \\N\\ training rows; each of its two
trees takes \\s = \max(2, \min(\lfloor N/2 \rfloor, \lfloor f N
\rfloor))\\ of its rows (\\f\\ = `frac`). With `hon = TRUE` the first
\\\lceil s/2 \rceil\\ of them place the splits and only the other
\\\lfloor s/2 \rfloor\\ (the estimation rows) enter the leaves: no row
both chooses a split and estimates an effect in the same tree. With
`hon = FALSE` all \\s\\ rows do both. Candidate cuts of a column are its
distinct values among the \\N\\ rows, or, when there are more than 256,
its type-1 sample quantiles at \\b/256\\, \\b = 1, \dots, 256\\; a row
goes left when \\x\_{ij} \le c\\. At a node \\P\\ with \\n_P\\ splitting
rows, means \\\bar D_P, \bar Y_P\\ of the residuals and \\\hat\beta_P =
\sum_P (\tilde D_i - \bar D_P)(\tilde Y_i - \bar Y_P) / \sum_P (\tilde
D_i - \bar D_P)^2\\, the pseudo-outcomes are \$\$\rho_i = (\tilde D_i -
\bar D_P)\\\tilde Y_i - \bar Y_P - (\tilde D_i - \bar
D_P)\hat\beta_P\\\$\$ (the influence of row \\i\\ on \\\hat\beta_P\\ up
to a factor common to the node), and among `mtry` columns drawn at
random the cut maximising \$\$\Delta(L, R) = \frac{(\sum\_{i \in L}
\rho_i)^2}{n_L} + \frac{(\sum\_{i \in R} \rho_i)^2}{n_R}\$\$ is taken
(the gradient criterion of Athey, Tibshirani and Wager 2019, sect. 2.3),
subject to each child holding at least \\\lceil a\\ n_P \rceil\\ rows
(\\a\\ = `imb`, at least 1), at least `minnode` rows, and at least
`minnode` rows with \\\tilde D_i \> \bar D_P\\ and `minnode` with
\\\tilde D_i \le \bar D_P\\. A node with fewer than `2 * minnode`
splitting rows, no variation in \\\tilde D\\, or no admissible cut with
\\\Delta \> 0\\ is a leaf. With a score matrix the forest is grown on
\\\Gamma_i = \Gamma\_{i1} - \Gamma\_{i0}\\ alone: \\\rho_i = \Gamma_i -
\bar\Gamma_P\\, and only the counts constrain a cut.

## Estimate

Let \\L_b(x)\\ be the leaf of tree \\b\\ that \\x\\ falls in (or its
deepest ancestor holding estimation rows, when it holds none) and \\\bar
u_b(x)\\ the mean over its estimation rows of \\u \in \\\tilde D, \tilde
Y, \tilde D^2, \tilde D \tilde Y\\\\; with \\\bar u(x) = B^{-1} \sum_b
\bar u_b(x)\\ (the forest weights \\\alpha_i(x) = B^{-1} \sum_b 1\\i \in
L_b(x)\\ / \|L_b(x)\|\\), \$\$\hat\tau(x) = \frac{\overline{\tilde D
\tilde Y}(x) - \bar{\tilde D}(x)\\ \bar{\tilde Y}(x)}{\overline{\tilde
D^2}(x) - \bar{\tilde D}(x)^2} = \frac{\sum_i \alpha_i(x) (\tilde D_i -
\bar D\_\alpha) (\tilde Y_i - \bar Y\_\alpha)}{\sum_i \alpha_i(x)
(\tilde D_i - \bar D\_\alpha)^2},\$\$ `NA` when the denominator is below
\\10^{-12}\\. With scores, \\\hat\tau(x) = \sum_i \alpha_i(x)
\Gamma_i\\. A row of fold \\k\\ takes its effect from the forest of fold
\\k\\; a row of `newx` takes the mean of the effects and of the
variances of the \\K\\ fold forests.

## Variance and interval

The bootstrap of little bags (Athey, Tibshirani and Wager 2019, sect. 4;
Sexton and Laake 2009). For tree \\b\\ let \\\psi_b = \\\bar r_b -
\bar{\tilde D}(x)\\ \bar q_b\\ / \\\overline{\tilde D^2}(x) -
\bar{\tilde D}(x)^2\\\\ with \\\bar r_b, \bar q_b\\ the leaf means of
\\\tilde D_i(\tilde Y_i - \tilde D_i \hat\tau - \hat\mu)\\ and \\\tilde
Y_i - \tilde D_i \hat\tau - \hat\mu\\, \\\hat\mu = \bar{\tilde Y}(x) -
\bar{\tilde D}(x) \hat\tau\\ (with scores \\\psi_b = \bar\Gamma_b -
\hat\tau\\). Over the \\G\\ little bags \\g\\ whose two trees both reach
\\x\\, \\\bar\psi_g\\ the mean of their two \\\psi_b\\, \$\$V_B = G^{-1}
\sum_g \bar\psi_g^2, \quad V_W = (2G)^{-1} \sum_b \psi_b^2 - V_B, \quad
\hat V = V_B - V_W,\$\$ and the reported variance is the posterior mean
of \\\hat V\\ under a flat prior on \\\[0, \infty)\\ with a normal error
of standard deviation \\s = \max(V_B, V_W) \sqrt{2/G}\\: \\\hat V + s\\
\phi(\hat V / s) / \Phi(\hat V / s)\\ (the debiasing of 'grf'). It is
`NA` with fewer than two little bags. The nuisances are treated as
known. The interval is \\\hat\tau \pm z\_{1 - (1 - level)/2}
\sqrt{\widehat{var}}\\; its coverage is asymptotic and in practice below
nominal where \\\tau\\ varies sharply (the forest's bias is not in the
variance).

## Average effect and scores

With nuisances, \\\hat m_0 = \hat m - \hat e \hat\tau\\, \\\hat m_1 =
\hat m + (1 - \hat e) \hat\tau\\ (all out of fold) and the AIPW scores
\\\Gamma\_{i1} = \hat m_1 + D_i (Y_i - \hat m_1)/\hat e\\,
\\\Gamma\_{i0} = \hat m_0 + (1 - D_i)(Y_i - \hat m_0)/(1 - \hat e)\\;
the average effect is \\n^{-1} \sum_i (\Gamma\_{i1} - \Gamma\_{i0})\\
with standard error \\sd(\Gamma\_{i1} - \Gamma\_{i0}) / \sqrt{n}\\ and a
normal interval. With `score` the same is computed from the scores
given.

## Algorithm

For each fold \\k\\: (1) the nuisance forests on \\T_k\\ (seed
`seed + k`) and the residuals; (2) the causal forest of the section
Trees on \\T_k\\ (seed `seed + 1000 + k`), each tree grown greedily by
the gradient criterion until no node can be split; (3) the estimate and
its variance at the rows of fold \\k\\, as above. Then the AIPW scores
and the average effect over all rows. No iterative fitting: each tree is
a fixed number of greedy splits. Cost about \\O(K B\\ \mathrm{mtry}\\ N
\log N)\\.

## Assumptions

Unconfoundedness (\\\\Y_i(0), Y_i(1)\\\\ independent of \\D_i\\ given
\\X_i\\), overlap (\\e(x)\\ bounded away from 0 and 1), and for the
forest's consistency and normality the conditions of Athey, Tibshirani
and Wager (2019): honesty, subsamples of size \\s \to \infty\\ with
\\s/N \to 0\\, splits that keep a share of the rows on each side (`imb`)
and randomised columns. A forest grown with `hon = FALSE` has no such
guarantee and its variances are too small.

## Variable importance

The split counts of every fold's forest at depths \\k = 1, \dots, 4\\,
as shares \\f\_{kj}\\ of the splits at depth \\k\\, weighted by
\\k^{-2}\\: \\\sum_k k^{-2} f\_{kj} / \sum_k k^{-2}\\ (as
`grf::variable_importance()` with its defaults). It describes the
forest, not the importance of a column for the effect.

## References

Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
forests. *The Annals of Statistics*, 47(2), 1148-1178.
[doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)

Nie, X. and Wager, S. (2021). Quasi-oracle estimation of heterogeneous
treatment effects. *Biometrika*, 108(2), 299-319.
[doi:10.1093/biomet/asaa076](https://doi.org/10.1093/biomet/asaa076)

Kennedy, E. H. (2023). Towards optimal doubly robust estimation of
heterogeneous causal effects. *Electronic Journal of Statistics*, 17(2),
3008-3049. [doi:10.1214/23-EJS2157](https://doi.org/10.1214/23-EJS2157)

Wager, S. and Athey, S. (2018). Estimation and inference of
heterogeneous treatment effects using random forests. *Journal of the
American Statistical Association*, 113(523), 1228-1242.
[doi:10.1080/01621459.2017.1319839](https://doi.org/10.1080/01621459.2017.1319839)

Sexton, J. and Laake, P. (2009). Standard errors for bagged and random
forest estimators. *Computational Statistics and Data Analysis*, 53(3),
801-811.
[doi:10.1016/j.csda.2008.08.007](https://doi.org/10.1016/j.csda.2008.08.007)

## See also

[`ulcate()`](https://rootcoder007.github.io/crimlab/reference/ulcate.md)
for other learners,
[`cateq()`](https://rootcoder007.github.io/crimlab/reference/cateq.md),
[`catcal()`](https://rootcoder007.github.io/crimlab/reference/catcal.md),
[`ratetc()`](https://rootcoder007.github.io/crimlab/reference/ratetc.md),
[`blproj()`](https://rootcoder007.github.io/crimlab/reference/blproj.md)
and
[`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md)
on its scores,
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md).

## Examples

``` r
set.seed(1)
n <- 400
x <- matrix(rnorm(n * 3), n)
d <- rbinom(n, 1, 0.5)
y <- x[, 1] + d * (1 + x[, 2]) + rnorm(n)
f <- cfrst(y, d, x, fold = rep(1:2, length.out = n), ntree = 50,
           m = x[, 1] + 0.5 * (1 + x[, 2]), ps = 0.5)
f
#> cfrst: causal forest, 400 rows in 2 folds
#> effects: 0.07349 0.24085 0.79490 1.46460 2.59528 (min, quartiles, max)
#>  term    est     se     lo    hi
#>   ate 0.9813 0.1163 0.7535 1.209
cor(f$tau, 1 + x[, 2])
#> [1] 0.8388915
```
