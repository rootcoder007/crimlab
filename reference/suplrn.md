# Stacking: the super learner

Combines the learners of the package (least squares or logistic
regression, the elastic net of
[`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md),
the random forest of
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md))
into one predictor by stacking (van der Laan, Polley and Hubbard 2007):
a prediction of the outcome from the predictors that, in large samples,
predicts new rows about as well as the best weighted combination of its
learners.

## Usage

``` r
suplrn(
  x,
  y,
  fam = "gaussian",
  lrns = c("glm", "lasso", "forest"),
  nfold = 5,
  fold = NULL,
  disc = FALSE,
  newx = NULL,
  alpha = 0.5,
  nlam = 100,
  nfin = 5,
  ntree = 500,
  mtry = NULL,
  seed = 1,
  w = NULL
)
```

## Arguments

- x:

  The predictors: a numeric matrix with at least four rows, no missing
  values.

- y:

  The outcome: one finite number per row of `x`; 0 or 1 for the binomial
  family.

- fam:

  `"gaussian"` or `"binomial"`. Default `"gaussian"`.

- lrns:

  The learners to stack, each named once: from `"glm"`, `"lasso"`,
  `"ridge"`, `"enet"`, `"forest"`, `"cart"` and `"boost"`, as in
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  (default `c("glm", "lasso", "forest")`).

- nfold:

  The number of folds when `fold` is `NULL`: one whole number from 2 to
  the rows of `x` (default 5).

- fold:

  `NULL` to draw the folds from `seed` (a shuffle of the rows dealt
  round robin, so that fold sizes differ by at most one), or the fold of
  each row: whole numbers from 1 to the number of folds, each used.

- disc:

  `TRUE` for the discrete super learner (all the weight on the learner
  of least risk), `FALSE` for the non-negative weights (default
  `FALSE`).

- newx:

  `NULL` to predict the rows of `x`, or the rows to predict: a numeric
  matrix with the columns of `x`.

- alpha, nlam:

  The mixing parameter of `"enet"`, from 0 to 1, and the number of
  penalties on each elastic net path, as in
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  (defaults 0.5 and 100).

- nfin:

  The number of inner folds that choose the penalty of the elastic net,
  at least 2 and at most the rows of `x` (default 5).

- ntree:

  The number of trees of `"forest"` and of `"boost"`: a whole number, at
  least 1 (default 500).

- mtry:

  The columns tried at each split of `"forest"`: `NULL` for the default
  of
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md),
  or a whole number.

- seed:

  The seed of the folds, the inner folds and the forests: one number, at
  least 0 (default 1).

- w:

  `NULL` (every row 1), or the case weight of each row of `x`: positive
  finite numbers.

## Value

A list: `wt`, the meta-weights (non-negative, summing to 1) and `risk`,
the cross-validated mean squared error of each learner (weighted by `w`
when given), both named by learner; `fold`, the fold of each row; `oof`,
the cross-fitted predictions, one column per learner; and `pred`, the
stack's predictions at the rows of `newx`.

## Details

Each learner \\\ell = 1, \dots, L\\ is fitted \\K\\ times, on the rows
outside each fold, and predicts the fold left out, giving the
cross-fitted prediction \\\hat f\_\ell^{(-k(i))}(x_i)\\ of row \\i\\
from the fit without its fold \\k(i)\\. The risk of a learner and the
meta-weights are \$\$\begin{aligned} R\_\ell &= \frac{1}{n} \sum_i
\\y_i - \hat f\_\ell^{(-k(i))}(x_i)\\^2, \\ \tilde\beta &=
\arg\min\_{\beta \ge 0} \sum_i \Big\\y_i - \sum\_\ell \beta\_\ell \hat
f\_\ell^{(-k(i))}(x_i)\Big\\^2, \\ \hat\beta\_\ell &=
\frac{\tilde\beta\_\ell}{\sum_m \tilde\beta_m}, \end{aligned}\$\$ a
non-negative least squares fit without intercept (Lawson and Hanson
1974), as the `method.NNLS` of 'SuperLearner'. With `disc = TRUE`, or
when every \\\tilde\beta\_\ell\\ is 0, all the weight goes to the
learner of least \\R\_\ell\\: the discrete super learner. The prediction
at a new row is \\\sum\_\ell \hat\beta\_\ell \hat f\_\ell(x)\\, with
each \\\hat f\_\ell\\ of positive weight refitted on all the rows.
Everything, the folds included, is computed in the compiled core and is
the same for the same `seed`; with one learner the stack is that
learner, bit for bit.

For a 0/1 outcome the learners predict probabilities (logistic
regression, the binomial elastic net, the forest's mean), the risk
\\R\_\ell\\ is the Brier score and the weighted sum is again a
probability.

With case weights \\w_i \> 0\\ (`w`), every fit of every learner (on
each fold and on all the rows) gets the weights of its training rows:
`"glm"` maximises the weighted likelihood (as
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
with `w`, or weighted least squares), `"lasso"`, `"ridge"` and `"enet"`
take them as
[`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md)
does (the weights of glmnet; the penalty's inner folds are dealt as
without weights), `"forest"` draws its bootstrap bags with probabilities
\\w_i / \sum_k w_k\\ (as
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md)
with `w` and `repl = TRUE`), and `"cart"` and `"boost"` take them as the
case weights of
[`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md)
and
[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md).
The risk and the meta-weights become \$\$\begin{aligned} R\_\ell &=
\frac{\sum_i w_i \\y_i - \hat f\_\ell^{(-k(i))}(x_i)\\^2} {\sum_i w_i},
\\ \tilde\beta &= \arg\min\_{\beta \ge 0} \sum_i w_i \Big\\y_i -
\sum\_\ell \beta\_\ell \hat f\_\ell^{(-k(i))}(x_i)\Big\\^2,
\end{aligned}\$\$ the non-negative least squares fit to the rows scaled
by \\\sqrt{w_i}\\. The folds are dealt as without weights. Without `w`
every row weighs 1 and all is as above. The weights are not a sampling
design; no variance is computed from them.

Read `risk` to compare the learners and `wt` to see which the stack
relies on. The weights are not a test of which predictors matter, and a
prediction is an estimate for a row like those the stack was fitted on,
not a statement about one person.

Errors: `x` with fewer than four rows or no column, or with missing or
infinite values; `y` not finite, or not 0 and 1 for `"binomial"`; `newx`
with other columns; `nfold` or `nfin` above the rows of `x`; a learner
named twice or unknown; a learner that fails on a fold.

**Notation.** Rows \\i = 1, \dots, n\\ with predictors \\x_i \in
\mathbb{R}^p\\, outcome \\y_i\\ and weight \\w_i\\; folds \\k(i) \in
\\1, \dots, K\\\\; learners \\\ell\\; \\Z\\ the \\n \times L\\ matrix of
cross-fitted predictions (`oof`).

**Algorithm.** (1) Folds: a shuffle of the rows from `seed`, dealt round
robin (or `fold` as given). (2) Each learner is fitted on each fold's
complement and predicts the fold; `"glm"` by iteratively reweighted
least squares (tolerance \\10^{-10}\\, at most 50 steps), the elastic
nets on their path with the penalty chosen by `nfin` inner folds. (3)
\\\tilde\beta\\ by the active set method of Lawson and Hanson (1974, ch.
23) on the normal equations \\Z^\top W Z\\ and \\Z^\top W y\\; a learner
whose column makes the system singular (its predictions a combination of
the others' to \\10^{-12}\\) gets weight 0. (4) The learners of positive
weight are refitted on all rows and predict `newx`.

**Assumptions.** Rows independent and identically distributed, so that
cross-validated risk estimates the risk on new rows; the oracle property
of the super learner is asymptotic and relative to the learners listed.
The meta-weights carry no standard error.

[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
takes the same stack as a nuisance learner (`lrn = "stack"`).

## Coefficients are not effects

The Golub Capital Social Impact Lab (2023, sec. 2.2.1) explains why
coefficients selected by the lasso should not be read as effects:
omitted variable bias, which refitting on the selected covariates does
not remove.

## References

van der Laan, M. J., Polley, E. C. and Hubbard, A. E. (2007). Super
learner. *Statistical Applications in Genetics and Molecular Biology*,
6(1), 25.
[doi:10.2202/1544-6115.1309](https://doi.org/10.2202/1544-6115.1309)

Lawson, C. L. and Hanson, R. J. (1974). *Solving Least Squares
Problems*. Prentice-Hall, Englewood Cliffs, NJ.

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## See also

[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md) and
[`ulcate()`](https://rootcoder007.github.io/crimlab/reference/ulcate.md),
which take the stack as a learner;
[`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md)
and [`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md)
for the learners alone.

## Examples

``` r
set.seed(1)
x <- matrix(rnorm(300 * 4), 300)
y <- sin(2 * x[, 1]) + x[, 2] + rnorm(300, sd = 0.3)
s <- suplrn(x, y, lrns = c("glm", "lasso", "forest"), ntree = 50)
s$wt
#>       glm     lasso    forest 
#> 0.0000000 0.0234579 0.9765421 
s$risk
#>       glm     lasso    forest 
#> 0.5327638 0.5345319 0.2611013 
```
