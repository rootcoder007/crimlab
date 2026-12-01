# Comparison of learners by held-out cases and nested cross-validation

The protocol of Zeng, Ustun and Rudin (2017) for comparing classifiers
of a 0/1 outcome: a share of the cases is held out as a test set; on the
rest, each learner is tuned by K-fold cross-validation for each weight
given to the positive class, refitted on all training cases with the
chosen value, and judged by its true and false positive rates, AUC,
error and size on the training cases, by nested cross-validation and on
the test cases. Tuning never sees the cases on which a reported figure
is computed.

## Usage

``` r
lrncmp(
  x,
  y,
  lrns = c("glm", "lasso", "forest"),
  test = 1/3,
  nfold = 5,
  cw = 1,
  fold = NULL,
  cut = 0.5,
  seed = 1
)

# S3 method for class 'lrncmp'
print(x, digits = 4, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix or data frame, one row per case; for
  [`print()`](https://rdrr.io/r/base/print.html), a result of
  `lrncmp()`.

- y:

  The outcomes: 0 or 1 (or `FALSE`/`TRUE`), one per case.

- lrns:

  The learners: built-in names (`"glm"`, `"lasso"`, `"forest"`), or a
  named list whose elements are such a name or a list with functions
  `fit(x, y, w, par)` and `pred(m, newx)` and optionally `grid` (a list
  of tuning values) and `size(m)` (default
  `c("glm", "lasso", "forest")`).

- test:

  The test cases: a share of the cases in (0, 1) drawn at random, or a
  logical vector, one per case (default `1/3`).

- nfold:

  The number of inner and outer folds: one whole number, at least 2
  (default 5).

- cw:

  The weights of the positive class: positive numbers (default 1).

- fold:

  `NULL` (the default) for a shuffle of the training cases dealt round
  robin into `nfold` folds from `seed`, or the outer fold of each
  training case (in the order of the training cases): whole numbers from
  1 to the number of folds, each used.

- cut:

  The cut on the probabilities: a number in (0, 1). Default 0.5.

- seed:

  The seed of the split and the outer folds: one whole number (default
  1).

- digits:

  The number of significant digits printed. Default 4.

- ...:

  Not used here.

## Value

A list of class `"lrncmp"`:

- tab:

  A data frame with one row per learner, class weight and set (`train`,
  `cv`, `test`): `lrn`, `cw`, `set`, `tpr`, `fpr`, `auc`, `err`, `size`,
  `par` (the index in `grid` chosen for the refitted model).

- test:

  The indices of the test cases.

- fold:

  The outer fold of each training case.

## Setting and notation

Cases \\i = 1, \dots, n\\ have predictors \\x_i\\ and an outcome \\y_i
\in \\0, 1\\\\. They are split into test cases \\T\\ and training cases
\\S\\. A learner is a pair of functions: `fit(x, y, w, par)` returns a
model from cases with case weights \\w\\ and a tuning value `par`, and
`pred(m, newx)` returns probabilities \\\hat p(x)\\; optionally `grid`,
a list of tuning values, and `size(m)`, the size of a model. The
built-in learners have the names
[`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md)
uses: `"glm"` (logistic regression by weighted maximum likelihood,
[`stats::glm.fit()`](https://rdrr.io/r/stats/glm.html) with the
quasi-binomial family so that weights need not be whole), `"lasso"`
([`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md)
with `fam = "binomial"` and the weights as its `w`, so that the loss of
row \\i\\ is weighted by \\w_i / \sum_k w_k\\, the penalty chosen by its
own 5-fold cross-validation at the least weighted deviance, folds dealt
round robin in row order) and `"forest"`
([`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md) on
the 0/1 outcome, 500 trees, its bootstrap bags drawn with probabilities
\\w_i / \sum_k w_k\\, its predictions clipped to \[0, 1\]). Class
weights \\w_i = c\\ for \\y_i = 1\\ and 1 for \\y_i = 0\\ take each
value \\c\\ of `cw` (the \\W^+\\ of Zeng, Ustun and Rudin; Berk 2019,
sec. 5.3, uses such weights to set the cost ratio).

## Tuning

For training cases \\R\\ (all of \\S\\, or \\S\\ without an outer fold),
the cases of \\R\\ are dealt round robin in their order into `nfold`
inner folds \\R_1, \dots, R_K\\; for each grid value \\\gamma\\,
\$\$\mathrm{cv}(\gamma) = \frac{\sum_k \sum\_{i \in R_k} w_i\\
\mathbf{1}\\\mathbf{1}\[\hat p\_{-k}(x_i; \gamma) \> c\] \ne y_i\\}
{\sum\_{i \in R} w_i},\$\$ the weighted error at the cut \\c\\ (`cut`)
of the model fitted without fold \\k\\; the value of least
\\\mathrm{cv}\\ (the first in `grid` on ties) is refitted on all of
\\R\\. A learner without a grid is fitted once.

## What is reported

For each learner and class weight, three rows: `train`, the refitted
model on the cases of \\S\\ it was fitted to (optimistic); `cv`, the
nested cross-validation estimate: the cases of \\S\\ are split into
outer folds (`fold`, or a shuffle of them dealt round robin from
`seed`), and the cases of each outer fold are predicted by a model tuned
and fitted, as above, on the other outer folds only, the measures being
computed on all such held-out predictions pooled; `test`, the refitted
model on \\T\\. The measures are \$\$\mathrm{tpr} = \frac{\\\\\hat p \>
c, y = 1\\}{\\\\y = 1\\}, \quad \mathrm{fpr} = \frac{\\\\\hat p \> c, y
= 0\\}{\\\\y = 0\\},\$\$ the AUC (Mann-Whitney, ties one half), the
unweighted error, and `size` of the refitted model. No interval is
given; with few test cases the test figures are noisy.

## Assumptions and conventions

The cases are exchangeable; the test split and the folds are random
unless given. `seed` sets R's generator for the split and the outer
folds and restores it afterwards; the inner folds are deterministic.
Every built-in learner takes the class weights; a learner given as a
list is handed them as `w` and must use them itself. Missing values are
refused. Failures of a learner are not caught. Time: about \\(K + 1)(K
\|\mathrm{grid}\| + 1)\\ fits per learner and class weight.

## What it does not do

It does not stratify the folds by outcome, repeat the split, test
differences between learners, or choose the cut (see
[`cstcut()`](https://rootcoder007.github.io/crimlab/reference/cstcut.md)
on the cross-validated predictions).

## References

Zeng, J., Ustun, B. and Rudin, C. (2017). Interpretable classification
models for recidivism prediction. *Journal of the Royal Statistical
Society, Series A*, 180(3), 689-722.
[doi:10.1111/rssa.12227](https://doi.org/10.1111/rssa.12227)

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Varma, S. and Simon, R. (2006). Bias in error estimation when using
cross-validation for model selection. *BMC Bioinformatics*, 7, 91.
[doi:10.1186/1471-2105-7-91](https://doi.org/10.1186/1471-2105-7-91)

## See also

[`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md),
[`optbs()`](https://rootcoder007.github.io/crimlab/reference/optbs.md),
[`rskslm()`](https://rootcoder007.github.io/crimlab/reference/rskslm.md),
[`cstcut()`](https://rootcoder007.github.io/crimlab/reference/cstcut.md).

## Examples

``` r
set.seed(1)
x <- matrix(rnorm(300 * 3), 300)
y <- rbinom(300, 1, plogis(-1 + x[, 1]))
stump <- list(
  fit = function(x, y, w, par) par,
  pred = function(m, newx) as.numeric(newx[, 1] > m),
  grid = list(-1, 0, 1)
)
r <- lrncmp(x, y, list(glm = "glm", stump = stump), cw = c(1, 2),
            nfold = 3)
r$tab
#>      lrn cw   set       tpr        fpr       auc   err size par
#> 1    glm  1 train 0.2542373 0.10638298 0.7743719 0.295    3   1
#> 2    glm  1    cv 0.3220339 0.10638298 0.7568217 0.275    3   1
#> 3    glm  1  test 0.1923077 0.06756757 0.7905405 0.260    3   1
#> 4    glm  2 train 0.6610169 0.23404255 0.7752134 0.265    3   1
#> 5    glm  2    cv 0.6271186 0.26950355 0.7577834 0.300    3   1
#> 6    glm  2  test 0.5000000 0.20270270 0.7895010 0.280    3   1
#> 7  stump  1 train 0.2881356 0.13475177 0.5766919 0.305   NA   3
#> 8  stump  1    cv 0.4406780 0.23404255 0.6033177 0.330   NA   3
#> 9  stump  1  test 0.1923077 0.08108108 0.5556133 0.270   NA   3
#> 10 stump  2 train 0.7966102 0.38297872 0.7068157 0.330   NA   2
#> 11 stump  2    cv 0.7966102 0.38297872 0.7068157 0.330   NA   2
#> 12 stump  2  test 0.8076923 0.29729730 0.7551975 0.270   NA   2
```
