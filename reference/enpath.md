# Elastic net by coordinate descent, with cross-validation

Fits a regression that shrinks coefficients towards zero, and sets some
exactly to zero, so that a model with many candidate predictors stays
stable and keeps only those that help prediction. It fits the lasso,
ridge and elastic net path by cyclical coordinate descent, for a numeric
(gaussian) or a 0/1 (binomial) outcome, and cross-validates it over
folds the caller supplies. The objective, the standardisation of the
columns and the scale of `lambda` are those of 'glmnet', so that with
the same `lambda` and the same folds the two give the same coefficients,
up to their convergence thresholds: the gaussian family minimises
\$\$\frac{1}{2n} \sum_i (y_i - a_0 - x_i' b)^2 + \lambda P(b),\$\$ the
binomial family \$\$-\frac{1}{n} \sum_i \big\[y_i \eta_i - \log(1 +
e^{\eta_i})\big\] + \lambda P(b), \quad \eta_i = a_0 + x_i' b,\$\$ with
\$\$P(b) = \sum_j \Big\[\frac{1 - \alpha}{2} (s_j b_j)^2 + \alpha \|s_j
b_j\|\Big\],\$\$ \\s_j\\ the population standard deviation of column
\\j\\ and \\\alpha\\ the mixing parameter `alpha`. For the gaussian
family the outcome is scaled to unit variance while fitting, as 'glmnet'
does. The intercept is never penalised; a constant column keeps a zero
coefficient.

## Usage

``` r
enpath(
  x,
  y,
  fam = "gaussian",
  alpha = 1,
  lambda = NULL,
  nlam = 100,
  lmr = NULL,
  fold = NULL,
  tol = 1e-07,
  maxit = 1e+05,
  scr = TRUE,
  w = NULL
)
```

## Arguments

- x:

  The predictors: a numeric matrix, one row per observation, with no
  missing values.

- y:

  The outcome: one finite number per row of `x`; 0 or 1 for the binomial
  family.

- fam:

  `"gaussian"` or `"binomial"`. Default `"gaussian"`.

- alpha:

  The mixing parameter, from 0 (ridge) to 1 (lasso). Default `1`.

- lambda:

  `NULL` (the default) for a path chosen here (see `nlam` and `lmr`), or
  the penalties to fit: non-negative numbers in decreasing order.

- nlam:

  When `lambda` is `NULL`, the number of penalties on the path: one
  whole number from 1 to 67108864 (2^26). Default `100`.

- lmr:

  When `lambda` is `NULL`, the smallest penalty as a share of the
  largest: one number strictly between 0 and 1, or `NULL` for 1e-4 when
  `x` has more rows than columns and 0.01 otherwise. The path runs from
  the smallest penalty that zeroes every coefficient down to `lmr` times
  it, evenly spaced on the log scale, and stops early as 'glmnet' does:
  from the fifth penalty on, once the share of the deviance explained
  grows by less than 1e-5 of itself or exceeds 0.999.

- fold:

  `NULL` (the default) for no cross-validation, or the fold of each row:
  whole numbers from 1 to the number of folds (at least 2), each fold
  used.

- tol:

  The convergence threshold: a pass that moves no standardised
  coefficient by more than `sqrt(tol)` (weighted by the curvature, for
  the binomial family) ends the descent. One positive number. Default
  `1e-07`.

- maxit:

  The most passes over the columns, in all: one whole number. Default
  `1e5`.

- scr:

  `TRUE` to screen the columns of a binomial path by the sequential
  strong rule of Tibshirani et al. (2012) before each penalty (faster;
  the optimality conditions are still checked over every column, so the
  solution does not change), `FALSE` to cycle over the active columns
  only. Ignored for the gaussian family. Default `TRUE`.

- w:

  `NULL` (every row 1), or the case weight of each row: positive finite
  numbers (see the section on case weights).

## Value

A list: `lambda`, the penalties fitted; `a0`, the intercepts; `beta`, a
matrix of coefficients with one column per penalty and one row per
column of `x`; and, when `fold` is given, `cvm` and `cvsd`, the mean
held-out loss (squared error, or the binomial deviance with
probabilities kept within 1e-5 of 0 and 1) and its standard error over
folds, computed as 'glmnet' computes them, `lmin`, the penalty at the
minimum, and `l1se`, the largest penalty within one standard error of
it; these four are `NULL` without folds. The list has class `enpath`,
whose [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
coefficient paths against \\\log\lambda\\ and, with folds, the
cross-validated loss with one standard error either side and dashed and
dotted lines at `lmin` and `l1se` (see
[plotm](https://rootcoder007.github.io/crimlab/reference/plotm.md)).

## Details

Speed against accuracy: `tol` and `maxit` set how far the descent goes.
The default `tol = 1e-7` is glmnet's; `tol = 1e-20, maxit = 1e7` is the
exact setting, which reproduces glmnet run at the same threshold to 1e-8
in every coefficient (tests). Between the two, the penalised objective
at each penalty differs by less than 1e-6 of its value (tested on the
gaussian and binomial paths). `nlam` and `lmr` set the length and the
end of a path chosen here, and `scr` the screening of a binomial path.

Each coordinate step is the minimiser of its one-dimensional objective,
by soft-thresholding, the proximal map of the absolute value: see
`proof("enpath")`. In the standardised gaussian problem, with \\z_j\\
the inner product of column \\j\\ with the partial residual over \\n\\,
\$\$b_j \leftarrow \frac{S(z_j, \lambda \alpha)}{1 + \lambda (1 -
\alpha)}, \quad S(z, \gamma) = \mathrm{sign}(z) (\|z\| - \gamma)\_+.\$\$

## Case weights

With case weights \\w_i \> 0\\ (`w`), each fit (the path, and the path
of each fold) uses its rows' shares \\v_i = w_i / \sum_k w_k\\ of the
weight in place of \\1/n\\: the column means and population standard
deviations \\\bar x_j = \sum_i v_i x\_{ij}\\ and \\s_j^2 = \sum_i v_i
(x\_{ij} - \bar x_j)^2\\ (and the mean and standard deviation of a
gaussian outcome), and the losses \$\$\frac{1}{2} \sum_i v_i (y_i -
a_0 - x_i' b)^2 \quad \mathrm{and} \quad -\sum_i v_i \big\[y_i \eta_i -
\log(1 + e^{\eta_i})\big\],\$\$ so that the largest penalty of a path is
\\\max_j \|\sum_i v_i (x\_{ij} - \bar x_j)(y_i - \bar y)\| / (s_j
\alpha)\\ (over \\\alpha\\ at least 0.001). A fold's held-out loss is
the weighted mean \\L_f = \sum\_{i \in f} w_i \ell_i / W_f\\, \\W_f =
\sum\_{i \in f} w_i\\, and \$\$\mathrm{cvm} = \frac{\sum_f W_f
L_f}{\sum_f W_f}, \qquad \mathrm{cvsd} = \sqrt{\frac{\sum_f W_f (L_f -
\mathrm{cvm})^2}{(F - 1) \sum_f W_f}},\$\$ with \\F\\ folds. This is
`glmnet(weights = w)` and `cv.glmnet(weights = w)` (tests: to 1e-8 at
the exact setting); without `w` every row weighs 1 and the formulas
above are those of the unweighted fit. Only the ratios of the weights
matter. A whole-number weight is that many copies of the row, the copies
in the row's fold (tests). The weights are taken as given: they are not
a sampling design, and no variance is computed from them.

The coefficients at a penalty chosen by cross-validation are for
prediction; they are biased towards zero and come with no standard
errors, and a predictor left at zero is not shown to have no effect. A
risk score built on records inherits what the records leave out.

The binomial fit is a proximal Newton method: iteratively reweighted
least squares around coordinate descent over the active columns, with
the optimality conditions checked over every column before a `lambda` is
left. The gaussian fit updates the gradient through the column inner
products, formed only for the columns that enter the model.

## Setting and notation

Rows \\i = 1, \dots, n\\ with predictors \\x_i \in \mathbb{R}^p\\ and
outcome \\y_i\\; case weights \\w_i\\; \\\beta_0\\, \\\beta\\ the
coefficients, \\\lambda\\ the penalty and \\\alpha\\ the mixing
parameter of the elastic net penalty \\\lambda\[(1 - \alpha)
\lVert\beta\rVert_2^2 / 2 + \alpha \lVert\beta\rVert_1\]\\.

## Assumptions

The penalised fit is an algorithm, defined for any data. Its use for
prediction assumes new rows like the old; the coefficients are not
effects (see below), and no standard errors or tests are given.

## Coefficients are not effects

The Golub Capital Social Impact Lab (2023, sec. 2.2.1) explains why
coefficients selected by the lasso should not be read as effects:
omitted variable bias, which refitting on the selected covariates does
not remove.

## References

Friedman, J., Hastie, T. and Tibshirani, R. (2010). Regularization paths
for generalized linear models via coordinate descent. *Journal of
Statistical Software*, 33(1), 1-22.
[doi:10.18637/jss.v033.i01](https://doi.org/10.18637/jss.v033.i01)

Tibshirani, R., Bien, J., Friedman, J., Hastie, T., Simon, N., Taylor,
J. and Tibshirani, R. J. (2012). Strong rules for discarding predictors
in lasso-type problems. *Journal of the Royal Statistical Society:
Series B*, 74(2), 245-266.
[doi:10.1111/j.1467-9868.2011.01004.x](https://doi.org/10.1111/j.1467-9868.2011.01004.x)

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## See also

[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
for an unpenalised logistic fit with standard errors.

## Examples

``` r
set.seed(1)
x <- matrix(rnorm(200 * 5), 200)
y <- x[, 1] - 0.5 * x[, 2] + rnorm(200)
f <- enpath(x, y, nlam = 20, fold = rep(1:5, 40))
f$lmin
#> [1] 0.04707722
f$beta[, f$lambda == f$lmin]
#> [1]  0.8700394 -0.4704137  0.0000000  0.0000000 -0.0208658
```
