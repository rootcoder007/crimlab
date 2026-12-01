# Matrix completion with a nuclear-norm penalty for panel data

Estimates the effect of a treatment on the treated cells of a panel by
imputing their untreated outcomes from a low-rank matrix plus unit and
time effects fitted to the untreated cells, with the nuclear norm of the
low-rank part penalised (the MC-NNM estimator of Athey, Bayati,
Doudchenko, Imbens and Khosravi 2021). Any pattern of treatment is
allowed (staggered or switching on and off); the penalty is chosen by
cross-validation over held-out untreated cells unless given.

## Usage

``` r
mcnnm(
  y,
  unit,
  time,
  trt,
  lam = NULL,
  nlam = 10,
  nfold = 5,
  tol = 1e-06,
  maxit = 5000,
  seed = 1
)

# S3 method for class 'mcnnm'
print(x, ...)
```

## Arguments

- y:

  The outcome of each row (one row per unit and time), numbers.

- unit:

  The unit of each row: labels.

- time:

  The period of each row: numbers or labels, sorted by value; each unit
  at most once per period.

- trt:

  The treatment of each row: 0 or 1 (or `FALSE` or `TRUE`). Every unit
  and every period needs an untreated row.

- lam:

  `NULL` (cross-validation) or the penalty \\\lambda\\, a positive
  number.

- nlam:

  The number of penalties tried, at least 2. Default 10.

- nfold:

  The folds of the cross-validation, at least 2. Default 5.

- tol:

  The relative change of the fit that stops the iterations. Default
  `1e-6`.

- maxit:

  The most iterations of one fit. Default 5000.

- seed:

  The seed of the folds; R's random state is restored. Default 1.

- x:

  A result of `mcnnm()`.

- ...:

  Not used here.

## Value

An object of class `mcnnm`, a list: `att`, the mean effect on the
treated cells; `eff`, a data frame of the treated cells (`unit`, `time`,
`y`, `y0` the imputed untreated outcome, `eff`); `y0`, the N x T matrix
\\\hat Y(0)\\ (units by times, named); `l`, the matrix \\\hat L\\;
`unit` and `time`, the effects \\\hat\Gamma\\ and \\\hat\Delta\\, named;
`lam`; `cv`, a data frame of `lam` and `rmse` (`NULL` when `lam` was
given); `rank`, the rank of \\\hat L\\; `iter` and `conv` of the final
fit; `nobs`, \\\|\mathcal{O}\|\\.

## Details

It gives no standard error or interval (the paper gives none for the
effect; a placebo or bootstrap analysis is left to the user), uses no
covariates, and does not weight cells. It does not take doubly robust
scores: the method works on the outcome matrix, not on rows with a
propensity. The fitted cells of treated units after treatment rest on
the untreated cells only: the effect is the mean over the treated cells,
not a population quantity.

## Setting, notation and estimand

Units \\i = 1, \dots, N\\ (the sorted distinct `unit`) and times \\t =
1, \dots, T\\ (the sorted distinct `time`; text is sorted byte by byte,
as in the C locale) form an \\N \times T\\ matrix with outcome
\\Y\_{it}\\ and treatment \\W\_{it} \in \\0, 1\\\\; a cell absent from
the data is unobserved. \\\mathcal{O} = \\(i, t): W\_{it} = 0\\\\ is the
set of untreated cells present and \\\mathcal{M}\\ that of treated
cells. The model of the untreated potential outcomes is \$\$Y\_{it}(0) =
L\_{it} + \Gamma_i + \Delta_t + \varepsilon\_{it}, \quad
E\[\varepsilon\_{it}\] = 0,\$\$ with \\L\\ of low rank, and the estimand
the average effect on the treated cells \\\tau = \|\mathcal{M}\|^{-1}
\sum\_{(i, t) \in \mathcal{M}} \\Y\_{it}(1) - Y\_{it}(0)\\\\.

## Estimator

For a penalty \\\lambda \> 0\\, \$\$(\hat L, \hat\Gamma, \hat\Delta) =
\arg\min\_{L, \Gamma, \Delta} \frac{1}{\|\mathcal{O}\|} \sum\_{(i, t)
\in \mathcal{O}} (Y\_{it} - L\_{it} - \Gamma_i - \Delta_t)^2 + \lambda
\lVert L \rVert\_\*,\$\$ \\\lVert L \rVert\_\*\\ the sum of the singular
values of \\L\\; the unit and time effects are not penalised (the
paper's estimator without covariates). Then \\\hat Y\_{it}(0) = \hat
L\_{it} + \hat\Gamma_i + \hat\Delta_t\\ for every cell, \\\hat\tau\_{it}
= Y\_{it} - \hat Y\_{it}(0)\\ for the treated cells, and \\\hat\tau\\
their mean. The effects are reported with \\\sum_t \hat\Delta_t = 0\\.

## Algorithm

Block coordinate descent from \\L = 0\\, \\\Gamma = \Delta = 0\\. Each
iteration (i) updates the effects by one sweep of means over
\\\mathcal{O}\\, \\\Gamma_i = \mathrm{mean}\_{t: (i, t) \in \mathcal{O}}
(Y\_{it} - L\_{it} - \Delta_t)\\, then \\\Delta_t\\ likewise with the
new \\\Gamma\\; (ii) updates \\L\\ by one soft-impute step (Mazumder,
Hastie and Tibshirani 2010): \$\$L \leftarrow \mathcal{S}\_{\lambda
\|\mathcal{O}\| / 2}\\P\_{\mathcal O}(Y - \Gamma 1^\top - 1
\Delta^\top) + P\_{\mathcal{O}}^\perp(L)\\, \$\$ \\P\_{\mathcal{O}}\\
keeping the cells of \\\mathcal{O}\\ and zeroing the others, and
\\\mathcal{S}\_s(A) = U \max(\Sigma - s, 0) V^\top\\ for the singular
value decomposition \\A = U \Sigma V^\top\\ (the threshold \\\lambda
\|\mathcal{O}\| / 2\\ because the loss is divided by
\\\|\mathcal{O}\|\\). Each step does not increase the objective. It
stops when the fitted matrix \\F = \hat L + \hat\Gamma 1^\top + 1
\hat\Delta^\top\\ changes by less than `tol` relative, \\\lVert
F\_{new} - F\_{old} \rVert_F / \max(1, \lVert F\_{new} \rVert_F) \<\\
`tol`, or after `maxit` iterations (`conv` is then `FALSE`). Each
iteration costs one SVD, \\O(N T \min(N, T))\\.

## Choice of the penalty

Without `lam`: \\\lambda\_{max} = 2 \sigma_1\\P\_{\mathcal{O}}(Y -
\hat\Gamma^0 1^\top - 1 \hat\Delta^{0\top})\\ / \|\mathcal{O}\|\\,
\\\sigma_1\\ the largest singular value and \\\hat\Gamma^0,
\hat\Delta^0\\ the effects fitted with \\L = 0\\, the smallest penalty
at which \\L = 0\\ solves the problem for those effects; the grid is
`nlam` values from \\\lambda\_{max}\\ to \\\lambda\_{max}/100\\, equally
spaced on the log scale (a smaller penalty is reached by giving `lam`;
the iterations slow down as it falls). The cells of \\\mathcal{O}\\,
taken time by time and unit by unit within a time (sorted), are dealt at
random (seed `seed`) into `nfold` folds; for each fold the estimator is
fitted on the other cells along the grid (each fit starting from the
previous one) and the mean squared error of \\Y\_{it} - \hat
Y\_{it}(0)\\ on the fold's cells recorded; the penalty with the least
root mean of these errors over the folds is refitted on all of
\\\mathcal{O}\\. A unit or time with no cell left in a fold's training
cells takes the mean effect of the others in that fit.

## Assumptions

The imputation is unbiased when the untreated outcomes follow the model
and the pattern of treatment is unrelated to \\\varepsilon\\ given \\L,
\Gamma, \Delta\\ (the treatment may depend on the latent factors in
\\L\\); the paper bounds the error of \\\hat L\\ when the untreated
cells are numerous enough and not too concentrated. With few untreated
cells in the rows and columns of the treated cells the imputation
extrapolates.

## References

Athey, S., Bayati, M., Doudchenko, N., Imbens, G. and Khosravi, K.
(2021). Matrix completion methods for causal panel data models. *Journal
of the American Statistical Association*, 116(536), 1716-1730.
[doi:10.1080/01621459.2021.1891924](https://doi.org/10.1080/01621459.2021.1891924)

Mazumder, R., Hastie, T. and Tibshirani, R. (2010). Spectral
regularization algorithms for learning large incomplete matrices.
*Journal of Machine Learning Research*, 11, 2287-2322.

## See also

[`ifesc()`](https://rootcoder007.github.io/crimlab/reference/ifesc.md)
for interactive fixed effects,
[`sdidx()`](https://rootcoder007.github.io/crimlab/reference/sdidx.md),
[`synthc()`](https://rootcoder007.github.io/crimlab/reference/synthc.md),
[`didfe()`](https://rootcoder007.github.io/crimlab/reference/didfe.md).

## Examples

``` r
set.seed(1)
nu <- 20
nt <- 12
l <- tcrossprod(rnorm(nu), rnorm(nt))
p <- expand.grid(unit = seq_len(nu), time = seq_len(nt))
p$trt <- as.numeric(p$unit <= 4 & p$time > 8)
p$y <- l[cbind(p$unit, p$time)] + p$unit / 10 + 2 * p$trt +
  rnorm(nrow(p), sd = 0.1)
# a given penalty; leave `lam` out to choose it by cross-validation
f <- mcnnm(p$y, p$unit, p$time, p$trt, lam = 0.005)
f
#> mcnnm: matrix completion, 20 units, 12 times, 16 treated cells
#> lambda 0.005, rank of L 3
#> effect on the treated cells: 2.018
```
