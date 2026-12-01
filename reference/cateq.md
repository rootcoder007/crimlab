# Average treatment effects by ranked predicted effect

Sorts the rows into `q` groups by their predicted treatment effect
(quintiles by default), within each fold of the cross-fitting, and
estimates the average treatment effect of each group by the mean of the
doubly robust (AIPW) scores of its rows, with the differences from the
first group, their tests and Romano-Wolf adjusted p-values from
[`wystep()`](https://rootcoder007.github.io/crimlab/reference/wystep.md)
(Chernozhukov et al. 2025; Golub Capital Social Impact Lab 2023, sec.
4.2.2.1). Rising group effects are evidence that the predicted effects
sort the rows by their true effects.

## Usage

``` r
cateq(
  tau,
  fold = NULL,
  y = NULL,
  d = NULL,
  m1 = NULL,
  m0 = NULL,
  ps = NULL,
  score = NULL,
  q = 5,
  nrep = 10000,
  seed = 1,
  level = 0.95
)

# S3 method for class 'cateq'
print(x, ...)

# S3 method for class 'cateq'
plot(x, ...)
```

## Arguments

- tau:

  The predicted effect of each row, from a model fitted without the
  row's fold.

- fold:

  `NULL` for one ranking of all the rows, or the fold of each row
  (numbers, text or a factor): rows are ranked within folds.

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

  `NULL` (the scores are formed from `y`, `d`, `m1`, `m0` and `ps`), or
  the doubly robust scores: a matrix of two columns (untreated,
  treated), the vector of their differences, or the result of
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  with `arm = TRUE` (its `score`).

- q:

  The number of groups: a whole number, at least 2. Default `5`.

- nrep:

  The draws for the adjusted p-values: a whole number, 0 for none.
  Default `10000`.

- seed:

  The seed of the draws; the random number state is restored afterwards.
  Default `1`.

- level:

  The level of the intervals: above 0, below 1. Default 0.95.

- x:

  A result of `cateq()`.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  graphical parameters passed on.

## Value

An object of class `cateq`, a list: `grp`, a data frame with a row per
group: `group`, `n`, `tau` (the mean predicted effect), `est`, `se`,
`lo`, `hi`; `dif`, a data frame with a row per group from the second:
`group`, `est` (the difference from group 1), `se`, `z`, `p`, `padj`;
`group`, the group of each row; `q`; `nrep`; `level`.

## Details

The predicted effect `tau` of a row must come from a model fitted
without that row's fold (as
[`cfrst()`](https://rootcoder007.github.io/crimlab/reference/cfrst.md)
returns): then no row's outcome is used both to rank it and to estimate
its group's effect. The function cannot check this. A `tau` fitted on
the same rows (the `tau` of
[`ulcate()`](https://rootcoder007.github.io/crimlab/reference/ulcate.md))
ranks rows by their own noise and exaggerates the spread of the group
effects. The function does not fit `tau` or the nuisances.

## Setting and notation

Row \\i\\ has covariates \\X_i\\, treatment \\D_i\\, potential outcomes
\\Y_i(0), Y_i(1)\\ (SUTVA), fold \\k(i)\\ and a predicted effect
\\\hat\tau_i = \hat\tau\_{-k(i)}(X_i)\\ from a model fitted without fold
\\k(i)\\. With \\n_k\\ rows in fold \\k\\ and \\r_i\\ the rank of
\\\hat\tau_i\\ among them (tied rows share the mean of their ranks), the
group of row \\i\\ is \$\$G_i = \min\\q, \lceil q\\ r_i / n_k
\rceil\\,\$\$ group 1 holding the smallest predicted effects. Given the
fitted ranking, the estimand of group \\g\\ is \\\theta_g = E\[Y_i(1) -
Y_i(0) \mid G_i = g\]\\.

## Estimator, variance and intervals

With the effect score \\\hat\Gamma_i\\ of
[`blproj()`](https://rootcoder007.github.io/crimlab/reference/blproj.md)
and \\n_g\\ rows in group \\g\\, \$\$\hat\theta_g = \frac{1}{n_g}
\sum\_{i: G_i = g} \hat\Gamma_i, \quad \widehat{se}\_g^2 = \frac{1}{n_g
(n_g - 1)} \sum\_{i: G_i = g} (\hat\Gamma_i - \hat\theta_g)^2,\$\$ which
is the regression of the scores on the group indicators with the HC2
covariance, as the tutorial computes it. The interval is \\\hat\theta_g
\pm z\_{1 - (1 - level)/2}\\ \widehat{se}\_g\\. Consistency needs
unconfoundedness given \\X_i\\, overlap and cross-fitted nuisances, as
in
[`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md).

## Tests of differences

For \\g = 2, \dots, q\\, \\\hat\delta_g = \hat\theta_g - \hat\theta_1\\
with \\\widehat{se}^2 = \widehat{se}\_g^2 + \widehat{se}\_1^2\\ (the
groups share no row), \\z_g = \hat\delta_g / \widehat{se}\\ and the
two-sided normal p-value `p` of \\H_0: \theta_g = \theta_1\\
(asymptotic). The adjusted p-values `padj` control the family-wise error
rate over the \\q - 1\\ differences by the stepdown of Romano and Wolf
(2005) as
[`wystep()`](https://rootcoder007.github.io/crimlab/reference/wystep.md)
computes it: `nrep` draws \\\delta^\*\\ from the estimated joint null
distribution of the differences, \$\$\delta^\* \sim N(0, \Sigma), \quad
\Sigma\_{gg} = \widehat{se}\_g^2 + \widehat{se}\_1^2, \quad \Sigma\_{gh}
= \widehat{se}\_1^2 \\ (g \ne h),\$\$ each divided by its standard
error, are passed as the null statistics with the \\z_g\\ as the
observed ones. With `nrep = 0` no draws are made and `padj` is `NA`.

## Algorithm

\(1\) The scores \\\hat\Gamma_i\\ (or `score` as given). (2) In each
fold the mid-ranks of \\\hat\tau\\ and the groups \\G_i\\. (3) The group
means and standard errors, the differences and their \\z\\. (4) With
`nrep` above 0, the normal draws from R's generator seeded with `seed`
(the caller's stream restored) and the stepdown of
[`wystep()`](https://rootcoder007.github.io/crimlab/reference/wystep.md).
Closed forms besides the draws; \\O(n \log n + \mathrm{nrep}\\ q^2)\\.

## Assumptions

Unconfoundedness given \\X_i\\, overlap, independent rows, and rankings
and nuisances fitted without the row's fold. The groups are defined by
the fitted ranking, so \\\theta_g\\ is an effect of that ranking, not of
a population subgroup fixed in advance; the normal intervals ignore the
randomness of the ranking itself.

## Edge cases

Missing values are refused. Rows with equal `tau` in a fold fall in one
group, so groups can differ in size; a group with fewer than two rows is
refused. The groups do not depend on the order of the rows.

## References

Chernozhukov, V., Demirer, M., Duflo, E. and Fernandez-Val, I. (2025).
Fisher-Schultz lecture: generic machine learning inference on
heterogeneous treatment effects in randomized experiments, with an
application to immunization in India. *Econometrica*, 93(4), 1121-1164.
[doi:10.3982/ECTA19303](https://doi.org/10.3982/ECTA19303)

Romano, J. P. and Wolf, M. (2005). Stepwise multiple testing as
formalized data snooping. *Econometrica*, 73(4), 1237-1282.
[doi:10.1111/j.1468-0262.2005.00615.x](https://doi.org/10.1111/j.1468-0262.2005.00615.x)

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## See also

[`cfrst()`](https://rootcoder007.github.io/crimlab/reference/cfrst.md)
for out-of-fold effects,
[`catcal()`](https://rootcoder007.github.io/crimlab/reference/catcal.md),
[`blproj()`](https://rootcoder007.github.io/crimlab/reference/blproj.md),
[`ratetc()`](https://rootcoder007.github.io/crimlab/reference/ratetc.md),
[`wystep()`](https://rootcoder007.github.io/crimlab/reference/wystep.md).

## Examples

``` r
set.seed(3)
n <- 600
x <- runif(n)
d <- rbinom(n, 1, 0.5)
y <- d * 2 * x + rnorm(n)
fold <- rep(1:3, length.out = n)
tau <- 2 * x + rnorm(n, sd = 0.3)  # stands for an out-of-fold fit
r <- cateq(tau, fold, y, d, m1 = 1, m0 = 0, ps = 0.5, nrep = 500)
r
#> cateq: average treatment effects in 5 groups ranked by predicted effect, 600 rows
#>  group   n    tau    est     se      lo     hi
#>      1 120 0.1478 0.3089 0.1926 -0.0685 0.6863
#>      2 120 0.5994 0.6757 0.2070  0.2700 1.0814
#>      3 120 0.9891 0.9553 0.1987  0.5659 1.3447
#>      4 120 1.4300 1.1117 0.1805  0.7579 1.4654
#>      5 120 1.9275 1.8553 0.1762  1.5099 2.2007
#> differences from group 1:
#>  group    est     se     z         p  padj
#>      2 0.3668 0.2827 1.297 1.945e-01 0.206
#>      3 0.6464 0.2767 2.336 1.948e-02 0.038
#>      4 0.8027 0.2639 3.042 2.354e-03 0.010
#>      5 1.5464 0.2610 5.924 3.145e-09 0.000
plot(r)
```
