# Double machine learning of the effect of alert complexity

The interactive regression model of Chernozhukov et al. (2018) for the
effect of complex alert profiles (`cx`) on placement volatility (`vm`)
on the person-year table, by
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md):
random forests (or another learner of
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md))
for the outcome regressions and the propensity, `nfold`-fold
cross-fitting, propensities kept within `trim` of 0 and 1, covariates
gender, age group, regional cluster and (pooled, with `yterm`) fiscal
year. Both the average effect (ATE) and the effect on the treated (ATTE)
are given, from one set of cross-fitted nuisances. The same refusals as
[`cxvol()`](https://rootcoder007.github.io/crimlab/reference/cxvol.md)
apply, and a sample with fewer person-years than `nfold` in either group
is refused.

## Usage

``` r
cxdml(
  x,
  by = c("pool", "year"),
  yterm = TRUE,
  lrn = "forest",
  ntree = 500,
  nfold = 3,
  trim = 0.01,
  seed = 1,
  ...
)
```

## Arguments

- x:

  A person-year table from
  [`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md),
  or what
  [`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md)
  takes (a data frame of the release or a table key).

- by:

  `"pool"` (the default) for the years together, `"year"` for each year.

- yterm:

  `TRUE` to adjust for the fiscal year in the pooled propensity and
  count models. Default `TRUE`.

- lrn:

  The learner of
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md),
  for both nuisances. Default `"forest"`.

- ntree:

  The trees of a forest. Default `500`.

- nfold:

  The folds of the cross-fitting: a whole number from 2. Default `3`.

- trim:

  Propensities are kept within `trim` of 0 and 1. Default `0.01`.

- seed:

  The seed of the folds and of the learners. Default `1`.

- ...:

  Passed to
  [`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md)
  when `x` is not a person-year table.

## Value

An object of class `cxdml`: a data frame with one row per sample and
estimand (`sample`, `n`, `estimand`, `est`, `se`, `lo`, `hi`).

## Details

With \\\hat g_d(X)\\ the cross-fitted outcome regressions for \\cx =
d\\, \\\hat m(X)\\ the cross-fitted propensity (kept in \\\[trim, 1 -
trim\]\\) and \\D\\ the indicator of complex alerts, the ATE is the mean
of the orthogonal score \$\$\hat g_1(X) - \hat g_0(X) + \frac{D (Y -
\hat g_1(X))}{\hat m(X)} - \frac{(1 - D)(Y - \hat g_0(X))}{1 - \hat
m(X)},\$\$ and the ATTE the solution of the score of the treated
(Chernozhukov et al. 2018, sec. 5.1), both with the standard errors of
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md) and
intervals \\\hat\theta \pm 1.96 \\ se\\. The effects are differences in
expected changes per person-year (additive), not ratios as in
[`cxvol()`](https://rootcoder007.github.io/crimlab/reference/cxvol.md).
They rest on the covariates holding every common cause of alerts and
changes, which records of this kind do not guarantee.

## Setting and notation

Person-years with outcome \\Y\\ (`vm`), treatment \\D\\ (`cx`) and
covariates \\X\\ (gender, age group, cluster and the year); estimands
\\\theta\_{ATE} = E\[Y(1) - Y(0)\]\\ and \\\theta\_{ATTE} = E\[Y(1) -
Y(0) \mid D = 1\]\\; \\\hat g_d\\ and \\\hat m\\ the cross-fitted
nuisances.

## Algorithm

[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
with the interactive model: `nfold` folds drawn at `seed`, the learners
fitted on each fold's complement and predicted on the fold, propensities
clipped to \\\[trim, 1 - trim\]\\, then the two scores' means (the ATTE
as the ratio of the summed score of the treated to the treated share)
and their standard errors from the scores' variance.

## Assumptions

Unconfoundedness given \\X\\, overlap (the trimming hides its failure
rather than curing it), independent person-years (a person over several
years is not independent: the standard errors are then too small), and
learners whose errors shrink fast enough.

`proof("cxdml")` names the machine-checked theorems behind this measure.

## References

Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C.,
Newey, W. and Robins, J. (2018). Double/debiased machine learning for
treatment and structural parameters. *The Econometrics Journal*, 21(1),
C1-C68. [doi:10.1111/ectj.12097](https://doi.org/10.1111/ectj.12097)

## See also

[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md),
[`cxvol()`](https://rootcoder007.github.io/crimlab/reference/cxvol.md)

## Examples

``` r
set.seed(5)
n <- 400
p <- data.frame(year = sample(2025:2026, n, TRUE),
                gender = sample(c("Male", "Female"), n, TRUE),
                age = sample(c("18 to 24", "25 to 49"), n, TRUE),
                rc = sample(c("A", "B"), n, TRUE), cx = rbinom(n, 1, 0.3))
p$vm <- rpois(n, exp(-1.5 + 0.4 * p$cx))
cxdml(p, lrn = "glm")
#> cxdml: interactive model, effect of cx on vm (additive scale)
#>     sample   n estimand    est      se      lo     hi
#>  2025-2026 400      ATE 0.1571 0.06122 0.03713 0.2771
#>  2025-2026 400     ATTE 0.1336 0.05927 0.01742 0.2498
```
