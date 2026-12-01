# Calibration test of predicted treatment effects

Tests whether predicted treatment effects are right on average and
whether they detect heterogeneity, by the best linear predictor
regression of Chernozhukov et al. (2025) in the form of the
`test_calibration()` of 'grf': the outcome residual is regressed on the
mean prediction and on the deviation of each row's prediction from the
mean, both multiplied by the treatment residual. A coefficient of 1 on
the first says the mean prediction is right; a coefficient of 1 on the
second says the predictions vary as the true effects do, and a
coefficient significantly above 0 that there is heterogeneity the
predictions capture.

## Usage

``` r
catcal(
  y = NULL,
  d = NULL,
  tau,
  m = NULL,
  ps = NULL,
  m1 = NULL,
  m0 = NULL,
  score = NULL,
  level = 0.95
)

# S3 method for class 'catcal'
print(x, ...)
```

## Arguments

- y:

  The outcome: one finite number per row. Not needed with `score`.

- d:

  The treatment received: 0 or 1 per row. Not needed with `score`.

- tau:

  The predicted effect of each row, out of fold.

- m:

  `NULL` (formed from `m1`, `m0` and `ps`), or the predicted outcome of
  each row given its covariates alone, out of fold.

- ps:

  The probability of treatment of each row (one number for a trial),
  above 0 and below 1. Not needed with `score`.

- m1:

  With `m0`, in place of `m`: the predicted outcome of each row if
  treated.

- m0:

  The predicted outcome of each row if untreated.

- score:

  `NULL` (the residual form), or doubly robust scores: an n x 2 matrix
  (untreated, treated), a vector of effect scores, or the result of
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  with `arm = TRUE` (its `score`); `y`, `d`, `m`, `ps`, `m1` and `m0`
  are then not used.

- level:

  The level of the intervals: above 0, below 1. Default 0.95.

- x:

  A result of `catcal()`.

- ...:

  Not used here.

## Value

An object of class `catcal`, a list: `coef`, a data frame with rows
`mean` (the mean prediction) and `dif` (the differential prediction) and
columns `term`, `est`, `se`, `t`, `p` (one-sided), `lo`, `hi`; `vcov`,
the HC3 covariance; `n`; `df`; `tbar`, the mean prediction; `level`.

## Details

The predicted effects `tau` and the nuisances must be out of fold (as
[`cfrst()`](https://rootcoder007.github.io/crimlab/reference/cfrst.md)
returns them) or out of bag: with in-sample predictions the test is
invalid. The test is a heuristic for small samples in the words of
'grf': its asymptotic claim holds for predictions from an independent
sample. A coefficient not distinguishable from 0 does not show the
effect is constant. The function does not fit anything but the
regression.

## Setting and notation

Row \\i\\ has outcome \\Y_i\\, treatment \\D_i \in \\0, 1\\\\,
covariates \\X_i\\, the outcome regression \\m(x) = E\[Y_i \mid X_i =
x\]\\, the propensity \\e(x) = P(D_i = 1 \mid X_i = x)\\ and the effect
\\\tau(x)\\ of
[`blproj()`](https://rootcoder007.github.io/crimlab/reference/blproj.md).
Under unconfoundedness, \\E\[Y_i - m(X_i) \mid X_i, D_i\] = \tau(X_i)
\\D_i - e(X_i)\\\\. Given predictions \\\hat\tau_i\\ with mean
\\\bar\tau = n^{-1} \sum_i \hat\tau_i\\, the estimands are the
coefficients \\(\alpha, \beta)\\ of the population least-squares fit
\$\$Y_i - m(X_i) = \alpha\\ \bar\tau \\D_i - e(X_i)\\ + \beta\\
(\hat\tau_i - \bar\tau) \\D_i - e(X_i)\\ + \varepsilon_i,\$\$ which are
\\\alpha = \beta = 1\\ when \\\hat\tau_i = \tau(X_i)\\, and \\\beta =
0\\ when the predictions are unrelated to the effects.

## Estimator, variance and tests

With \\a_i = \bar\tau (D_i - \hat e_i)\\, \\b_i = (\hat\tau_i -
\bar\tau)(D_i - \hat e_i)\\, \\Z\\ the \\n \times 2\\ matrix of rows
\\(a_i, b_i)\\ and \\r_i = Y_i - \hat m_i\\, \$\$(\hat\alpha,
\hat\beta)^\top = (Z^\top Z)^{-1} Z^\top r\$\$ (no intercept), with the
HC3 covariance of
[`blproj()`](https://rootcoder007.github.io/crimlab/reference/blproj.md).
`t` is the estimate over its standard error and `p` the one-sided
p-value \\P(T\_{n - 2} \> t)\\ against Student's t with \\n - 2\\
degrees of freedom, for \\H_0: \alpha \le 0\\ and \\H_0: \beta \le 0\\:
the test of 'grf'. The interval is two-sided, \\\pm t\_{n - 2, 1 - (1 -
level)/2}\\ \widehat{se}\\. When `m1` and `m0` are given instead of `m`,
\\\hat m_i = \hat e_i \hat m\_{1i} + (1 - \hat e_i) \hat m\_{0i}\\.

## From doubly robust scores

Given `score` (\\\Gamma_i = \Gamma\_{i1} - \Gamma\_{i0}\\, the effect
scores of
[`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md),
with \\E\[\Gamma_i \mid X_i\] = \tau(X_i)\\), the regression is instead
\$\$\Gamma_i = \alpha\\ \bar\tau + \beta\\ (\hat\tau_i - \bar\tau) +
\varepsilon_i\$\$ (no intercept; \\Z\\ has rows \\(\bar\tau,
\hat\tau_i - \bar\tau)\\ and \\r_i = \Gamma_i\\), the doubly robust form
of the best linear predictor of Chernozhukov et al. (2025) and of the
projection of
[`blproj()`](https://rootcoder007.github.io/crimlab/reference/blproj.md)
on the prediction. The estimands, the HC3 covariance, the tests and the
intervals are as above; \\\alpha = \beta = 1\\ when \\\hat\tau_i =
\tau(X_i)\\. It does not reproduce `grf::test_calibration()`, which uses
the residual form.

## Algorithm

The two columns of \\Z\\ are formed, the no-intercept least squares
solved by a QR decomposition (a column of zeros, as when every
\\\hat\tau_i\\ is equal, is refused by name), the leverages and the HC3
covariance computed, then the one-sided tests and the intervals. Closed
form; \\O(n)\\.

## Assumptions

Unconfoundedness and overlap (as in
[`blproj()`](https://rootcoder007.github.io/crimlab/reference/blproj.md)),
independent rows, and predictions and nuisances that do not use the
row's own outcome (cross-fitted or out of bag). The test of \\\beta\\
has power only against heterogeneity that the predictions track; a weak
prediction gives \\\hat\beta\\ near 0 even when effects vary.

## Relation to 'grf'

With a causal forest's `Y.hat`, `W.hat` and out-of-bag predictions the
coefficients, standard errors and p-values equal those of
`grf::test_calibration()` (without clusters or sample weights, which
this function does not take).

## Edge cases

Missing values are refused. Predictions that are all equal, or all 0,
leave a column of zeros and are refused by name (`dif`, `mean`).

## References

Chernozhukov, V., Demirer, M., Duflo, E. and Fernandez-Val, I. (2025).
Fisher-Schultz lecture: generic machine learning inference on
heterogeneous treatment effects in randomized experiments, with an
application to immunization in India. *Econometrica*, 93(4), 1121-1164.
[doi:10.3982/ECTA19303](https://doi.org/10.3982/ECTA19303)

Athey, S., Tibshirani, J. and Wager, S. (2019). Generalized random
forests. *The Annals of Statistics*, 47(2), 1148-1178.
[doi:10.1214/18-AOS1709](https://doi.org/10.1214/18-AOS1709)

## See also

[`cfrst()`](https://rootcoder007.github.io/crimlab/reference/cfrst.md),
[`cateq()`](https://rootcoder007.github.io/crimlab/reference/cateq.md),
[`blproj()`](https://rootcoder007.github.io/crimlab/reference/blproj.md),
[`ratetc()`](https://rootcoder007.github.io/crimlab/reference/ratetc.md).

## Examples

``` r
set.seed(4)
n <- 500
x <- runif(n)
d <- rbinom(n, 1, 0.5)
y <- x + d * 2 * x + rnorm(n)
tau <- 2 * x + rnorm(n, sd = 0.2)  # stands for an out-of-fold fit
catcal(y, d, tau, m = 2 * x, ps = 0.5)
#> catcal: calibration of predicted effects, 500 rows; one-sided p-values, HC3
#>  term    est      se      t         p     lo    hi
#>  mean 0.9785 0.08853 11.054 7.490e-26 0.8046 1.152
#>   dif 0.9990 0.13225  7.554 1.021e-13 0.7391 1.259
```
