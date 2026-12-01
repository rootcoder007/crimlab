# Best linear projection of the conditional average treatment effect

Summarises how the effect of a 0/1 treatment varies with chosen
covariates by the least-squares regression of the doubly robust (AIPW)
effect scores on them (Semenova and Chernozhukov 2021), with
heteroskedasticity-robust (HC3) standard errors: the
`best_linear_projection()` of 'grf'.

## Usage

``` r
blproj(
  x = NULL,
  y = NULL,
  d = NULL,
  m1 = NULL,
  m0 = NULL,
  ps = NULL,
  score = NULL,
  level = 0.95
)

# S3 method for class 'blproj'
print(x, ...)
```

## Arguments

- x:

  The chosen covariates: a numeric matrix or a data frame of numeric
  columns, one row per observation; column names label the coefficients.
  `NULL` for the constant alone (the average effect).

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

- level:

  The level of the intervals: above 0, below 1. Default 0.95.

- ...:

  Not used here.

## Value

An object of class `blproj`, a list: `coef`, a data frame with a row per
coefficient (`term`, `"(Intercept)"` first) and `est`, `se`, `t`, `p`,
`lo`, `hi`; `vcov`, the HC3 covariance matrix; `n`, the rows; `df`, the
residual degrees of freedom; `level`.

## Details

The coefficients describe the best linear approximation to the effect
function, not the effect function itself, and are not partial causal
effects of the covariates: a covariate's coefficient changes with the
other covariates chosen. The function does not fit the nuisances (pass
cross-fitted `m1`, `m0`, `ps`, as from
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md), or
the scores) and does not select covariates.

## Setting and notation

Rows \\i = 1, \dots, n\\ are independent draws with covariates \\X_i\\,
treatment \\D_i \in \\0, 1\\\\, potential outcomes \\Y_i(0), Y_i(1)\\
and \\Y_i = Y_i(D_i)\\ (SUTVA). The conditional average treatment effect
is \\\tau(x) = E\[Y_i(1) - Y_i(0) \mid X_i = x\]\\. With \\A_i = (1,
a\_{i1}, \dots, a\_{ik})^\top\\ the constant and the chosen covariates
`x` (functions of \\X_i\\), the estimand is \$\$\beta^\* =
\operatorname{arg\\min}\_\beta E\[\\\tau(X_i) - A_i^\top \beta\\^2\] =
E\[A_i A_i^\top\]^{-1} E\[A_i \tau(X_i)\].\$\$

## Estimator

The effect score is \\\hat\Gamma_i = \Gamma\_{i1} - \Gamma\_{i0}\\, the
AIPW scores of
[`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md):
\$\$\hat\Gamma_i = \hat m_1(X_i) - \hat m_0(X_i) + \frac{D_i \\Y_i -
\hat m_1(X_i)\\}{\hat e(X_i)} - \frac{(1 - D_i) \\Y_i - \hat
m_0(X_i)\\}{1 - \hat e(X_i)},\$\$ whose expectation given \\X_i\\ is
\\\tau(X_i)\\ when the treatment is unconfounded given \\X_i\\, the
propensity is strictly between 0 and 1 (overlap) and either nuisance is
correct. With \\A\\ the \\n \times (k + 1)\\ matrix of rows
\\A_i^\top\\, \$\$\hat\beta = (A^\top A)^{-1} A^\top \hat\Gamma,\$\$
computed by a QR decomposition.

## Variance, intervals and tests

With residuals \\u_i = \hat\Gamma_i - A_i^\top \hat\beta\\ and leverages
\\h_i = A_i^\top (A^\top A)^{-1} A_i\\, the HC3 covariance (MacKinnon
and White 1985) is \$\$\hat V = (A^\top A)^{-1} \left\\\sum_i
\frac{u_i^2}{(1 - h_i)^2} A_i A_i^\top\right\\ (A^\top A)^{-1}.\$\$
Standard errors are the roots of its diagonal; `t` is the estimate over
its standard error, `p` its two-sided p-value against Student's t with
\\n - k - 1\\ degrees of freedom for the hypothesis that the coefficient
is 0, and the interval is \\\hat\beta_j \pm t\_{n - k - 1, 1 - (1 -
level)/2}\\ \widehat{se}\_j\\: the reference distribution 'grf' uses; it
is asymptotic, and the errors in the nuisances are ignored (valid when
they are cross-fitted and converge fast enough: Semenova and
Chernozhukov 2021).

## Assumptions

Unconfoundedness, \\\\Y_i(0), Y_i(1)\\ \perp D_i \mid X_i\\; overlap,
\\0 \< e(X_i) \< 1\\ (scores with \\\hat e\\ near 0 or 1 have large
variance and dominate the fit); independent rows; nuisances
cross-fitted, with the product of their errors of order \\o(n^{-1/2})\\.
Under these \\\hat\beta\\ is consistent for \\\beta^\*\\ and
asymptotically normal; when they fail, the coefficients describe the
scores, not the effect. The projection is linear in the chosen
covariates whatever the true shape of \\\tau\\.

## Relation to 'grf'

On the scores of a causal forest (`grf::get_scores()`) the estimates,
standard errors and p-values equal those of
`grf::best_linear_projection()` with its default HC3 (without clusters,
sample weights or a target sample, which this function does not take).

## Edge cases

Missing values are refused. A constant or collinear column is refused by
name, as is a row with leverage 1 (HC3 divides by \\1 - h_i\\). At least
\\k + 2\\ rows are needed.

## References

Semenova, V. and Chernozhukov, V. (2021). Debiased machine learning of
conditional average treatment effects and other causal functions. *The
Econometrics Journal*, 24(2), 264-289.
[doi:10.1093/ectj/utaa027](https://doi.org/10.1093/ectj/utaa027)

MacKinnon, J. G. and White, H. (1985). Some heteroskedasticity-
consistent covariance matrix estimators with improved finite sample
properties. *Journal of Econometrics*, 29(3), 305-325.
[doi:10.1016/0304-4076(85)90158-7](https://doi.org/10.1016/0304-4076%2885%2990158-7)

## See also

[`cateq()`](https://rootcoder007.github.io/crimlab/reference/cateq.md)
and
[`catcal()`](https://rootcoder007.github.io/crimlab/reference/catcal.md)
for other summaries of the same scores,
[`cfrst()`](https://rootcoder007.github.io/crimlab/reference/cfrst.md)
for the effects themselves,
[`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md)
for the scores.

## Examples

``` r
set.seed(2)
n <- 500
x <- matrix(rnorm(n * 2), n, dimnames = list(NULL, c("age", "prior")))
d <- rbinom(n, 1, 0.5)
y <- x[, 2] + d * (1 + 0.5 * x[, 1]) + rnorm(n)
blproj(x, y, d, m1 = x[, 2] + 1 + 0.5 * x[, 1], m0 = x[, 2], ps = 0.5)
#> blproj: best linear projection of the effect, 500 rows, HC3 standard errors
#>         term      est      se      t         p      lo     hi
#>  (Intercept)  0.98196 0.08945 10.978 2.979e-25  0.8062 1.1577
#>          age  0.54546 0.08800  6.198 1.200e-09  0.3726 0.7184
#>        prior -0.06493 0.09120 -0.712 4.768e-01 -0.2441 0.1143
```
