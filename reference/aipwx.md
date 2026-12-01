# Augmented inverse probability weighting without cross-fitting

The doubly robust estimate of the average effect of a 0/1 treatment: the
outcome models' predicted difference, corrected by the weighted
residuals, consistent when either the propensity scores or the two
outcome models are right (Robins, Rotnitzky and Zhao 1994; Bang and
Robins 2005; Glynn and Quinn 2010). The scores and the predictions are
the user's, or are fitted here on the whole sample from covariates `x`.
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
(`model = "aipw"`) computes the same score from nuisances learned out of
fold (cross-fitting) by flexible learners, and with the predictions
given (`pred`, `fold = NULL`, `arm = TRUE`) the same estimates and
standard errors as here; this function also fits the parametric
nuisances (a logistic and a linear model) itself. Prefer cross-fitting
when the nuisances are learned by machine learning or with many
covariates, where fitting and evaluating on the same units biases the
estimate.

## Usage

``` r
aipwx(
  y,
  d,
  ps = NULL,
  m1 = NULL,
  m0 = NULL,
  x = NULL,
  fam = c("gaussian", "binomial"),
  trim = 0.025,
  level = 0.95
)
```

## Arguments

- y:

  The outcome: finite numbers, one per unit.

- d:

  The treatment: 0 or 1 (or `FALSE`, `TRUE`), one per unit, two units in
  each arm at least.

- ps:

  `NULL` (fitted from `x`) or the propensity score of each unit, from 0
  to 1.

- m1, m0:

  `NULL` (fitted from `x`) or the predicted outcome of each unit under
  treatment and under control.

- x:

  `NULL`, or the covariates: a numeric vector, matrix or data frame of
  numeric columns, one row per unit; needed for every nuisance not
  given.

- fam:

  The outcome models fitted from `x`: `"gaussian"` (least squares) or
  `"binomial"` (logistic, for an outcome of 0 and 1). Default
  `"gaussian"`.

- trim:

  The scores are kept within `trim` of 0 and 1: one number in (0, 0.5).
  Default `0.025`.

- level:

  The confidence level: one number strictly between 0 and

  1.  Default `0.95`.

## Value

A list: `tab`, a data frame with rows `mu1`, `mu0`, `ate` (`term`,
`est`, `se`, `lo`, `hi`); and `ps`, `m1`, `m0`, the nuisances used (`ps`
before trimming).

## Details

**Setting and notation.** As in
[`hjkipw()`](https://rootcoder007.github.io/crimlab/reference/hjkipw.md):
units \\i = 1, \dots, n\\, the treatment \\d_i\\, the outcome \\y_i\\,
the potential outcomes \\Y(1)\\, \\Y(0)\\, the score \\e_i = P(D_i = 1
\mid X_i)\\, and the outcome regressions \\m_a(x) = E\[Y \mid D = a, X =
x\]\\, \\m\_{ai} = m_a(X_i)\\. The estimands are \\\mu_a = E\[Y(a)\]\\
and \\\tau = \mu_1 - \mu_0\\.

With \\w_i\\ the weights of
[`cipw()`](https://rootcoder007.github.io/crimlab/reference/cipw.md)
(the score kept within `trim` of 0 and 1), \\m_1\\, \\m_0\\ the
predicted outcomes under treatment and control: \$\$\psi\_{1i} =
m\_{1i} + d_i w_i (y_i - m\_{1i}), \quad \psi\_{0i} = m\_{0i} + (1 -
d_i) w_i (y_i - m\_{0i}),\$\$ the arm means are the means of \\\psi_1\\
and \\\psi_0\\ and the effect the mean of \\\psi_1 - \psi_0\\, the score
of [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
with `model = "aipw"`. Each standard error is the standard deviation of
its \\\psi\\ over \\\sqrt n\\ (the influence function, with the \\n -
1\\ divisor of the 'AIPW' package and of
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md));
intervals are normal. The default `trim`, 0.025, is that of
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md) for
`"aipw"`.

What is not given is fitted from `x`: the score by the logistic
regression of `d` on `x`
([`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md));
`m1` and `m0` by least squares of `y` on `x` among the treated and among
the controls (`fam = "gaussian"`) or by logistic regression
(`"binomial"`), predicted for every unit. The nuisances fitted are
returned.

**Algorithm.** (1) Each nuisance not given is fitted once on the whole
sample: the logistic fits by
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
(its Newton-Raphson and its convergence rule), least squares by the
Cholesky factor of \\X^\top X\\ (with an intercept), refused when a
pivot is not above \\10^{-10}\\ of its diagonal element. (2) The scores
are kept within \\\[t, 1 - t\]\\, \\t\\ = `trim`, by
[`cipw()`](https://rootcoder007.github.io/crimlab/reference/cipw.md);
scores given are kept within it too. (3) The means and \\\mathrm{se} =
\mathrm{sd}(\psi) / \sqrt n\\; intervals \\\hat\mu \pm z\\\mathrm{se}\\.
The nuisances are not refitted out of fold and their estimation is not
added to the variance.

**Assumptions.** SUTVA, unconfoundedness given \\X\\, overlap, and
either the score model or both outcome models correct (double
robustness); the standard error is valid when both are correct, or under
the conditions of the cross-fitted estimator
([`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md))
when the nuisances converge fast enough.

The estimate is that of a causal effect only if `x` holds every common
cause of treatment and outcome; it is an estimate, not a finding about
any one person.

Errors: `y` not finite numbers (not 0 or 1 for `"binomial"`); `d` not 0
or 1, one per unit; fewer than two units in an arm; `ps` outside 0 to 1,
`m1` or `m0` not finite, one per unit; `x` missing where a nuisance is
to be fitted, or not numeric columns, one row per unit, or with columns
that the others explain; a logistic fit that fails; `trim` not one
number in (0, 0.5); `fam` not one of the two; `level` outside (0, 1).

## Worked example

The tutorial of the Golub Capital Social Impact Lab (2023, ch. 3, sec.
3.6) derives this estimator step by step on public data; its
cross-fitted version is
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
with `model = "aipw"`, whose help compares the two results.

## References

Robins, J. M., Rotnitzky, A. and Zhao, L. P. (1994). Estimation of
regression coefficients when some regressors are not always observed.
*Journal of the American Statistical Association*, 89(427), 846-866.
[doi:10.1080/01621459.1994.10476818](https://doi.org/10.1080/01621459.1994.10476818)

Bang, H. and Robins, J. M. (2005). Doubly robust estimation in missing
data and causal inference models. *Biometrics*, 61(4), 962-973.
[doi:10.1111/j.1541-0420.2005.00377.x](https://doi.org/10.1111/j.1541-0420.2005.00377.x)

Glynn, A. N. and Quinn, K. M. (2010). An introduction to the augmented
inverse propensity weighted estimator. *Political Analysis*, 18(1),
36-56. [doi:10.1093/pan/mpp036](https://doi.org/10.1093/pan/mpp036)

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## See also

[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md) for
the cross-fitted estimate;
[`hjkipw()`](https://rootcoder007.github.io/crimlab/reference/hjkipw.md)
for weighting alone;
[`rcttml()`](https://rootcoder007.github.io/crimlab/reference/rcttml.md)
for a randomised trial.

## Examples

``` r
set.seed(4)
n <- 500
x <- cbind(age = rnorm(n), prior = rpois(n, 2))
d <- rbinom(n, 1, plogis(0.4 * x[, 1]))
y <- 1 + 1.5 * d + x[, 1] + 0.3 * x[, 2] + rnorm(n)
aipwx(y, d, x = x)$tab
#>   term      est         se       lo       hi
#> 1  mu1 3.064276 0.07917879 2.909089 3.219464
#> 2  mu0 1.555112 0.08187373 1.394642 1.715581
#> 3  ate 1.509164 0.09074738 1.331303 1.687026
# a binary outcome
r <- rbinom(n, 1, plogis(-1 + 0.8 * d + 0.5 * x[, 1]))
aipwx(r, d, x = x, fam = "binomial")$tab
#>   term       est         se        lo        hi
#> 1  mu1 0.4692189 0.03129242 0.4078868 0.5305509
#> 2  mu0 0.2660526 0.02941836 0.2083936 0.3237115
#> 3  ate 0.2031663 0.04262794 0.1196171 0.2867155
try(aipwx(y, d))
#> Error : aipwx: `x` is needed to fit `ps`.
```
