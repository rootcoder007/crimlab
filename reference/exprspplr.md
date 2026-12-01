# Exposure-response estimate with a bootstrap sensitivity interval

Fits the partially linear exposure-response model (the effect of an
exposure on an outcome, the confounders partialled out by cross-fitted
regressions), or any estimator with the same interface, then re-fits it
on `nboot` non-parametric resamples of the rows for a percentile
interval (Efron and Tibshirani 1993, chapter 13). The bootstrap interval
does not lean on the estimator's own standard error, so it is a check on
it: when the two disagree, the analytic one should not be trusted alone.

## Usage

``` r
exprspplr(data, y, expo, confs, nboot = 100L, rstate = 42L, estr = NULL)

# S3 method for class 'exprspplr'
print(x, ...)
```

## Arguments

- data:

  A data frame, one row per unit (an area and period, a person).

- y, expo, confs:

  Column names: the outcome and the exposure (single strings) and the
  confounders (one or more strings).

- nboot:

  Number of resamples, a whole number up to 1,000,000 (default 100); at
  least 10 must succeed, so a smaller `nboot` is an error.

- rstate:

  Seed for the resampling (default 42), a whole number from -2147483647
  to \\2^{53} - 1\\.

- estr:

  `NULL` (the default) for the built-in cross-fitted partially linear
  regression, or a function (or the name of one)
  `(data, outcome, treatment, covariates)` returning a list with `ate`
  and `se` (and optionally `method`).

- x:

  A result of `exprspplr()`.

- ...:

  Not used here.

## Value

A list of class `exprspplr` with `ate` (the full-sample estimate),
`seana` (the estimator's standard error), `seboot` (the standard
deviation of the replicates), `cilobs` and `ciupbs` (the 95% percentile
interval), `nboot` (the number of successful resamples) and `method`
(the estimator's `method`, or `"exposure-response"` when it gives none,
with `" + percentile bootstrap"`).

## Details

In environmental criminology the exposure is a pollutant or heat and the
outcome a count of offences or victimisations by place and period, with
the neighbourhood's population and deprivation as confounders: the
estimate is the change in the outcome per unit of exposure.

The built-in estimator (`estr = NULL`) is the partially linear
regression \\y = \theta d + g(x) + e\\ fitted by double machine learning
with cross-fitting (the DML2 estimator of Chernozhukov et al. 2018): the
rows with every column present are split at random into five folds, the
outcome and the exposure are each regressed on the confounders by
ordinary least squares on four folds and predicted on the fifth, and
\\\theta\\ is the regression of the outcome's residuals on the
exposure's, with the heteroskedasticity-robust standard error:
\$\$\hat\theta = \frac{\sum_i \tilde v_i \tilde u_i}{\sum_i \tilde
v_i^2}, \qquad se(\hat\theta) = \frac{\sqrt{\sum_i \tilde v_i^2 (\tilde
u_i - \hat\theta \tilde v_i)^2}}{\sum_i \tilde v_i^2},\$\$ with \\\tilde
u_i = y_i - \hat\ell(x_i)\\ and \\\tilde v_i = d_i - \hat m(x_i)\\ the
residuals of the outcome and the exposure on the confounders (with a
constant), each predicted from the four folds that do not hold row
\\i\\. \\\hat\theta\\ is the change in the mean outcome per unit of
exposure at fixed confounders, causal only if the confounders hold every
common cause of the two and their effect on both is linear (OLS
nuisances). The folds are drawn from R's generator seeded with 1 for
every fit, the stream then restored, so the estimate does not depend on
the session. It refuses a column that is not numeric, fewer than ten
complete rows, and an exposure with no variation left after the
confounders are partialled out.

Each resample draws `nrow(data)` rows with replacement and calls
`estr(resample, y, expo, confs)`; a resample on which the estimator
fails is skipped, and the run stops if fewer than 10 succeed. With the
built-in estimator the rows of a resample with a missing value are then
left out (so resamples differ in size), and a resample with fewer than
ten complete rows is skipped. The interval is the 2.5% and 97.5% type-7
quantiles of the replicate estimates, and `seboot` their standard
deviation. Resampling uses R's generator seeded with `rstate` and
restores R's own random stream afterwards. The cost is `nboot + 1`
estimator calls; the built-in estimator runs in the compiled core.

Refusals: column names that are not strings, an `nboot` that is not a
single non-negative whole number, an estimator that is not a function,
and the estimator's own errors on the full sample.

## Setting and notation

Units \\i = 1, \dots, n\\ (the complete rows of `data` in the columns
named), outcome \\y_i\\ (`y`), exposure \\d_i\\ (`expo`; the treatment
\\D_i\\ of the shared notation, here continuous) and confounders \\x_i
\in \mathbb{R}^p\\ (`confs`). The model is \\y_i = \theta d_i + g(x_i) +
e_i\\, \\E\[e_i \mid d_i, x_i\] = 0\\; the estimand is \\\theta\\. The
nuisances \\\ell(x) = E\[y \mid x\]\\ and \\m(x) = E\[d \mid x\]\\ are
fitted by least squares on \\(1, x_i^\top)\\. Folds \\k(i) \in \\1,
\dots, 5\\\\; \\\hat\ell\_{-k}, \hat m\_{-k}\\ the fits on the rows
outside fold \\k\\. Bootstrap replicates \\\hat\theta^\*\_b\\, \\b = 1,
\dots, B\\ (\\B\\ those that succeeded, `nboot` in the result).

## Estimator and standard errors

\\\hat\theta\\ and \\\mathrm{se}(\hat\theta)\\ are the formulas above,
with \\\tilde u_i = y_i - \hat\ell\_{-k(i)}(x_i)\\ and \\\tilde v_i =
d_i - \hat m\_{-k(i)}(x_i)\\. The standard error is the plug-in sandwich
\\\\\hat J^{-2} n^{-1} \sum_i \hat\psi_i^2 / n\\^{1/2}\\ with \\\hat J =
n^{-1} \sum_i \tilde v_i^2\\ and \\\hat\psi_i = (\tilde u_i - \hat\theta
\tilde v_i) \tilde v_i\\: no degrees-of-freedom correction. Then
\$\$\mathrm{se}\_{boot} = \Big\\\frac{1}{B - 1} \sum_b
(\hat\theta^\*\_b - \bar\theta^\*)^2\Big\\^{1/2}, \qquad \[\hat
Q^\*(0.025), \hat Q^\*(0.975)\],\$\$ \\\hat Q^\*(p)\\ the type-7
quantile of the replicates: with the sorted replicates
\\\theta^\*\_{(1)} \le \dots \le \theta^\*\_{(B)}\\ and \\h = 1 +
(B - 1) p\\, \\\hat Q^\*(p) = \theta^\*\_{(\lfloor h \rfloor)} + (h -
\lfloor h \rfloor)(\theta^\*\_{(\lceil h \rceil)} - \theta^\*\_{(\lfloor
h \rfloor)})\\. The interval is on the scale of \\\theta\\; nothing is
transformed.

## Algorithm

\(1\) The complete rows are kept (at least 10). (2) The folds are
`sample(rep_len(1:5, m))` for a sample of \\m\\ rows, drawn with
`set.seed(1)` (so every sample of the same size gets the same fold
pattern by position). (3) The resamples are
`sample.int(n, n, replace = TRUE)` for \\b = 1, \dots,\\ `nboot` after
`set.seed(rstate)` (`n = nrow(data)`), each then cut to its complete
rows and skipped below 10. (4) For each sample and fold, \\y\\ and \\d\\
are regressed on the intercept and the confounders of the other folds:
by the Cholesky factor of the cross-products of the design with the
confounders centred and scaled by their mean and root mean square
deviation in the sample, or, when that factor fails or its reciprocal
1-norm condition number is below \\10^{-5}\\, by the Householder QR with
limited pivoting of [`lm.fit()`](https://rdrr.io/r/stats/lmfit.html)
(tolerance \\10^{-7}\\, aliased coefficients 0). (5) The residuals of
the held-out fold are formed and \\\hat\theta\\ and its standard error
computed (sums in long double). A sample with \\\sum_i \tilde v_i^2 \le
10^{-10} \max\\1, \sum_i (d_i - \bar d)^2\\\\ has no estimate: an error
for the full sample, a skipped replicate otherwise. Cost \\O((B + 1)\\
5\\ m p^2)\\. With `estr` given, steps (2) to (5) are that function's,
called on `data[idx, ]` (the incomplete rows kept).

## Assumptions

\\\hat\theta\\ is consistent for \\\theta\\ and asymptotically normal
when \\g\\ and \\m\\ are linear in \\x\\ (the least squares nuisances
are then correctly specified; otherwise the estimate is the
partialling-out coefficient of the linear projection, not \\\theta\\),
the rows are independent, and \\\mathrm{Var}(d \mid x) \> 0\\. A causal
reading also needs no unmeasured confounding and a constant effect per
unit of exposure. The row bootstrap assumes independent rows: with areas
observed over several periods or spatially dependent units it
understates the variability, as does the analytic error. With five folds
and least squares nuisances the cross-fitting changes little against
ordinary regression of `y` on `expo` and `confs`; it is the building
block for other learners in
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md).

## References

Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the
Bootstrap*. New York: Chapman and Hall.
[doi:10.1007/978-1-4899-4541-9](https://doi.org/10.1007/978-1-4899-4541-9)

Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C.,
Newey, W. and Robins, J. (2018). Double/debiased machine learning for
treatment and structural parameters. *The Econometrics Journal*, 21(1),
C1-C68. [doi:10.1111/ectj.12097](https://doi.org/10.1111/ectj.12097)

## See also

[`dmlx`](https://rootcoder007.github.io/crimlab/reference/dmlx.md) for
double machine learning with other learners and models.

## Examples

``` r
# simulated areas: exposure driven by x1, the outcome by the exposure and
# x2
set.seed(1)
d <- data.frame(x1 = rnorm(200), x2 = rnorm(200))
d$exposure <- 20 + 2 * d$x1 + rnorm(200)
d$asthma <- 5 + 0.3 * d$exposure + d$x2 + rnorm(200)
r <- exprspplr(d, y = "asthma", expo = "exposure", confs = c("x1", "x2"),
               nboot = 20)
r$ate
#> [1] 0.2536464
c(r$cilobs, r$ciupbs)
#> [1] 0.1365177 0.3476568

# Any estimator with the same interface: here an ordinary regression.
ols <- function(data, outcome, treatment, covariates) {
  f <- stats::reformulate(c(treatment, covariates), outcome)
  cf <- summary(stats::lm(f, data = data))$coefficients
  list(ate = cf[treatment, 1], se = cf[treatment, 2], method = "OLS")
}
exprspplr(d, "asthma", "exposure", c("x1", "x2"), nboot = 20,
          estr = ols)$method
#> [1] "OLS + percentile bootstrap"

# Fewer than 10 resamples cannot give an interval.
try(exprspplr(d, "asthma", "exposure", c("x1", "x2"), nboot = 5))
#> Error : exprspplr: Only 5 successful bootstrap fits; need >=10. Inspect the model's convergence on your resamples.
```
