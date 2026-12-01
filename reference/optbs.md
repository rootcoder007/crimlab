# Bootstrap internal validation: optimism-corrected performance

Estimates how much the performance of a fitted model on the cases it was
fitted to overstates its performance on new cases from the same
population, by the bootstrap optimism of Efron (1983) as used by
Harrell, Lee and Mark (1996): the whole fitting procedure is repeated on
resamples of the cases, and the average drop in performance from the
resample to the original cases is subtracted from the apparent
performance. Any fitting procedure and any performance measures can be
given as functions; this is the internal validation Fazel et al. (2016)
report for a risk tool.

## Usage

``` r
optbs(fit, perf, data, nboot = 200, seed = NULL)

# S3 method for class 'optbs'
print(x, digits = 4, ...)
```

## Arguments

- fit:

  A function of one argument, a data set with the rows of `data`,
  returning a model.

- perf:

  A function of two arguments, a model returned by `fit` and a data set,
  returning one number or a named numeric vector of the same length
  every time.

- data:

  The cases: a data frame or matrix, one row per case.

- nboot:

  The number of resamples: one whole number, at least 1 (default 200).

- seed:

  `NULL` to draw from R's generator as it stands, or a seed: one whole
  number.

- x:

  A result of `optbs()`.

- digits:

  The number of significant digits printed. Default 4.

- ...:

  Not used here.

## Value

A list of class `"optbs"`:

- perf:

  A data frame with one row per measure: `measure`, `app` (apparent),
  `opt` (mean optimism), `corr` (corrected), `se` (Monte Carlo standard
  error of `opt`).

- rep:

  A matrix of the optimism \\O_b\\, one row per resample (`NA` for one
  that failed) and one column per measure.

- nok:

  The number of resamples used.

- nboot:

  As given.

## Setting and notation

The data are \\n\\ cases \\D = (d_1, \dots, d_n)\\ (the rows of `data`),
taken as independent draws from a population. `fit` maps a data set to a
model \\M(D)\\; `perf` maps a model and a data set to one or more
measures \\P(M, D)\\ (numbers, a named vector for several). The estimand
is the expected performance of \\M(D)\\ on new cases from the
population, \\\theta = E\_{\mathrm{new}}\[P(M(D),
D\_{\mathrm{new}})\]\\.

## The estimator

The apparent performance is \\A = P(M(D), D)\\. For \\b = 1, \dots, B\\
(`nboot`), \\D_b^\*\\ is a resample of \\n\\ cases drawn with
replacement, \\M_b = M(D_b^\*)\\, and \$\$O_b = P(M_b, D_b^\*) - P(M_b,
D), \qquad \hat O = \frac{1}{B'} \sum\_{b \in \mathcal{B}} O_b, \qquad
\hat\theta = A - \hat O,\$\$ with \\\mathcal{B}\\ the \\B'\\ replicates
in which `fit` and `perf` returned finite values (`nok`). For a measure
where larger is better (AUC, accuracy) the optimism is usually positive;
for a loss (Brier score, deviance) usually negative; the sign convention
above is the same for both.

## Monte Carlo error

`se` is the Monte Carlo standard error of \\\hat O\\, \\s_O /
\sqrt{B'}\\ with \\s_O\\ the standard deviation of the \\O_b\\: it
measures the error from using finitely many resamples, not the sampling
uncertainty of \\\hat\theta\\, for which this method gives no standard
error or interval.

## Assumptions and what it means

The bootstrap stands in for drawing new samples from the population; the
correction is valid when every step that used the data (selection of
predictors, tuning, weighting such as
[`eqbase()`](https://rootcoder007.github.io/crimlab/reference/eqbase.md),
choice of cut) is inside `fit`, so that it is repeated in every
resample. It estimates performance in the population sampled, not in
another place or time (external validation). With clustered or dependent
cases, resampling single rows understates the optimism.

## Algorithm and conventions

One call of `fit` and `perf` on the original data, then for each
resample one call of `fit` and two of `perf`: \\B + 1\\ fits in all. A
replicate in which `fit` or `perf` fails, or returns a value that is not
finite or of another length, is dropped and counted; all failing is
refused; a failure on the original data is that error. The resamples are
drawn by the package's C++ core as R's `sample.int(n, n, TRUE)` draws
them (`R_unif_index()`, rejection sampling, on the Mersenne-Twister),
from the session's stream (set from `seed` and restored afterwards when
`seed` is given), which `fit` and `perf` also draw from between the
resamples: the draws R's own
[`sample.int()`](https://rdrr.io/r/base/sample.html) made. (With
[`RNGkind()`](https://rdrr.io/r/base/Random.html) not the default, the
core draws from its own copy of the default generator, seeded from the
session's stream.) The means and standard deviations are computed in the
core.

The user's functions run apart from the calling code: a restart or a
calling handler established outside the call cannot be reached from
inside them; an error or an interrupt in them is passed on unchanged
once the core has stopped.

Outside R (the command line, Python, Go, Rust, Java, JavaScript) the
same core runs, with `fit` and `perf` functions of that language, given
the resampled rows; or, on the command line, the built-in logistic
regression `{"logit": {"y": "<column>", "x": ["<column>", ...]}}`
([`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md),
R's `glm(y ~ x, binomial)`) with `perf` one or both of `"brier"` (the
mean of \\(y_i - \hat p_i)^2\\) and `"auc"` (the share of pairs of a 1
and a 0 that the linear predictor orders, ties a half); a seed left out
there is drawn from the operating system.

## What it does not do

It does not give the .632 or .632+ estimators, a calibration slope, or a
confidence interval for the corrected performance; it does not run
anything in parallel.

## References

Efron, B. (1983). Estimating the error rate of a prediction rule:
improvement on cross-validation. *Journal of the American Statistical
Association*, 78(382), 316-331.
[doi:10.1080/01621459.1983.10477973](https://doi.org/10.1080/01621459.1983.10477973)

Harrell, F. E., Lee, K. L. and Mark, D. B. (1996). Multivariable
prognostic models: issues in developing models, evaluating assumptions
and adequacy, and measuring and reducing errors. *Statistics in
Medicine*, 15(4), 361-387.
[doi:10.1002/(sici)1097-0258(19960229)15:4\<361::aid-sim168\>3.0.co;2-4](https://doi.org/10.1002/%28sici%291097-0258%2819960229%2915%3A4%3C361%3A%3Aaid-sim168%3E3.0.co%3B2-4)

Fazel, S., Chang, Z., Fanshawe, T., Langstrom, N., Lichtenstein, P.,
Larsson, H. and Mallett, S. (2016). Prediction of violent reoffending on
release from prison: derivation and external validation of a scalable
tool. *The Lancet Psychiatry*, 3(6), 535-543.
[doi:10.1016/s2215-0366(16)00103-6](https://doi.org/10.1016/s2215-0366%2816%2900103-6)

## See also

[`lrncmp()`](https://rootcoder007.github.io/crimlab/reference/lrncmp.md)
for held-out and nested cross-validated comparison of learners;
[`rskslm()`](https://rootcoder007.github.io/crimlab/reference/rskslm.md)
(its `fold` argument).

## Examples

``` r
set.seed(1)
d <- data.frame(x = rnorm(60))
d$y <- rbinom(60, 1, plogis(d$x))
fit <- function(d) stats::glm(y ~ x, binomial, d)
brier <- function(m, d) {
  mean((d$y - stats::predict(m, d, type = "response"))^2)
}
optbs(fit, brier, d, nboot = 50, seed = 2)$perf
#>   measure       app         opt      corr          se
#> 1    perf 0.2115135 -0.01581628 0.2273298 0.003497383
```
