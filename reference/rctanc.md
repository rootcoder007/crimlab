# Covariate-adjusted effect of a randomised trial

The average effect of a two-arm randomised trial adjusted for baseline
covariates in closed form: Lin's regression with treatment-by-covariate
interactions and HC2 standard errors, with the unadjusted difference in
means beside it, and for a 0/1 outcome the risk difference by
standardisation.
[`rcttml()`](https://rootcoder007.github.io/crimlab/reference/rcttml.md)
with `inter = TRUE, se = "hc2"` gives the same Lin estimate and HC2
error in its `gcomp` row, beside the targeted maximum likelihood
estimate; `rctanc()` gives it in closed form without fitting that
estimate, as the regulators' guidance describes (FDA 2023), and
[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
with `est = "gcomp"` gives Lin's point estimate with a bootstrap
standard error.

## Usage

``` r
rctanc(y, tr, x = NULL, fam = c("gaussian", "binomial"), level = 0.95)
```

## Arguments

- y:

  The outcome: finite numbers (0 or 1 for `"binomial"`).

- tr:

  The arm of each participant: 0 or 1 (or `FALSE`, `TRUE`).

- x:

  `NULL` or the baseline covariates: a numeric vector, matrix or data
  frame of numeric columns, one row per participant. With `NULL`
  (default) the `lin` row is the difference in means with Neyman's
  standard error.

- fam:

  `"gaussian"` or `"binomial"` (a 0/1 outcome). Default `"gaussian"`.

- level:

  The level of the intervals: one number strictly between 0 and 1.
  Default 0.95.

## Value

A list: `tab`, a data frame with rows `lin`, `unadj` (and `gcomp` for
`"binomial"`): `method`, `est`, `se`, `lo`, `hi` and `p`; `n1`; `n0`;
`fam`; and `level`.

## Details

Lin (2013) answers Freedman's (2008) critique of regression adjustment
in experiments: with \\x\\ centred at its mean over all participants,
the least-squares fit of \$\$y_i = a + \tau z_i + x_i' b + z_i x_i' c +
e_i\$\$ (\\z_i\\ the arm `tr`) gives in \\\hat\tau\\ an estimate of the
average effect that is consistent, and never less precise asymptotically
than the difference in means, whatever the true model; its standard
error is the HC2 sandwich (MacKinnon and White 1985) with hat values
\\h_i\\, \$\$\widehat{V}(\hat\tau) = \sum_i a_i^2 \hat e_i^2 / (1 -
h_i),\$\$ \\a_i\\ the element for \\\tau\\ of \\(Z'Z)^{-1} Z_i\\, \\Z\\
the design matrix of the fit and \\Z_i\\ its \\i\\th row. Without
covariates it is Neyman's (Samii and Aronow 2012). The unadjusted row is
the difference in means with Neyman's standard error \\\sqrt{s_1^2 /
n_1 + s_0^2 / n_0}\\.

With `fam = "binomial"` a third row standardises a logistic model of
\\y\\ on \\z\\ and \\x\\ (fitted by
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)):
with \\\hat m_1(x)\\ and \\\hat m_0(x)\\ its predictions for every
participant as treated and as control, the risk difference is
\\\hat\Delta = \frac{1}{n} \sum (\hat m_1(x_i) - \hat m_0(x_i))\\
(Tsiatis, Davidian, Zhang and Lu 2008; Ye, Shao, Yi and Zhao 2023), and
its standard error is \\\sqrt{\sum \phi_i^2} / n\\ with the influence
function \$\$\phi_i = \frac{z_i}{\pi} (y_i - \hat m_1) + \hat m_1 -
\frac{1 - z_i}{1 - \pi} (y_i - \hat m_0) - \hat m_0 - \hat\Delta,\$\$
\\\pi = n_1 / n\\. The rows of Lin and of the difference in means are
then risk differences too. Intervals and p-values are normal.

The adjustment is pre-specified in a trial, covariates measured before
randomisation (ICH E9(R1) 2019 on the estimand; FDA 2023).

Errors: `y` not finite numbers, or not 0 and 1 (both) for `"binomial"`;
`tr` not 0 or 1, one per value of `y`; `x` not numeric covariates, one
row per value of `y`, or collinear; an arm with fewer than the
covariates plus two participants; the logistic model not fitted; `level`
not strictly between 0 and 1.

**Notation.** Participants \\i = 1, \dots, n\\, arm \\z_i\\, outcome
\\y_i\\, centred covariates \\x_i\\; the estimand is \\\tau = E\[Y(1) -
Y(0)\]\\.

**Algorithm.** Closed-form least squares and the HC2 sandwich; the
logistic model of the binomial row by
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)'s
iteratively reweighted least squares.

**Assumptions.** Simple randomisation of the arm independent of the
covariates and of the potential outcomes; independent participants;
covariates measured before randomisation. The intervals are asymptotic.

## Worked example

The unadjusted row is the difference-in-means estimator of the Golub
Capital Social Impact Lab (2023, sec. 3.2).

## References

Lin, W. (2013). Agnostic notes on regression adjustments to experimental
data: reexamining Freedman's critique. *The Annals of Applied
Statistics*, 7(1), 295-318.
[doi:10.1214/12-AOAS583](https://doi.org/10.1214/12-AOAS583)

Freedman, D. A. (2008). On regression adjustments to experimental data.
*Advances in Applied Mathematics*, 40(2), 180-193.
[doi:10.1016/j.aam.2006.12.003](https://doi.org/10.1016/j.aam.2006.12.003)

MacKinnon, J. G. and White, H. (1985). Some
heteroskedasticity-consistent covariance matrix estimators with improved
finite sample properties. *Journal of Econometrics*, 29(3), 305-325.
[doi:10.1016/0304-4076(85)90158-7](https://doi.org/10.1016/0304-4076%2885%2990158-7)

Samii, C. and Aronow, P. M. (2012). On equivalencies between
design-based and regression-based variance estimators for randomized
experiments. *Statistics & Probability Letters*, 82(2), 365-370.
[doi:10.1016/j.spl.2011.10.024](https://doi.org/10.1016/j.spl.2011.10.024)

Tsiatis, A. A., Davidian, M., Zhang, M. and Lu, X. (2008). Covariate
adjustment for two-sample treatment comparisons in randomized clinical
trials: a principled yet flexible approach. *Statistics in Medicine*,
27(23), 4658-4677.
[doi:10.1002/sim.3113](https://doi.org/10.1002/sim.3113)

Ye, T., Shao, J., Yi, Y. and Zhao, Q. (2023). Toward better practice of
covariate adjustment in analyzing randomized clinical trials. *Journal
of the American Statistical Association*, 118(544), 2370-2382.
[doi:10.1080/01621459.2022.2049278](https://doi.org/10.1080/01621459.2022.2049278)

U.S. Food and Drug Administration (2023). *Adjusting for Covariates in
Randomized Clinical Trials for Drugs and Biological Products*. Guidance
for Industry, May 2023 (docket FDA-2019-D-0934).

International Council for Harmonisation (2019). *Addendum on Estimands
and Sensitivity Analysis in Clinical Trials to the Guideline on
Statistical Principles for Clinical Trials E9(R1)*. Adopted 20 November
2019.

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## See also

[`rcttml()`](https://rootcoder007.github.io/crimlab/reference/rcttml.md)
for targeted maximum likelihood;
[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
for g-computation with bootstrap errors;
[`blndix()`](https://rootcoder007.github.io/crimlab/reference/blndix.md)
for blinding.

## Examples

``` r
set.seed(1)
x <- cbind(age = rnorm(120, 30, 8), prior = rpois(120, 2))
tr <- rep(0:1, 60)
y <- 5 + 2 * tr + 0.1 * x[, 1] - 0.5 * x[, 2] + rnorm(120)
rctanc(y, tr, x)$tab
#>   method      est        se       lo       hi            p
#> 1    lin 2.059519 0.1901024 1.686925 2.432113 2.382329e-27
#> 2  unadj 1.987985 0.2661348 1.466370 2.509599 8.029132e-14
yb <- rbinom(120, 1, plogis(-1 + tr + 0.3 * x[, 2]))
rctanc(yb, tr, x, fam = "binomial")$tab
#>   method       est         se          lo        hi         p
#> 1    lin 0.1276298 0.08788938 -0.04463018 0.2998899 0.1464559
#> 2  unadj 0.1333333 0.09040607 -0.04385931 0.3105260 0.1402590
#> 3  gcomp 0.1297674 0.08539916 -0.03761186 0.2971467 0.1286267
try(rctanc(y, tr, cbind(x, x[, 1])))
#> Error : rctanc: the covariates are collinear, over both arms or within one.
```
