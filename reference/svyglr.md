# Regression with design-based standard errors

Linear, logistic and Poisson regression on a weighted, stratified,
clustered sample: the coefficients solve the weighted estimating
equations and their standard errors respect the design, by linearisation
over strata and first-stage units or from replicate weights; with Wald
tests of each term. It gives no model-based (likelihood) standard
errors, dispersion estimate, likelihood-ratio test or prediction, and
takes the first stage of the design only.

## Usage

``` r
svyglr(
  y,
  x = NULL,
  w = NULL,
  strata = NULL,
  psu = NULL,
  fpc = NULL,
  rep = NULL,
  fam = c("gaussian", "binomial", "poisson"),
  lonely = c("fail", "certainty", "adjust"),
  expo = NULL,
  df = NULL,
  level = 0.95,
  tol = 1e-10,
  maxit = 50,
  narm = FALSE,
  ...
)
```

## Arguments

- y:

  The outcome: numbers, one per respondent (0 or 1 for `"binomial"`,
  from 0 for `"poisson"`).

- x:

  `NULL` (an intercept alone) or the predictors: a data frame or a
  numeric matrix, one row per respondent. Factor, text and logical
  columns enter as indicators of each level but the first.

- w:

  `NULL` (default; every weight 1) or the sampling weights: finite
  numbers from 0.

- strata:

  `NULL` (the default: one stratum) or the stratum of each respondent:
  labels.

- psu:

  `NULL` (each respondent its own) or the first-stage unit of each
  respondent: labels.

- fpc:

  `NULL` (the default: first-stage units drawn with replacement, \\f_h =
  0\\) or the number of first-stage units in the population of each
  respondent's stratum (constant within strata).

- rep:

  `NULL` (default; linearisation, or the jackknife built here with
  `type = "jkn"`) or the replicate weights, as in
  [`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md).

- fam:

  `"gaussian"` (linear), `"binomial"` (logistic) or `"poisson"`
  (log-linear). Default `"gaussian"`.

- lonely:

  What a stratum with one first-stage unit does to the variance by
  linearisation: `"fail"`, `"certainty"` or `"adjust"` (default
  `"fail"`).

- expo:

  For `"poisson"`: `NULL` (the default: offset 0) or the exposure of
  each respondent, positive numbers; its logarithm is the offset.

- df:

  `NULL` (the default: \\d\\ as stated above) or the degrees of freedom
  of the tests and intervals: one number from 1.

- level:

  The confidence level of the intervals: one number strictly between 0
  and 1 (default 0.95).

- tol:

  The convergence tolerance on the coefficients: one positive number
  (default 1e-10).

- maxit:

  The most iterations: one whole number from 1 (default 50).

- narm:

  `TRUE` to leave out the rows with a missing `y`, `x` or `expo`
  (default `FALSE`).

- ...:

  With `rep` (or for `type = "jkn"`): `type`, `mean`, `fay`, `scale`,
  `rscales`, `ctr`, `id` and `key` of
  [`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md).

## Value

An object of class `svyglr`, a list: `coef`, one row per coefficient
(`term`, `est`, `se`, `t`, `p`, `lo`, `hi`, and `or`, the odds ratio,
for `"binomial"` or `irr`, the rate ratio, for `"poisson"`); `vcov`, the
variance matrix of the coefficients; `wald`, one row per column of `x`
(`term`, `q` its coefficients, `chi2` Wald's \\W\\, `f`, `df2`, `p`;
`NULL` without `x`); `n`, the respondents in the fit; `df`; `conv`,
whether the fit converged; `iter`, its iterations; `fam`; `var`,
`"taylor"` or the replicate `type`; `rdrop`, the replicates left out (0
by linearisation); `nna`, the rows left out as missing; and `level`.

## Setting and notation

A sample \\s\\ of \\n\\ respondents \\i\\ from a finite population
\\U\\, with weights \\w_i\\ (`w`; 1 without), in first-stage units \\j =
1, \dots, n_h\\ (`psu`; each respondent its own without) of strata \\h\\
(`strata`; one without). \\y_i\\ is the outcome and \\x_i\\ the row of
respondent \\i\\ in the design matrix, of \\p\\ columns: an intercept,
each numeric column of `x`, and for a factor, text or logical column an
indicator of each level but the first (the reference; text levels in
sorted order). The mean function is \$\$\mu_i(\beta) = g^{-1}(x_i^\top
\beta + o_i),\$\$ with \\g\\ the identity (`"gaussian"`), the logit
\\\log(\mu / (1 - \mu))\\ (`"binomial"`) or the logarithm (`"poisson"`),
and the offset \\o_i = \log e_i\\ for an exposure \\e_i\\ (`expo`; 0
without). The estimand is the census parameter \\B\\, the solution of
\$\$\sum\_{i \in U} x_i (y_i - \mu_i(B)) = 0,\$\$ the coefficients the
same fit would give on the whole population (Binder 1983): it is defined
whether or not the model holds. `or` and `irr` are
\\\exp(\hat\beta_k)\\, the odds ratio and the rate ratio for one unit of
the column.

## Estimator

\\\hat\beta\\ solves the weighted estimating equations \$\$\sum\_{i \in
s} w_i x_i (y_i - \mu_i(\beta)) = 0,\$\$ the score equations of the
weighted log-likelihood kernels \$\$\ell(\beta) = -\tfrac12 \sum_i w_i
(y_i - \eta_i)^2, \quad \sum_i w_i \big(y_i \eta_i - \log(1 +
e^{\eta_i})\big), \quad \sum_i w_i (y_i \eta_i - e^{\eta_i})\$\$ for the
three families, \\\eta_i = x_i^\top \beta + o_i\\. For `"gaussian"` this
is weighted least squares, \\\hat\beta = (\sum_i w_i x_i x_i^\top)^{-1}
\sum_i w_i x_i y_i\\.

## Variance by linearisation

The variance is the sandwich \$\$\widehat V(\hat\beta) = A^{-1} B
A^{-1}, \qquad A = \sum\_{i \in s} w_i v_i x_i x_i^\top,\$\$ with \\v_i
= 1\\, \\\hat\mu_i (1 - \hat\mu_i)\\ or \\\hat\mu_i\\, and \\B\\ the
design variance of the total of the scores \\u_i = w_i x_i (y_i -
\hat\mu_i)\\: \$\$B = \sum_h (1 - f_h) \frac{n_h}{n_h - 1} \sum\_{j =
1}^{n_h} (U\_{hj} - \bar U_h)(U\_{hj} - \bar U_h)^\top, \qquad U\_{hj} =
\sum\_{i \in (h, j)} u_i,\$\$ \\\bar U_h\\ the mean of the \\n_h\\ unit
totals of stratum \\h\\ and \\f_h = n_h / N_h\\ with \\N_h\\ from `fpc`
(0 without: first-stage units drawn with replacement). This is the
estimator of Binder (1983) with the first-stage variance of
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md),
as in `survey::svyglm()` (Lumley 2004). No dispersion parameter enters:
the standard errors do not assume the variance function. Without
`strata` and `psu` it is the heteroskedasticity-robust variance with the
factor \\n / (n - 1)\\.

A stratum with one first-stage unit has no variance of its own:
`lonely = "fail"` refuses it; `"certainty"` gives it none (the unit
taken as sampled with certainty); `"adjust"` gives it \$\$(1 -
f_h)(U\_{h1} - \bar U)(U\_{h1} - \bar U)^\top, \qquad \bar U =
\frac{1}{\sum_h n_h} \sum_h \sum_j U\_{hj},\$\$ its total centred at the
mean of all the units' totals, a conservative choice. These are the
'survey' package's `survey.lonely.psu` options of the same names. Such
strata arise when the file is a subset of the sample (victims only,
say); with the whole file at hand, give the other rows a weight of 0
instead, which keeps every unit.

## Variance from replicate weights

With `rep`, the replicate weights of
[`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md),
or `type = "jkn"` and no `rep` (the stratified jackknife built from
`strata` and `psu`), the model is fitted again with each replicate,
\\\hat\beta_r\\, and \$\$\widehat V(\hat\beta) = c \sum_r s_r
(\hat\beta_r - \bar\beta) (\hat\beta_r - \bar\beta)^\top,\$\$ \\c\\,
\\s_r\\ and the centre \\\bar\beta\\ as in
[`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md),
whose arguments `type`, `mean` (12 for mean bootstrap weights of 12
samples each), `fay`, `scale`, `rscales`, `ctr`, `id` and `key` pass
through `...`. A replicate whose fit fails (no convergence, or a
singular \\A\\) is left out of the sum and of \\R\\, and counted in
`rdrop`.

## Intervals and tests

Each coefficient has \\t_k = \hat\beta_k / \mathrm{se}\_k\\,
\\\mathrm{se}\_k^2 = \widehat V\_{kk}\\, referred to Student's \\t\\ on
\\d\\ degrees of freedom for the null hypothesis \\B_k = 0\\, two-sided;
the interval is \\\hat\beta_k \pm t\_{1 - \alpha / 2, d}\\
\mathrm{se}\_k\\. \\d\\ is the first-stage units less the strata,
\\\sum_h n_h - H\\; with replicates the replicates used less 1 (units
less strata for the jackknife built here); or `df`. The reference
distribution is an approximation (the unit totals taken as normal). The
test of a term with \\q\\ coefficients \\\hat\beta_T\\ and null
hypothesis \\B_T = 0\\ is Wald's, with the adjustment for the degrees of
freedom of the design (Korn and Graubard 1990): \$\$W = \hat\beta_T^\top
\widehat V_T^{-1} \hat\beta_T, \qquad F = \frac{d - q + 1}{d\\ q} W \sim
F\_{q,\\ d - q + 1},\$\$ upper tail; `p` is `NA` when \\d \< q\\. For
\\q = 1\\, \\F = t_k^2\\ and the two tests agree.

## Algorithm

Newton's method on \\\ell\\ (Fisher scoring: the links are canonical):
from \\\beta^{(0)} = 0\\ (for `"poisson"` the intercept starts at
\\\log(\sum_i w_i y_i / \sum_i w_i e_i)\\), the step is \$\$\delta =
A(\beta)^{-1} \sum_i w_i x_i (y_i - \mu_i(\beta)),\$\$ halved until
\\\ell(\beta + \delta) \ge \ell(\beta) - 10^{-10} (\|\ell(\beta)\| +
1)\\ (or until \\\max_k \|\delta_k\| \< 10^{-14}\\). The fit has
converged when \$\$\max_k \|\beta_k^{\mathrm{new}} -
\beta_k^{\mathrm{old}}\| \le \mathtt{tol}\\ (1 + \max_k
\|\beta_k^{\mathrm{new}}\|).\$\$ \\A\\ is inverted by its Cholesky
factor and taken as singular when a pivot is at most \\10^{-10}\\ of its
diagonal entry. One iteration costs \\O(n p^2 + p^3)\\; a replicate fit
starts from \\\hat\beta\\. A logistic fit whose fitted probabilities
reach \\10^{-6}\\ of 0 or 1 without converging (separation: a predictor
splits the outcomes) is refused with its iteration count; any other fit
that has not converged after `maxit` iterations is returned as it
stands, with a warning and `conv = FALSE`.

## Assumptions

\\\hat\beta\\ is consistent for \\B\\ under the design as the number of
first-stage units grows, whether or not the mean model is right; to read
\\B\\ as the parameter of a model for the population, that model's mean
function must hold. The linearisation variance takes the first-stage
units as drawn independently within strata (with replacement, or with
`fpc` without replacement at the first stage only); later stages,
post-stratification and calibration of the weights are not accounted
for. With few first-stage units \\d\\ is small and the intervals are
wide for that reason.

## Edge cases

A weight of 0 leaves a respondent out of the fit and keeps its
first-stage unit in the variance and in \\d\\; so does `narm = TRUE` for
a row with a missing `y`, `x` or `expo` (counted in `nna`), which is the
estimate for the domain of complete rows. Without it missing values are
refused. `w`, `strata`, `psu`, `fpc` and `rep` must be complete. A
column of `x` that is 0 in every fitted row is dropped; a level of a
factor absent from the fitted rows has no coefficient. A first-stage
unit label is read within its stratum.

Errors: `y` not numeric, not 0 and 1 for `"binomial"`, or negative for
`"poisson"`; `x` not a data frame or numeric matrix with one row per
value; `w` not finite numbers from 0, or all 0; `expo` not positive, or
given with another family than `"poisson"`; columns of `x` that are
linearly dependent; fewer complete rows than coefficients; a stratum
with one first-stage unit under `lonely = "fail"`; `lonely` or `fpc`
with replicates; `fpc` not constant within a stratum or below the units
sampled; `rep` or its options as
[`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md)
refuses them; separation; `df` below 1; `level` outside 0 to 1.

## Relation to other software

The coefficients and the linearisation standard errors are those of
`survey::svyglm()` on
`svydesign(ids = ~psu, strata = ~strata, weights = ~w, fpc = ~fpc)` with
`family = gaussian()`,
[`quasibinomial()`](https://rdrr.io/r/stats/family.html) or
[`quasipoisson()`](https://rdrr.io/r/stats/family.html) (and
`offset(log(expo))`); with `rep`, those of `svyglm()` on the
`svrepdesign()` that
[`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md)
names. 'survey' refers \\t_k\\ to \\d - p + 1\\ degrees of freedom where
this function uses \\d\\, and its `regTermTest(method = "Wald")` reports
\\W / q\\ on \\(q, d - p + 1)\\ where this function reports the adjusted
\\F\\: `chi2` is the same \\W\\.

## References

Binder, D. A. (1983). On the variances of asymptotically normal
estimators from complex surveys. *International Statistical Review*,
51(3), 279-292. [doi:10.2307/1402588](https://doi.org/10.2307/1402588)

Lumley, T. (2004). Analysis of complex survey samples. *Journal of
Statistical Software*, 9(8), 1-19.
[doi:10.18637/jss.v009.i08](https://doi.org/10.18637/jss.v009.i08)

Korn, E. L. and Graubard, B. I. (1990). Simultaneous testing of
regression coefficients with complex survey data: use of Bonferroni t
statistics. *The American Statistician*, 44(4), 270-276.
[doi:10.1080/00031305.1990.10475737](https://doi.org/10.1080/00031305.1990.10475737)

## See also

[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
for means and totals under the same design,
[`svyrep()`](https://rootcoder007.github.io/crimlab/reference/svyrep.md)
for the replicate weights,
[`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md)
and
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
for samples without a design.

## Examples

``` r
set.seed(1)
n <- 240
d <- data.frame(region = rep(c("north", "south"), each = n / 2),
                block = rep(1:24, each = 10),
                age = round(runif(n, 18, 80)),
                sex = sample(c("f", "m"), n, TRUE),
                w = runif(n, 50, 150))
d$victim <- rbinom(n, 1, plogis(-0.5 - 0.02 * (d$age - 40)))
svyglr(d$victim, d[c("age", "sex")], d$w, d$region, d$block,
       fam = "binomial")
#> svyglr: binomial, 240 respondents, 22 degrees of freedom (taylor)
#>         term      est       se       t        p       lo        hi     or
#>  (Intercept)  0.46406 0.357049  1.2997 0.207153 -0.27641  1.204537 1.5905
#>          age -0.02154 0.006688 -3.2203 0.003939 -0.03541 -0.007667 0.9787
#>         sexm  0.03338 0.298216  0.1119 0.911879 -0.58508  0.651847 1.0339
#>  term q     chi2        f df2        p
#>   age 1 10.37052 10.37052  22 0.003939
#>   sex 1  0.01253  0.01253  22 0.911879
# the same by the stratified jackknife
svyglr(d$victim, d[c("age", "sex")], d$w, d$region, d$block,
       fam = "binomial", type = "jkn")$coef
#>                    term         est          se          t           p
#> (Intercept) (Intercept)  0.46406233 0.361851278  1.2824670 0.213027678
#> age                 age -0.02153610 0.006806814 -3.1639037 0.004498329
#> sexm               sexm  0.03338492 0.301439485  0.1107516 0.912817459
#>                      lo           hi        or
#> (Intercept) -0.28637129  1.214495950 1.5905221
#> age         -0.03565257 -0.007419635 0.9786941
#> sexm        -0.59176231  0.658532147 1.0339484
try(svyglr(d$victim, d["age"], d$w, d$region, d$region))
#> Error : svyglr: a stratum has one first-stage unit: its variance cannot be estimated.
```
