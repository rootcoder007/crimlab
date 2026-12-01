# Cox proportional-hazards regression

How the hazard of an event (a first arrest, a reconviction, the end of a
placement, the disposition of a case) differs with covariates, with no
assumption about the shape of the hazard over time (Cox 1972).
`coxphr()` maximises the partial likelihood with Efron's or Breslow's
treatment of tied event times, within strata when asked, for durations
or for `(start, time]` intervals (left truncation, covariates that
change over time), with weights, and returns the coefficients and hazard
ratios with their intervals, the likelihood-ratio, score and Wald tests,
a variance robust to clustering, the baseline cumulative hazard,
absolute risks by given times, Schoenfeld residuals with the test of
proportional hazards of Grambsch and Therneau (1994), and Harrell's
concordance. With `coef` (and `base`) nothing is estimated: a published
model is applied to the data as it stands, which is the external
validation of a risk tool such as OxRec (Fazel et al. 2016).

## Usage

``` r
coxphr(
  time,
  event,
  x,
  strata = NULL,
  clus = NULL,
  ties = c("efron", "breslow"),
  start = NULL,
  w = NULL,
  at = NULL,
  newx = NULL,
  coef = NULL,
  base = NULL,
  level = 0.95,
  maxit = 30,
  tol = 1e-12
)
```

## Arguments

- time:

  The time to the event or to the end of observation: finite numbers
  from 0, none missing.

- event:

  1 (or `TRUE`) where the time is an event and 0 (or `FALSE`) where it
  is censored; at least one event.

- x:

  The covariates: a data frame or list of columns, a numeric matrix, or
  one vector, one row per time. Factor, text and logical columns enter
  as indicators of each level but the first (a factor's levels in their
  order, text sorted in the C locale).

- strata:

  `NULL` (one stratum) or the stratum of each row: labels. Each stratum
  has its own baseline hazard.

- clus:

  `NULL` (no clusters: `var` is `nvar`) or the cluster of each row:
  labels, at least two clusters.

- ties:

  `"efron"` (the default) or `"breslow"`.

- start:

  `NULL` (every row at risk from minus infinity), or the time at which
  each row comes under observation: numbers below `time`. The row is at
  risk on `(start, time]`.

- w:

  `NULL` (weight 1) or the weight of each row: positive numbers,
  frequencies without `clus` and sampling weights with it.

- at:

  `NULL` (no absolute risks: `risk` is `NULL`) or the times by which
  `risk` gives the absolute risk: finite numbers from 0.

- newx:

  `NULL` (the rows of the data) or the covariates of the rows `risk` is
  for, in the form of `x` with the same column names; a text column
  needs only the levels it holds.

- coef:

  `NULL` (estimate), or coefficients to apply as given: finite numbers
  named by term, as `coef$term` of a fit names them.

- base:

  With `coef`, `NULL` (Breslow's estimator at `coef` in these data) or
  the baseline cumulative hazard at covariates 0 to use for `risk`: a
  data frame with the columns `time` and `haz` (and `strata`), as `base`
  of a fit.

- level:

  The confidence level of the intervals: one number strictly between 0
  and 1. Default `0.95`.

- maxit:

  The most Newton-Raphson iterations: a whole number from

  1.  Default `30`.

- tol:

  The relative change of the log-likelihood that ends the iterations:
  one positive number. Default `1e-12`.

## Value

An object of class `coxphr`, a list: `coef`, one row per coefficient
(`term`, `est`, `se`, `z`, `p`, `hr`, `lo`, `hi`, the last three the
hazard ratio and its interval); `loglik`, a named vector (`null`,
`fit`); `test`, the tests that every coefficient is 0 (`test`: `"lr"`,
`"score"`, `"wald"`; `stat`, `df`, `p`); `conc`, a named vector (`c`,
`se`, and the weighted numbers of pairs `con`, `dis`, `tie`); `zph`, the
test of proportional hazards (`term`, `chisq`, `df`, `p`; the last row
`GLOBAL`); `base`, one row per stratum and event time (`strata`, `time`,
`nrisk`, the rows at risk, `nevent`, `haz`, the cumulative hazard at
covariates 0, and `surv`); `sch`, one row per event in order of stratum
and time (`strata`, `time`, then a column per coefficient); `var` and
`nvar`, the variance matrices (the same without `clus`); `lp`, \\(x_i -
\bar x)^\top \hat\beta\\ for each row; `means`, the column means \\\bar
x\\; `risk`, `NULL` without `at`, otherwise one row per stratum, row and
time (`strata`, `row`, `time`, `lp`, here \\x^\top \hat\beta\\, and
`risk`); `n`, `nevent`, `ncl` (0 without `clus`), `iter`, `conv` (1 when
converged, `NA` with `coef`), `frozen` (`TRUE` with `coef`), `ties` and
`level`.

## Setting and notation

Row \\i = 1, \dots, n\\ is under observation on the interval \\(s_i,
t_i\]\\ (`start`, minus infinity when not given, and `time`), ends in an
event when \\\delta_i = 1\\ (`event`) and is censored otherwise, has the
covariate vector \\x_i \in R^p\\ (the columns of the design made from
`x`), the weight \\w_i \> 0\\ (`w`, 1 when not given), the stratum
\\h_i\\ and the cluster \\c_i\\. The times, covariates, strata and
weights are taken as fixed; the events are random. The model is the
hazard \$\$\lambda(t \mid x_i) = \lambda\_{0 h_i}(t) \exp(x_i^\top
\beta),\$\$ with an unspecified baseline hazard \\\lambda\_{0h}\\ in
each stratum; the estimand is \\\beta\\, and \\\exp(\beta_k)\\ is the
ratio of the hazards of two rows of one stratum that differ by one unit
in covariate \\k\\ alone. A factor, text or logical column of `x` enters
as indicators of each level but the first (reference) level, named by
the column followed by the level.

Within a stratum let \\t\_{(1)} \< t\_{(2)} \< \dots\\ be the distinct
event times, \\D_j\\ the \\d_j\\ rows with an event at \\t\_{(j)}\\,
\\R_j = \\i : s_i \< t\_{(j)} \le t_i\\\\ the risk set, \\r_i =
\exp(x_i^\top \beta)\\, \\\bar w_j = \sum\_{i \in D_j} w_i / d_j\\, and
for \\q = 0, 1, 2\\ \$\$S^{(q)}\_j = \sum\_{i \in R_j} w_i r_i
x_i^{\otimes q}, \qquad T^{(q)}\_j = \sum\_{i \in D_j} w_i r_i
x_i^{\otimes q},\$\$ where \\x^{\otimes 0} = 1\\, \\x^{\otimes 1} = x\\
and \\x^{\otimes 2} = x x^\top\\. A tied time is taken in steps \\k = 0,
\dots, K_j - 1\\: with Efron's ties \\K_j = d_j\\, \\f\_{jk} = k / d_j\\
and step weight \\\omega_j = \bar w_j\\; with Breslow's one step, \\K_j
= 1\\, \\f\_{j0} = 0\\ and \\\omega_j = d_j \bar w_j\\. For each step
\$\$\phi\_{jk} = S^{(0)}\_j - f\_{jk} T^{(0)}\_j, \quad m\_{jk} =
\frac{S^{(1)}\_j - f\_{jk} T^{(1)}\_j}{\phi\_{jk}}, \quad V\_{jk} =
\frac{S^{(2)}\_j - f\_{jk} T^{(2)}\_j}{\phi\_{jk}} - m\_{jk}
m\_{jk}^\top.\$\$

## Estimator

\\\hat\beta\\ maximises the log partial likelihood, summed over the
strata and their event times, \$\$\ell(\beta) = \sum_j \Big\[\sum\_{i
\in D_j} w_i x_i^\top \beta - \omega_j \sum\_{k=0}^{K_j - 1} \log
\phi\_{jk}\Big\]\$\$ (Efron 1977; Breslow 1974, for whose ties the
bracket is \\\sum\_{i \in D_j} w_i x_i^\top \beta - d_j \bar w_j \log
S^{(0)}\_j\\). The two agree when no two events of a stratum share a
time. The exact (discrete) partial likelihood for ties is not offered.
The score and the observed information are \$\$U(\beta) = \sum_j
\Big\[\sum\_{i \in D_j} w_i x_i - \omega_j \sum_k m\_{jk}\Big\], \qquad
I(\beta) = \sum_j \omega_j \sum_k V\_{jk}.\$\$

## Variance and intervals

`nvar` is \\I(\hat\beta)^{-1}\\, the model-based variance. With `clus`,
`var` is the grouped sandwich of Lin and Wei (1989): with the score
residual of row \\i\\ \$\$L_i = \delta_i (x_i - \bar m\_{j(i)}) - r_i
\sum\_{j : s_i \< t\_{(j)} \le t_i} \sum_k a\_{ijk}
\frac{\omega_j}{\phi\_{jk}} (x_i - m\_{jk}),\$\$ where \\j(i)\\ is the
event time of row \\i\\, \\\bar m_j\\ the mean of the \\m\_{jk}\\ over
\\k\\, and \\a\_{ijk} = 1 - f\_{jk}\\ for \\i \in D_j\\ and 1 otherwise
(so that \\\sum_i w_i L_i = U\\), \$\$\widehat{\mathrm{var}}(\hat\beta)
= \sum_c D_c^\top D_c, \qquad D_c = \Big(\sum\_{i : c_i = c} w_i
L_i^\top\Big) I(\hat\beta)^{-1},\$\$ with no small-sample factor.
Without `clus`, `var` is `nvar`. The standard errors are the square
roots of the diagonal of `var`, `z` is \\\hat\beta_k / \mathrm{se}\_k\\
with a two-sided normal p-value, and the interval of the hazard ratio is
\\\exp(\hat\beta_k \pm z\_{(1 + level)/2}\\ \mathrm{se}\_k)\\.

Weights. `w` multiplies each row's contribution, as
`survival::coxph(weights = )` does. Alone, the weights are taken as
frequencies: a row of weight 3 stands for three identical records (a
count of placements), and `nvar` is the variance the repeated rows would
give (exactly so with Breslow's ties; with Efron's, the ties among the
copies of one row are not multiplied). For sampling weights give `clus`
as well (the sampled unit, or `seq_along(time)`): the sandwich then
treats the weights as sampling weights, as `coxph(robust = TRUE)` does.
Give the person as `clus` when one person has several rows.

## Tests

That every coefficient is 0: the likelihood-ratio statistic
\\2\\\ell(\hat\beta) - \ell(0)\\\\, the score statistic \\U(0)^\top
I(0)^{-1} U(0)\\ and the Wald statistic \\\hat\beta^\top
\widehat{\mathrm{var}}^{-1} \hat\beta\\, each referred to the chi-square
distribution on \\p\\ degrees of freedom (asymptotic). Only the Wald
test uses `var`; the other two do not allow for clustering or sampling
weights.

Proportional hazards: with \\\hat S\_{KM}\\ the Kaplan-Meier estimate
from all rows (unweighted, strata ignored, risk sets by
`(start, time]`), \\g(t) = 1 - \hat S\_{KM}(t-)\\ less its mean over the
events, the Schoenfeld residual of an event \\s_i = x_i - \bar
m\_{j(i)}\\, and \$\$u = \sum\_{i : \delta_i = 1} w_i\\ g(t_i)\\ s_i,
\qquad M = \begin{pmatrix} \sum g^0 V & \sum g^1 V \\ \sum g^1 V & \sum
g^2 V \end{pmatrix}, \quad \sum g^q V = \sum_j g(t\_{(j)})^q\\ \omega_j
\sum_k V\_{jk},\$\$ the statistic of coefficient \\k\\ is \\u_k^2\\
times the last diagonal element of the inverse of \\M\\ restricted to
the \\p\\ coefficients and row \\p + k\\, on 1 degree of freedom, and
the `GLOBAL` statistic is \\u^\top (M^{-1})\_{22}\\ u\\ on \\p\\,
\\(M^{-1})\_{22}\\ the lower right block: the score test of adding \\x\\
g(t)\\ to the model (Grambsch and Therneau 1994), asymptotically
chi-square. A small p-value says the coefficient changes with time; the
residuals in `sch`, smoothed against time, show how.

## Baseline hazard and absolute risk

The baseline cumulative hazard of a stratum, at covariates 0, is
Breslow's estimator with the denominators of the likelihood, \$\$\hat
H\_{0h}(t) = \sum\_{t\_{(j)} \le t} \sum_k
\frac{\omega_j}{\phi\_{jk}(\hat\beta)},\$\$ which with Breslow's ties is
\\\sum\_{t\_{(j)} \le t} \sum\_{i \in D_j} w_i / S^{(0)}\_j\\. `base`
gives it at each event time with `surv`, \\\exp(-\hat H\_{0h})\\. With
`at`, `risk` gives the probability of an event by each time of `at` for
covariates \\x\\, \$\$\hat\pi(t \mid x) = 1 - \exp\\-\hat H\_{0h}(t)
\exp(x^\top \hat\beta)\\,\$\$ for the rows of `newx` in every stratum,
or without `newx` for the rows of the data in their own strata (\\\hat
H\_{0h}(t)\\ is 0 before the first event time and constant after the
last). No standard error is given for the curve or the risks. The
baseline at covariates 0 can be far from the data (an age of 0); it is
the form in which published tools state it.

With `coef`, \\\beta\\ is taken as given: no iteration, no standard
errors, no tests (`test` and `zph` are `NULL`); `loglik`, `conc`, `sch`
and `lp` are computed at it, and `base` is Breslow's estimator at it in
these data (a recalibrated baseline) unless `base` is given too, in
which case the risks use the baseline given.
`rskval(risk, time = , event = , at = )` then measures the calibration
and discrimination of the published tool at the horizon.

## Concordance

A pair is comparable when one row has an event at \\t\\ and the other is
in the same stratum, under observation at \\t\\, and has a later time or
the same time without an event. It is concordant when the row with the
event has the higher \\x^\top \hat\beta\\, discordant when lower, tied
when equal; a pair counts \\w_i w_j\\. With the totals `con`, `dis` and
`tie`, \\N\\ their sum and \\c_i, d_i, e_i\\ the weights of the rows
that row \\i\\ is concordant, discordant and tied with, \$\$C =
\frac{\mathrm{con} + \mathrm{tie} / 2}{N}, \qquad \mathrm{se}(C) =
\frac12 \Big(\sum_i U_i^2\Big)^{1/2}, \quad U_i = \frac{w_i}{N}
\Big\\(c_i - d_i) - \frac{\mathrm{con} - \mathrm{dis}}{N} (c_i + d_i +
e_i)\Big\\,\$\$ the infinitesimal jackknife of Somers' d (the \\U_i\\
are summed within clusters first when `clus` is given), in which each
row or cluster is one unit whatever its weight (Harrell et al. 1982 for
\\C\\).

## Algorithm

Newton-Raphson from \\\beta = 0\\ on covariates centred at their means
(the likelihood does not depend on the centring): \\\beta \leftarrow
\beta + I(\beta)^{-1} U(\beta)\\, the step halved, up to 30 times, while
the likelihood is not finite or falls. The iterations end when
\\\|\ell\_{new} - \ell\_{old}\| \le tol \cdot \max(\|\ell\_{new}\|, 1)\\
(`conv` 1), after `maxit` steps, or when \\I\\ stops being positive
definite (`conv` 0, with a warning). Risk-set sums come from cumulative
sums over the rows sorted by time, so one iteration costs of the order
of \\(n + E) p^2\\ operations after a sort, \\E\\ the number of tie
steps (the events with Efron's ties, the event times with Breslow's).
The concordance takes of the order of \\n \log n\\ operations by a
binary indexed tree over the ranks of the linear predictor, and of the
order of the events times the rows when `start` is given.

When a covariate orders the events perfectly the likelihood has no
maximum: a coefficient runs to plus or minus infinity while the
likelihood converges (monotone likelihood). This is reported, with the
terms and `conv` 0, when after convergence the next Newton step of a
coefficient still exceeds both `tol` and \\\sqrt{tol}\\ times its size,
or when the iterations run out with a coefficient beyond 10 standard
deviations of its covariate. The coefficient reported is where the
iterations stopped; its Wald test and interval mean nothing, the
likelihood-ratio test still does.

## Assumptions

The estimates are consistent for \\\beta\\ when the hazards are
proportional as modelled (the test above), the log hazard is linear in
the columns given, and censoring and late entry are unrelated to the
event given the covariates and stratum. When hazards are not
proportional \\\exp(\hat\beta)\\ is an average ratio that depends on the
censoring pattern. A hazard ratio describes an association in these data
given the covariates in the model; recorded events (arrests,
convictions) are events of recording. With competing events, censoring
the other causes gives cause-specific hazards, and one minus `surv` is
then not a probability of the event: see
[`cmprk()`](https://rootcoder007.github.io/crimlab/reference/cmprk.md).

## Edge cases

Missing values are refused in every argument. `time` 0 is allowed. No
event, a constant column, or a column that is a linear combination of
earlier ones (within strata) is refused, naming the column. One event,
or separation, gives the monotone-likelihood warning. A stratum without
events adds nothing. Text levels are sorted in the C locale; a factor
keeps the order of its levels.

## Relation to other software

The fit is that of
`survival::coxph(Surv(start, time, event) ~ x + strata(), weights, ties, cluster)`:
coefficients, `nvar` (`naive.var`), `var`, the log-likelihoods and the
score test. `zph` is
`survival::cox.zph(fit, transform = "km", terms = FALSE)`, `conc` is
`survival::concordance(fit)`, `sch` is `residuals(fit, "schoenfeld")`,
and `base` is `survival::basehaz(fit, centered = FALSE)`. `coxph` stops
at a relative change of 1e-9, `coxphr()` at `tol` = 1e-12, so the last
digits differ.

## References

Cox, D. R. (1972). Regression models and life-tables. *Journal of the
Royal Statistical Society, Series B*, 34(2), 187-202.
[doi:10.1111/j.2517-6161.1972.tb00899.x](https://doi.org/10.1111/j.2517-6161.1972.tb00899.x)

Breslow, N. (1974). Covariance analysis of censored survival data.
*Biometrics*, 30(1), 89-99.
[doi:10.2307/2529620](https://doi.org/10.2307/2529620)

Efron, B. (1977). The efficiency of Cox's likelihood function for
censored data. *Journal of the American Statistical Association*,
72(359), 557-565.
[doi:10.1080/01621459.1977.10480613](https://doi.org/10.1080/01621459.1977.10480613)

Harrell, F. E., Califf, R. M., Pryor, D. B., Lee, K. L. and Rosati, R.
A. (1982). Evaluating the yield of medical tests. *JAMA*, 247(18),
2543-2546.
[doi:10.1001/jama.1982.03320430047030](https://doi.org/10.1001/jama.1982.03320430047030)

Lin, D. Y. and Wei, L. J. (1989). The robust inference for the Cox
proportional hazards model. *Journal of the American Statistical
Association*, 84(408), 1074-1078.
[doi:10.1080/01621459.1989.10478874](https://doi.org/10.1080/01621459.1989.10478874)

Grambsch, P. M. and Therneau, T. M. (1994). Proportional hazards tests
and diagnostics based on weighted residuals. *Biometrika*, 81(3),
515-526.
[doi:10.1093/biomet/81.3.515](https://doi.org/10.1093/biomet/81.3.515)

Therneau, T. M. and Grambsch, P. M. (2000). *Modeling Survival Data:
Extending the Cox Model*. Springer, New York.
[doi:10.1007/978-1-4757-3294-8](https://doi.org/10.1007/978-1-4757-3294-8)

Fazel, S., Chang, Z., Fanshawe, T., Langstrom, N., Lichtenstein, P.,
Larsson, H. and Mallett, S. (2016). Prediction of violent reoffending on
release from prison: derivation and external validation of a scalable
tool. *The Lancet Psychiatry*, 3(6), 535-543.
[doi:10.1016/S2215-0366(16)00103-6](https://doi.org/10.1016/S2215-0366%2816%2900103-6)

## See also

[`kmrec()`](https://rootcoder007.github.io/crimlab/reference/kmrec.md)
for Kaplan-Meier curves and the log-rank test,
[`spcure()`](https://rootcoder007.github.io/crimlab/reference/spcure.md)
for a split-population model,
[`cmprk()`](https://rootcoder007.github.io/crimlab/reference/cmprk.md)
for competing events,
[`rskval()`](https://rootcoder007.github.io/crimlab/reference/rskval.md)
to validate predicted risks.

## Examples

``` r
set.seed(4)
n <- 200
prior <- rbinom(n, 1, 0.4)
age <- round(runif(n, 18, 50))
tt <- rexp(n, 0.01 * exp(0.7 * prior - 0.03 * (age - 30)))
cens <- runif(n, 50, 400)
d <- data.frame(prior, age)
r <- coxphr(pmin(tt, cens), tt <= cens, d)
r
#> coxphr: 200 rows, 172 events; efron ties
#>   term         est          se         z            p        hr        lo
#>  prior  0.50923951 0.158450325  3.213875 0.0013095675 1.6640252 1.2197947
#>    age -0.02898538 0.008487069 -3.415241 0.0006372568 0.9714307 0.9554052
#>         hi
#>  2.2700377
#>  0.9877249
#> log-likelihood -762.1275; likelihood-ratio chi-square 24.14475 on 2 df, p 5.715243e-06
#> concordance 0.6123231 (se 0.02431709); proportional hazards, global p 0.8933276
r$zph
#>     term       chisq df         p
#> 1  prior 0.006519646  1 0.9356453
#> 2    age 0.224515029  1 0.6356210
#> 3 GLOBAL 0.225603797  2 0.8933276
# the risk of an event within 100 and 200 days, 25 years old, a prior
coxphr(pmin(tt, cens), tt <= cens, d, at = c(100, 200),
       newx = data.frame(prior = 1, age = 25))$risk
#>   strata row time        lp      risk
#> 1    all   1  100 -0.215395 0.8885675
#> 2    all   1  200 -0.215395 0.9833033
# a published model applied as it stands: no refit
f <- coxphr(pmin(tt, cens), tt <= cens, d,
            coef = c(prior = 0.7, age = -0.03), at = 200)
f$conc
#>            c           se          con          dis          tie 
#> 6.117910e-01 2.424485e-02 1.135800e+04 7.156000e+03 2.800000e+02 
head(f$risk)
#>   strata row time    lp      risk
#> 1    all   1  200 -1.26 0.7486539
#> 2    all   2  200 -1.29 0.7381837
#> 3    all   3  200 -0.99 0.8361759
#> 4    all   4  200 -0.90 0.8618368
#> 5    all   5  200 -0.20 0.9814235
#> 6    all   6  200 -0.60 0.9308725
try(coxphr(c(1, 2, 3), c(0, 0, 0), c(1, 2, 3)))
#> Error : coxphr: `event` has no events: every time is censored.
```
