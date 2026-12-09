# The generalised ordered logit

An ordered outcome (a risk level, a charge's seriousness, a sentence
band) regressed on covariates without forcing each covariate to act the
same way at every cut of the scale. For an outcome with levels
`1, ..., M`, each threshold `j < M` has its own intercept and slopes,
`P(y > j) = F(a_j + x b_j)` with `F` the logistic distribution function
(Peterson and Harrell 1990; Williams 2006, the parameterisation of
'gologit2'); a covariate named in `par` keeps one slope for all the
thresholds, as in the proportional-odds model, so that `par = x` is that
model. O'Connell and Laniyonu (2025) fit Bayesian ordinal models whose
effects vary by threshold to the low, medium and high risk scores of
people in Canadian federal prisons, and find the disadvantage of Black
and Indigenous men in the offender security level larger at the
low-to-medium threshold than at the medium-to-high one; a
proportional-odds model would give a single effect for both. `gologt()`
fits these models by maximum likelihood (the cumulative one, or with
`fam = "acat"` the adjacent-category one), not their Bayesian model, so
its estimates are not expected to match theirs.

## Usage

``` r
gologt(
  data,
  y,
  x,
  par = NULL,
  lev = NULL,
  level = 0.95,
  maxit = 500,
  fam = c("cum", "acat")
)

# S3 method for class 'gologt'
print(x, ...)
```

## Arguments

- data:

  A data frame, one row per unit.

- y:

  The name of the ordered outcome column: an ordered factor or a factor
  (its levels in order), numbers (in increasing order) or text (with
  `lev`).

- x:

  The names of the covariate columns: numeric or logical, at least one.

- par:

  `NULL`, or the names of covariates in `x` held parallel (one slope for
  every threshold).

- lev:

  `NULL`, or the levels of the outcome from lowest to highest, each
  present in the data; needed for text.

- level:

  The confidence level of the Wald intervals: one number strictly
  between 0 and 1. Default `0.95`.

- maxit:

  The quasi-Newton steps: one whole number from 1 (default 500).

- fam:

  `"cum"`, the cumulative logit, or `"acat"`, the adjacent-category
  logit. Default `"cum"`.

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html).

## Value

An object of class `gologt`, a list: `coef`, one row per parameter
(`term`, `thr` the threshold, as `"low|med"`, or `"all"` for a parallel
slope; `est`, `se`, `z`, `p`, `lo`, `hi`); `wald`, one row per covariate
(`term`, `stat`, `df`, `p`; `NA` for a parallel one); `lr`, the test
against proportional odds (`stat`, `df`, `p`; `NA` when every slope is
parallel); `fit` (`loglik`, `aic`, `iter`, `conv`, 1 when converged);
`vcov`; `lev`; `n`; and, for `fam = "acat"` only, `fam`, `"acat"` (the
cumulative fit has no `fam` element).

## Details

The parameters are estimated by maximum likelihood (quasi-Newton steps
with the analytic gradient, in the compiled core), with standard errors
from the inverse of the Hessian. A free covariate's slopes may cross, so
that a category's fitted probability is negative for some `x`; the fit
refuses such points within the data. `wald` tests, for each free
covariate, that its slopes are equal at every threshold (the test
'gologit2' uses to choose the parallel ones), and `lr` is the
likelihood-ratio test of the fit against the proportional-odds model.

In symbols, with \\F(u) = 1 / (1 + e^{-u})\\ and \\\eta_j = \alpha_j +
x^\top \beta_j\\ for \\j = 1, \dots, M - 1\\, \$\$P(y = 1) = 1 -
F(\eta_1), \quad P(y = j) = F(\eta\_{j-1}) - F(\eta_j), \quad P(y = M) =
F(\eta\_{M-1}),\$\$ with \\\beta\_{jk} = \beta_k\\ for every \\j\\ when
covariate \\k\\ is in `par`. A positive slope raises the chance of being
above cut \\j\\; \\e^{\beta\_{jk}}\\ is the odds ratio for \\y \> j\\
per unit of covariate \\k\\. For a free covariate, the Wald statistic is
\$\$W = (R\hat\beta_k)^\top (R \hat V_k R^\top)^{-1} (R\hat\beta_k)\$\$
with \\\hat\beta_k\\ its \\M - 1\\ slopes, \\\hat V_k\\ their covariance
and \\R\\ the \\M - 2\\ successive differences, referred to
\\\chi^2\_{M-2}\\; the likelihood-ratio statistic is \\2(\ell -
\ell_0)\\, \\\ell_0\\ the log likelihood with every covariate parallel,
on \\(M - 2)\\ times the number of free covariates degrees of freedom.
Intervals are \\\hat\theta \pm z\_{(1 + c)/2}\\\mathrm{se}\\ at level
\\c\\, and `p` is two-sided from the normal; `aic` is \\-2\ell + 2q\\,
\\q\\ the number of parameters.

With `fam = "acat"` the model is the adjacent-category logit instead
(Agresti 2010): each pair of neighbouring levels has its own log odds,
\$\$\log\frac{P(y = j + 1)}{P(y = j)} = \alpha_j + x^\top\beta_j, \quad
j = 1, \dots, M - 1,\$\$ so that, with \\S_1 = 0\\ and \\S_m = \sum\_{j
\< m} (\alpha_j + x^\top\beta_j)\\, \\P(y = m) = e^{S_m} / \sum_l
e^{S_l}\\. Here \\e^{\beta\_{jk}}\\ is the odds ratio of level \\j + 1\\
against level \\j\\ per unit of covariate \\k\\, and \\-\alpha_j\\ is
the threshold \\\tau_j\\ of the form \\x^\top\beta_j - \tau_j\\. The
probabilities are positive for every \\x\\, so slopes that differ by
threshold never cross, and the likelihood is concave; with every slope
free the model is the baseline-category (multinomial) logit
reparameterised, its coefficients of level \\m\\ the sums of the
\\\alpha_j\\ and \\\beta_j\\ below it. `par` holds a slope equal across
the pairs, `wald` and `lr` test the same equality, and the covariance is
the inverse of the analytic Hessian. The two families are different
models: their coefficients are on different scales and are not to be
compared with each other. Use `"acat"` when a study reports
adjacent-category effects, as the figures of O'Connell and Laniyonu
(2025) appear to, or when a free cumulative fit crosses.
[`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md)
fits the same adjacent-category model, with the same estimates and
standard errors.

A slope that differs between cuts describes the data; it does not by
itself show that a tool treats people unfairly, and a difference by
group may reflect variables the model leaves out.

Errors: fewer than three levels, or a level of `lev` absent; columns
missing or not numeric or logical; `par` not among `x`; `level` not
strictly between 0 and 1; fitted probabilities that are negative at
points of the data (crossing slopes).

## Setting and notation

Rows \\i = 1, \dots, n\\ with outcome \\y_i \in \\1, \dots, M\\\\ (the
levels of `lev`, lowest first) and covariates \\x_i \in \mathbb{R}^p\\
(`x`); thresholds \\j = 1, \dots, M - 1\\ with intercepts \\\alpha_j\\
and slopes \\\beta_j\\; \\\ell\\ the log likelihood \\\sum_i \log P(y =
y_i \mid x_i)\\, \\\hat V\\ the inverse of the Hessian of \\-\ell\\ at
the estimate, \\q\\ the parameters.

## Assumptions

Independent rows; the logistic link with the stated pattern of free and
parallel slopes; the standard errors and tests are large-sample (Wald
and likelihood ratio), poor with sparse outcome levels. Under `"cum"`
with free slopes the model is valid only where the fitted probabilities
are positive, which is checked at the data and nowhere else.

## References

Peterson, B. and Harrell, F. E. (1990). Partial proportional odds models
for ordinal response variables. *Journal of the Royal Statistical
Society Series C*, 39(2), 205-217.
[doi:10.2307/2347760](https://doi.org/10.2307/2347760)

Williams, R. (2006). Generalized ordered logit/partial proportional odds
models for ordinal dependent variables. *The Stata Journal*, 6(1),
58-82.
[doi:10.1177/1536867X0600600104](https://doi.org/10.1177/1536867X0600600104)

O'Connell, S. and Laniyonu, A. (2025). Race, gender, and risk
assessments in Canadian federal prison. *Race and Justice*, 15(3),
428-453.
[doi:10.1177/21533687231153993](https://doi.org/10.1177/21533687231153993)

Agresti, A. (2010). *Analysis of Ordinal Categorical Data*, 2nd ed.
Wiley.
[doi:10.1002/9780470594001](https://doi.org/10.1002/9780470594001)

## See also

[`gocoef()`](https://rootcoder007.github.io/crimlab/reference/gocoef.md)
for the slopes by threshold.

## Examples

``` r
set.seed(7)
n <- 400
d <- data.frame(race = rbinom(n, 1, 0.4), age = rnorm(n))
e1 <- 0.5 + 0.8 * d$race - 0.5 * d$age
e2 <- -1 + 0.1 * d$race - 0.5 * d$age
u <- runif(n)
d$risk <- factor(1 + (u < plogis(e1)) + (u < plogis(e2)), 1:3,
                 c("low", "med", "high"))
r <- gologt(d, "risk", c("race", "age"), par = "age")
r
#> gologt: generalised ordered logit, 400 rows, 3 levels; log-likelihood -414.564
#>         term      thr        est         se          z            p         lo
#>  (Intercept)  low|med  0.5549532 0.14198273  3.9085965 9.283386e-05  0.2766722
#>  (Intercept) med|high -0.8280252 0.14776492 -5.6036654 2.098656e-08 -1.1176391
#>         race  low|med  0.5972906 0.22943154  2.6033498 9.231770e-03  0.1476130
#>         race med|high -0.1312268 0.22560745 -0.5816599 5.607958e-01 -0.5734093
#>          age      all -0.5709891 0.09757872 -5.8515741 4.869423e-09 -0.7622399
#>          hi
#>   0.8332342
#>  -0.5384113
#>   1.0469681
#>   0.3109557
#>  -0.3797383
#> against proportional odds: LR 8.875 on 1 df, p 0.00289
# the adjacent-category logit
gologt(d, "risk", c("race", "age"), par = "age", fam = "acat")
#> gologt: adjacent-category logit, 400 rows, 3 levels; log-likelihood -414.947
#>         term      thr         est         se          z            p         lo
#>  (Intercept)  low|med -0.12942236 0.16488748 -0.7849132 4.325045e-01 -0.4525959
#>  (Intercept) med|high -0.06542326 0.17244880 -0.3793779 7.044073e-01 -0.4034167
#>         race  low|med  0.80885938 0.25234561  3.2053633 1.348921e-03  0.3142711
#>         race med|high -0.43667192 0.24866643 -1.7560550 7.907902e-02 -0.9240492
#>          age      all -0.39311021 0.07020423 -5.5995229 2.149426e-08 -0.5307080
#>           hi
#>   0.19375117
#>   0.27257017
#>   1.30344770
#>   0.05070532
#>  -0.25551244
#> against parallel slopes: LR 8.857 on 1 df, p 0.00292
try(gologt(d, "risk", "race", fam = "probit"))
#> Error : gologt: `fam` must be one of "cum", "acat", not "probit".
```
