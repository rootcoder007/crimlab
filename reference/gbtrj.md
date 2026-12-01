# Group-based trajectory model

Finds a few groups of people who follow a similar course over age or
time, and the polynomial course of each: the group-based trajectory
model (Nagin and Land 1993; Nagin 1999, 2005), a finite mixture in which
person \\i\\ belongs to group \\j\\ with probability \\\pi_j\\ and,
within the group, the outcomes at the periods \\t\\ are independent with
a mean that is a polynomial of degree `deg` in time, \$\$\eta\_{jt} =
\beta\_{j0} + \beta\_{j1} x_t + \dots + \beta\_{j,deg} x_t^{deg},\$\$
with \\x_t = (t - c) / s\\ the period centred on the middle of the range
of times and scaled by half its width (so \\x\\ runs from -1 to 1;
`center` and `scale` are returned). The person's likelihood is \\\sum_j
\pi_j \prod_t f(y\_{it} \| \eta\_{jt})\\, with \\f\\: `"poisson"`,
counts with mean \\e^{\eta}\\; `"zip"`, the same with a share
\\\omega_j\\ of structural zeros in each group, \\\omega_j = 1 / (1 +
e^{-\gamma_j})\\ (Jones, Nagin and Roeder 2001 give one zero-inflation
parameter per group); `"logit"`, 0 and 1 with probability \\1 / (1 +
e^{-\eta})\\; `"cnorm"`, a normal with mean \\\eta\\ and one standard
deviation \\\sigma\\ for all groups, censored below `lo` and above `hi`.
Periods with `y` missing are left out of the person's product, so people
may be seen in different periods.

## Usage

``` r
gbtrj(
  d,
  id,
  y,
  time = "time",
  k = 2,
  deg = 2,
  model = c("poisson", "zip", "logit", "cnorm"),
  lo = NULL,
  hi = NULL,
  starts = 1,
  maxit = 500,
  tol = 1e-10
)
```

## Arguments

- d:

  The person-period table: a data frame.

- id:

  The name of the column that identifies a person.

- y:

  The name of the column of offences in the period: counts from 0, or 0
  and 1; `NA` for a period not observed.

- time:

  The name of the column of periods (years or ages): numbers. Default
  `"time"`.

- k:

  The number of groups: a whole number from 1 to 10, 2 by default.

- deg:

  The degree of the polynomials: a whole number from 0 to 5, 2 by
  default.

- model:

  `"poisson"` (the default), `"zip"`, `"logit"` or `"cnorm"`.

- lo, hi:

  For `"cnorm"`, the censoring points: `NULL` for the smallest and the
  largest `y`.

- starts:

  The number of starts: a whole number from 1 to 5, 1 by default.

- maxit:

  The most iterations of each start: 500 by default.

- tol:

  The relative change of the log-likelihood that ends the iterations:
  `1e-10` by default.

## Value

An object of class `gbtrj`, a list: `groups` (`group`, `share`, `se`,
`n` assigned, `avepp`, `occ`); `coef` (`group`, `term`: `b0` to
`b<deg>`, `gamma` for `"zip"`, `logsigma` for `"cnorm"`; `est`, `se`,
`z`, `p`); `post`, one row per person with an observed period (`id`,
`p1` to `p<k>`, `group`); `fit`, one row per period and group (`time`,
`group`, `fit` the expected outcome: \\e^\eta\\, \\(1 - \omega)
e^\eta\\, the probability, or \\\eta\\ for `"cnorm"`; `obs`, the mean
outcome of those assigned to the group, `NA` where none is observed);
`stat`, a named vector (`loglik`, `npar`, `n` persons, `nobs` periods
observed, `bic`, `aic`, `entropy`, `iter`, `conv` 1 when converged,
`start`); `model`, `center` and `scale`.

## Details

The fit is the EM algorithm, made deterministic. Start: people are
ranked by their mean outcome and cut into `k` groups at the fractions
\\(j / k)^a\\ of the ranking, \\a\\ = 1 for the first start and 2/3,
3/2, 1/2 and 2 for the further ones (`starts`, at most 5); each group's
intercept starts at the link of its mean, the other coefficients at 0,
\\\gamma_j\\ at -2 and \\\log \sigma\\ at the log of the standard
deviation of `y`. Each iteration sets \\\pi_j\\ to the mean posterior
probability of the group, takes one Newton step on each group's weighted
log-likelihood (halved until it does not fall), then for `"cnorm"` one
on \\\log \sigma\\, and computes the posterior probabilities (E-step).
For `"zip"`, whose log-likelihood is not concave in \\\beta_j\\ and
\\\gamma_j\\ together, a Hessian \\H\\ that is not negative definite is
shifted to \\H - cI\\, with \\c\\ the first of \\10^{-4}\\, \\10^{-3}\\,
... times its largest absolute diagonal element (at least 1) that makes
it so, and the step goes uphill. It stops when the log-likelihood
changes by at most `tol` times its size (`conv` 1), or after `maxit`
iterations (`conv` 0, with a warning: the result is then the last
iterate, not a maximum, to be fitted again with a larger `maxit` or
other `starts`); `conv` is also 0, with a warning, when it stops because
no step was taken although one promised a gain above `tol`. A parameter
whose variance from the information matrix is not positive, as happens
away from a maximum, has `NA` for its standard error, `z` and `p`, never
0. The start with the largest log-likelihood is kept. Standard errors
are from the observed information, the Hessian of the log-likelihood by
central differences of its gradient (the gradient by the identity of
Louis 1982, the posterior mean of the complete-data score); the shares'
by the delta method from the multinomial logits.

To choose `k`, compare `bic` (\\-2 \log L + p \log N\\, \\N\\ persons,
smaller is better; Nagin 2005 writes it as \\\log L - p \log(N) / 2\\,
larger is better: the same order) and `aic` across fits. For each group
`avepp` is the average posterior probability of those assigned to it and
`occ` the odds of correct classification, \\(avepp / (1 - avepp)) / (\pi
/ (1 - \pi))\\; Nagin (2005, chapter 5) asks for an average posterior
probability of at least 0.7 and odds of at least 5 (as do Nagin and
Odgers 2010). `entropy` is the relative entropy \\1 - \sum_i \sum_j
-\tau\_{ij} \log \tau\_{ij} / (N \log k)\\, 1 for a clean separation
(Ramaswamy, DeSarbo, Reibstein and Robinson 1993).

**Notation.** Persons \\i = 1, \dots, N\\ with observed periods \\t\\,
outcomes \\y\_{it}\\, groups \\j = 1, \dots, k\\ with shares \\\pi_j\\
(multinomial logits against group 1), coefficients \\\beta_j\\,
\\\gamma_j\\ (`"zip"`) and \\\log\sigma\\ (`"cnorm"`); the posterior
\$\$\tau\_{ij} = \frac{\pi_j \prod_t f(y\_{it} \mid \eta\_{jt})}{\sum_l
\pi_l \prod_t f(y\_{it} \mid \eta\_{lt})},\$\$ a person's `group` the
\\j\\ of largest \\\tau\_{ij}\\, `avepp` the mean of \\\tau\_{ij}\\ over
those assigned to \\j\\, and \\p\\ (`npar`) the number of free
parameters.

**Assumptions.** Within a group the outcomes of a person are independent
given time (no serial dependence), the polynomial is the true course,
missing periods are missing at random, and the number of groups is fixed
in advance; the standard errors are conditional on \\k\\ and on the
maximum found (the likelihood of a mixture has several local maxima, so
`starts` matters).

The groups are a summary of a continuous spread of courses, not types of
people that exist: a model with more groups usually fits better, and
groups appear even in data drawn from one continuous distribution (Nagin
and Tremblay 2005; Skardhamar 2010). A person's group is an estimate,
and the posterior probabilities say how sure it is. Unlike
[`agemix()`](https://rootcoder007.github.io/crimlab/reference/agemix.md),
which takes given curves and shares of types and asks what their mixture
implies for the aggregate age-crime curve and the covariance between
ages, `gbtrj()` estimates the curves and shares from individual data.

Errors: those of
[`crcar()`](https://rootcoder007.github.io/crimlab/reference/crcar.md)
for `d`, `id`, `y` and `time`; `k` not a whole number from 1 to 10, or
above the number of persons; `deg` not a whole number from 0 to 5, or
not below the number of distinct times; `starts` not from 1 to 5;
`maxit` not a whole number from 1; `tol` not positive; `y` not whole
numbers for `"poisson"` and `"zip"`, not 0 or 1 for `"logit"`, or
outside `lo` to `hi` for `"cnorm"`; `lo` not below `hi`.

## References

Nagin, D. S. and Land, K. C. (1993). Age, criminal careers, and
population heterogeneity: specification and estimation of a
nonparametric, mixed Poisson model. *Criminology*, 31(3), 327-362.
[doi:10.1111/j.1745-9125.1993.tb01133.x](https://doi.org/10.1111/j.1745-9125.1993.tb01133.x)

Nagin, D. S. (1999). Analyzing developmental trajectories: a
semiparametric, group-based approach. *Psychological Methods*, 4(2),
139-157.
[doi:10.1037/1082-989X.4.2.139](https://doi.org/10.1037/1082-989X.4.2.139)

Nagin, D. S. (2005). *Group-Based Modeling of Development*. Harvard
University Press, Cambridge, MA.
[doi:10.4159/9780674041318](https://doi.org/10.4159/9780674041318)

Jones, B. L., Nagin, D. S. and Roeder, K. (2001). A SAS procedure based
on mixture models for estimating developmental trajectories.
*Sociological Methods & Research*, 29(3), 374-393.
[doi:10.1177/0049124101029003005](https://doi.org/10.1177/0049124101029003005)

Nagin, D. S. and Odgers, C. L. (2010). Group-based trajectory modeling
in clinical research. *Annual Review of Clinical Psychology*, 6(1),
109-138.
[doi:10.1146/annurev.clinpsy.121208.131413](https://doi.org/10.1146/annurev.clinpsy.121208.131413)

Nagin, D. S. and Tremblay, R. E. (2005). Developmental trajectory
groups: fact or a useful statistical fiction? *Criminology*, 43(4),
873-904.
[doi:10.1111/j.1745-9125.2005.00026.x](https://doi.org/10.1111/j.1745-9125.2005.00026.x)

Skardhamar, T. (2010). Distinguishing facts and artifacts in group-based
modeling. *Criminology*, 48(1), 295-320.
[doi:10.1111/j.1745-9125.2010.00185.x](https://doi.org/10.1111/j.1745-9125.2010.00185.x)

Ramaswamy, V., DeSarbo, W. S., Reibstein, D. J. and Robinson, W. T.
(1993). An empirical pooling approach for estimating marketing mix
elasticities with PIMS data. *Marketing Science*, 12(1), 103-124.
[doi:10.1287/mksc.12.1.103](https://doi.org/10.1287/mksc.12.1.103)

Louis, T. A. (1982). Finding the observed information matrix when using
the EM algorithm. *Journal of the Royal Statistical Society, Series B*,
44(2), 226-233.
[doi:10.1111/j.2517-6161.1982.tb01203.x](https://doi.org/10.1111/j.2517-6161.1982.tb01203.x)

## See also

[`wdlng()`](https://rootcoder007.github.io/crimlab/reference/wdlng.md)
for the long form;
[`crcar()`](https://rootcoder007.github.io/crimlab/reference/crcar.md)
for careers;
[`agemix()`](https://rootcoder007.github.io/crimlab/reference/agemix.md)
for the aggregate curve of a mixture of types.

## Examples

``` r
set.seed(7)
age <- 12:24
lam <- list(low = exp(-2 + 0 * age), peak = exp(1 - 0.08 * (age - 17)^2))
d <- do.call(rbind, lapply(1:60, function(i) {
  g <- if (i <= 40) "low" else "peak"
  data.frame(id = i, age = age, n = rpois(length(age), lam[[g]]))
}))
r <- gbtrj(d, id = "id", y = "n", time = "age", k = 2, deg = 2)
r$groups
#>   group     share         se  n     avepp          occ
#> 1     1 0.6666015 0.06086996 40 0.9999023 5.117587e+03
#> 2     2 0.3333985 0.06086996 20 1.0000000 2.121320e+08
r$stat[c("loglik", "bic", "entropy")]
#>       loglik          bic      entropy 
#> -581.0722311 1190.8048741    0.9993013 
head(r$post)
#>   id        p1           p2 group
#> 1  1 0.9999976 2.380275e-06     1
#> 2  2 0.9996024 3.976283e-04     1
#> 3  3 0.9999996 4.072210e-07     1
#> 4  4 0.9999771 2.290185e-05     1
#> 5  5 1.0000000 3.688895e-08     1
#> 6  6 1.0000000 3.688895e-08     1
try(gbtrj(d, id = "id", y = "n", time = "age", k = 2, deg = 9))
#> Error : gbtrj: `deg` must be between 0 and 5.
```
