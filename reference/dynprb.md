# Dynamic random-effects probit: state dependence against heterogeneity

People who offended (or were victimised) last period are more likely to
do so this period. Either the event itself changes what follows (state
dependence: contagion in a criminal career, the boost of repeat
victimisation), or the same people are at higher risk throughout
(heterogeneity: the flag), and a regression on the lagged outcome alone
cannot tell which (Heckman 1981; Nagin and Paternoster 2000). `dynprb()`
fits the dynamic probit with a random intercept for each person by
maximum likelihood, with Wooldridge's (2005) treatment of the first
period, and reports the coefficient and the average partial effect of
the lagged outcome net of the heterogeneity, the share of the variance
that is heterogeneity, the test that there is none, and the pooled
probit for comparison.

## Usage

``` r
dynprb(
  d,
  id,
  y,
  time = "time",
  x = NULL,
  nq = 12,
  level = 0.95,
  maxit = 100,
  tol = 1e-08
)
```

## Arguments

- d:

  A data frame in long form, one row per person and period.

- id:

  The name of the column that identifies the person.

- y:

  The name of the 0/1 outcome column (`NA` where not observed).

- time:

  The name of the period column: numbers, equally spaced. Default
  `"time"`.

- x:

  `NULL` or the names of the covariate columns: numbers (`NA` where not
  observed). `NULL`, the default, fits the model with the lagged
  outcome, `y0` and the intercept only.

- nq:

  The number of quadrature points: a whole number from 2 to 200. Default
  `12`.

- level:

  The confidence level of the intervals: one number strictly between 0
  and 1. Default `0.95`.

- maxit:

  The most Newton-Raphson iterations: a whole number from

  1.  Default `100`.

- tol:

  The largest change of a parameter in a step that ends the iterations:
  one positive number. Default `1e-8`.

## Value

An object of class `dynprb`, a list: `coef`, one row per parameter
(`term`: `lag`, the covariates, `(Intercept)`, `y0`, `m.<covariate>` for
the means and `sigma`; `est`, `se`, `rse`, `z`, `p`, `lo`, `hi`; `z` and
`p` are `NA` for `sigma`); `ape`, a named vector for the lagged outcome
(`est`, `se`, `rse`, `lo`, `hi`, and `pool`, the same effect in the
pooled probit); `pool`, the pooled probit (`term`, `est`, `se`); `stat`,
a named vector (`loglik`, `loglik0` of the pooled probit, `lr`, `plr`,
`sigma`, `rho`, `nq`, `qchk`, `iter`, `conv` 1 when converged, `n`
persons, `nobs` rows that enter, `ndrop`); `var` and `rvar`, the
variance matrices; `notes`, text; and `level`.

## Setting and notation

Person \\i = 1, \dots, n\\ is seen in periods \\t\\; \\y\_{it} \in \\0,
1\\\\ is the outcome, \\x\_{it}\\ the covariates (`x`), \\y\_{i0}\\ the
person's first observed outcome and \\T_i\\ the set of the person's
periods that enter (below), \\N = \sum_i \|T_i\|\\. The model is
\$\$y\_{it} = 1\\\gamma y\_{i,t-1} + x\_{it}^\top \beta + c_i + e\_{it}
\> 0\\, \qquad e\_{it} \sim N(0, 1) \\ \mbox{independent},\$\$ with a
person effect \\c_i\\. Because the first outcome of a person seen
part-way through a career depends on \\c_i\\ too, the effect is modelled
given it (Wooldridge 2005): \$\$c_i = a_0 + a_1 y\_{i0} + \bar x_i^\top
a_2 + \sigma u_i, \qquad u_i \sim N(0, 1),\$\$ \\\bar x_i\\ the person's
means of the covariates over \\T_i\\ (the periods after the first, as
Rabe-Hesketh and Skrondal 2013 advise: means that include the first
period bias the estimates in short panels). Writing \\z\_{it} =
(y\_{i,t-1}, x\_{it}, 1, y\_{i0}, \bar x_i)\\ and \\\theta = (\gamma,
\beta, a_0, a_1, a_2)\\, the parameters are \\\theta\\ (rows `lag`, the
covariates, `(Intercept)`, `y0`, `m.<covariate>` of `coef`) and \\\sigma
\ge 0\\ (row `sigma`), the standard deviation of the person effect on
the scale on which the error has variance 1. The coefficients are on the
scale of the latent index given the person effect; dividing by
\\\sqrt{1 + \sigma^2}\\ gives the population-averaged scale of a pooled
probit.

## Estimator

\\(\hat\theta, \hat\sigma)\\ maximise the log-likelihood \\\ell = \sum_i
\log L_i\\, \$\$L_i(\theta, \sigma) = \int\_{-\infty}^{\infty} \prod\_{t
\in T_i} \Phi\\q\_{it} (z\_{it}^\top \theta + \sigma u)\\\\ \phi(u)\\
du, \qquad q\_{it} = 2 y\_{it} - 1,\$\$ \\\Phi\\ and \\\phi\\ the
standard normal distribution and density. The integral is computed by
adaptive Gauss-Hermite quadrature (Liu and Pierce 1994): with \\\hat
u_i\\ the mode in \\u\\ of the logarithm of the integrand \\f_i(u)\\,
\\\hat s_i = \\-\partial^2 \log f_i(\hat u_i) / \partial u^2\\^{-1/2}\\,
and \\(a_k, \omega_k)\\, \\k = 1, \dots, nq\\, the nodes and weights of
the Gauss-Hermite rule for the weight \\e^{-a^2}\\, \$\$L_i \approx
\sqrt2\\ \hat s_i \sum\_{k=1}^{nq} \omega_k\\ e^{a_k^2}\\ f_i(\hat u_i +
\sqrt2\\ \hat s_i a_k).\$\$ `loglik` is this approximation at the
estimates. `pool` is the probit of \\y\_{it}\\ on the same \\z\_{it}\\
with \\\sigma = 0\\ (its log-likelihood is `loglik0`).

## Variance and intervals

With \\g_i\\ the score of person \\i\\ and \\H\\ the Hessian of \\\ell\\
in \\(\theta, \sigma)\\, computed analytically at the quadrature nodes
(the nodes held fixed), \$\$\mathrm{var} = (-H)^{-1}, \qquad
\mathrm{rvar} = (-H)^{-1} \Big(\sum_i g_i g_i^\top\Big) (-H)^{-1},\$\$
the inverse observed information and the sandwich with the persons as
clusters (no small-sample factor). `se` and `rse` are the square roots
of their diagonals; `z`, `p` (two-sided normal) and the interval
\\\hat\theta_k \pm z\_{(1 + level)/2}\\ \mathrm{se}\_k\\ use `se`. For
`sigma` no `z` or `p` is given (the value 0 is on the boundary; see the
test below), and its interval is the Wald interval on the natural scale,
not truncated at 0.

## Average partial effect and the share of heterogeneity

With \\m\_{it} = z\_{it}^\top \hat\theta - \hat\gamma y\_{i,t-1}\\, the
index without the lag, the effect of the lagged outcome on the
probability of the outcome, averaged over the person effect and over the
rows, is \$\$\widehat{\mathrm{APE}} = \frac1N \sum_i \sum\_{t \in T_i}
\Big\[\Phi\Big(\frac{\hat\gamma + m\_{it}}{\sqrt{1 +
\hat\sigma^2}}\Big) - \Phi\Big(\frac{m\_{it}}{\sqrt{1 +
\hat\sigma^2}}\Big)\Big\],\$\$ with standard errors \\(\nabla^\top V
\nabla)^{1/2}\\ by the delta method, \\\nabla\\ the gradient of the
expression in \\(\theta, \sigma)\\ with the covariates taken as fixed
and \\V\\ `var` (`se`) or `rvar` (`rse`); the interval is \\\pm
z\\\mathrm{se}\\. `pool` of `ape` is the same expression at the pooled
probit (\\\sigma = 0\\). `rho` is \\\hat\sigma^2 / (1 + \hat\sigma^2)\\,
the share of the variance of \\\sigma u_i + e\_{it}\\ that is the
person's, equal to the correlation of that composite error between two
periods.

## Test of no heterogeneity

\\H_0: \sigma = 0\\ against \\\sigma \> 0\\ by the likelihood-ratio
statistic `lr` \\= 2 (\ell - \ell_0)\\, \\\ell_0\\ the pooled probit's,
taken as 0 when at most \\10^{-10} \max(1, \|\ell_0\|)\\ (negative, or a
difference at the rounding of the two log-likelihoods). The null value
is on the boundary of the parameter space, so the asymptotic reference
distribution is the equal mixture of a point mass at 0 and a chi-square
on 1 degree of freedom (Self and Liang 1987): `plr` is \\\frac12
P(\chi^2_1 \> lr)\\, and 1 when `lr` is 0. A lag coefficient that falls
from the pooled probit (`pool`) to this fit is the part of the apparent
state dependence that heterogeneity explains.

## Algorithm

The pooled probit is fitted by Newton-Raphson from 0. The random-effects
likelihood is maximised by Newton-Raphson from the pooled coefficients
times \\\sqrt{1.25}\\ and \\\sigma = 0.5\\, in \\\sigma\\ itself (the
likelihood is even in it; the absolute value is reported). At each
evaluation the modes \\\hat u_i\\ are found by Newton's method (at most
50 steps, to 1e-10) and the score and Hessian are computed analytically
with the nodes held fixed. A step is halved, up to 20 times, while it
lowers the likelihood, unless its largest element is below 0.001, when
it is taken whole; where \\-H\\ is not positive definite the outer
product of the scores replaces it. The iterations end when the largest
element of a step is below `tol` (`conv` 1), after `maxit` steps, or
when no step raises the likelihood (`conv` 0, with a warning). One
evaluation costs of the order of \\N \cdot nq \cdot p^2\\ operations for
\\p\\ parameters. After the fit one Newton step is computed with \\2\\
nq\\ points: `qchk` is the largest change of an estimate in units of its
standard error, and a warning is given when it passes 0.01 (raise `nq`).

## Which rows enter

The periods must be equally spaced: the smallest gap between two
distinct values of `time` is the period, and every time must be a whole
number of periods from the first. A row enters (is in \\T_i\\) when its
outcome and covariates are observed and the same person's outcome one
period earlier is observed. \\y\_{i0}\\ is the person's first observed
outcome, whenever that is, so panels may be unbalanced at either end.
After a gap (a missing period, or an outcome that is `NA`) the next row
has no lagged outcome and is left out; the rows after it enter again,
with the same \\y\_{i0}\\ and person effect: the gap is taken as
unrelated to the outcome. A person with no row that enters is dropped
(`ndrop`). A mean \\\bar x\\ (or \\y\_{i0}\\) that is constant or a
linear combination of the other columns (the mean of a covariate that
does not change over time, of a period indicator in a balanced panel) is
left out and named in `notes`.

## Assumptions

Given \\y\_{i0}\\ and \\\bar x_i\\ the person effect is normal with
constant variance and independent of the covariates in every period
(strict exogeneity: no feedback from past outcomes to later covariates);
the errors are independent standard normal; the dynamics are of first
order with a coefficient common to all persons. State dependence is
identified from these assumptions and the functional form: a wrong
distribution of the person effect, or serially correlated errors, shows
up as state dependence. A positive \\\gamma\\ for recorded events
(arrests) may be the recording (surveillance of known people) rather
than behaviour. Heckman's (1981) own estimator, a separate equation for
the first period, is not offered (Stewart 2007 applies both).

## Edge cases

Missing outcomes and covariates mark rows as not observed; missing `id`
or `time`, two rows of a person in one period, and unequal spacing are
refused. A lagged outcome that is the same in every row, a constant
covariate, or a covariate that is a linear combination of earlier ones
is refused, naming it; so is a pooled probit without a finite maximum
(an outcome predicted perfectly). When \\\hat \sigma\\ is 0 or close to
it the fit is the pooled probit and the standard error of `sigma` means
little.

## Relation to other software

The estimates are those of a random-intercept probit of the outcome on
\\z\_{it}\\:
`lme4::glmer(y ~ lag + x + y0 + mx + (1 | id), family = binomial("probit"), nAGQ = nq)`
gives them to the tolerance of its optimiser. It is the model that
Stata's `xtprobit, re` fits to the same columns (not compared here).

## References

Heckman, J. J. (1981). The incidental parameters problem and the problem
of initial conditions in estimating a discrete time-discrete data
stochastic process. In C. F. Manski and D. McFadden (eds), *Structural
Analysis of Discrete Data with Econometric Applications*, 179-195. MIT
Press, Cambridge, MA.

Wooldridge, J. M. (2005). Simple solutions to the initial conditions
problem in dynamic, nonlinear panel data models with unobserved
heterogeneity. *Journal of Applied Econometrics*, 20(1), 39-54.
[doi:10.1002/jae.770](https://doi.org/10.1002/jae.770)

Stewart, M. B. (2007). The interrelated dynamics of unemployment and
low-wage employment. *Journal of Applied Econometrics*, 22(3), 511-531.
[doi:10.1002/jae.922](https://doi.org/10.1002/jae.922)

Rabe-Hesketh, S. and Skrondal, A. (2013). Avoiding biased versions of
Wooldridge's simple solution to the initial conditions problem.
*Economics Letters*, 120(2), 346-349.
[doi:10.1016/j.econlet.2013.05.009](https://doi.org/10.1016/j.econlet.2013.05.009)

Liu, Q. and Pierce, D. A. (1994). A note on Gauss-Hermite quadrature.
*Biometrika*, 81(3), 624-629.
[doi:10.1093/biomet/81.3.624](https://doi.org/10.1093/biomet/81.3.624)

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*, 82(398),
605-610.
[doi:10.1080/01621459.1987.10478472](https://doi.org/10.1080/01621459.1987.10478472)

Nagin, D. and Paternoster, R. (2000). Population heterogeneity and state
dependence: state of the evidence and directions for future research.
*Journal of Quantitative Criminology*, 16(2), 117-144.
[doi:10.1023/A:1007502804941](https://doi.org/10.1023/A%3A1007502804941)

## See also

[`gmmpnl()`](https://rootcoder007.github.io/crimlab/reference/gmmpnl.md)
for the linear dynamic panel model,
[`gbtrj()`](https://rootcoder007.github.io/crimlab/reference/gbtrj.md)
for groups of trajectories,
[`rptvic()`](https://rootcoder007.github.io/crimlab/reference/rptvic.md)
for repeat victimisation.

## Examples

``` r
set.seed(6)
n <- 300
nt <- 6
a <- rnorm(n, 0, 0.8)
d <- data.frame(id = rep(1:n, each = nt), wave = rep(1:nt, n),
                job = rbinom(n * nt, 1, 0.6))
d$y <- 0
for (i in seq_len(nrow(d))) {
  lag <- if (d$wave[i] == 1) 0 else d$y[i - 1]
  d$y[i] <- as.numeric(-0.8 + 0.5 * lag - 0.4 * d$job[i] + a[d$id[i]] +
                         rnorm(1) > 0)
}
r <- dynprb(d, id = "id", y = "y", time = "wave", x = "job")
r
#> dynprb: 300 persons, 1500 person-periods; log-likelihood -643.3063
#>         term        est         se       rse         z            p         lo
#>          lag  0.8562171 0.13762197 0.1425959  6.221515 4.923778e-10  0.5864830
#>          job -0.3786135 0.09433205 0.0858298 -4.013626 5.979316e-05 -0.5635009
#>  (Intercept) -0.8461813 0.15843164 0.1562904 -5.340987 9.244188e-08 -1.1567016
#>           y0  0.7627663 0.16279553 0.1707726  4.685425 2.793794e-06  0.4436929
#>        m.job -0.3896010 0.27159918 0.2569162 -1.434470 1.514381e-01 -0.9219256
#>        sigma  0.5526650 0.10925271 0.1096025        NA           NA  0.3385337
#>          hi
#>   1.1259512
#>  -0.1937261
#>  -0.5356610
#>   1.0818397
#>   0.1427236
#>   0.7667964
#> average partial effect of the lagged outcome 0.2319501 (se 0.04974324); pooled probit 0.3877392
#> share of variance from heterogeneity 0.2339739; test of none: chi-square 11.66629, p 0.0003182132
r$ape
#>        est         se        rse         lo         hi       pool 
#> 0.23195010 0.04974324 0.05167855 0.13445514 0.32944507 0.38773924 
try(dynprb(d, id = "id", y = "y", time = "wave", x = "nojob"))
#> Error : dynprb: no column named nojob.
```
