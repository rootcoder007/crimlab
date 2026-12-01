# Split-population (cure) model of recidivism

Asks two questions that an ordinary survival model runs together: what
share of people released will ever be reconvicted, and how soon those
who are reconvicted fail. A Kaplan-Meier curve of time to reconviction
levels off well above 0: many released people never fail, however long
they are followed. Schmidt and Witte (1989) model this with a split
population: person \\i\\ would eventually fail with chance \$\$\delta_i
= \frac{1}{1 + \exp(-x_i^\top \gamma)}\$\$ (the `"fail"` part), and the
time to failure of those who would fail has scale \\\lambda_i =
\exp(x_i^\top \beta)\\ (the `"time"` part): a Weibull with a common
shape \\k\\, \\S_i(t) = \exp(-(t / \lambda_i)^k)\\; an exponential (\\k
= 1\\); or a lognormal, \\S_i(t) = 1 - \Phi((\log t - x_i^\top \beta) /
\sigma)\\ with a common \\\sigma\\ (\\f_i = -S_i'\\ the density). The
log-likelihood is \$\$\ell = \sum\_{i:\\\mathrm{failed}}
\log\left(\delta_i f_i(t_i) \right) + \sum\_{i:\\\mathrm{censored}}
\log\left(1 - \delta_i + \delta_i S_i(t_i)\right),\$\$ and the shape is
estimated on the log scale (the row `log(shape)` or `log(sigma)`). A
positive coefficient in the `"fail"` part raises the chance of ever
failing; in the `"time"` part it lengthens the time to failure. The
model estimates shares and times for groups of people with the same
covariates; it is not a prediction that any one person will or will not
be reconvicted. The parameters are estimated by maximum likelihood
(quasi-Newton steps with the analytic gradient) with standard errors
from the inverse of the Hessian.

## Usage

``` r
spcure(time, event, x = NULL, dist = "weibull", level = 0.95, maxit = 500)
```

## Arguments

- time:

  The time each person was followed to failure or to the end of
  follow-up: positive numbers.

- event:

  Whether each time is a failure (1 or `TRUE`) or the end of follow-up
  (0 or `FALSE`); failures and censored times both.

- x:

  `NULL` (the default: the intercepts alone) or the covariates of both
  parts: a numeric matrix, a data frame or list of numeric columns, or
  one numeric vector, one row per person.

- dist:

  The time to failure: `"weibull"`, `"exp"` or `"lognormal"` (default
  `"weibull"`).

- level:

  The confidence level of the Wald intervals: one number strictly
  between 0 and 1. Default `0.95`.

- maxit:

  The quasi-Newton steps: one whole number from 1 (default 500).

## Value

An object of class `spcure`, a list: `coef`, one row per parameter
(`part`: `"fail"`, `"time"` or `"shape"`; `term`, `est`, `se`, `lo`,
`hi`, `z`, `p`); `fit`, a named vector (`loglik`, `aic`, `iter`, `conv`
(1 when converged), `pfail`); `dist`; and `n`.

## Details

The two parts are told apart by the long right tail of the follow-up: if
everyone is followed only briefly, a low share failing and slow failure
look alike and the estimates are unstable (large standard errors).
`pfail` is the mean of `delta` over the people, the estimated share who
would ever fail.

**Notation.** People \\i = 1, \dots, n\\ with follow-up \\t_i \> 0\\ and
failure indicator \\d_i \in \\0, 1\\\\ (`event`); \\x_i\\ the row of `x`
with an intercept first, the same \\p + 1\\ columns in both parts;
\\\gamma\\ the `"fail"` and \\\beta\\ the `"time"` coefficients,
\\\eta_i = x_i^\top \beta\\. The parameter vector is \\\theta = (\gamma,
\beta, \log k)\\ (Weibull), \\(\gamma, \beta)\\ (exponential, \\k = 1\\)
or \\(\gamma, \beta, \log\sigma)\\ (lognormal). The Weibull densities
are \\\log f_i(t) = \log k - k\eta_i + (k - 1)\log t - (t /
\lambda_i)^k\\, as R's `dweibull(t, shape = k, scale = lambda_i)` gives
them; the lognormal is `dlnorm(t, eta_i, sigma)`.

**Algorithm.** \\\hat\theta\\ maximises \\\ell\\ above by BFGS on the
inverse Hessian with the analytic gradient and a backtracking (Armijo,
constant \\10^{-4}\\, halving, at most 60 halvings) line search, from
\\\gamma_0 = \operatorname{logit}(\min(0.95, \bar d + 0.05))\\ with
\\\bar d\\ the share failing, \\\beta_0\\ the mean log time of the
failures, the slopes 0, and \\\log k = 0\\ (Weibull) or \\\log\sigma\\
the log standard deviation (divisor the number of failures, at least
\\10^{-2}\\) of the failures' log times (lognormal). It stops when the
largest gradient element is at most \\10^{-8} (1 + \|\ell\|)\\, when no
step lowers \\-\ell\\ even down the gradient, or when three accepted
steps in a row lower it by no more than its rounding (all three count as
converged, `conv = 1`), or after `maxit` steps (`conv = 0`, the last
point returned).

**Standard errors and intervals.** \\\widehat{\mathrm{Var}}(\hat \theta)
= H^{-1}\\, \\H\\ the Hessian of \\-\ell\\ at \\\hat\theta\\ by central
differences of the analytic gradient (step \\10^{-5} \max(1,
\|\hat\theta_k\|)\\), symmetrised; when it is not positive definite
every `se` is `NA`. Each row has the Wald interval \\\hat\theta_k \pm
z\_{1-\alpha/2}\\ \mathrm{se}\_k\\ on the scale shown (the shape on the
log scale), \\z = \hat\theta_k / \mathrm{se}\_k\\ and the two-sided
normal \\p = 2\Phi(-\|z\|)\\, all asymptotic. `aic` \\= -2\ell + 2 m\\
with \\m\\ the number of parameters; `pfail` \\= n^{-1} \sum_i
\hat\delta_i\\.

**Assumptions.** Censoring independent of the failure time given
\\x_i\\; the logistic and the chosen time distribution correct; the same
covariates in both parts. The share who never fail is identified only by
the plateau of the follow-up; with short follow-up the model is weakly
identified, and the Wald intervals (especially for \\\gamma\\) can be
far from their nominal coverage. Times must be positive, `event` must
contain both failures and censored times, and the model is refused when
the likelihood is not finite at the start.

## References

Schmidt, P. and Witte, A. D. (1989). Predicting criminal recidivism
using 'split population' survival time models. *Journal of
Econometrics*, 40(1), 141-159.
[doi:10.1016/0304-4076(89)90034-1](https://doi.org/10.1016/0304-4076%2889%2990034-1)

Maltz, M. D. (1984). *Recidivism*. Academic Press, Orlando.

## See also

[`kmrec()`](https://rootcoder007.github.io/crimlab/reference/kmrec.md)
for the Kaplan-Meier curve.

## Examples

``` r
set.seed(10)
n <- 600
prior <- rbinom(n, 1, 0.4)
fail <- rbinom(n, 1, plogis(-0.5 + 1.2 * prior))
tt <- ifelse(fail == 1, rweibull(n, 1.3, 300), Inf)
cens <- runif(n, 365, 1500)
r <- spcure(pmin(tt, cens), as.numeric(tt <= cens), data.frame(prior))
r
#> spcure: 600 people, weibull times; share who would ever fail 0.5268; log-likelihood -2343.2
#>   part        term        est         se         lo         hi          z
#>   fail (Intercept) -0.3366152 0.11268803 -0.5574797 -0.1157507 -2.9871424
#>   fail       prior  1.1306239 0.18545011  0.7671484  1.4940995  6.0966475
#>   time (Intercept)  5.7522378 0.06907445  5.6168543  5.8876212 83.2759080
#>   time       prior -0.0414838 0.09364132 -0.2250174  0.1420498 -0.4430074
#>  shape  log(shape)  0.3494171 0.04854205  0.2542765  0.4445578  7.1982364
#>             p
#>  2.815985e-03
#>  1.083160e-09
#>  0.000000e+00
#>  6.577604e-01
#>  6.099631e-13
```
