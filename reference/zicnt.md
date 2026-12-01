# Zero-inflated and hurdle Poisson and negative binomial regression

Maximum likelihood fit of a count regression with an extra process for
the zeros: zero-inflated (a share of the units can only give 0) or
hurdle (every zero from one binary process, the positive counts from a
zero-truncated count model), with a Poisson or negative binomial (NB2)
count part: the models Lord, Qin and Geedipally (2021) list for crash
counts with many zeros, and use with the cautions below.

## Usage

``` r
zicnt(
  y,
  x = NULL,
  z = NULL,
  expo = NULL,
  dist = c("poisson", "negbin"),
  type = c("zi", "hurdle"),
  level = 0.95,
  maxit = 500
)
```

## Arguments

- y:

  The counts: whole numbers from 0, with zeros and positive counts both
  present.

- x:

  `NULL` (an intercept only) or the covariates of the count part: a
  numeric vector, matrix or data frame, one row per count; an intercept
  is always added.

- z:

  `NULL` (an intercept only) or the covariates of the zero part, as `x`.

- expo:

  `NULL` (default; exposure 1, no offset) or the exposure of each count
  (vehicle-kilometres, years): positive numbers; its logarithm is the
  offset of the count part.

- dist:

  `"poisson"` or `"negbin"` (NB2). Default `"poisson"`.

- type:

  `"zi"` (zero-inflated) or `"hurdle"` (default `"zi"`).

- level:

  The level of the intervals. Default `0.95`.

- maxit:

  The most BFGS steps: a whole number from 1. Default `500`.

## Value

A list of class `zicnt`: `coef`, a data frame with a row per coefficient
(`part` `"count"` or `"zero"`, `term`, `est`, `se`, `z`, `p`, `lo`,
`hi`); `theta`, `setheta`, `thlo`, `thhi` (NB2; `NA` for Poisson) and
`alpha` \\= 1/\theta\\; `cov`, the covariance of \\(\beta, \gamma,
\log\theta)\\; `loglik`, `aic`, `npar`; `p0` and `mu`, fitted zero
probabilities and means per unit; `zeros`, observed and expected numbers
of zeros; `n`, `dist`, `type`, `conv`, `iter`, `level`.

## Notation and models

Units \\i = 1, \dots, n\\, counts \\y_i\\, count covariates \\x_i\\
(`x`, an intercept added), zero covariates \\z_i\\ (`z`, an intercept
added; intercept only by default), exposure \\E_i\\ (`expo`, 1 by
default). Count part: \\\log\mu_i = \log E_i + x_i^\top\beta\\, with
\\f(y; \mu)\\ the Poisson \\e^{-\mu}\mu^y/y!\\ or the NB2
\\\frac{\Gamma(y + \theta)}{ \Gamma(\theta)
y!}\big(\frac{\theta}{\theta + \mu}\big)^\theta \big(\frac{\mu}{\theta +
\mu}\big)^y\\ (Lord et al. 2021, eq. 3.6, with \\\theta = 1/\alpha\\,
variance \\\mu + \mu^2/\theta\\), \\f_0 = f(0; \mu)\\. Zero part:
\\\pi_i = \mathrm{logit}^{-1}(z_i^\top\gamma)\\.

Zero-inflated (`type = "zi"`; Lambert 1992): \\\pi_i\\ is the
probability of the zero state, \$\$P(y_i = 0) = \pi_i + (1 - \pi_i)
f_0,\quad P(y_i = y) = (1 - \pi_i) f(y; \mu_i),\\ y \> 0;\$\$ mean
\\(1 - \pi_i)\mu_i\\. Hurdle (`type = "hurdle"`; Mullahy 1986):
\\\pi_i\\ is the probability of a positive count, \$\$P(y_i = 0) = 1 -
\pi_i,\quad P(y_i = y) = \pi_i \frac{f(y; \mu_i)}{1 - f_0},\\ y \>
0;\$\$ mean \\\pi_i\mu_i/(1 - f_0)\\. These are the parameterisations of
`pscl::zeroinfl()` and `pscl::hurdle()` (binomial logit zero part), so
the coefficients compare directly.

## Estimator and variance

\\\hat\vartheta = (\hat\beta, \hat\gamma, \log\hat\theta)\\ maximises
\\\ell = \sum_i \log P(y_i)\\. The score is analytic: with \\\eta_i =
\log\mu_i\\, \\\partial\log f(y) /\partial\eta = y - \mu\\ (Poisson) or
\\\theta(y - \mu)/(\theta + \mu)\\ (NB2), \\\partial\log
f(y)/\partial\log\theta = \theta\[\psi(y + \theta) - \psi(\theta) +
\log\frac{\theta}{\theta + \mu} + \frac{\mu - y}{\theta + \mu}\]\\, and
the chain rule through the two formulas above. The covariance is the
inverse of the observed information, a Hessian by central differences of
the analytic score (steps \\10^{-5}\max(1, \|\vartheta_j\|)\\,
symmetrised); intervals are Wald, estimate \\\pm z\_{1-\alpha/2}\\ SE;
\\\theta\\'s on the log scale, transformed. `p0` is the fitted \\P(y_i =
0)\\, `mu` the fitted mean; `zeros` compares \\\sum_i P(y_i = 0)\\ with
the zeros observed. AIC \\= -2 \ell + 2q\\ with \\q\\ parameters.

## Algorithm

The quasi-Newton minimiser of the C++ core (BFGS on the inverse Hessian
with a backtracking line search; R and the command line run the same
compiled fit, so they agree to rounding), until the largest score
element is below \\10^{-8}(1 + \|\ell\|)\\ or `maxit` steps, from
\\\beta = (\log\bar y, 0, \dots)\\ (less the mean log exposure),
\\\gamma = 0\\, \\\log\theta = 0\\. `conv` is `FALSE` when the steps ran
out; `iter` counts the steps. Cost \\O(n q)\\ per evaluation. Points
with \\\|\log \theta\| \ge 230\\ are outside the domain. For \\\theta \>
10^3 \max(y_i, 1)\\ the differences \\\log\Gamma(y + \theta) -
\log\Gamma(\theta)\\ and \\\psi(y + \theta) - \psi(\theta)\\ are taken
from \\\sum\_{j\<y}\log(\theta + j)\\ and \\\sum\_{j\<y} 1/(\theta +
j)\\ expanded in \\j/\theta\\ to \\\theta^{-3}\\ (error below
\\y(y/\theta)^4\\), as the direct differences lose their digits there.

## Assumptions and cautions

Independent units given the covariates; the count model right for the
units not in the zero state. Lord et al. (2021, section 3.11) warn that
a zero state, a long-term mean of exactly 0 at a road site with traffic,
is not credible for crash data, and that a better fit of a ZI or hurdle
model is not by itself a reason to use it; excess zeros from short
periods or low exposure are better handled by the exposure and an
overdispersed model
([`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md)).
No Vuong test is computed (its use for choosing these models has been
criticised; Wilson 2015). A zero part whose fitted \\\pi\\ runs to 0 or
1 (perfect separation) gives huge standard errors: read `conv` and the
`se`.

Errors: `y` not whole numbers from 0 or with no zeros and no positive
counts; `x`, `z` not finite numeric columns, one row per count; `expo`
not positive; `level` outside (0, 1); an information matrix that is not
positive definite at the fit.

## References

Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
Sections 3.5.2 (eq. 3.6), 3.7.1 and 3.11, pp. 65-66, 75-76, 94-95.

Lambert, D. (1992). Zero-inflated Poisson regression, with an
application to defects in manufacturing. *Technometrics*, 34(1), 1-14.
doi:10.2307/1269547.

Mullahy, J. (1986). Specification and testing of some modified count
data models. *Journal of Econometrics*, 33(3), 341-365.
doi:10.1016/0304-4076(86)90002-3.

Wilson, P. (2015). The misuse of the Vuong test for non-nested models to
test for zero-inflation. *Economics Letters*, 127, 51-53.
doi:10.1016/j.econlet.2014.12.029.

## See also

[`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md),
[`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md),
[`cmpreg()`](https://rootcoder007.github.io/crimlab/reference/cmpreg.md),
[`nbmix()`](https://rootcoder007.github.io/crimlab/reference/nbmix.md).

## Examples

``` r
set.seed(1)
n <- 300
x <- runif(n)
y <- ifelse(runif(n) < 0.3, 0, rpois(n, exp(0.5 + x)))
zicnt(y, x)
#> zicnt: zero-inflated poisson fit to 300 counts; log-likelihood -538.77 AIC 1083.54 
#>   part        term     est     se      z         p      lo      hi
#>  count (Intercept)  0.3726 0.1078  3.456 5.481e-04  0.1613  0.5839
#>  count          x1  1.2728 0.1605  7.928 2.225e-15  0.9581  1.5874
#>   zero (Intercept) -0.8896 0.1483 -5.998 1.998e-09 -1.1802 -0.5989
#> zeros: observed 105 expected 105.26 
zicnt(y, x, dist = "negbin", type = "hurdle")$coef
#>    part        term       est        se        z            p        lo
#> 1 count (Intercept) 0.3416676 0.1219505 2.801691 5.083548e-03 0.1026491
#> 2 count          x1 1.3085847 0.1788867 7.315158 2.570787e-13 0.9579731
#> 3  zero (Intercept) 0.6190392 0.1210455 5.114103 3.152351e-07 0.3817944
#>          hi
#> 1 0.5806862
#> 2 1.6591962
#> 3 0.8562840
```
