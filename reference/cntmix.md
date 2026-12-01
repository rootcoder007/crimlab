# Count regression with a random intercept per cluster

Fits the log-linear model of a count with a normal random intercept for
each cluster, \\\log E\[y\_{ij} \| u_j\] = x\_{ij}'\beta + u_j\\, \\u_j
\sim N(0, \sigma^2)\\, with a Poisson or a negative binomial (variance
`mu + mu^2 / theta`) response, by maximum likelihood with the Laplace
approximation of each cluster's integral (Breslow and Clayton 1993), as
'glmmTMB' and 'lme4' fit it. It is the main model of Ruhela (2026):
placement volatility on alert complexity with a random intercept per
regional cluster.

## Usage

``` r
cntmix(
  y,
  x,
  grp,
  fam = c("nb", "poisson"),
  w = NULL,
  level = 0.95,
  expo = NULL
)
```

## Arguments

- y:

  The counts: whole numbers from 0.

- x:

  The covariates: a data frame (factors and text enter as indicators of
  each level but the first) or a numeric matrix, one row per count; an
  intercept is added.

- grp:

  The cluster of each count: labels, at least two clusters, one of them
  with two rows or more.

- fam:

  `"nb"` (the default) or `"poisson"`.

- w:

  `NULL` (weight 1) or a weight from 0 for each count.

- level:

  The level of the intervals of the coefficients and of the variance
  parameters: one number strictly between 0 and 1. Default `0.95`.

- expo:

  `NULL` (every exposure 1, no offset) or the exposure of each count
  (population, person-days): positive finite numbers, one per count; its
  logarithm is the offset.

## Value

An object of class `cntmix`, a list: `coef`, a data frame (`term`,
`est`, `se`, `z`, `p`, `irr`, `lo`, `hi`; `NA` for a term that cannot be
estimated); `sigma`, the standard deviation of the intercepts; `theta`
(`NA` for Poisson); `loglik`, `aic`; `fam`, the family reported; `n`,
`ngrp`; `conv`, the optimiser's code (0 when it converged); `level`;
`notes`, why a term or a variance parameter has no estimate, standard
error or limit (empty when every one has); `vc`, a data frame of the
variance parameters (`par`: `"sigma"`, and `"theta"` for the negative
binomial; `est`, `se`, `lo`, `hi`, `kind`); `lr0`, the tests of their
boundaries (`par`, `stat`, `p`).

## Details

With `expo`, the exposure \\t\_{ij}\\ of each count (a population,
person-days) enters as an offset whose coefficient is fixed at 1,
\$\$\log E\[y\_{ij} \| u_j\] = \log t\_{ij} + x\_{ij}'\beta + u_j,\$\$
so that \\\exp(\beta_k)\\ is a ratio of rates per unit of exposure,
conditional on the cluster. Use it when the counts come from groups of
different sizes: force used on a group per area and year against the
group's population there, as in Laniyonu and Goff (2021). Putting \\\log
t\\ among the covariates instead estimates its slope rather than fixing
it. Without `expo` every exposure is 1 and the fit is the one above.

The algorithm: for given `beta`, `log sigma` (and `log theta`), each
cluster's mode of the random intercept is found by Newton's method on
its one-dimensional log-density, all clusters at once (`O(n)` per step,
quadratic convergence); the Laplace approximation of the marginal
log-likelihood is then a sum over clusters, \$\$\ell(\beta, \sigma,
\theta) \approx \sum_j \Big\[\sum\_{i \in j} w\_{ij} \log f(y\_{ij} \mid
x\_{ij}'\beta + \hat u_j) - \frac{\hat u_j^2}{2 \sigma^2} - \frac{1}{2}
\log \sigma^2 - \frac{1}{2} \log(-h_j)\Big\],\$\$ with \\\hat u_j\\ the
mode, \\h_j\\ the second derivative of the cluster's log-density in
\\u_j\\ there (the \\2\pi\\ of the normal density and of the Laplace
approximation cancel), and \\f\\ the Poisson or negative binomial
probability. `irr` is \\\exp(\hat\beta)\\ with the interval
\\\exp(\hat\beta \pm z \\ se)\\: the ratio of expected counts per unit
of the covariate within a cluster (at \\u_j\\ fixed). `sigma` measures
how much clusters differ: \\\exp(\sigma)\\ is the factor by which a
cluster one standard deviation above the average cluster multiplies the
rate. The outer parameters are maximised by BFGS from the Poisson fit
without random effects, and their standard errors are from the inverse
of the numerically differentiated Hessian at the maximum.

When the negative binomial's `theta` runs off to the Poisson limit
(above `1e6`), its likelihood is flat in that direction and the Hessian
is singular; the Poisson model is then reported, as it is the limit,
with `theta` noted (`fam` says which). Fewer than two clusters, or
clusters of one row each, are refused: the variance of the intercepts is
then not identified.

A coefficient that cannot be estimated is `NA` with its standard error,
test and interval, and `notes` says why, never a standard error of 0: a
column aliased with the others (a constant, or a combination of other
columns, found by the QR decomposition of the design before the fit,
which drops it as [`stats::lm()`](https://rdrr.io/r/stats/lm.html)
does); a 0/1 column all of whose counts on one side are 0 (separation:
its rate ratio is 0 or infinite, and so is the intercept's when the
zeros are where the column is 0); and an estimate whose variance from
the Hessian is not a positive number.

`proof("cntmix")` checks that `exp(beta)` is a ratio of rates with the
other terms and the cluster held fixed, and that the negative binomial
variance exceeds the Poisson one.

## Setting and notation

Clusters \\j = 1, \dots, J\\ (`grp`), rows \\i\\ within them; count
\\y\_{ij}\\, covariates \\x\_{ij}\\ (with an intercept), weight
\\w\_{ij}\\, exposure \\t\_{ij}\\; random intercepts \\u_j\\ with
standard deviation \\\sigma\\; \\\theta\\ the negative binomial size
(NB2: variance \\\mu + \mu^2 / \theta\\, \\\alpha = 1 / \theta\\ in the
other parameterisation). The optimisation is over \\(\beta, \log\sigma,
\log\theta)\\; \\\hat\ell\\ is the maximum of the log-likelihood and
\\\chi^2\_{1,\mathrm{level}}\\ the `level` quantile of the chi-square
law of 1 degree of freedom. \\z\\ is \\z\_{(1 + \mathrm{level})/2}\\.

## Assumptions

The random intercepts are normal, independent of the covariates and of
each other; given them the counts are independent Poisson or NB2. The
coefficients are conditional (cluster-specific) effects, not
population-averaged ones. The Laplace approximation is accurate when
clusters carry enough counts; with small counts per cluster it can bias
\\\sigma\\ downwards. A \\\sigma\\ near 0, or a \\\theta\\ so large that
the counts are nearly Poisson, lies near the boundary of its range,
where a Wald interval is poor: the profile likelihood interval is given
there (see Variance parameters).

## Variance parameters

For \\\psi = \log\sigma\\ and \\\psi = \log\theta\\,
\\\widehat{\mathrm{se}}(\hat\psi)\\ is the square root of its diagonal
element of the inverse Hessian of \\-\ell\\ at the maximum, and by the
delta method \$\$\widehat{\mathrm{se}}(e^{\hat\psi}) = e^{\hat\psi}\\
\widehat{\mathrm{se}}(\hat\psi).\$\$ The interval is Wald on the log
scale, \\\exp(\hat\psi \pm z\\ \widehat{\mathrm{se}}(\hat\psi))\\, which
stays positive, unless the parameter's boundary lies inside the
likelihood-ratio region or the Hessian gives \\\hat\psi\\ no positive
variance. The boundaries are \\\sigma = 0\\ (the model without random
intercepts, log-likelihood \\\ell_0\\) and, for the negative binomial,
\\\theta = \infty\\ (the Poisson model with random intercepts); each is
tested by \$\$\mathrm{LR} = 2(\hat\ell - \ell_0),\quad p = \tfrac{1}{2}
P(\chi^2_1 \ge \mathrm{LR})\\ (p = 1 \text{ at } \mathrm{LR} = 0),\$\$
the reference law of a single variance parameter on the boundary of its
range, the others being interior, being the 50:50 mixture of a point
mass at 0 and the chi-square law of 1 degree of freedom (Self and Liang
1987, Case 5, p. 608; for the negative binomial written with \\a =
1/\theta\\, the test of \\a = 0\\, the Poisson model, has the same law:
Lawless 1987, Section 5, p. 218, who notes that it overstates
significance unless \\n\\ or the means are large), whose `level`
quantile is \\c = \chi^2\_{1,\\2\\\mathrm{level} - 1}\\. When
\\\mathrm{LR} \le c\\ (the test does not reject at \\1 -
\mathrm{level}\\), or the variance is not positive, the interval is the
profile likelihood one, with \\\ell_p(\psi)\\ the maximum of \\\ell\\
over the other parameters at \\\psi\\: its end away from the boundary
solves \\2(\hat\ell - \ell_p(\psi)) = \chi^2\_{1,\mathrm{level}}\\; its
end on the boundary's side is the boundary (\\\sigma = 0\\, \\\theta =
\infty\\) when \\\mathrm{LR} \le c\\, and otherwise solves
\\2(\hat\ell - \ell_p(\psi)) = c\\, so that the boundary is in the
interval exactly when its test does not reject. Both are brought back by
\\\exp\\. Each boundary is tested with the other parameter free. When
neither test rejects, both parameters may lie on their boundaries at
once, where the reference law is another mixture (Self and Liang 1987,
Cases 7-8, p. 608); it is not computed here: the 50:50 mixture is still
used for each test, and `notes` says so. Algorithm: \\\ell_0\\ and each
\\\ell_p(\psi)\\ by BFGS from the estimates (as the fit); a limit is
bracketed by steps of 1 in \\\psi\\ from \\\hat\psi\\ (at most 50; the
boundary when none leaves the region, with a note) and found by Brent's
root finder ([`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html),
tolerance \\10^{-8}\\). `vc$kind` says which interval each row has:
`"wald-log"` or `"profile"`.

## References

Breslow, N. E. and Clayton, D. G. (1993). Approximate inference in
generalized linear mixed models. *Journal of the American Statistical
Association*, 88(421), 9-25.
[doi:10.1080/01621459.1993.10594284](https://doi.org/10.1080/01621459.1993.10594284)

Brooks, M. E., Kristensen, K., van Benthem, K. J., Magnusson, A., Berg,
C. W., Nielsen, A., Skaug, H. J., Maechler, M. and Bolker, B. M. (2017).
glmmTMB balances speed and flexibility among packages for zero-inflated
generalized linear mixed modeling. *The R Journal*, 9(2), 378-400.
[doi:10.32614/RJ-2017-066](https://doi.org/10.32614/RJ-2017-066)

Laniyonu, A. and Goff, P. A. (2021). Measuring disparities in police use
of force and injury among persons with serious mental illness. *BMC
Psychiatry*, 21, 500.
[doi:10.1186/s12888-021-03510-w](https://doi.org/10.1186/s12888-021-03510-w)

Lawless, J. F. (1987). Negative binomial and mixed Poisson regression.
*The Canadian Journal of Statistics*, 15(3), 209-225.
[doi:10.2307/3314912](https://doi.org/10.2307/3314912)

Ruhela, V. S. (2026). rmoriebricklayer: Reproducible Data Capsules with
Provenance. R package version 1.1.1.
[doi:10.32614/CRAN.package.rmoriebricklayer](https://doi.org/10.32614/CRAN.package.rmoriebricklayer)

Ruhela, V. S. (2026). Alert complexity and placement volatility in
Ontario restrictive confinement data. Major research paper, Centre for
Criminology and Sociolegal Studies, University of Toronto.

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*, 82(398),
605-610.
[doi:10.1080/01621459.1987.10478472](https://doi.org/10.1080/01621459.1987.10478472)

## See also

[`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md)
for counts without random effects,
[`cxvol()`](https://rootcoder007.github.io/crimlab/reference/cxvol.md)

## Examples

``` r
set.seed(2)
g <- rep(1:12, each = 40)
d <- rbinom(480, 1, 0.3)
y <- rpois(480, exp(-1 + 0.4 * d + rnorm(12, 0, 0.5)[g]))
cntmix(y, data.frame(d = d), g, fam = "poisson")
#> cntmix: poisson counts with a random intercept per cluster
#> 480 counts in 12 clusters; sigma 0.5101; log-likelihood -459.3308
#>         term     est     se      z         p    irr     lo    hi
#>  (Intercept) -0.8465 0.1695 -4.994 5.919e-07 0.4289 0.3077 0.598
#>            d  0.4339 0.1215  3.573 3.535e-04 1.5433 1.2164 1.958
#> variance parameters (95% intervals):
#>    par    est     se     lo     hi     kind
#>  sigma 0.5101 0.1216 0.3197 0.8137 wald-log
#> tests of the boundaries (sigma = 0, theta = Inf), p from the 50:50 mixture of chi-square 0 and 1:
#>    par  stat         p
#>  sigma 75.96 1.448e-18
# counts per population: the offset log(expo)
pop <- rep(c(800, 1500, 2600), 160)
yr <- rpois(480, pop / 1000 * exp(0.3 * d + rnorm(12, 0, 0.4)[g]))
cntmix(yr, data.frame(d = d), g, fam = "poisson", expo = pop)
#> cntmix: poisson counts with a random intercept per cluster
#> 480 counts in 12 clusters; sigma 0.3218; log-likelihood -769.1795
#>         term     est      se       z         p       irr        lo       hi
#>  (Intercept) -6.9835 0.10332 -67.590 0.000e+00 0.0009271 0.0007571 0.001135
#>            d  0.3004 0.07211   4.166 3.095e-05 1.3504225 1.1724471 1.555414
#> variance parameters (95% intervals):
#>    par    est      se     lo     hi     kind
#>  sigma 0.3218 0.07787 0.2002 0.5171 wald-log
#> tests of the boundaries (sigma = 0, theta = Inf), p from the 50:50 mixture of chi-square 0 and 1:
#>    par  stat         p
#>  sigma 54.23 8.898e-14
try(cntmix(yr, data.frame(d = d), g, expo = rep(0, 480)))
#> Error : cntmix: `expo` must be positive.
```
