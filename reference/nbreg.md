# Negative binomial regression

The NB2 regression of a count on covariates, with a log link and an
optional exposure, by maximum likelihood: every coefficient with its
standard error, z statistic and rate ratio, the dispersion with its
standard error, the log-likelihood, and the likelihood-ratio test of the
negative binomial against the Poisson model. Counts of offences by area
or by person are nearly always overdispersed, the Poisson standard
errors too small for them (Osgood 2000).
[`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md)
fits the same model for rate ratios between the groups of a table, with
clusters and GEE, and needs a group; prefer this function for a
regression on numeric covariates and the full table of coefficients, and
[`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md)
for rate ratios between groups and cluster-robust errors.

## Usage

``` r
nbreg(y, x = NULL, expo = NULL, level = 0.95, tol = 1e-10, maxit = 100)
```

## Arguments

- y:

  The counts: whole numbers from 0, not all 0, for `nbreg()`.

- x:

  `NULL` (an intercept only) or the covariates: a numeric vector, matrix
  or data frame of numeric columns, one row per count; an intercept is
  always added.

- expo:

  `NULL` or the exposure of each count (population, person-years):
  positive numbers; its logarithm is the offset.

- level:

  The confidence level: one number strictly between 0 and

  1.  Default `0.95`.

- tol:

  The convergence threshold: one positive number. Default `1e-10`.

- maxit:

  The most steps of each stage: a whole number from 1. Default `100`.

## Value

A list: `coef`, a data frame with a row per term (`term`, `est`, `se`,
`z`, `p`, `irr` the rate ratio, `lo`, `hi` its interval); `alpha` and
`sealpha`; `theta` and `setheta` (with no overdispersion `alpha` is 0,
`theta` is `Inf` and both standard errors are `NA`); `loglik` and
`llpois`, the log-likelihoods of the two models; `lr` and `plr`, the
test; `iter`, the steps taken; `conv`, `TRUE` when the fit met `tol`;
and `n`.

## Details

**Setting and notation.** Counts \\y_i\\, \\i = 1, \dots, n\\,
independent given the covariate row \\x_i\\ (with a leading 1 for the
intercept) and the exposure \\E_i\\ (1 without `expo`), both fixed;
\\\beta\\ the log rate ratios, \\\alpha \ge 0\\ the NB2 dispersion.

The mean is \\\mu_i = \exp(x_i'\beta) E_i\\, \\E_i\\ the exposure, and
the variance \\\mu_i + \alpha \mu_i^2\\ (Cameron and Trivedi 2013; Hilbe
2011); \\\theta = 1 / \alpha\\. The log-likelihood is \$\$\ell = \sum_i
\log\Gamma(y_i + \theta) - \log\Gamma(\theta) - \log y_i! + \theta
\log\frac{\theta}{\theta + \mu_i} + y_i \log\frac{\mu_i}{\theta +
\mu_i}.\$\$ The fit, the same in every language: the Poisson model by
iteratively reweighted least squares from \\\mu = y + 0.1\\; then, from
the moment estimate \\\alpha = \sum((y - \mu)^2 - y) / \sum \mu^2\\,
alternate one reweighted least-squares step for \\\beta\\ (weights \\\mu
/ (1 + \alpha\mu)\\) and one Newton step for \\\log \alpha\\, halved
until the likelihood does not fall, until no coefficient moves by more
than `tol` \\(1 + \|\beta\|)\\ and \\\log\alpha\\ by more than `tol`.
The standard errors of \\\beta\\ are those of the expected information,
as [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) reports
them; that of \\\theta\\ comes from the observed information.

The likelihood ratio \\LR = 2(\ell\_{NB} - \ell_P)\\ tests \\\alpha =
0\\, a value on the boundary of the parameter space: its p-value is half
the chi-square tail on 1 degree of freedom (Lawless 1987; Cameron and
Trivedi 2013; the general result is Self and Liang 1987). When the
Poisson score of \\\alpha\\ at 0, \\\sum((y - \mu)^2 - y)\\, is not
positive the data show no overdispersion: \\\alpha\\ is 0, the fit is
the Poisson one and the p-value 1.

The Wald statistic is \\z_j = \hat\beta_j / \mathrm{se}\_j\\ with the
two-sided normal p-value; the rate ratio is \\\exp(\hat\beta_j)\\ with
the interval \\\exp(\hat\beta_j \pm z\\\mathrm{se}\_j)\\;
\\\mathrm{se}(\hat\alpha) = \hat\alpha\\\mathrm{se}(\log\hat\alpha)\\
and \\\mathrm{se}(\hat\theta) =
\hat\theta\\\mathrm{se}(\log\hat\alpha)\\ by the delta method. A fit
that reaches `maxit` steps is returned with `conv = FALSE`.

**Assumptions.** The log-linear mean is right, the counts are
independent (no clustering; see
[`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md)
for it), and the variance is quadratic in the mean with one \\\alpha\\
for all counts. Excess zeros beyond those of the negative binomial are
not modelled. The standard errors of \\\beta\\ are model-based, not
robust.

Rate ratios describe associations in the data; a count regression is not
by itself a causal model.

Errors: `y` not whole numbers from 0, or all 0; `x` not numeric columns
with one row per count, or with columns that the others explain; `expo`
not positive, one per count; `tol` not one positive number; `maxit` not
a whole number from 1; `level` outside (0, 1); a fit that leaves the
finite range.

## References

Cameron, A. C. and Trivedi, P. K. (2013). *Regression Analysis of Count
Data*, 2nd ed. Cambridge University Press. ISBN 978-1-107-01416-9.
[doi:10.1017/CBO9781139013567](https://doi.org/10.1017/CBO9781139013567)

Hilbe, J. M. (2011). *Negative Binomial Regression*, 2nd ed. Cambridge
University Press. ISBN 978-0-521-19815-8.
[doi:10.1017/CBO9780511973420](https://doi.org/10.1017/CBO9780511973420)

Lawless, J. F. (1987). Negative binomial and mixed Poisson regression.
*Canadian Journal of Statistics*, 15(3), 209-225.
[doi:10.2307/3314912](https://doi.org/10.2307/3314912)

Osgood, D. W. (2000). Poisson-based regression analysis of aggregate
crime rates. *Journal of Quantitative Criminology*, 16(1), 21-43.
[doi:10.1023/A:1007521427059](https://doi.org/10.1023/A%3A1007521427059)

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*, 82(398),
605-610.
[doi:10.1080/01621459.1987.10478472](https://doi.org/10.1080/01621459.1987.10478472)

## See also

[`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md)
for rate ratios between groups;
[`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md)
for rates of groups without a model.

## Examples

``` r
# burglaries in 20 areas by deprivation and a policing scheme,
# households in thousands as the exposure
d <- data.frame(
  n = c(0, 15, 1, 22, 0, 2, 12, 1, 0, 5, 9, 2, 0, 7, 4, 1, 6, 0, 3, 3),
  scheme = rep(c(0, 1), 10),
  dep = c(2, 5, 1, 9, 3, 4, 12, 2, 1, 8, 7, 6, 3, 11, 5, 4, 9, 2, 13,
          6) / 30,
  hh = c(1.2, 0.8, 1, 1.5, 0.9, 1.1, 2, 0.7, 1, 1.3, 1.4, 0.9, 0.6, 1.8,
         1, 0.8, 1.2, 0.5, 2.2, 1)
)
r <- nbreg(d$n, d[c("scheme", "dep")], expo = d$hh)
r$coef
#>          term        est        se          z           p         irr        lo
#> 1 (Intercept) -0.4628474 0.5843328 -0.7920954 0.428305049   0.6294887 0.2002640
#> 2      scheme  0.8936689 0.4704232  1.8997127 0.057470837   2.4440803 0.9720543
#> 3         dep  5.7862387 1.9469360  2.9719717 0.002958939 325.7853456 7.1729305
#>             hi
#> 1     1.978668
#> 2     6.145262
#> 3 14796.754436
c(theta = r$theta, lr = r$lr, p = r$plr)
#>        theta           lr            p 
#> 1.447932e+00 3.319641e+01 4.165205e-09 
try(nbreg(c(0, 0, 0)))
#> Error : nbreg: `y` has no events: every count is 0.
```
