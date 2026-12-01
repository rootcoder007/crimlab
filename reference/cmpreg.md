# Conway-Maxwell-Poisson regression of counts

Maximum likelihood fit of the Conway-Maxwell-Poisson (COM-Poisson)
generalised linear model in the mean-centred parameterisation of Guikema
and Coffelt (2008), with covariates on the centring parameter and,
optionally, on the shape: a count model for crash or call counts that
are under- as well as over-dispersed (Lord, Qin and Geedipally 2021,
section 3.6.1).

## Usage

``` r
cmpreg(y, x = NULL, z = NULL, expo = NULL, level = 0.95, maxit = 500)
```

## Arguments

- y:

  The counts: whole numbers from 0, not all 0.

- x:

  `NULL` (an intercept only) or the covariates of \\\mu\\: a numeric
  vector, matrix or data frame, one row per count.

- z:

  `NULL` (an intercept only, one shape) or the covariates of \\\nu\\, as
  `x`.

- expo:

  `NULL` (every exposure 1) or positive exposures; their logarithm is
  the offset of \\\log\mu\\.

- level:

  The level of the intervals. Default `0.95`.

- maxit:

  The most BFGS steps: a whole number from 1. Default `500`.

## Value

A list of class `cmpreg`: `coef` (`part` `"mu"` or `"nu"`, `term`,
`est`, `se`, `z`, `p`, `lo`, `hi`), `nu` (the fitted \\\nu_i\\), `mean`
and `var` (exact fitted moments per unit), `cov`, `loglik`, `aic`,
`npar`, `n`, `conv`, `iter`, `level`.

## Notation and model

Units \\i = 1, \dots, n\\, counts \\y_i\\, covariates \\x_i\\ (`x`) and
\\z_i\\ (`z`), each with an intercept added, exposure \\E_i\\. Lord et
al. (2021, eq. 3.9a-3.9d): \$\$P(y_i = y) = \frac{1}{Z(\mu_i,
\nu_i)}\Big(\frac{\mu_i^y}{y!} \Big)^{\nu_i},\quad Z(\mu, \nu) =
\sum\_{m=0}^\infty \Big( \frac{\mu^m}{m!}\Big)^{\nu},\$\$ \\\log\mu_i =
\log E_i + x_i^\top\beta\\, \\\log\nu_i = z_i^\top\gamma\\. \\\nu = 1\\
is the Poisson; \\\nu \< 1\\ over-dispersion, \\\nu \> 1\\
under-dispersion. In the original form (eq. 3.7a) \\\lambda = \mu^\nu\\
and \\Z = \sum_m \lambda^m/(m!)^\nu\\: the printed eq. 3.7b (with
\\\lambda^\nu\\ in the numerator) and the sentence that \\\nu \< 0\\
gives over-dispersion do not match Shmueli et al. (2005), whose form
(\\\nu \ge 0\\, over-dispersion for \\\nu \< 1\\) is used here. \\\mu\\
is a centring parameter, close to the mean, not the mean (eq. 3.8a:
\\E(y) \approx \mu + 1/(2\nu) - 1/2\\); `mean` and `var` give the exact
moments of the fitted distribution.

## Estimator and variance

\\(\hat\beta, \hat\gamma)\\ maximise \\\ell = \sum_i \[\nu_i(y_i
\log\mu_i - \log y_i!) - \log Z(\mu_i, \nu_i)\]\\. With \\T_i = y_i
\log\mu_i - \log y_i!\\ and expectations under the fitted distribution
of unit \\i\\, the score is \$\$\frac{\partial\ell_i}{\partial\log\mu_i}
= \nu_i(y_i - E\[Y_i\]),\quad \frac{\partial\ell_i}{\partial\log\nu_i} =
\nu_i(T_i - E\[T(Y_i)\]).\$\$ The covariance is the inverse of a
central-difference Hessian of this score (steps \\10^{-5}\max(1,
\|\vartheta_j\|)\\, symmetrised); Wald intervals, estimate \\\pm
z\_{1-\alpha/2}\\ SE. AIC \\= -2\ell + 2q\\.

## Algorithm

\\\log Z\\ is summed in the log domain over \\m = 0, \dots, K-1\\ for
every unit, \\K = 64 \cdot 2^j\\ the smallest such that every unit has
\\K - 1 \> \mu_i\\ and its last term below \\e^{-40}\\ of its largest;
the terms then decrease with ratios below \\r = (\mu_i/K)^{\nu_i}\\, so
the omitted tail is below \\e^{-40}/(1 - r)\\ of the largest term. More
than 131072 terms is refused. The quasi-Newton minimiser of the C++ core
(BFGS on the inverse Hessian with a backtracking line search; R and the
command line run the same compiled fit, so they agree to rounding),
until the largest score element is below \\10^{-8}(1 + \|\ell\|)\\ or
`maxit` steps, from \\\beta = (\log\bar y - \overline{\log E}, 0,
\dots)\\, \\\gamma = 0\\ (the Poisson). `conv` is `FALSE` when the steps
ran out; `iter` counts the steps.

## Assumptions

Independent counts given the covariates. A very small \\\nu\\ with a
large \\\mu\\ needs many terms of \\Z\\: such fits are refused rather
than truncated. Lord et al. (2021) note the model's use for
under-dispersed crash data (their exercise 3.3, data not printed).

Errors: `y` not whole numbers from 0 or all 0; `x`, `z` not finite
numeric columns, one row per count, or a column of either that is
constant or a combination of the others; `expo` not positive; `level`
outside (0, 1); a normalising sum needing more than 131072 terms; an
information matrix that is not positive definite at the fit.

## References

Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
Section 3.6.1, eq. 3.7-3.9, pp. 72-73.

Shmueli, G., Minka, T. P., Kadane, J. B., Borle, S. and Boatwright, P.
(2005). A useful distribution for fitting discrete data: revival of the
Conway-Maxwell-Poisson distribution. *Journal of the Royal Statistical
Society C*, 54(1), 127-142. doi:10.1111/j.1467-9876.2005.00474.x.

Guikema, S. D. and Coffelt, J. P. (2008). A flexible count data
regression model for risk analysis. *Risk Analysis*, 28(1), 213-223.
doi:10.1111/j.1539-6924.2008.01014.x.

Lord, D., Guikema, S. D. and Geedipally, S. R. (2008). Application of
the Conway-Maxwell-Poisson generalized linear model for analyzing motor
vehicle crashes. *Accident Analysis and Prevention*, 40(3), 1123-1134.
doi:10.1016/j.aap.2007.12.003.

## See also

[`zicnt()`](https://rootcoder007.github.io/crimlab/reference/zicnt.md),
[`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md),
[`nbmix()`](https://rootcoder007.github.io/crimlab/reference/nbmix.md).

## Examples

``` r
set.seed(2)
x <- runif(200)
y <- rbinom(200, 8, plogis(-1 + x))  # under-dispersed counts
cmpreg(y, x)
#> cmpreg: Conway-Maxwell-Poisson fit to 200 counts; log-likelihood -350.406 AIC 706.811 
#>  part        term    est     se      z         p     lo     hi
#>    mu (Intercept) 0.9126 0.0659 13.849 1.298e-43 0.7834 1.0417
#>    mu          x1 0.4516 0.1057  4.271 1.946e-05 0.2444 0.6589
#>    nu (Intercept) 0.4318 0.1097  3.936 8.286e-05 0.2168 0.6468
#> nu (shape) from 1.54 to 1.54 (1 = Poisson, < 1 over-dispersed)
```
