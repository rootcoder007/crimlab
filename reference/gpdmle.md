# Generalised Pareto and extreme-value fits with return levels

Maximum likelihood fit of the generalised Pareto distribution (GPD) to
the excesses of a series over a threshold (peaks over threshold), or of
the generalised extreme-value distribution (GEV) to block maxima, with
standard errors and return levels: the extreme-value models used for
traffic conflicts (the shortest times to collision, as negated values),
the largest daily counts of calls or collisions, or response delays.

## Usage

``` r
gpdmle(x, u = NULL, type = c("gpd", "gev"), rp = c(10, 100), level = 0.95)
```

## Arguments

- x:

  The series (GPD) or the block maxima (GEV).

- u:

  The threshold (GPD); `NULL`, the default, is refused for GPD.

- type:

  `"gpd"` or `"gev"`. Default `"gpd"`.

- rp:

  Return periods: observations (GPD) or blocks (GEV). Default
  `c(10, 100)`.

- level:

  The level of the intervals. Default `0.95`.

## Value

A list of class `gpdmle`: `par` (a data frame of `est`, `se`, `lo`, `hi`
by parameter), `cov`, `loglik`, `rl` (a data frame of `rp`, `est`, `se`,
`lo`, `hi`), `n`, `k` (excesses), `zeta`, `u`, `type`, `conv`, `iter`,
`y` (the excesses or maxima), `level`.

## Models

GPD (Coles 2001, section 4.3, eq. 4.10): \\k\\ excesses \\y_i = x_i -
u\\ of the \\x_i \> u\\, scale \\\sigma \> 0\\, shape \\\xi\\,
\$\$\ell(\sigma,\xi) = -k\log\sigma - (1 + 1/\xi)\sum_i \log(1 + \xi
y_i/\sigma),\$\$ with \\1 + \xi y_i/\sigma \> 0\\; at \\\xi = 0\\ the
exponential \\-k\log\sigma - \sum y_i/\sigma\\. GEV (Coles 2001, section
3.3.2, eq. 3.7, 3.9): \\m\\ maxima, \\z_i = (x_i - \mu)/\sigma\\,
\$\$\ell = -m\log\sigma - (1 + 1/\xi)\sum_i\log(1 + \xi z_i) - \sum_i
(1 + \xi z_i)^{-1/\xi},\$\$ and at \\\xi = 0\\ the Gumbel
\\-m\log\sigma - \sum z_i - \sum e^{-z_i}\\. The code uses the \\\xi =
0\\ forms when \\\|\xi\| \< 10^{-6}\\.

## Return levels and variances

GEV: the level exceeded with probability \\p = 1/T\\ per block, \\z_p =
\mu - \frac{\sigma}{\xi}\[1 - y_p^{-\xi}\]\\, \\y_p = -\log(1 - p)\\
(\\\mu - \sigma\log y_p\\ at \\\xi = 0\\; eq. 3.10). GPD: the level
exceeded once in \\T\\ observations, \\x_T = u +
\frac{\sigma}{\xi}\[(T\zeta_u)^\xi - 1\]\\ with \\\zeta_u = k/n\\ (eq.
4.13; \\u + \sigma\log(T\zeta_u)\\ at \\\xi = 0\\, eq. 4.14), with
\\\mathrm{Var}(\hat\zeta_u) = \hat\zeta_u(1 - \hat\zeta_u)/n\\ added as
an independent component (section 4.3.3). Variances: the inverse of the
observed information, a central-difference Hessian of \\-\ell\\ at the
estimate (steps \\10^{-4}\max(1, \|\theta_j\|)\\), on the scale \\(\mu,
\sigma, \xi)\\; return-level standard errors by the delta method
\\\mathrm{Var}(\hat z) \approx \nabla z^\top V \nabla z\\ (eq. 3.11 and
4.15) with the analytic gradient printed there; at \\\xi = 0\\ its
\\\xi\\ component is the limit \\\sigma(\log y_p)^2/2\\ (GEV) or
\\\sigma\log^2(T\zeta_u)/2\\ (GPD), not zero, so
\\\mathrm{Var}(\hat\xi)\\ still enters. Intervals are estimate \\\pm
z\_{1-\alpha/2}\\ SE (normal; profile-likelihood intervals, better for
return levels, are not computed).

## Algorithm

Nelder-Mead on \\(\log\sigma, \xi)\\ or \\(\mu, \log\sigma, \xi)\\
(coefficients 1, 2, 0.5, 0.5; initial steps 0.1), from \\\sigma_0 = \bar
y\\, \\\xi_0 = 0.1\\ (GPD) or the Gumbel moment estimates and \\\xi_0 =
0.1\\ (GEV), stopping when the simplex's function values agree to
\\10^{-12}(1 + \|\ell\|)\\ or after 4000 iterations (`conv` is then
`FALSE`); infeasible points have \\-\ell = \infty\\. The fit is compiled
in the C++ core: R and the command line run the same code.

## Assumptions

Independent, identically distributed exceedances (decluster dependent
peaks first) or block maxima of long enough blocks; the threshold high
enough that the GPD holds (check the stability of \\\xi\\ over
thresholds). Coles (2001, section 3.3.1) reports from Smith (1985): for
\\\xi \> -0.5\\ the maximum likelihood estimators are regular (the usual
asymptotic normality); for \\-1 \< \xi \< -0.5\\ they are obtainable but
not asymptotically standard; for \\\xi \< -1\\ they are unlikely to be
obtainable. The statement is made for the GEV; the GPD has the same kind
of finite upper end point \\u - \sigma/\xi\\ when \\\xi \< 0\\. The
standard errors and intervals returned are not valid when \\\hat\xi \le
-0.5\\; such fits are not refused. Fewer than 5 excesses or maxima are
refused, as are return periods not above the mean spacing of the
excesses \\n/k\\ (GPD) or not above 1 block (GEV), and a fit whose
information matrix is not positive definite.

## References

Coles, S. (2001). *An Introduction to Statistical Modeling of Extreme
Values*. Springer, London. ISBN 978-1-84996-874-4 (eBook ISBN
978-1-4471-3675-0), doi:10.1007/978-1-4471-3675-0. Chapter 3, sections
3.3.1 to 3.3.3 (equations 3.7 to 3.11), pp. 54-56; chapter 4, sections
4.3.2 and 4.3.3 (equations 4.10 to 4.15), pp. 80-82.

Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
Section 11.6 (extreme value theory of traffic conflicts).

Smith, R. L. (1985). Maximum likelihood estimation in a class of
nonregular cases. *Biometrika*, 72(1), 67-90.
[doi:10.1093/biomet/72.1.67](https://doi.org/10.1093/biomet/72.1.67) .
(The regularity conditions on \\\xi\\, as reported by Coles 2001,
section 3.3.1.)

## See also

[`ttcpet()`](https://rootcoder007.github.io/crimlab/reference/ttcpet.md),
[`hilltl()`](https://rootcoder007.github.io/crimlab/reference/hilltl.md).

## Examples

``` r
set.seed(3)
x <- rexp(500, 0.5)
gpdmle(x, u = 3, rp = c(100, 1000))
#> gpdmle: GPD fit to 105 values above u = 3 ; log-likelihood -165.515 
#>           est     se      lo       hi
#> sigma  2.1750 0.2847  1.6170  2.73296
#> xi    -0.2007 0.0894 -0.3759 -0.02545
#> return levels:
#>    rp    est     se    lo     hi
#>   100  7.955 0.3986 7.174  8.736
#>  1000 10.132 0.8463 8.473 11.790
gpdmle(apply(matrix(rnorm(3000), 100), 1, max), type = "gev", rp = 100)
#> gpdmle: GEV fit to 100 values  ; log-likelihood -66.001 
#>           est      se      lo       hi
#> mu     1.7792 0.04818  1.6847  1.87359
#> sigma  0.4423 0.03242  0.3787  0.50583
#> xi    -0.1611 0.05164 -0.2623 -0.05985
#> return levels:
#>   rp   est     se    lo    hi
#>  100 3.216 0.1429 2.936 3.496
```
