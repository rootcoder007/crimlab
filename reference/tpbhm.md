# Bayesian preservation model

A Bayesian linear model of a preservation score (or any outcome) on
burial conditions and measurements, with a normal prior on each
coefficient and the noise variance fixed at the least-squares residual
variance (an empirical Bayes plug-in), so that the posterior is normal
in closed form. An informative prior on a treatment (say, that quicklime
preserves) is set through `pm` and `psd`, and the data revise it. With
groups (cemeteries, sites) the mean residual of each group is shrunk
towards 0 by the method of moments: `tau2` is the variance between the
group means beyond what the noise explains.

## Usage

``` r
tpbhm(y, x, grp = NULL, pm = 0, psd = 10, level = 0.95)
```

## Arguments

- y:

  The outcome: finite numbers, at least two cases. A `clpre` list from
  [`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md)
  is taken too (the `taph-*` presets): its elements fill the arguments
  by name.

- x:

  The predictors: a numeric matrix or data frame of finite numbers, one
  row per case (code a factor as indicator columns first).

- grp:

  `NULL` (default; no group effects, so `groups` is `NULL`), or the
  group of each case: labels, at least two groups.

- pm, psd:

  The prior means and standard deviations of the intercept and the
  coefficients: one number each or one per term (`psd` positive).
  Defaults 0 and 10.

- level:

  The confidence level of the intervals: one number strictly between 0
  and 1 (default 0.95).

## Value

A list: `coef`, a data frame with one row per term (`term`, `mean`,
`sd`, the interval `lo`, `hi`, `ppos` the posterior probability that the
coefficient is above 0, `prior` the prior's standard deviation);
`sigma`, the noise standard deviation; `tau2` (`NA` without `grp`);
`groups`, `NULL` or a data frame with one row per group (`group`, `n`,
`raw` the mean residual, `shrink` the factor, `pooled` the shrunk group
effect \\\lambda_j r_j\\, to add to the intercept); `fitted`; `level`.

## Details

With \\X\\ the design (an intercept and the columns of `x`, \\p\\
terms), \\s^2\\ the least-squares residual variance on \\n - p\\ (the
variance of `y` when the fit is exact), prior means \\m_0\\ and \\D =
\mathrm{diag}(1 / \mathrm{psd}^2)\\, the posterior of the coefficients
is normal with \$\$\Sigma = (X^\top X / s^2 + D)^{-1}, \qquad \mu =
\Sigma (X^\top y / s^2 + D m_0);\$\$ `mean` is \\\mu\\, `sd` the root of
the diagonal of \\\Sigma\\, the interval \\\mu \pm z\_{1 - \alpha/2}\\
\mathrm{sd}\\ and `ppos` \\\Phi(\mu / \mathrm{sd})\\. With groups,
\\r_j\\ is the mean residual from the posterior mean fit in group \\j\\
of \\n_j\\ cases, \\J\\ the groups, and \$\$\tau^2 = \max\Big(0,
\frac{1}{J - 1} \sum_j (r_j - \bar r)^2 - \frac{1}{J} \sum_j
\frac{s^2}{n_j}\Big), \qquad \lambda_j = \frac{\tau^2}{\tau^2 + s^2 /
n_j},\$\$ with `pooled` the shrunk group effect \\\lambda_j r_j\\.
Fixing the noise variance at its estimate makes the intervals a little
narrow in small samples; the prior matters most when the data are few.

Errors: `y` or `x` not finite, fewer than two cases, or `x` with another
number of rows; a design that is not of full rank; `pm` or `psd` neither
one number nor one per term, or `psd` not positive; `grp` with fewer
than two groups; `level` outside 0 to 1.

**Notation.** Cases \\i\\, design \\X\\ (\\n \times p\\), groups \\j\\,
as above.

**Algorithm.** Closed form: the least-squares fit for \\s^2\\, the
normal posterior, then the moment estimate of \\\tau^2\\.

**Assumptions.** A linear model with independent normal errors of one
variance (fixed at its estimate), normal priors, and group effects
independent of the predictors.

## References

Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A. and
Rubin, D. B. (2013). *Bayesian Data Analysis*, 3rd ed. CRC Press.
[doi:10.1201/b16018](https://doi.org/10.1201/b16018)

## Examples

``` r
set.seed(1)
d <- data.frame(lime = rbinom(30, 1, 0.5), temp = rnorm(30, 12, 3))
y <- 0.3 + 0.2 * d$lime - 0.01 * d$temp + rnorm(30, sd = 0.05)
tpbhm(y, d, grp = rep(c("a", "b", "c"), 10), pm = c(0, 0.2, 0))$coef
#>          term        mean          sd          lo          hi      ppos prior
#> 1 (Intercept) 0.173071063 0.045858883  0.08318930 0.262952821 0.9999197    10
#> 2        lime 0.184805792 0.016328473  0.15280257 0.216809011 1.0000000    10
#> 3        temp 0.001683087 0.003552176 -0.00527905 0.008645224 0.6821854    10
```
