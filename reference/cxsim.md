# Simulation of the alert complexity estimators

Draws person-year tables from the model of Ruhela (2026) and reports the
bias, spread and interval coverage of the estimators of
[`cxvol()`](https://rootcoder007.github.io/crimlab/reference/cxvol.md).
Each table has `n` person-years in `ncl` regional clusters with normal
intercepts (standard deviation `sdcl`), an age group (three levels) and
a gender, a treatment drawn from a logistic model in which the
covariates and the cluster raise the chance of a complex profile, and a
negative binomial count (dispersion `theta`) whose log mean is
`b0 + beta * cx` plus the covariates and the cluster. With `conf` the
person-year also has an unobserved trait that raises both the chance of
treatment and the count (by `conf` on the logit and on the log mean):
ignorability given the observed covariates then fails.

## Usage

``` r
cxsim(
  reps = 200,
  n = 2000,
  beta = log(1.3),
  ncl = 24,
  sdcl = 1,
  theta = 2,
  b0 = -2.5,
  conf = 0,
  seed = 1
)
```

## Arguments

- reps:

  The replicates: a whole number from 1 to 10000000. Default `200`.

- n:

  The person-years of each table: a whole number from 50 to 10000000.
  Default `2000`.

- beta:

  The log rate ratio of `cx`, from -20 to 20. Default `log(1.3)`.

- ncl, sdcl:

  The clusters (a whole number from 2 to `n / 10`) and the standard
  deviation of their intercepts (from 0 to 10). Defaults `ncl = 24`,
  `sdcl = 1`.

- theta:

  The negative binomial dispersion (the size): above 0; a larger value
  is closer to Poisson. Default `2`.

- b0:

  The intercept of the log mean, from -20 to 20. Default `-2.5`.

- conf:

  0, or the effect of the unobserved trait, from -20 to 20. Default `0`.

- seed:

  The seed of the whole run, set once before the first table is drawn:
  one whole number. The session's own random stream is left as it was.
  Default `1`.

## Value

An object of class `cxsim`, a list: `res`, one row per estimator (`est`,
`bias`, `sd`, `rmse`, `cover`, `ok` the replicates fitted); `draws`,
every replicate's estimates (`est` the estimator, `b` the log rate
ratio, `lo` and `hi` its 95% interval); and the settings `beta`, `n`,
`reps` and `conf`.

## Setting and notation

Person-year \\i\\ falls in cluster \\c(i)\\, drawn uniformly from the
`ncl`, with intercept \\u_c \sim N(0, \sigma^2)\\, \\\sigma\\ = `sdcl`;
its age group is 18 to 24, 25 to 49 or 50+ with chances 0.15, 0.74 and
0.11, it is male with chance 0.9, and \\z_i \sim N(0, 1)\\ is the
unobserved trait. With \\\gamma\\ = `conf`, \$\$\mathrm{logit}\\ P(x_i
= 1) = -2 + 0.3\\ a_i + 0.2\\ m_i + 0.5\\ u\_{c(i)} + \gamma z_i,\$\$
\$\$\log \mu_i = b_0 + \beta x_i + 0.2\\ o_i - 0.1\\ m_i + u\_{c(i)} +
\gamma z_i,\$\$ with \\x_i\\ the treatment `cx`, \\a_i\\ and \\o_i\\ 1
for the groups 18 to 24 and 50+, \\m_i\\ 1 for male; the count is
negative binomial with mean \\\mu_i\\ and variance \\\mu_i + \mu_i^2 /
\theta\\, \\\theta\\ = `theta`.

The estimators: `crude`, the Poisson log rate ratio of `cx` alone;
`mixed`,
[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
on the full table with the covariates (log rate ratio, Wald interval);
`matched`,
[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
on the frame matched as in
[`cxvol()`](https://rootcoder007.github.io/crimlab/reference/cxvol.md).
The target is `beta`, the log rate ratio given the covariates and the
cluster, which the model holds constant
([`proof()`](https://rootcoder007.github.io/crimlab/reference/proof.md)
names the log-link identity). Results are `bias` (mean estimate less
`beta`), `sd`, `rmse`, and `cover`, the share of 95% intervals holding
`beta` (`NA` for `crude`, which reports no interval). Each replicate is
a fresh table from `seed`; a fit that fails is left out and counted.
Over the \\R\\ fitted replicates with estimates \\\hat\beta_r\\:
\\\mathrm{bias} = \bar{\hat\beta} - \beta\\, `sd` the standard deviation
of the \\\hat\beta_r\\ (divisor \\R - 1\\) and \\\mathrm{rmse} =
\sqrt{R^{-1} \sum_r (\hat\beta_r - \beta)^2}\\.

## Algorithm

For \\r = 1, \dots, R\\ (`reps`): draw a table as above (the draws of
the section Random draws), fit the three estimators, record
\\\hat\beta_r\\ and whether the interval holds \\\beta\\; a replicate
whose fit fails is skipped and counted. Then the summaries above over
the fitted replicates. Cost \\R\\ times three fits of
[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
(the matched one on the smaller frame). The Monte Carlo standard error
of `bias` is about `sd / sqrt(R)` and of `cover` about
`sqrt(cover (1 - cover) / R)`.

## Assumptions

The results hold for this model only. They show how the estimators
behave when the model is true (or, with `conf`, wrong in one known way);
they do not show that the model fits a real table.

Errors: `reps`, `n` or `ncl` not whole numbers in their ranges; `beta`,
`b0`, `conf` or `sdcl` out of their ranges; `theta` not above 0; `seed`
not one whole number.

## Random draws

The tables are drawn by the package's C++ core on its copy of R's
generator: the Mersenne-Twister seeded as `set.seed(seed)` seeds it
(past 2147483647 as the package's other functions set it), uniforms as
[`runif()`](https://rdrr.io/r/stats/Uniform.html), normals by inversion
(Wichura's AS241 with R's coefficients),
[`sample.int()`](https://rdrr.io/r/base/sample.html) by rejection
sampling, `sample(prob = )` by inversion over the probabilities sorted
into decreasing order,
[`rbinom()`](https://rdrr.io/r/stats/Binomial.html) by inversion of the
distribution function (BTPE of Kachitvichyanukul and Schmeiser 1988 from
\\n \min(p, 1 - p) = 30\\), and `rnbinom(mu = )` as a Poisson draw
(Ahrens and Dieter 1982) at a gamma mean (Ahrens and Dieter 1982) of
shape \\\theta\\ and scale \\\mu_i / \theta\\, in the order R's own
functions drew them: the tables, and so every result, are those of R's
functions after `set.seed(seed)` (the package's tests compare them draw
for draw). The command line and the Python, Go, Rust, Java and
JavaScript packages draw the same tables from the same seed and fit them
with the C++
[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
and
[`cxvol()`](https://rootcoder007.github.io/crimlab/reference/cxvol.md),
whose estimates agree with R's to the stopping rule of BFGS (about
\\10^{-5}\\), not to the last digit.

## References

Ruhela, V. S. (2026). rmoriebricklayer: Reproducible Data Capsules with
Provenance. R package version 1.1.1.
[doi:10.32614/CRAN.package.rmoriebricklayer](https://doi.org/10.32614/CRAN.package.rmoriebricklayer)

Ruhela, V. S. (2026). Alert complexity and placement volatility in
Ontario restrictive confinement data. Major research paper, Centre for
Criminology and Sociolegal Studies, University of Toronto.

Kachitvichyanukul, V. and Schmeiser, B. W. (1988). Binomial random
variate generation. *Communications of the ACM*, 31(2), 216-222.
[doi:10.1145/42372.42381](https://doi.org/10.1145/42372.42381)

Ahrens, J. H. and Dieter, U. (1982). Computer generation of Poisson
deviates from modified normal distributions. *ACM Transactions on
Mathematical Software*, 8(2), 163-179.
[doi:10.1145/355993.355997](https://doi.org/10.1145/355993.355997)

## See also

[`cxvol()`](https://rootcoder007.github.io/crimlab/reference/cxvol.md)
for the analysis,
[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
for the mixed model.

## Examples

``` r
cxsim(reps = 1, n = 100, ncl = 5, b0 = 0, seed = 1)
#> cxsim: 1 tables of 100 person-years, log rate ratio 0.2624
#>      est   bias sd   rmse cover ok
#>    crude 0.4090 NA 0.4090    NA  1
#>    mixed 0.1381 NA 0.1381     1  1
#>  matched 0.0113 NA 0.0113     1  1
```
