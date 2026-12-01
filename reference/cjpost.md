# Conjugate posterior of a proportion or a rate

Updates a beta prior for a proportion with a binomial count, or a gamma
prior for a Poisson rate with a count over an exposure, and summarises
the posterior: mean, variance, median, an equal-tailed credible
interval, the posterior probability above a threshold, the weight of the
prior in the posterior mean, and the prior predictive probability of a
count at least as large as the one observed (the computation of Banks
and Tackett 2020, sec. 3.2.2, for a nurse with many deaths on his
shifts).

## Usage

``` r
cjpost(x, n, fam = c("binom", "pois"), a = 1, b = 1, level = 0.95, thr = NULL)

# S3 method for class 'cjpost'
plot(x, ..., main = NULL, col = NULL, pal = NULL)

# S3 method for class 'cjpost'
print(x, ...)
```

## Arguments

- x:

  The count: a whole number from 0 (at most `n` for `"binom"`); for the
  methods, a `cjpost` result.

- n:

  The trials (`"binom"`, a whole number from 0) or the exposure
  (`"pois"`, a number from 0).

- fam:

  `"binom"` (beta prior, the default) or `"pois"` (gamma prior).

- a, b:

  The prior parameters \\\alpha, \beta\\: positive numbers (for `"pois"`
  `b` is the rate). Defaults `a = 1`, `b = 1`.

- level:

  The level of the credible interval. Default `0.95`.

- thr:

  `NULL` (no `thr` table), or thresholds \\\theta_0\\ for `pthr`.

- ...:

  Further graphical arguments.

- main, col, pal:

  The title, colours and palette, as for the package's other plots.

## Value

A list of class `cjpost`: `fam`; `prior` and `post`, named parameters
`a`, `b`; `tab`, a data frame of one row: `mean`, `var`, `sd`, `median`,
`lo`, `hi`, `wt`, `ptail`; `thr`, a data frame `thr`, `pthr` (`NULL`
without `thr`); `level`. Its plot method draws the prior and posterior
densities with the interval's ends marked (the figure type of Handbook
Figures 3.1 and 3.2).

Errors: counts that are not whole numbers from 0, `x` above `n`,
non-positive prior parameters, `level` outside (0, 1).

## Setting and notation

`fam = "binom"`: \\x\\ successes in \\n\\ independent trials with
probability \\\theta\\, prior \\\theta \sim \mathrm{Beta}(\alpha,
\beta)\\ (`a`, `b`), density \\\pi(\theta) =
\theta^{\alpha-1}(1-\theta)^{\beta-1} / B(\alpha, \beta)\\.
`fam = "pois"`: a total count \\x\\ over an exposure \\n\\ (periods,
person-years), \\x \sim \mathrm{Poisson}(n \theta)\\, prior \\\theta
\sim \mathrm{Gamma}(\alpha, \beta)\\ with rate \\\beta\\: density
\\\beta^\alpha \theta^{\alpha-1} e^{-\beta\theta} / \Gamma(\alpha)\\
(mean \\\alpha/\beta\\; a scale parameterisation uses \\1/\beta\\).

## Posterior

\$\$\theta \mid x \sim \mathrm{Beta}(\alpha + x, \beta + n - x)
\quad\text{or}\quad \mathrm{Gamma}(\alpha + x, \beta + n).\$\$ With
\\(\alpha^\*, \beta^\*)\\ the posterior parameters, the mean is
\\\alpha^\*/(\alpha^\* + \beta^\*)\\ (beta) or \\\alpha^\*/\beta^\*\\
(gamma), the variance \\\alpha^\*\beta^\* / \\(\alpha^\*+\beta^\*)^2
(\alpha^\* + \beta^\* + 1)\\\\ or \\\alpha^\*/\beta^{\*2}\\. The
posterior mean is \\c\\m_0 + (1 - c)\\x/n\\, \\m_0\\ the prior mean,
with prior weight `wt` \\c = (\alpha + \beta)/(\alpha + \beta + n)\\
(beta) or \\\beta/(\beta + n)\\ (gamma). The interval is equal-tailed:
the \\(1 \mp \mathrm{level})/2\\ quantiles of the posterior. `pthr` is
\\P(\theta \> \theta_0 \mid x)\\.

## Prior predictive tail

`ptail` is \\P(X \ge x)\\ for \\X\\ drawn from the prior predictive
distribution: beta-binomial, \\P(X = k) = \binom{n}{k} B(k + \alpha, n -
k + \beta) / B(\alpha, \beta)\\, summed over \\k \ge x\\; or negative
binomial, \$\$P(X = k) = \frac{\Gamma(\alpha + k)}{k!\\\Gamma(\alpha)}
\left(\frac{\beta}{\beta + n}\right)^\alpha \left(\frac{n}{\beta +
n}\right)^k\$\$ (equation of sec. 3.2.2 at \\n = 1\\), computed as one
minus the distribution function at \\x - 1\\. It asks how surprising the
count is for a unit whose rate is drawn from the prior; it is not a
posterior quantity (Banks and Tackett 2020 call it a hybrid).

## Algorithm and assumptions

Closed forms; quantiles by
[`stats::qbeta()`](https://rdrr.io/r/stats/Beta.html) and
[`stats::qgamma()`](https://rdrr.io/r/stats/GammaDist.html), sums on the
log scale. Independent trials with one probability, or a Poisson count
with one rate per unit of exposure; the prior is the analyst's, and the
posterior means nothing without it. No highest-density interval is
given.

## References

Banks, D. and Tackett, M. (2020). Bayesian methods and forensic
inference. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
(eds.), *Handbook of Forensic Statistics*, chapter 3, sections 3.2.1 and
3.2.2, Figures 3.1 and 3.2. Chapman and Hall/CRC, Boca Raton. ISBN
978-1-138-29540-7.
[doi:10.1201/9780367527709-3](https://doi.org/10.1201/9780367527709-3)

Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A. and
Rubin, D. B. (2013). *Bayesian Data Analysis*, 3rd ed., chapter 2.
Chapman and Hall/CRC, Boca Raton.

## See also

[`smlci()`](https://rootcoder007.github.io/crimlab/reference/smlci.md),
[`cnsamp()`](https://rootcoder007.github.io/crimlab/reference/cnsamp.md).

## Examples

``` r
# 3 fraudulent claims in 50 audited, flat prior: P(rate > 3%)?
cjpost(3, 50, thr = 0.03)$thr
#>    thr      pthr
#> 1 0.03 0.9334468
# 9 deaths in a year; prior rate 4 per year, 95% range 2 to 6 (eq. 3.4)
cjpost(9, 1, "pois", a = 16, b = 4)$tab
#>   mean var sd   median       lo      hi  wt      ptail
#> 1    5   1  1 4.933494 3.235736 7.14202 0.8 0.03617499
op <- par(no.readonly = TRUE)
plot(cjpost(3, 50, a = 0.5, b = 0.5))

par(op)
```
