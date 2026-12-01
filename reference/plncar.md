# Poisson-lognormal regression with a CAR area effect by MCMC

Counts of crimes (or crashes) by area regressed on area covariates with
two random effects, an unstructured lognormal one (overdispersion) and
an intrinsic conditional autoregressive one (spatial smoothing between
neighbouring areas), fitted by Markov chain Monte Carlo: the
Poisson-lognormal-CAR model of CrimeStat IV and Lord, Qin and Geedipally
(2021).

## Usage

``` r
plncar(
  y,
  x = NULL,
  w,
  e = NULL,
  nsamp = 2000,
  burn = 1000,
  thin = 1,
  seed = 42,
  a0 = 1,
  b0 = 0.01,
  level = 0.95
)
```

## Arguments

- y:

  The counts: whole numbers from 0, one per area.

- x:

  `NULL` or the covariates: a numeric matrix or data frame, one row per
  area.

- w:

  The neighbours: a symmetric `n x n` matrix (nonzero for neighbours),
  an
  [`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md)
  list or an spdep `listw` object.

- e:

  `NULL` or the exposures: positive numbers, one per area.

- nsamp, burn, thin:

  Draws kept, sweeps discarded first, and the thinning: 2000, 1000 and 1
  by default.

- seed:

  The seed of the chain. Default 42.

- a0, b0:

  The shape and rate of the gamma priors of the precisions: 1 and 0.01
  by default.

- level:

  The level of the posterior intervals. Default 0.95.

## Value

A list of class `plncar`: `coef` (a data frame: `term`, `mean`, `sd`,
`lo`, `hi`, and `rr = exp(mean)`), `rr` (the area relative risks:
`mean`, `sd`, `lo`, `hi`), `tau` (the two precisions), `draws` (the kept
draws of the coefficients), `dic` (`dic`, `pd`, `dbar`), `acc`
(acceptance rates of the coefficients, the lognormal and the CAR
effects), `nsamp`.

## Setting and notation

Areas \\i = 1, \dots, n\\ with counts \\y_i\\, exposures \\E_i \> 0\\
(population, traffic; 1 without `e`), covariates \\x_i\\ (first an
intercept) and neighbours \\\partial i\\, \\m_i = \|\partial i\|\\, from
the symmetric binary weights `w`. The model is \$\$y_i \mid \mu_i \sim
\mathrm{Poisson}(E_i \mu_i), \quad \log\mu_i = x_i^\top\beta + \phi_i +
\varepsilon_i, \quad \varepsilon_i \sim N(0,
\tau\_\varepsilon^{-1}),\$\$ \$\$\phi_i \mid \phi\_{-i} \sim
N\Big(\frac{1}{m_i}\sum\_{k \in \partial i}\phi_k,\\ \frac{1}{\tau\_\phi
m_i}\Big)\$\$ (the intrinsic CAR of Besag, York and Mollie 1991,
identified by \\\sum_i \phi_i = 0\\), flat priors on \\\beta\\ and
\\\tau\_\varepsilon, \tau\_\phi \sim \mathrm{Gamma}(a_0, b_0)\\. `rr`
summarises the area relative risk \\e^{\phi_i + \varepsilon_i}\\ and
`coef` \\\beta\\; \\e^{\beta_j}\\ is the rate ratio of a unit of
covariate \\j\\.

## Algorithm

Each sweep: a random-walk Metropolis step for each \\\beta_j\\; for each
area a random-walk Metropolis step for \\\varepsilon_i\\ and one for
\\\phi_i\\ given its neighbours; \\\phi\\ centred (its mean moved into
the intercept, leaving every \\\mu_i\\ unchanged); then the conjugate
draws \\\tau\_\varepsilon \sim \mathrm{Gamma}(a_0 + n/2, b_0 + \sum
\varepsilon_i^2/2)\\ and \\\tau\_\phi \sim \mathrm{Gamma}(a_0 + (n-1)/2,
b_0 + \sum\_{i \sim k} (\phi_i - \phi_k)^2/2)\\. Starting values:
\\\beta_0 = \log((\sum y + 0.5)/\sum E)\\, all else 0, precisions 1.
During the burn-in the proposal scales are multiplied by 1.2 or 0.83
every 50 sweeps towards an acceptance of 0.44; after it they are fixed.
`nsamp` draws are kept, one every `thin` sweeps; summaries are the
posterior mean, standard deviation and the equal-tailed interval of
level `level` (quantiles of type 7). `dic` holds DIC \\= \bar D + p_D\\,
\\p_D = \bar D - D(\bar\eta)\\ and \\\bar D\\, with \\D = -2 \log p(y
\mid \eta)\\ (Spiegelhalter et al. 2002). Random numbers are R's for
`seed`, so a run is reproducible across languages. \\O(n p + \sum_i
m_i)\\ per sweep.

## Assumptions and failure cases

The chain is not checked for convergence here: inspect `draws` (trace,
several seeds) and the acceptance rates `acc`. The intrinsic CAR needs a
connected neighbour graph with no isolated area (refused otherwise); the
result depends on the priors of the precisions when areas are few. The
full-Bayes before-after evaluation of Lord et al. (ch. 9) is not done:
fit the model to the before period and compare the predicted with the
observed after counts. No proper CAR, no Leroux or BYM2 parameterisation
(see
[`bym2sc()`](https://rootcoder007.github.io/crimlab/reference/bym2sc.md)
for the BYM2 scaling).

## Relation to other software

The model of `CARBayes::S.CARbym()` (which uses the same ICAR, with
inverse-gamma priors on the variances and other proposal schemes): the
posteriors agree up to Monte Carlo error.

## References

Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the
Analysis of Crime Incident Locations*, NCJ 242960 (program version
4.02), ch. 17 and 19. Ned Levine & Associates, Houston, and the National
Institute of Justice, Washington, DC.

Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
Analytics and Modeling*, ch. 7 and 9. Elsevier, Amsterdam.

Besag, J., York, J. and Mollie, A. (1991). Bayesian image restoration,
with two applications in spatial statistics. *Annals of the Institute of
Statistical Mathematics*, 43(1), 1-20.
[doi:10.1007/BF00116466](https://doi.org/10.1007/BF00116466)

Spiegelhalter, D. J., Best, N. G., Carlin, B. P. and van der Linde, A.
(2002). Bayesian measures of model complexity and fit. *Journal of the
Royal Statistical Society, Series B*, 64(4), 583-639.
[doi:10.1111/1467-9868.00353](https://doi.org/10.1111/1467-9868.00353)

## See also

[`bym2sc()`](https://rootcoder007.github.io/crimlab/reference/bym2sc.md),
[`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md),
[`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md)

## Examples

``` r
g <- expand.grid(r = 1:6, c = 1:6)
w <- as.matrix(dist(g)) == 1
set.seed(1)
x1 <- rnorm(36)
y <- rpois(36, 20 * exp(0.4 * x1 + 0.1 * g$r - 0.35))
f <- plncar(y, cbind(x1 = x1), w, nsamp = 500, burn = 500)
f$coef
#>          term      mean         sd        lo        hi        rr
#> 1 (Intercept) 3.0031740 0.03973203 2.9304025 3.0872651 20.149389
#> 2          x1 0.4014084 0.05240318 0.2921439 0.5036952  1.493927
```
