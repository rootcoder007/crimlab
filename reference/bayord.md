# Bayesian ordinal regression with threshold-varying effects

The ordered-outcome models of
[`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md)
(`fam = "acat"`, the default) and
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
(`fam = "cum"`), each slope free by threshold unless named in `par`,
fitted in a Bayesian way: the model O'Connell and Laniyonu (2025) fit to
the security levels and reintegration scores of people in Canadian
federal prison, with race and gender effects that differ at the
low-to-medium and the medium-to-high threshold. The two families are
those of Bürkner and Vuorre (2019), whose tutorial sets out when each
fits.

## Usage

``` r
bayord(
  data,
  y,
  x,
  par = NULL,
  fam = c("acat", "cum"),
  lev = NULL,
  psd = 5,
  chains = 4,
  iter = 1000,
  warm = 500,
  seed = NULL,
  level = 0.95,
  keep = FALSE
)
```

## Arguments

- data:

  A data frame, one row per unit.

- y:

  The name of the ordered outcome column: an ordered factor or a factor
  (its levels in order), numbers (in increasing order) or text (with
  `lev`).

- x:

  The names of the covariate columns: numeric or logical, at least one.

- par:

  `NULL`, or the names of covariates in `x` held parallel (one slope for
  every threshold).

- fam:

  `"acat"` (adjacent-category) or `"cum"` (cumulative). Default
  `"acat"`.

- lev:

  `NULL`, or the levels of the outcome from lowest to highest, each
  present in the data; needed for text.

- psd:

  The prior standard deviation of every coefficient, or `Inf`. Default
  `5`.

- chains:

  The number of chains, 1 to 64. Default `4`.

- iter:

  The draws kept per chain, from 4. Default `1000`.

- warm:

  The draws discarded at the start of each chain. Default `500`.

- seed:

  The seed, a whole number from 0 below \\2^{53}\\; `NULL` (the default)
  draws one from R's generator.

- level:

  The confidence level of the Wald intervals: one number strictly
  between 0 and 1. Default `0.95`.

- keep:

  `TRUE` to return the draws. Default `FALSE`.

## Value

An object of class `bayord`, a list: `coef`, one row per parameter
(`term`, `thr` as in
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md),
`est` the posterior mean, `med`, `sd`, `lo`, `hi`, `rhat`, `ess`);
`mode`, the posterior mode (`est`, and `se` from the information there);
`vcov`, the posterior covariance; `fit` (`acc`, the share of proposals
accepted after warm-up; `div`, the rejected impossible trajectories;
`eps`, `steps`, `chains`, `iter`, `warm`, `psd`, `seed`); `lev`; `n`;
`fam`; and with `keep`, `draws`, a matrix of one row per draw (chain
after chain) and one column per parameter.

## Details

Every coefficient (intercepts and slopes) has the prior \\N(0, psd^2)\\,
independently; `psd = Inf` is a flat prior. This is this function's
choice: the paper reports 4,000 posterior samples and an R-hat of 1 for
every estimate, which the defaults (4 chains of 1,000 draws after 500 of
warm-up) reproduce, but it does not state its priors, its software or
its sampler. Weak priors matter little in large samples and a great deal
in nearly empty cells, where they hold the estimates that maximum
likelihood would send to infinity.

The sampler is Hamiltonian Monte Carlo (Neal 2011) on the coefficients
standardised at the posterior mode: the mode \\m\\ is found by Newton's
method as in
[`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md)
(with the expected information for the cumulative family), \\\Sigma\\ is
the inverse of the information plus the prior precision there, \\\theta
= m + Lz\\ with \\LL' = \Sigma\\, and the leapfrog runs in \\z\\ with
the step \\\epsilon = \min(1, P^{-1/4})\\ (\\P\\ coefficients) times a
uniform factor from 0.8 to 1.2 drawn at each iteration, and \\\lceil 1.5
/ \epsilon \rceil\\ steps. Each chain starts at \\z\\ drawn from \\N(0,
4I)\\, overdispersed about the mode (at the mode itself when that draw
is an impossible point). A trajectory that reaches an impossible point
(a negative probability of the cumulative model) is rejected and counted
in `div`. Every random number comes from
[`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md):
the seed of chain \\c\\ is \\\lfloor 2^{52} u_c \rfloor\\, \\u\\ =
`cunif(chains, seed)`, and the normals are the Box-Muller transforms of
its uniforms, so a seed gives the same draws in every language.

Each parameter is reported with its posterior mean, median, standard
deviation and equal-tailed credible interval, the rank-normalised split
R-hat (the larger of the bulk and the folded one) and the bulk effective
sample size of Vehtari, Gelman, Simpson, Carpenter and Bürkner (2021),
computed as the 'posterior' package computes them (the autocovariances
directly rather than by the fast Fourier transform). Values of R-hat
above 1.01 mean the chains have not mixed: run longer.

This is a compact sampler written for these models, not a replacement
for Stan or 'brms'. Its time grows with the number of rows times the
number of coefficients times the leapfrog steps: in R, about half a
minute for 3,000 rows and 6 coefficients and about two minutes for
10,000 rows and 10 coefficients with the default iterations (measured on
one core of a laptop). Predicted probabilities with credible intervals
come from
[`goprob()`](https://rootcoder007.github.io/crimlab/reference/goprob.md)
on a fit with `keep = TRUE`.

Errors: those of
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
for `data`, `y`, `x`, `par` and `lev`; `fam` not one of the two; `psd`
not one positive number; `chains`, `iter` or `warm` not whole numbers in
range; `seed` not a whole number from 0 below \\2^{53}\\; `level`
outside (0, 1); `keep` not `TRUE` or `FALSE`; a posterior mode that
cannot be found (collinear columns, or a flat prior with a separated
level).

## Setting and notation

As in
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
and
[`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md):
levels \\1, \dots, M\\, the coefficients \\\theta = (\alpha, \beta)\\
with independent normal priors of standard deviation `psd`; the estimand
is their posterior distribution given the data.

## Assumptions

The likelihood of the chosen family, independent rows, and the stated
prior; the posterior summaries are Monte Carlo estimates whose accuracy
depends on the chains having mixed.

## References

O'Connell, S. and Laniyonu, A. (2025). Race, gender, and risk
assessments in Canadian federal prison. *Race and Justice*, 15(3),
428-453.
[doi:10.1177/21533687231153993](https://doi.org/10.1177/21533687231153993)

Bürkner, P.-C. and Vuorre, M. (2019). Ordinal regression models in
psychology: a tutorial. *Advances in Methods and Practices in
Psychological Science*, 2(1), 77-101.
[doi:10.1177/2515245918823199](https://doi.org/10.1177/2515245918823199)

Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. and Bürkner, P.-C.
(2021). Rank-normalization, folding, and localization: an improved R-hat
for assessing convergence of MCMC. *Bayesian Analysis*, 16(2), 667-718.
[doi:10.1214/20-BA1221](https://doi.org/10.1214/20-BA1221)

Neal, R. M. (2011). MCMC using Hamiltonian dynamics. In *Handbook of
Markov Chain Monte Carlo*, 113-162. Chapman and Hall/CRC.
[doi:10.1201/b10905-6](https://doi.org/10.1201/b10905-6)

## See also

[`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md)
and
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
for maximum likelihood;
[`goprob()`](https://rootcoder007.github.io/crimlab/reference/goprob.md)
for predicted probabilities.

## Examples

``` r
set.seed(4)
n <- 300
d <- data.frame(black = rbinom(n, 1, 0.4), agec = rnorm(n))
e1 <- 0.5 + 0.6 * d$black
e2 <- -1 + 0.1 * d$black
u <- runif(n)
p1 <- 1 / (1 + exp(e1) + exp(e1 + e2))
p3 <- exp(e1 + e2) * p1
d$osl <- factor(1 + (u > p1) + (u > 1 - p3), 1:3,
                c("low", "medium", "high"))
b <- bayord(d, "osl", c("black", "agec"), par = "agec", iter = 200,
            warm = 100, chains = 2, seed = 1, keep = TRUE)
b$coef
#>          term         thr        est         med         sd          lo
#> 1 (Intercept)  low|medium  0.2173633  0.22228554 0.14685521 -0.07696957
#> 2 (Intercept) medium|high -1.4003570 -1.39776680 0.24417722 -1.86753694
#> 3       black  low|medium  1.3696260  1.38604709 0.30920392  0.79838811
#> 4       black medium|high  0.2217335  0.21594898 0.32522481 -0.41564664
#> 5        agec         all  0.0694846  0.07274002 0.09376072 -0.11350957
#>           hi      rhat      ess
#> 1  0.4933875 0.9969733 803.4976
#> 2 -0.9575398 0.9980655 740.6767
#> 3  2.0252455 1.0012591 713.1900
#> 4  0.8546088 0.9999900 624.8823
#> 5  0.2680719 1.0207496 863.3747
goprob(b, data.frame(black = 0:1, agec = 0))$ratio
#>   prof ref    lev        r         se        lo        hi
#> 1    2   1    low 0.354413 0.08729305 0.2100871 0.5457271
#> 2    2   1 medium 1.358640 0.12940211 1.1387054 1.6309011
#> 3    2   1   high 1.751020 0.48361634 0.9814464 2.9489365
try(bayord(d, "osl", "black", psd = 0))
#> Error : bayord: `psd` must be one positive number, or Inf.
```
