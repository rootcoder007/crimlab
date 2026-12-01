# Mixed (random-parameters) logit for an unordered outcome

Maximum simulated likelihood fit of the mixed logit with unit covariates
and category-specific coefficients, some of them random across units
(normal or lognormal), the integral over their distribution simulated
with Halton draws: the random-parameters model Lord, Qin and Geedipally
(2021, section 4.4.3) use for crash severity when a covariate's effect
varies from crash to crash.

## Usage

``` r
mxlgt(
  y,
  x,
  rand,
  dist = "n",
  ref = NULL,
  ndraw = 100,
  level = 0.95,
  maxit = 1000
)
```

## Arguments

- y:

  The outcome: a factor, or text or numbers taken as categories
  (sorted), no missing values, 3 categories or more.

- x:

  The unit covariates: a numeric vector, matrix or data frame, one row
  per unit; an intercept is added.

- rand:

  The terms with random coefficients (in every category but the
  reference): names of columns of `x` (`"x1"`, ... when unnamed) or
  `"(Intercept)"`.

- dist:

  The distribution of each `rand` term: `"n"` (normal) or `"ln"`
  (lognormal), recycled. Default `"n"`.

- ref:

  The reference category: a label or a position; `NULL` (the default)
  for the first level.

- ndraw:

  The Halton draws per unit \\R\\: a whole number from 10 to 10000.
  Default 100.

- level:

  The level of the intervals. Default `0.95`.

- maxit:

  The most BFGS steps of each fit: a whole number from 1. Default 1000.

## Value

A list of class `mxlgt`: `coef` (`cat`, `term`, `type` `"fixed"`,
`"mean"` or `"sd"`, `dist`, `est`, `se`, `z`, `p`, `lo`, `hi`; for
lognormal terms `mean` and `sd` are \\\mu, \sigma\\ of \\\log\beta\\),
`dstat` (`cat`, `term`, `dist`, `mean`, `sd`, `pos`), `loglik`
(simulated), `llmnl`, `aic`, `npar`, `prob` (an n by J matrix of
simulated \\\check P\_{ij}\\), `cov`, `ndraw`, `n`, `conv`, `iter`,
`level`.

## Notation and model

Units \\i = 1, \dots, n\\, outcome \\y_i\\ among categories \\1, \dots,
J\\ (the levels of `y`; `ref` has all coefficients 0), covariates
\\x_i\\ (intercept first). For category \\j \ne ref\\ and term \\c\\: a
fixed coefficient \\\beta\_{jc}\\, or, for a term in `rand`, a random
one, independent across units, terms and categories: normal
\\\beta\_{ijc} = \mu\_{jc} + \sigma\_{jc}z\_{ijc}\\ or lognormal
\\\beta\_{ijc} = \exp(\mu\_{jc} + \sigma\_{jc}z\_{ijc})\\ (positive;
give the covariate the sign the effect should have), with \\z \sim N(0,
1)\\. Lord et al. (2021, eq. 4.9): \$\$P\_{ij} = \int
\frac{e^{x_i^\top\beta_j}}{\sum\_{l=1}^J e^{x_i^\top\beta_l}} f(\beta
\mid \phi)\\d\beta,\$\$ simulated as \\\check P\_{ij} =
R^{-1}\sum\_{r=1}^R L\_{ijr}\\, \\L\_{ijr}\\ the logit probability at
the draw \\\beta^{(r)}\_i\\.

## Estimator and variance

\\\vartheta\\ (the fixed coefficients and the \\\mu\_{jc}\\, category by
category, then the \\\sigma\_{jc}\\) maximises the simulated
log-likelihood \\\check\ell = \sum_i\log\check P\_{iy_i}\\ (McFadden and
Train 2000). Its score is exact for \\\check\ell\\:
\$\$\frac{\partial\check\ell}{\partial\vartheta} = \sum_i
\frac{1}{R\check P\_{iy_i}}\sum_r L\_{iy_ir}\sum\_{j}(1(j = y_i) -
L\_{ijr})\frac{\partial V\_{ijr}}{\partial\vartheta},\$\$ \\V\_{ijr} =
x_i^\top\beta^{(r)}\_{ij}\\, with \\\partial V/\partial \mu\_{jc} =
x\_{ic}\\, \\\partial V/\partial\sigma\_{jc} = x\_{ic}z\\ (normal) and
both multiplied by \\\beta\_{ijc}\\ (lognormal). The covariance is the
inverse of a central-difference Hessian of this score (steps
\\10^{-5}\max(1, \|\vartheta_j\|)\\), conditional on the draws (the
simulation noise is not included); Wald intervals. \\\sigma\\ and
\\-\sigma\\ give the same model (not quite the same simulated
likelihood, the draws not being symmetric): `sd` rows report
\\\hat\sigma\\ as estimated, `dstat` uses \\\|\hat\sigma\|\\. `dstat`
gives the mean and standard deviation of each random coefficient: \\\mu,
\|\sigma\|\\ (normal) and \\e^{\mu + \sigma^2/2}\\, \\e^{\mu +
\sigma^2/2}\sqrt{e^{\sigma^2} - 1}\\ (lognormal), and the share of units
with a positive coefficient (normal: \\\Phi(\mu/\|\sigma\|)\\).

## Algorithm

Halton draws (Bhat 2001): dimension \\d\\ (the random coefficients in
the order of \\\vartheta\\) uses the radical-inverse sequence in the
\\d\\-th prime base, its first 10 elements discarded, unit \\i\\ taking
the elements \\(i - 1)R + 1, \dots, iR\\ of what remains; \\z =
\Phi^{-1}(u)\\. The draws are fixed for the whole fit. The quasi-Newton
minimiser of the C++ core (BFGS on the inverse Hessian with a
backtracking line search; R and the command line run the same compiled
fit, so they agree to rounding), until the largest score element is
below \\10^{-8}(1 + \|\ell\|)\\ or `maxit` steps: the multinomial logit
first (`llmnl`), then the mixed model from its estimate with every
\\\sigma = 0.1\\ (at \\\sigma = 0\\ the score in \\\sigma\\ vanishes by
symmetry). Cost \\O(nRJp)\\ per evaluation. `conv` is `FALSE` when the
steps of the mixed fit ran out; `iter` counts them.

## Assumptions

Independent units; the distributions and which coefficients are random
chosen in advance; random coefficients independent of each other and of
the covariates. The estimator is consistent as \\R\\ grows faster than
\\\sqrt n\\; with few draws it is biased: compare fits with larger
`ndraw`. A \\\sigma\\ near 0 makes the likelihood flat in its sign and
the information near singular (refused when not positive definite); a
likelihood-ratio test of \\\sigma = 0\\ lies on the boundary and is not
computed.

Errors: `y` with missing values or fewer than 3 categories; `rand` not
names of columns of `x` (or `"(Intercept)"`); `dist` not `"n"` or `"ln"`
for each; `ref` not a category; `x` not finite numeric columns; `ndraw`
not a whole number from 10 to 10000; `level` outside (0, 1); an
information matrix that is not positive definite at the fit.

## References

Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
Section 4.4.3, eq. 4.9, pp. 116-117.

McFadden, D. and Train, K. (2000). Mixed MNL models for discrete
response. *Journal of Applied Econometrics*, 15(5), 447-470.
doi:10.1002/1099-1255(200009/10)15:5\<447::AID-JAE570\>3.0.CO;2-1.

Bhat, C. R. (2001). Quasi-random maximum simulated likelihood estimation
of the mixed multinomial logit model. *Transportation Research Part B*,
35(7), 677-693. doi:10.1016/S0191-2615(00)00014-X.

Milton, J. C., Shankar, V. N. and Mannering, F. L. (2008). Highway
accident severities and the mixed logit model: an exploratory empirical
analysis. *Accident Analysis and Prevention*, 40(1), 260-266.
doi:10.1016/j.aap.2007.06.006.

Train, K. E. (2003). *Discrete Choice Methods with Simulation*.
Cambridge University Press, Cambridge. ISBN 0-521-81696-3. Chapter 6
(mixed logit), pp. 138-154; sections 9.3.3-9.3.5 (Halton draws), pp.
224-238.

## See also

[`mnlogt()`](https://rootcoder007.github.io/crimlab/reference/mnlogt.md),
[`nstlgt()`](https://rootcoder007.github.io/crimlab/reference/nstlgt.md).

## Examples

``` r
set.seed(2)
n <- 400
x <- data.frame(spd = rnorm(n), dark = rbinom(n, 1, 0.3))
y <- sample(c("PDO", "inj", "KA"), n, TRUE)
mxlgt(y, x, rand = "spd", ndraw = 50)$coef
#>   cat        term  type dist         est        se           z         p
#> 1 PDO (Intercept) fixed      -0.13778158 0.1485253 -0.92766405 0.3535819
#> 2 PDO         spd  mean    n -0.02002043 0.1188847 -0.16840204 0.8662670
#> 3 PDO        dark fixed       0.07269140 0.2583607  0.28135632 0.7784371
#> 4 inj (Intercept) fixed      -0.21795155 0.2143169 -1.01695927 0.3091728
#> 5 inj         spd  mean    n -0.13851996 0.1643153 -0.84301337 0.3992210
#> 6 inj        dark fixed      -0.02545446 0.2872423 -0.08861670 0.9293865
#> 7 PDO         spd    sd    n -0.01398545 0.4797715 -0.02915022 0.9767448
#> 8 inj         spd    sd    n  0.85988472 0.8451254  1.01746401 0.3089327
#>           lo        hi
#> 1 -0.4288858 0.1533227
#> 2 -0.2530302 0.2129893
#> 3 -0.4336862 0.5790690
#> 4 -0.6380049 0.2021018
#> 5 -0.4605719 0.1835320
#> 6 -0.5884389 0.5375300
#> 7 -0.9543204 0.9263495
#> 8 -0.7965307 2.5163001
```
