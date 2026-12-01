# Finite mixture of negative binomial regressions

Maximum likelihood fit of the finite mixture negative binomial model
(FMNB-K) of Park and Lord (2009): the counts of each unit come from one
of \\K\\ unobserved subpopulations, each a negative binomial (NB2)
regression with its own coefficients and dispersion; the weights,
component coefficients, dispersions and each unit's posterior component
probabilities are returned (Lord, Qin and Geedipally 2021, section
3.7.1).

## Usage

``` r
nbmix(
  y,
  x = NULL,
  k = 2,
  expo = NULL,
  nstart = 10,
  seed = 1,
  level = 0.95,
  maxit = 1000
)
```

## Arguments

- y:

  The counts: whole numbers from 0, not all 0.

- x:

  `NULL` (intercepts only) or the covariates: a numeric vector, matrix
  or data frame, one row per count; an intercept is added.

- k:

  The number of components \\K\\: a whole number from 2. Default 2.

- expo:

  `NULL` or positive exposures (offset \\\log E_i\\).

- nstart:

  The number of starts: a whole number from 1 (the quantile start alone)
  to 1000. Default 10.

- seed:

  The seed of the random starts: a whole number from 0 to \\2^{31} -
  1\\; the caller's random-number state is left as it was. Default 1.

- level:

  The level of the intervals. Default `0.95`.

- maxit:

  The most BFGS steps: a whole number from 1. Default `500`.

## Value

A list of class `nbmix`: `coef` (`comp`, `term`, `est`, `se`, `z`, `p`,
`lo`, `hi`), `w` (`comp`, `est`, `se`, `lo`, `hi`), `theta` (`comp`,
`est`, `se`, `lo`, `hi`), `post` (an n by K matrix of \\\tau\_{ik}\\),
`mean` and `var` (eq. 3.11-3.12 per unit), `cov` (of \\\vartheta\\),
`loglik`, `aic`, `bic`, `npar`, `n`, `k`, `conv`, `iter`, `level`;
`starts`, the maximised log-likelihood of each start (`NA` for a start
where the likelihood is not finite).

## Notation and model

Units \\i\\, counts \\y_i\\, covariates \\x_i\\ (intercept added),
exposure \\E_i\\; components \\k = 1, \dots, K\\ with \\\mu\_{ki} =
E_i\exp(x_i^\top\beta_k)\\, inverse dispersion \\\theta_k\\ (\\\alpha_k
= 1/\theta_k\\) and weights \\w_k \> 0\\, \\\sum_k w_k = 1\\. Lord et
al. (2021, eq. 3.10-3.12): \$\$P(y_i) = \sum\_{k=1}^K
w_k\\\frac{\Gamma(y_i + \theta_k)}{ \Gamma(y_i +
1)\Gamma(\theta_k)}\Big(\frac{\mu\_{ki}}{\mu\_{ki} +
\theta_k}\Big)^{y_i}\Big(\frac{\theta_k}{\mu\_{ki} +
\theta_k}\Big)^{\theta_k},\$\$ \$\$E(y_i) = \sum_k w_k\mu\_{ki},\quad
\mathrm{Var}(y_i) = E(y_i) + \sum_k w_k\mu\_{ki}^2(1 + 1/\theta_k) -
E(y_i)^2.\$\$ The weights are \\w_k = e^{a_k}/\sum_l e^{a_l}\\, \\a_1 =
0\\. Components are returned in increasing order of their intercepts
(labels are otherwise arbitrary).

## Estimator and variance

\\\vartheta = (\beta_1, \dots, \beta_K, \log\theta_1, \dots,
\log\theta_K, a_2, \dots, a_K)\\ maximises \\\ell = \sum_i \log
P(y_i)\\. With posterior probabilities \\\tau\_{ik} = w_k
f_k(y_i)/P(y_i)\\, the score is \\\sum_i\tau\_{ik}x_i\theta_k(y_i -
\mu\_{ki})/(\theta_k + \mu\_{ki})\\ for \\\beta_k\\, \\\sum_i
\tau\_{ik}\\\partial\log f_k/\partial\log\theta_k\\ for \\\log\theta_k\\
(the NB2 derivative given in
[`zicnt()`](https://rootcoder007.github.io/crimlab/reference/zicnt.md))
and \\\sum_i(\tau\_{ik} - w_k)\\ for \\a_k\\. Covariance: the inverse of
a central-difference Hessian of the score (steps \\10^{-5}\max(1,
\|\vartheta_j\|)\\); standard errors of \\w_k\\ by the delta method
through the softmax, of \\\theta_k\\ as \\\theta_k\\
\mathrm{se}(\log\theta_k)\\; Wald intervals, for \\\theta_k\\ on the log
scale and for \\w_k\\ on the logit scale (\\\mathrm{se} =
\mathrm{se}(w_k)/(w_k(1 - w_k))\\), transformed back. AIC \\= -2\ell +
2q\\, BIC \\= -2\ell + q\log n\\.

## Algorithm

The quasi-Newton minimiser of the C++ core (BFGS on the inverse Hessian
with a backtracking line search; R and the command line run the same
compiled fit, so they agree to rounding), until the largest score
element is below \\10^{-8}(1 + \|\ell\|)\\ or `maxit` steps, from
`nstart` starts, the best log-likelihood kept. Start 1: units ranked by
\\y_i/E_i\\ (ties in input order) and cut into \\K\\ groups of equal
size; \\\beta_k\\'s intercept the log of group \\k\\'s rate \\\sum
y/\sum E\\ (floored at 0.1), slopes 0, \\\theta_k = 1\\, equal weights.
Starts 2 to `nstart`: the same intercepts plus standard normal draws and
weight logits \\a_k\\ of half a standard normal draw, the numbers R
draws after `set.seed(seed)` (drawn by the core's copy of R's generator;
the random-number state of the R session is not touched). The mixture
likelihood has local maxima: `starts` shows the log-likelihood each
start reached, and the print method how many came within 0.01 of the
best; few such starts mean an unstable fit (raise `nstart`, reconsider
\\K\\). The component labels are resolved by ordering the components by
intercept. Lord et al. (2021) give the model, not an estimation
algorithm (Park and Lord 2009 fit it by Gibbs sampling); EM would reach
the same maxima. `conv` is `FALSE` when the steps of the best start ran
out; \\\theta_k \< 10^{-100}\\ is outside the domain; large \\\theta_k\\
are computed as in
[`zicnt()`](https://rootcoder007.github.io/crimlab/reference/zicnt.md).

## Assumptions

Independent units; a fixed, known \\K\\ (choose it by BIC); each
component identified (enough units in each). Components whose weight
runs to 0 give huge standard errors or a refused information matrix; a
fit where \\\mu\_{ki} / \theta_k \< 10^{-4}\\ for every unit (the
Poisson boundary, no overdispersion left in that component) is refused.
Lord et al. (2021) note that a zero-inflated model is the special case
with a component of mean 0.

Errors: `y` not whole numbers from 0 or all 0; `x` not finite numeric
columns, one row per count; `k` not a whole number from 2 to n / 5;
`expo` not positive; `level` outside (0, 1); an information matrix that
is not positive definite at the fit.

## References

Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
Section 3.7.1, eq. 3.10-3.12, pp. 75-76.

Park, B.-J. and Lord, D. (2009). Application of finite mixture models
for vehicle crash data analysis. *Accident Analysis and Prevention*,
41(4), 683-691. doi:10.1016/j.aap.2009.03.007.

## See also

[`zicnt()`](https://rootcoder007.github.io/crimlab/reference/zicnt.md),
[`cmpreg()`](https://rootcoder007.github.io/crimlab/reference/cmpreg.md),
[`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md).

## Examples

``` r
set.seed(5)
x <- runif(400)
g <- runif(400) < 0.4
y <- rnbinom(400, mu = ifelse(g, exp(3 + x), exp(0.2 + x)), size = 3)
r <- nbmix(y, x)
r$w
#>   comp       est         se        lo        hi
#> 1    1 0.5864678 0.03085076 0.5249942 0.6453598
#> 2    2 0.4135322 0.03085076 0.3546402 0.4750058
r$coef
#>   comp        term        est        se          z             p         lo
#> 1    1 (Intercept) 0.03002465 0.1574834  0.1906528  8.487976e-01 -0.2786372
#> 2    1          x1 1.38621798 0.2265831  6.1179236  9.480252e-10  0.9421233
#> 3    2 (Intercept) 2.94812807 0.1108170 26.6035758 6.171289e-156  2.7309308
#> 4    2          x1 0.99525650 0.1883423  5.2842963  1.261889e-07  0.6261124
#>          hi
#> 1 0.3386865
#> 2 1.8303127
#> 3 3.1653254
#> 4 1.3644006
```
