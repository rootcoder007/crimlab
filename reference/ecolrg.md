# Ecological regression with expected counts

Regression of area counts `y` on covariates with the offset `log(e)`,
`e` the expected counts (from indirect standardisation, say), so that
the coefficients act on the standardised ratio: Poisson by iteratively
reweighted least squares; negative binomial, alternating Newton steps on
the score of `theta` with reweighted fits of the coefficients; or
zero-inflated Poisson (Lambert 1992) by EM, the zero part logistic on an
intercept and the columns of `z`. With \\e_i\\ the expected count of
area \\i\\ and \\x_i\\ its covariates (an intercept first), \$\$\log
\mu_i = \log e_i + x_i^\top \beta,\$\$ so that \\e^{\beta_k}\\
multiplies the standardised ratio \\\mu_i / e_i\\ per unit of covariate
\\k\\. The negative binomial has variance \\\mu_i + \mu_i^2 / \theta\\,
as [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) (whose
estimates it reproduces); the zero-inflated Poisson has \\P(Y_i = 0) =
\pi_i + (1 - \pi_i) e^{-\mu_i}\\ with \\\mathrm{logit}\\ \pi_i =
z_i^\top \gamma\\ (`zcoef`). The coefficients describe areas, not the
people in them: reading them as effects on individuals is the ecological
fallacy.

## Usage

``` r
ecolrg(y, e, x = NULL, family = "poisson", z = NULL, tol = 1e-12, maxit = 500)
```

## Arguments

- y:

  The counts: numbers from 0.

- e:

  The expected counts: positive numbers, one per count.

- x:

  `NULL` (the default) for an intercept only, or the covariates: a
  numeric matrix (or vector) with one row per count. An intercept is
  added, so a column that does not vary is refused.

- family:

  `"poisson"`, `"negbin"` or `"zip"` (default `"poisson"`).

- z:

  For `"zip"`: `NULL` (the default) for a zero part on an intercept
  only, or the covariates of the zero part, as `x`.

- tol:

  The convergence tolerance of `theta` and of the zero-inflated
  log-likelihood: one number strictly between 0 and 1 (default 1e-12).

- maxit:

  The rounds: one whole number from 1 (default 500). The zero-inflated
  fit runs at most `20 * maxit` EM rounds.

## Value

A list of class `ecolrg`: `coef` (the intercept first), `theta`
(negative binomial), `zcoef` (zero-inflated), `fitted` (the means of the
count part) and `loglik`.

## Details

Notation: areas \\i = 1, \dots, n\\, counts \\y_i\\. Algorithm: as
above, stopped when the change of \\\theta\\ or of the zero-inflated
log-likelihood is below `tol` (relative), or after `maxit` rounds.
Assumptions: the counts are independent given the covariates (no spatial
dependence;
[`bym2sc()`](https://rootcoder007.github.io/crimlab/reference/bym2sc.md)
and
[`lerprc()`](https://rootcoder007.github.io/crimlab/reference/lerprc.md)
give the structures that model it), the expected counts known, the log
link correct.

## References

Lambert, D. (1992). Zero-inflated Poisson regression, with an
application to defects in manufacturing. *Technometrics*, 34(1), 1-14.
[doi:10.2307/1269547](https://doi.org/10.2307/1269547)

Lawson, A. B. (2018). *Bayesian Disease Mapping: Hierarchical Modeling
in Spatial Epidemiology*, third edition. Chapman and Hall/CRC, Boca
Raton.
[doi:10.1201/9781351271769](https://doi.org/10.1201/9781351271769)

## See also

Other spatial epidemiology:
[`bayout()`](https://rootcoder007.github.io/crimlab/reference/bayout.md),
[`bufexp()`](https://rootcoder007.github.io/crimlab/reference/bufexp.md),
[`bym2sc()`](https://rootcoder007.github.io/crimlab/reference/bym2sc.md),
[`evfilt()`](https://rootcoder007.github.io/crimlab/reference/evfilt.md),
[`kerexp()`](https://rootcoder007.github.io/crimlab/reference/kerexp.md),
[`lerprc()`](https://rootcoder007.github.io/crimlab/reference/lerprc.md),
[`sfrail()`](https://rootcoder007.github.io/crimlab/reference/sfrail.md),
[`spbias()`](https://rootcoder007.github.io/crimlab/reference/spbias.md),
[`spsir()`](https://rootcoder007.github.io/crimlab/reference/spsir.md)

## Examples

``` r
# simulated counts and expected counts
set.seed(1)
x <- rnorm(30)
e <- runif(30, 3, 8)
y <- rpois(30, e * exp(0.2 + 0.4 * x))
ecolrg(y, e, x)
#> ecolrg: 30 counts, log-likelihood -67.3106
#> [1] 0.1404659 0.4851843
```
