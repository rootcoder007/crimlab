# Linear mixed model with a random intercept

Fits `y ~ x + (1 | group)` by restricted maximum likelihood, or by
maximum likelihood with `REML = FALSE`. One grouping factor and a random
intercept: the formula carries exactly one random term, `(1 | g)` with
`g` one variable. Random slopes (`(x | g)`, `(0 + x | g)`), a second
random term (`(1 | a) + (1 | b)`) and nested or crossed groupings
(`(1 | a/b)`, `(1 | a:b)`) are not implemented and are refused, never
dropped. The grouping variable needs at least two groups.

## Usage

``` r
hlmfit(formula, data, REML = TRUE)
```

## Arguments

- formula:

  The fixed part of the model and one `(1 | group)` term, as in
  `y ~ x + (1 | g)`.

- data:

  A data frame, one row per observation, carrying the columns the
  formula names.

- REML:

  Use restricted maximum likelihood. `TRUE` is what `lme4` reports by
  default and is the better choice with few groups.

## Value

A list of class `hlmfit` with `coefficients`, `se`, `sigma_b`,
`sigma_e`, `logLik`, `n`, `ngroups` and `REML`.

## Details

The variance components are profiled: for each value of the ratio
`sigma_b^2 / sigma_e^2` the fixed effects are generalised least squares
and the residual variance has a closed form, so the likelihood is a
function of one variable and is maximised directly.

## Examples

``` r
set.seed(1)
d <- data.frame(g = rep(1:10, each = 5), x = rnorm(50))
d$y <- 1 + 2 * d$x + rep(rnorm(10), each = 5) + rnorm(50, sd = 0.5)
hlmfit(y ~ x + (1 | g), d)
#> Linear mixed model with a random intercept (REML) 
#> groups 10, n 50, logLik -47.880
#> sd(group) 1.0374, residual 0.4441
#>             estimate       se
#> (Intercept) 1.227495 0.334113
#> x           1.950500 0.078432
```
