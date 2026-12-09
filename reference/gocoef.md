# The slopes of a generalised ordered logit by threshold

The coefficients of
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
laid out as a table: one row per threshold of the outcome, one column
per term, so that a covariate's slopes can be read across the cuts of
the scale (a parallel covariate repeats its one slope), with their
standard errors and, for the free covariates, the Wald test that the
slopes are equal. For a fit with `fam = "acat"` the rows are the pairs
of neighbouring levels and the slopes the log odds ratios of each level
against the one below.

## Usage

``` r
gocoef(object, v = NULL)
```

## Arguments

- object:

  A result of
  [`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md).

- v:

  `NULL` for every term, or the names of terms: `"(Intercept)"` and the
  covariates.

## Value

A list: `est` and `se`, matrices with one row per threshold (named as
`"low|med"`) and one column per term of `v`; `wald`, the rows of the
fit's Wald tests for the covariates of `v`.

## Details

No new estimate is computed. With the fit of
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md),
thresholds \\j = 1, \dots, M - 1\\ (rows, named by the two levels they
separate) and terms \\k\\ (columns: the intercept \\\alpha_j\\ and the
covariates), the tables are \$\$\mathrm{est}\_{jk} = \hat\beta\_{jk},
\qquad \mathrm{se}\_{jk} = \sqrt{\hat V(\hat\beta\_{jk})},\$\$ read from
the fit's `coef`; a parallel covariate (in `par`) has one estimate
\\\hat\beta_k\\ and one standard error, repeated on every row, so equal
entries in a column are one parameter and are not independent estimates.
`wald` is the subset of the fit's `wald` for the terms asked for: the
statistic \\W\\ on \\M - 2\\ degrees of freedom of
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
(`NA` for a parallel covariate). No intervals or tests of single slopes
are added; take them from the fit's `coef`.

## Setting and notation

As in
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md):
thresholds \\j\\, terms \\k\\, estimates \\\hat\beta\_{jk}\\ and their
covariance \\\hat V\\.

## Algorithm

A rearrangement of the fit's `coef` table into matrices; nothing is
estimated.

## Assumptions

Those of the
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
fit it reads.

## References

Williams, R. (2006). Generalized ordered logit/partial proportional odds
models for ordinal dependent variables. *The Stata Journal*, 6(1),
58-82.
[doi:10.1177/1536867X0600600104](https://doi.org/10.1177/1536867X0600600104)

## See also

[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md).

## Examples

``` r
set.seed(8)
n <- 300
d <- data.frame(race = rbinom(n, 1, 0.4), age = rnorm(n))
u <- runif(n)
d$risk <- 1 + (u < plogis(0.5 + 0.8 * d$race)) +
  (u < plogis(-1 + 0.1 * d$race - 0.3 * d$age))
gocoef(gologt(d, "risk", c("race", "age")), "race")
#> $est
#>            race
#> 1|2  0.69848032
#> 2|3 -0.03629894
#> 
#> $se
#>          race
#> 1|2 0.2765599
#> 2|3 0.2509516
#> 
#> $wald
#>   term     stat df          p
#> 1 race 6.354065  1 0.01171127
#> 
```
