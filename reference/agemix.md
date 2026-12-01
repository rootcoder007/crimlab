# The age-crime curve of a mixture of offender types

The aggregate age-crime curve is the share-weighted mean of the curves
of latent types (adolescence-limited, life-course persistent, and so
on), and one aggregate curve fits many mixtures: the aggregate alone
cannot tell one type from several (Moffitt 1993; Gottfredson and Hirschi
1990). What does tell them apart is the covariance of an individual's
offending at two ages: with one type it is 0 (given the type, ages are
independent), with several it is the covariance across types of their
curves at the two ages, which `cov` gives for every pair of ages. With a
panel of individuals observed at two ages, the observed covariance and
its permutation test say whether one type is enough. See
`proof("agemix")`.

## Usage

``` r
agemix(
  curves = NULL,
  shares = NULL,
  ages = NULL,
  panel = NULL,
  nperm = 2000,
  seed = NULL
)
```

## Arguments

- curves:

  `NULL` (no curves: the panel test alone), or the curves of the types:
  a numeric matrix or a data frame, one row per age and one column per
  type (at most 30).

- shares:

  The share of each type: numbers from 0 that sum to 1. Needed with
  `curves`; `NULL` (the default) otherwise.

- ages:

  `NULL` (1, 2, ...) or the age of each row of `curves`.

- panel:

  `NULL` (no panel test), or the outcomes of individuals at two ages: a
  numeric matrix or data frame of two columns, at least three rows.

- nperm:

  The number of permutations of the second age's outcomes for the panel
  test: a whole number from 0. Default `2000`.

- seed:

  `NULL` (the draws follow
  [`set.seed()`](https://rdrr.io/r/base/Random.html)) or a whole number
  from 0.

## Value

An object of class `agemix`, a list: `curve` (`age`, `agg` the
aggregate, then the types' curves; with `curves`), `cov` (the covariance
across types between ages, a matrix named by age; with `curves`) and
`panel` (`cov`, `p` the permutation p-value, `NA` without permutations,
`n`, `nperm`; with `panel`); the parts not asked for are `NULL`.

## Details

With \\f_k(a)\\ the curve of type \\k\\ at age \\a\\ and \\w_k\\ its
share (\\\sum_k w_k = 1\\), the aggregate curve and the covariance
across types are \$\$\bar f(a) = \sum_k w_k f_k(a), \qquad C(a, b) =
\sum_k w_k \\f_k(a) - \bar f(a)\\\\f_k(b) - \bar f(b)\\.\$\$ With a
panel of \\n\\ individuals with outcomes \\y\_{i1}\\, \\y\_{i2}\\ at two
ages, the observed covariance is \\n^{-1} \sum_i y\_{i1} y\_{i2} - \bar
y_1 \bar y_2\\ (divisor \\n\\). The test permutes the second age's
outcomes `nperm` times; `p` is \\(1 + G) / (1 + B)\\, with \\B\\ =
`nperm` and \\G\\ the permutations whose covariance is at least the
observed one in absolute value (two-sided).

A small `p` says the panel's outcomes at the two ages go together more
than one type with independent ages would allow; it does not say how
many types there are, nor which person belongs to which.

Errors: neither `curves` (with `shares`) nor `panel`; `curves` with no
age, more than 30 types, or a value that is not finite; `shares` below 0
or not summing to 1; `ages` not one per row; `panel` not two columns of
finite numbers, or fewer than three rows; `nperm` not a whole number
from 0; `seed` not `NULL` or a whole number from 0.

## Setting and notation

Types \\k = 1, \dots, K\\ (columns of `curves`, \\K \le 30\\), ages
\\a\\ (rows; `ages`, or \\1, 2, \dots\\), \\f_k(a)\\ the mean outcome of
type \\k\\ at age \\a\\ and \\w_k \ge 0\\ its share (`shares`). In the
panel, individuals \\i = 1, \dots, n\\ with outcomes \\y\_{i1},
y\_{i2}\\ (the two columns of `panel`); \\B\\ = `nperm` permutations
\\\sigma_b\\. The model behind the test: given the type, \\y\_{i1}\\ and
\\y\_{i2}\\ are independent with means \\f_k(a_1), f_k(a_2)\\, so
\\\mathrm{Cov}(y\_{i1}, y\_{i2}) = C(a_1, a_2)\\, which is 0 with one
type.

## Test

\\H_0\\: \\y\_{i1}\\ and \\y\_{i2}\\ independent (one type). The
statistic is the observed covariance \\c_0\\ above; \\c_b\\ the same
with \\y\_{\sigma_b(i)2}\\ in place of \\y\_{i2}\\, and \$\$p =
\frac{1 + \\\\b : \|c_b\| \ge \|c_0\| - 10^{-12}\\}{1 + B},\$\$ a
two-sided Monte Carlo permutation p-value, valid at any \\n\\ under
exchangeability (the \\10^{-12}\\ counts ties of the rounding as ties).
`p` is `NA` with \\B = 0\\.

## Algorithm

The shares are checked to sum to 1 within \\10^{-8}\\; the sums of the
aggregate, the covariance and the panel covariance are compensated
(Kahan) sums; \\C\\ is formed for \\a \le b\\ and mirrored, \\O(K A^2)\\
for \\A\\ ages. Each permutation is a Fisher-Yates shuffle of the second
column drawn from the package's own generator, seeded from `seed` (or,
with `seed = NULL`, from R's stream), \\O(B n)\\ in all.

## Assumptions

The covariance argument needs independence of the ages within a type (no
state dependence: offending at one age does not raise offending at the
next within a type). With state dependence a single type gives a
covariance too, so a small `p` does not prove several types. The
permutation test assumes the individuals are exchangeable under \\H_0\\;
it is not adjusted for covariates or exposure time.

## References

Moffitt, T. E. (1993). Adolescence-limited and life-course-persistent
antisocial behavior: a developmental taxonomy. *Psychological Review*,
100(4), 674-701.
[doi:10.1037/0033-295X.100.4.674](https://doi.org/10.1037/0033-295X.100.4.674)

Gottfredson, M. R. and Hirschi, T. (1990). *A General Theory of Crime*.
Stanford, CA: Stanford University Press.
[doi:10.1515/9781503621794](https://doi.org/10.1515/9781503621794)

## See also

[`cumrsk()`](https://rootcoder007.github.io/crimlab/reference/cumrsk.md)
for the share of a cohort with a first event.

## Examples

``` r
ages <- 12:30
al <- dnorm(ages, 17, 2)
lcp <- rep(0.08, length(ages))
r <- agemix(cbind(al = al, lcp = lcp), c(0.8, 0.2), ages)
r$cov["15", "25"]
#> [1] -0.0005241738
```
