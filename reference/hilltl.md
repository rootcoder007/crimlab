# Tail index of a heavy-tailed count

The exponent `alpha` of a power-law tail, \\P(X = k)\\ proportional to
\\k^{-\alpha}\\ above a threshold `xmin`, as when a few people account
for most repeat placements or most steps of an offender's path are short
and a few very long (Clauset, Shalizi and Newman 2009). For counts the
maximum likelihood estimate of the discrete law is the default, its
normalising constant the Hurwitz zeta function \\\zeta(\alpha,
x\_{min})\\; `approx = TRUE` gives the closed form with \\x\_{min} -
1/2\\, and `discrete = FALSE` the continuous Hill estimator for
measurements such as distances. `ks` is the Kolmogorov-Smirnov distance
between the tail and the fitted law: an exponent is only as good as that
fit. The values at or below 0 are left out.

## Usage

``` r
hilltl(x, xmin = NULL, discrete = TRUE, approx = FALSE, mintl = 3)
```

## Arguments

- x:

  The values: numbers from 0.

- xmin:

  `NULL` (the 50th largest value, or the smallest when there are fewer
  than 50) or the threshold: one positive number.

- discrete:

  `TRUE` for counts, `FALSE` for measurements. Default `TRUE`.

- approx:

  `TRUE` for the closed form for counts instead of the maximum
  likelihood estimate. Default `FALSE`.

- mintl:

  The fewest tail values to fit to: a whole number (at least 2 are
  always needed). Default `3`.

## Value

An object of class `hilltl`, a list: `alpha` and its standard error `se`
(the observed information for the discrete estimate,
`(alpha - 1) / sqrt(n)` otherwise; both `NA` when no fit is made),
`xmin`, `ntl` (the tail size), `ks`, `reliable` (`TRUE` with 50 or more
tail values and an estimate inside the search interval `[1.0001, 25]`)
and `method`.

## Details

With \\x_1, \dots, x_n\\ the values at or above \\x\_{min}\\: for counts
\\\hat\alpha\\ maximises \$\$\ell(\alpha) = -n \log \zeta(\alpha,
x\_{min}) - \alpha \sum_i \log x_i\$\$ on \\\[1.0001, 25\]\\,
\\\zeta(\alpha, x\_{min}) = \sum\_{k \ge 0} (k + x\_{min})^{-\alpha}\\,
with standard error \\1 / \sqrt{-\ell''(\hat\alpha)}\\, the second
derivative taken by a central difference of step \\10^{-4}\\.
`approx = TRUE` gives \\\hat\alpha = 1 + n / \sum_i \log(x_i /
(x\_{min} - 1/2))\\ and `discrete = FALSE` \\\hat\alpha = 1 + n / \sum_i
\log(x_i / x\_{min})\\ (Hill 1975), each with standard error
\\(\hat\alpha - 1) / \sqrt n\\. `ks` is \\\max_x \|S(x) - P(x)\|\\ over
the tail values, \\S\\ the empirical and \\P\\ the fitted distribution
function of the tail (Clauset, Shalizi and Newman 2009, section 3). With
`approx = TRUE` the count \\k\\ carries the mass of the continuous law
on \\\[k - 1/2, k + 1/2\]\\, so \\P(u) = 1 - ((u + 1/2) / (x\_{min} -
1/2))^{1 - \hat\alpha}\\ (Clauset, Shalizi and Newman 2009, appendix B).

## Setting and notation

The symbols above; \\n\\ the tail size (`ntl`), \\\alpha\\ the exponent,
\\P(u)\\ the fitted distribution function of the tail: \\1 -
\zeta(\alpha, u + 1) / \zeta(\alpha, x\_{min})\\ for the discrete law,
\\1 - (u / x_0)^{1 - \alpha}\\ for the closed forms, \\x_0 = x\_{min} -
1/2\\ (`approx`) or \\x\_{min}\\ (`discrete = FALSE`).

## Algorithm

Discrete: golden-section search of the negative log-likelihood on
\\\[1.0001, 25\]\\ until the bracket is below \\10^{-11}(1 + \alpha)\\;
the Hurwitz zeta by direct terms up to \\q + N \ge \max(20, 2s)\\ and
the Euler-Maclaurin tail with ten Bernoulli terms; an estimate within
\\10^{-3}\\ of either end is not `reliable`. The KS distance is taken at
each distinct tail value (for the continuous law also just below it).
Closed forms otherwise.

## Assumptions

The tail above \\x\_{min}\\ follows the power law and the values are
independent; the standard errors are asymptotic and understate the
uncertainty for small tails. `xmin` is taken as given (the default is a
rule of thumb, not the KS-minimising choice of Clauset et al.), and no
goodness-of-fit p-value is computed: `ks` alone does not test the law.

## References

Clauset, A., Shalizi, C. R. and Newman, M. E. J. (2009). Power-law
distributions in empirical data. *SIAM Review*, 51(4), 661-703.
[doi:10.1137/070710111](https://doi.org/10.1137/070710111)

Hill, B. M. (1975). A simple general approach to inference about the
tail of a distribution. *The Annals of Statistics*, 3(5), 1163-1174.
[doi:10.1214/aos/1176343247](https://doi.org/10.1214/aos/1176343247)

## Examples

``` r
set.seed(4)
k <- floor(runif(400)^(-1 / 1.5))
hilltl(k, xmin = 1)
#> hilltl: discrete maximum likelihood
#> alpha 2.146 (se 0.0619), xmin 1, 400 tail values, KS 0.0377
```
