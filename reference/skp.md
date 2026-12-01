# Scott-Knott grouping of measurements

Splits sorted measurements into groups that differ (Scott and Knott
1974) when the variance of one measurement is known, as in the forensic
glass version of Triggs, Curran, Buckleton and Walsh (1997): a segment
is split at the cut with the largest between-groups sum of squares when
that is significant at `alpha`, judged against `nsim` simulated samples
of independent normal values with the known variance (a test of exact
size under that null).

## Usage

``` r
skp(x, s2, alpha = 0.05, nsim = 999, seed = NULL)
```

## Arguments

- x:

  Measurements: finite numbers (refractive indices, say).

- s2:

  The variance of one measurement, on the scale of `x`: positive.

- alpha:

  The level of each split's test, strictly between 0 and 1 (default
  0.05).

- nsim:

  The number of simulated samples per test: a whole number from 1
  (default 999).

- seed:

  `NULL` to draw the simulations' seed from R's generator (so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes them), or one
  whole number from 0.

## Value

An integer vector of group labels, one per measurement in input order,
numbered from 1 in increasing order of the values.

## Details

For a segment of \\k\\ sorted values with mean \\\bar v\\, the split
after the \\i\\-th value has between-groups sum of squares \\B_i = k
C_i^2 / (i (k - i))\\, with \\C_i = \sum\_{l \le i} (v_l - \bar v)\\;
\\B_0 = \max_i B_i\\ (the first maximum on ties) and the statistic is
\$\$\lambda = \frac{\pi}{2 (\pi - 2)} \frac{B_0}{\sigma^2},\$\$
\\\sigma^2 = \\ `s2`. The split is made when \\(1 + \\\\\lambda^\* \ge
\lambda\\) / (nsim + 1) \le \alpha\\, \\\lambda^\*\\ computed on \\k\\
independent normal values of variance \\\sigma^2\\; the two parts are
then examined in turn. Scott and Knott compare \\\lambda\\ with a
chi-square law on \\k / (\pi - 2)\\ degrees of freedom; the simulation
replaces that approximation. Two fragments in one group are consistent
with a common source; the grouping does not say they share one.

**Notation.** Measurements \\x_1, \dots, x_n\\, sorted \\v\_{(1)} \le
\dots \le v\_{(n)}\\; a segment is a run of consecutive sorted values of
length \\k\\; \\\sigma^2\\ the known variance of one measurement.

**Algorithm.** The whole sample is the first segment. A segment with \\k
\ge 2\\ gets \\B_0\\ and \\\lambda\\; the simulated \\\lambda^\*\\ are
drawn (normal values by Box-Muller from the package's generator seeded
by `seed`) and the count stops early as soon as the p-value must exceed
`alpha`. A significant segment is cut at the first maximiser of \\B_i\\
and both parts are examined, the lower first (a depth-first stack), so
groups are numbered in increasing order of their values; a segment that
is not split is a group.

**Assumptions.** The measurements are independent normal with the stated
variance, the same for every fragment; an underestimated `s2` splits too
often. Each split is tested at `alpha`, so the overall error rate of the
grouping is not `alpha`.

Errors: non-finite `x`, `s2` not positive, `alpha` outside (0, 1),
`nsim` below 1.

## References

Scott, A. J. and Knott, M. (1974). A cluster analysis method for
grouping means in the analysis of variance. *Biometrics*, 30(3),
507-512. [doi:10.2307/2529204](https://doi.org/10.2307/2529204)

Triggs, C. M., Curran, J. M., Buckleton, J. S. and Walsh, K. A. J.
(1997). The grouping problem in forensic glass analysis: a divisive
approach. *Forensic Science International*, 85(1), 1-14.
[doi:10.1016/S0379-0738(96)02037-3](https://doi.org/10.1016/S0379-0738%2896%2902037-3)

## Examples

``` r
set.seed(1)
x <- c(rnorm(5, 1.5180, 4e-5), rnorm(5, 1.5195, 4e-5))
skp(x, s2 = 4e-5^2, nsim = 199, seed = 1)
#>  [1] 1 1 1 1 1 2 2 2 2 2
```
