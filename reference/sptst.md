# Andresen's spatial point pattern test

Compares where two point patterns fall over the same areal units
(Andresen 2009): for each unit, the difference between its share of the
test pattern `b` and its share of the base pattern `a`, with a bootstrap
p-value from multinomial resamples of each pattern; the S index is the
share of units whose difference is not significant (1: the patterns are
alike everywhere).

## Usage

``` r
sptst(a, b, nboot = 200, seed = NULL, alpha = 0.05, scale = 100)
```

## Arguments

- a, b:

  The counts of the base and the test pattern by unit: whole numbers
  from 0; `NA` in either leaves the unit out (counted, never taken as
  0).

- nboot:

  The number of bootstrap resamples: a whole number from 1 (default
  200).

- seed:

  `NULL` to draw the simulations' seed from R's generator (so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes them), or one
  whole number from 0.

- alpha:

  The level of each unit's test, strictly between 0 and 1 (default
  0.05).

- scale:

  The multiplier of the differences (100: percentage points). Default
  100.

## Value

A list: `units`, a data frame with one row per unit of `diff`, `p` and
`flag` (the sign of a significant difference, 0 otherwise; `NaN` without
a p-value); `glob`, a named vector: units `left` out, `empty` in both,
`elig`ible and `flagged`, the S index `s`, its `z` against `1 - alpha`,
the exact `p` of so many flags and `nboot`.

## Details

With totals \\N_a\\, \\N_b\\ over the units used and \\c\\ = `scale`,
unit \\i\\ has \\D_i = c (b_i / N_b - a_i / N_a)\\. Each resample draws
\\N_a\\ points over the units with probabilities \\a_i / N_a\\, and
\\N_b\\ with \\b_i / N_b\\; with \\\bar D_i^\*\\ the mean of the
resampled differences, \$\$p_i = \frac{1 + \\\\\|D_i^\* - \bar D_i^\*\|
\ge \|D_i\|\\}{nboot + 1}.\$\$ Over the \\E\\ eligible units (not empty
in both) with \\F\\ flagged at \\p_i \le \alpha\\, \\S = 1 - F / E\\,
\\z = (S - (1 - \alpha)) / \sqrt{\alpha (1 - \alpha) / E}\\ and \\p =
P(X \ge F)\\, \\X\\ Binomial\\(E, \alpha)\\. Units are tested one by
one, so about \\\alpha E\\ flags are expected when the patterns are
alike.

**Notation.** Units \\i = 1, \dots, n\\ with counts \\a_i\\ (base) and
\\b_i\\ (test); the units used are those with neither count missing; a
unit is eligible when \\a_i + b_i \> 0\\.

**Algorithm.** Each resample draws the two multinomials by Walker's
alias method (the package's generator seeded by `seed`). The resamples
are streamed twice from the same seed, the first time for \\\bar
D_i^\*\\, the second to count the centred resamples, so memory is linear
in the number of units.

**Assumptions.** Points independent given their unit shares (the
multinomial); the per-unit tests are not adjusted for multiplicity, and
the binomial `p` treats the units' flags as independent, which the fixed
totals make only approximately true.

Errors: counts that are not whole numbers from 0, `nboot` below 1,
`alpha` outside (0, 1), `scale` not positive.

## References

Andresen, M. A. (2009). Testing for similarity in area-based spatial
patterns: a nonparametric Monte Carlo approach. *Applied Geography*,
29(3), 333-345.
[doi:10.1016/j.apgeog.2008.12.004](https://doi.org/10.1016/j.apgeog.2008.12.004)

## Examples

``` r
set.seed(1)
a <- rpois(30, 10)
b <- rpois(30, 10)
sptst(a, b, nboot = 199, seed = 1)$glob
#>        left       empty        elig     flagged           s           z 
#>   0.0000000   0.0000000  30.0000000   2.0000000   0.9333333  -0.4188539 
#>           p       nboot 
#>   0.4464579 199.0000000 
```
