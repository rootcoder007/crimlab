# Match probability of a Y-STR or mitochondrial haplotype

The chance that an unrelated man (Y chromosome) or person (mitochondrial
DNA) of the same population carries a haplotype seen in the person of
interest, from how often it appears in a database, with the coancestry
correction of Balding and Nichols. Lineage markers are inherited whole,
so loci are not multiplied: the haplotype is counted as one type.

## Usage

``` r
hapmp(x, n, theta = 0, mthd = c("aug", "count", "cp"), level = 0.95)
```

## Arguments

- x:

  The number of copies of the haplotype in the database: whole numbers
  from 0.

- n:

  The size of the database: whole numbers from 1, not below `x`.

- theta:

  The coancestry coefficient: one number from 0, below 1. Default `0`.

- mthd:

  `"aug"`, `"count"` or `"cp"`, as in Details. Default `"aug"`.

- level:

  The one-sided confidence level of `"cp"`: one number in (0, 1).
  Default `0.95`.

## Value

A data frame, one row per case: `x`, `n`, `pi` (the estimate of
\\\pi_A\\), `mp` (the match probability), `lr` (its reciprocal) and
`log10lr`.

Errors: counts that are not whole numbers in range; `x` of 0 with
`"count"`; `theta` or `level` out of range.

## Setting and notation

A database of \\n\\ haplotypes holds \\x\\ copies of haplotype \\A\\,
the type of the person of interest (the person's own entry not counted).
\\\pi_A\\ is the population proportion of \\A\\ and \\\theta\\ the
chance that two haplotypes drawn from the population are identical by
descent (for 20 Y-STR loci of order \\10^{-5}\\, Weir 2020).

## Estimator

The match probability is equation 11.4 of Weir (2020), \$\$P(A \mid A) =
\theta + (1 - \theta)\\\hat\pi_A,\$\$ and the ratio is its reciprocal.
`mthd` chooses \\\hat\pi_A\\: `"aug"`, the count with the person of
interest's haplotype added, \\(x + 1)/(n + 1)\\; `"count"`, \\x / n\\
(needs \\x \> 0\\); `"cp"`, the one-sided upper Clopper-Pearson bound at
`level`, \$\$\hat\pi_A = B^{-1}(\mathrm{level};\\ x + 1,\\ n - x),\$\$
the quantile of the beta distribution (\\1 - (1 -
\mathrm{level})^{1/n}\\ when \\x = 0\\; 1 when \\x = n\\). The bound is
the largest proportion not rejected by the exact binomial test of one
side, so the ratio it gives is a lower bound for the ratio at the
population proportion with confidence `level`.

## Variance and intervals

None beyond `"cp"`, which is itself the interval end.

## Assumptions

The database is a random sample of the relevant population, and
\\\theta\\ describes the relationship of the person of interest's
lineage to that population. Close paternal (Y) or maternal (mtDNA)
relatives share the haplotype by descent and are not covered.

## Edge cases

Inputs are recycled to the longest length. \\x\\ may be 0 (an unseen
haplotype) except with `"count"`. For a haplotype never seen the match
probability tends to \\\theta\\ as the database grows.

## Relation to other functions

[`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md) is
the autosomal counterpart, multiplied over loci;
[`smlci()`](https://rootcoder007.github.io/crimlab/reference/smlci.md)
gives two-sided intervals for \\x / n\\.

## Algorithm

Closed forms case by case; the Clopper-Pearson bound by the beta
quantile function (`qbeta`).

## References

Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, chapter 11, section 11.3.4, equation 11.4. Chapman and
Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-11](https://doi.org/10.1201/9780367527709-11)

Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
fiducial limits illustrated in the case of the binomial. *Biometrika*,
26(4), 404-413.
[doi:10.1093/biomet/26.4.404](https://doi.org/10.1093/biomet/26.4.404)

## See also

[`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md),
[`smlci()`](https://rootcoder007.github.io/crimlab/reference/smlci.md).

## Examples

``` r
hapmp(x = 0, n = 2e5, theta = 1e-5, mthd = "cp")
#>   x     n           pi          mp       lr  log10lr
#> 1 0 2e+05 1.497855e-05 2.49784e-05 40034.59 4.602435
hapmp(x = c(0, 3), n = 2e5)
#>   x     n           pi           mp        lr  log10lr
#> 1 0 2e+05 4.999975e-06 4.999975e-06 200001.00 5.301032
#> 2 3 2e+05 1.999990e-05 1.999990e-05  50000.25 4.698972
```
