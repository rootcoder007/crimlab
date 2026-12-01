# Allele-matching estimates of population structure and kinship

Estimates the coancestry \\\theta\\ of the sampling formula from allele
counts of several populations, as the population-specific
\\\hat\beta_i\\ and their average \\\hat\beta_W\\ (Weir 2020, section
12.2.1; Goudet, Kay and Weir 2018), or the kinship of every pair of
people from SNP allele dosages (section 12.2.3; Weir and Goudet 2017).
Both measure relationship relative to the average pair of the reference
set, so they can be negative.

## Usage

``` r
betaw(cnt = NULL, dose = NULL, narm = FALSE)
```

## Arguments

- cnt:

  Allele counts of populations: a data frame with columns `pop`,
  `locus`, `allele` and `n` (whole numbers from 0), or `NULL`.

- dose:

  SNP dosages: a numeric matrix with one row per individual (row names
  name them) and one column per SNP, values 0, 1 or 2, or `NULL`. Give
  exactly one of `cnt` and `dose`.

- narm:

  With `dose`: `TRUE` to drop SNPs with a missing dosage. Default
  `FALSE`.

## Value

With `cnt`, a list: `pop`, a data frame (`pop`, `beta`); `betaw`;
`locus`, a data frame (`locus`, `mb`). With `dose`, a list: `beta`, the
symmetric matrix of \\\hat\beta\_{jj'}\\; `mb`, the \\\tilde M\_{Bl}\\
by SNP; `nsnp`.

## Details

Errors: both or neither input; counts not whole numbers from 0; fewer
than two populations, or two individuals; a population with fewer than
two alleles at a locus; dosages not 0, 1 or 2.

## Setting and notation

Loci (or SNPs) \\l\\, populations \\i = 1, \dots, r\\ (\\r\\ those
present at the locus), allele types \\u\\, individuals \\j\\; \\\tilde
M\\ a matching proportion (within a population or pair, and \\\tilde
M_B\\ between), \\\hat\beta\\ the estimate. The estimand is \\\beta_i =
(\theta_i - \theta_B) / (1 - \theta_B)\\, the probability of identity by
descent within population \\i\\ relative to that between populations
(Weir and Goudet 2017).

## Populations

At locus \\l\\, population \\i\\ has \\n\_{il}\\ alleles of which
\\n\_{ilu}\\ are of type \\u\\, sample proportions \\\tilde p\_{ilu}\\.
The matching proportion of two distinct alleles drawn from population
\\i\\ (without regard to who carries them) and the average over pairs of
distinct populations of the matching proportion of one allele from each
are \$\$\tilde M\_{il} = \frac{\sum_u n\_{ilu}(n\_{ilu} -
1)}{n\_{il}(n\_{il} - 1)}, \qquad \tilde M\_{Bl} = \frac{1}{r(r - 1)}
\sum\_{i \ne i'} \sum_u \tilde p\_{ilu} \tilde p\_{i'lu},\$\$ with \\r\\
the number of populations, and, over loci (numerator and denominator
summed separately, as section 12.2.3 combines SNPs), \$\$\hat\beta_i =
\frac{\sum_l (\tilde M\_{il} - \tilde M\_{Bl})}{\sum_l (1 - \tilde
M\_{Bl})}, \qquad \hat\beta_W = \frac1r \sum_i \hat\beta_i.\$\$ A
population missing at a locus is left out of that locus's sums.

## Individuals

With dosages \\X\_{jl} \in \\0, 1, 2\\\\ (copies of one allele of SNP
\\l\\), the matching proportion of individuals \\j \ne j'\\ is \\\tilde
M\_{jj'l} = \[1 + (X\_{jl} - 1)(X\_{j'l} - 1)\]/2\\, \\\tilde M\_{Bl}\\
its average over all pairs \\j \ne j'\\, and \$\$\hat\beta\_{jj'} =
\frac{\sum_l (\tilde M\_{jj'l} - \tilde M\_{Bl})}{\sum_l (1 - \tilde
M\_{Bl})}.\$\$ The diagonal is `NA` (the inbreeding of an individual is
not estimated here). SNPs with a missing dosage are dropped with
`narm = TRUE`.

## Algorithm

Populations: per locus, the table of counts by population and allele,
\\\tilde M\_{il}\\ for each population with a count, \\\tilde M\_{Bl}\\
from the products of the proportions of distinct populations (the square
of the summed proportions less the sum of the squares, over \\r(r -
1)\\), then the ratio of sums over loci (for each population, the loci
where it is present). Individuals: with \\Y = X - 1\\, \\\sum_l \tilde
M\_{jj'l} = (L + (Y Y^\top)\_{jj'}) / 2\\ for all pairs at once, and
\\\tilde M\_{Bl}\\ from the column sums by the same sum-of-squares
identity. Closed forms, \\O(n^2 L)\\ for \\n\\ individuals and \\L\\
SNPs.

## Assumptions

Random samples of the populations (or individuals of the reference set);
no standard errors are given (Goudet et al. 2018 use resampling of
loci). The value describes the samples relative to their own average, so
it changes with the reference set.

## References

Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H. and
Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 12,
sections 12.2.1 and 12.2.3. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-12](https://doi.org/10.1201/9780367527709-12)

Weir, B. S. and Goudet, J. (2017). A unified characterization of
population structure and relatedness. *Genetics*, 206(4), 2085-2103.
[doi:10.1534/genetics.116.198424](https://doi.org/10.1534/genetics.116.198424)

Goudet, J., Kay, T. and Weir, B. S. (2018). How to estimate kinship.
*Molecular Ecology*, 27(20), 4121-4135.
[doi:10.1111/mec.14833](https://doi.org/10.1111/mec.14833)

## See also

[`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md) for
the sampling formula that takes the estimate.

## Examples

``` r
cnt <- data.frame(pop = rep(c("P1", "P2"), each = 2), locus = "L",
                  allele = c("a", "b", "a", "b"), n = c(50, 50, 90, 10))
betaw(cnt)
#> $pop
#>   pop        beta
#> 1  P1 -0.01010101
#> 2  P2  0.63636364
#> 
#> $betaw
#> [1] 0.3131313
#> 
#> $locus
#>   locus  mb
#> 1     L 0.5
#> 
```
