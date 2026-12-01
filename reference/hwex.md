# Exact test of Hardy-Weinberg proportions

Tests, marker by marker, whether the genotypes of a sample (an allele
frequency database, say) are in Hardy-Weinberg proportions, by the exact
conditional test given the allele counts: exactly for two alleles, by
permutation of the alleles for more. A database is checked this way
before its frequencies are multiplied into match probabilities (Weir
2020, section 11.3.1); a small p-value says the genotypes are not
independent pairs of alleles, through population structure, typing error
(allele drop-out, null alleles) or chance among many markers.

## Usage

``` r
hwex(geno, nsim = 10000, seed = NULL, narm = FALSE)
```

## Arguments

- geno:

  The genotypes: a data frame with columns `locus`, `a1` and `a2`, one
  row per person and marker.

- nsim:

  The number of permutations for markers of more than two alleles: a
  whole number from 1 to 1e7. Default `10000`.

- seed:

  `NULL` (one is drawn from R's generator) or a whole number from 0 to
  2147483647.

- narm:

  `TRUE` to drop rows with a missing allele.

## Value

A list: `tab`, a data frame with one row per marker: `locus`, `n`,
`nall` (alleles seen), `het`, `ehet`, `p`, `se` (0 when exact) and
`mthd` (`"exact"`, `"perm"` or `"mono"`); and `seed`, the seed used.

Errors: `geno` not such a data frame; missing alleles without `narm`.

## Setting and notation

At a marker, \\n\\ people, allele counts \\n_1, \dots, n_k\\ (\\\sum n_u
= 2n\\), genotype counts \\n\_{uv}\\ (\\u \le v\\) and \\H = \sum\_{u \<
v} n\_{uv}\\ heterozygotes. Null hypothesis: the \\2n\\ alleles are
paired at random.

## Test

Given the allele counts, under the null every pairing of the \\2n\\
alleles is equally likely, so the genotype counts have the conditional
probability (Levene 1949) \$\$P(\\n\_{uv}\\ \mid \\n_u\\) = \frac{n!\\
\prod_u n_u!\\ 2^H}{(2n)!\\ \prod\_{u \le v} n\_{uv}!}.\$\$ The p-value
is the total probability of the tables no more probable than the
observed one (a relative tolerance of \\10^{-7}\\ counts ties as equal),
the test of Wigginton, Cutler and Abecasis (2005). For two alleles every
table is enumerated (by \\H\\, of the parity of the minor count) and the
p-value is exact. For more alleles the alleles are permuted `nsim` times
(Guo and Thompson 1992), each permutation the order of \\2n\\ uniforms
from
[`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)
at a seed of its own, \\\lfloor 2^{52} u_s \rfloor\\ with \\u_s\\ the
\\s\\-th of `cunif(nsim, seed + j - 1)` for the \\j\\-th marker (the
alleles listed as all first alleles, then all second alleles), paired as
(1, 2), (3, 4), ..., and the p-value is the share of permutations whose
table is no more probable than the observed; `se` is its binomial
standard error \\\sqrt{p(1 - p)/\mathrm{nsim}}\\. The command line draws
the same permutations and gives the same p-values.

## Edge cases

A marker with one allele has p-value 1. Rows with a missing allele are
dropped with `narm = TRUE`. `ehet` is \\n(1 - \sum_u \hat p_u^2)\\, the
heterozygotes expected at the sample's allele proportions.

## Assumptions

Unrelated people sampled at random; one test per marker, so with many
markers some small p-values are expected by chance (see
[`p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)).

## Algorithm

Two alleles: the probabilities of every table with the observed allele
counts, by \\H\\, summed where they do not exceed the observed one. More
alleles: `nsim` permutations as above, \\O(\mathrm{nsim}\\ n)\\ per
marker; no stopping rule.

## References

Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, chapter 11, section 11.3.1. Chapman and Hall/CRC, Boca
Raton.
[doi:10.1201/9780367527709-11](https://doi.org/10.1201/9780367527709-11)

Levene, H. (1949). On a matching problem arising in genetics. *The
Annals of Mathematical Statistics*, 20(1), 91-94.
[doi:10.1214/aoms/1177730093](https://doi.org/10.1214/aoms/1177730093)

Guo, S. W. and Thompson, E. A. (1992). Performing the exact test of
Hardy-Weinberg proportion for multiple alleles. *Biometrics*, 48(2),
361-372. [doi:10.2307/2532296](https://doi.org/10.2307/2532296)

Wigginton, J. E., Cutler, D. J. and Abecasis, G. R. (2005). A note on
exact tests of Hardy-Weinberg equilibrium. *American Journal of Human
Genetics*, 76(5), 887-893.
[doi:10.1086/429864](https://doi.org/10.1086/429864)

## See also

[`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md),
[`betaw()`](https://rootcoder007.github.io/crimlab/reference/betaw.md).

## Examples

``` r
g <- data.frame(locus = "A", a1 = c("a", rep("a", 8), "b"),
                a2 = c("a", rep("b", 8), "b"))
hwex(g)
#> $tab
#>   locus  n nall het ehet         p se  mthd
#> 1     A 10    2   8    5 0.1998095  0 exact
#> 
#> $seed
#> [1] 264592119
#> 
```
