# Kinship of pairs of individuals from SNP genotypes

Estimates the kinship coefficient of every pair of individuals typed at
many biallelic SNPs: by the allele-matching estimator of Weir and Goudet
(2017) described by Weir (2020, sec. 12.2.3), relative to the sample as
reference population, or by the KING-robust estimator of Manichaikul et
al. (2010), which needs no allele frequencies and is robust to
population structure between families.

## Usage

``` r
snpkin(g, method = c("wg", "king"))
```

## Arguments

- g:

  The genotypes: a numeric matrix (or data frame) with one row per
  individual and one column per SNP, values 0, 1, 2 or `NA`; at least
  two rows.

- method:

  `"wg"` (Weir-Goudet allele matching) or `"king"` (KING-robust).
  Default `"wg"`.

## Value

A list: `kin`, the \\n \times n\\ matrix of estimates (row names of `g`
as dimnames); `pairs`, a data frame with one row per pair \\j \< j'\\:
`id1`, `id2`, `kin`, `nsnp` (SNPs typed in both); `method`.

Errors: values other than 0, 1, 2 or `NA`; fewer than two individuals;
with `"wg"`, no SNP where the sample varies.

## Setting and notation

\\X\_{jl} \in \\0, 1, 2\\\\ is the dose of one allele of individual \\j
= 1, \dots, n\\ at SNP \\l = 1, \dots, L\\; \\Z = X - 1\\. The kinship
coefficient \\\theta\_{jj'}\\ is the probability that an allele drawn
from \\j\\ and one from \\j'\\ at a locus are identical by descent (1/4
for parent and child or full sibs, 1/8 for half sibs, 1/2 for an
individual with itself or its identical twin, without inbreeding).

## Estimators

`method = "wg"`: the matching proportion \\\tilde M\_{jj'l} = \\1 +
Z\_{jl} Z\_{j'l}\\/2\\ (0, 1/2 or 1), its average over all ordered pairs
\\j \ne j'\\ typed at SNP \\l\\, \\\tilde M\_{Bl}\\, and
\$\$\hat\beta\_{jj'} = \frac{\sum_l (\tilde M\_{jj'l} - \tilde
M\_{Bl})}{\sum_l (1 - \tilde M\_{Bl})},\$\$ sums over the SNPs typed in
both, numerator and denominator summed separately (Weir 2020).
\\\hat\beta\\ is the kinship relative to the average pair of the sample:
negative for pairs less related than that, and it changes with the
sample chosen as reference. The diagonal is the same formula with \\j =
j'\\.

`method = "king"`, over the SNPs typed in both: \\N\_{Aa,Aa}\\ SNPs
where both are heterozygous, \\N\_{AA,aa}\\ where they are opposite
homozygotes, \\N^{(j)}\_{Aa}\\ the heterozygous SNPs of \\j\\; with
\\j\\ the one with fewer heterozygous SNPs, \$\$\hat\phi\_{jj'} =
\frac{N\_{Aa,Aa} - 2 N\_{AA,aa}}{2 N^{(j)}\_{Aa}} + \frac{1}{2} -
\frac{N^{(j)}\_{Aa} + N^{(j')}\_{Aa}}{4 N^{(j)}\_{Aa}}\$\$ (Manichaikul
et al. 2010, the between-family estimator); `NaN` when the smaller count
is 0. Its diagonal is 1/2.

## Algorithm and assumptions

Matrix products of the indicator matrices of typed, heterozygous and
homozygous genotypes, \\O(n^2 L)\\; missing genotypes drop the SNP for
the pairs involving them only. Unlinked SNPs (linked ones add no bias
but correlate the terms); `"wg"` needs a reference sample of the
population the pair is to be compared with; `"king"` assumes
Hardy-Weinberg proportions within each individual's ancestry. Neither
classifies relationships beyond the second degree reliably (Weir 2020,
sec. 12.2.4); no standard error is given.

## References

Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H. and
Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 12,
section 12.2.3. Chapman and Hall/CRC, Boca Raton. ISBN
978-1-138-29540-7.
[doi:10.1201/9780367527709-12](https://doi.org/10.1201/9780367527709-12)

Weir, B. S. and Goudet, J. (2017). A unified characterization of
population structure and relatedness. *Genetics*, 206(4), 2085-2103.
[doi:10.1534/genetics.116.198424](https://doi.org/10.1534/genetics.116.198424)

Manichaikul, A., Mychaleckyj, J. C., Rich, S. S., Daly, K., Sale, M. and
Chen, W.-M. (2010). Robust relationship inference in genome-wide
association studies. *Bioinformatics*, 26(22), 2867-2873.
[doi:10.1093/bioinformatics/btq559](https://doi.org/10.1093/bioinformatics/btq559)

## See also

[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md),
[`patidx()`](https://rootcoder007.github.io/crimlab/reference/patidx.md),
[`betaw()`](https://rootcoder007.github.io/crimlab/reference/betaw.md).

## Examples

``` r
set.seed(1)
p <- runif(2000, 0.1, 0.9)
par1 <- rbind(rbinom(2000, 1, p), rbinom(2000, 1, p))
par2 <- rbind(rbinom(2000, 1, p), rbinom(2000, 1, p))
kid <- function() {
  par1[cbind(sample(2, 2000, TRUE), 1:2000)] +
    par2[cbind(sample(2, 2000, TRUE), 1:2000)]
}
un <- t(replicate(6, rbinom(2000, 2, p)))
g <- rbind(sib1 = kid(), sib2 = kid(), un)
round(snpkin(g)$kin[1:3, 1:3], 3)
#>        sib1   sib2       
#> sib1  0.481  0.236 -0.012
#> sib2  0.236  0.487 -0.019
#>      -0.012 -0.019  0.474
round(snpkin(g, "king")$kin[1:3, 1:3], 3)
#>       sib1  sib2      
#> sib1 0.500 0.259 0.028
#> sib2 0.259 0.500 0.014
#>      0.028 0.014 0.500
```
