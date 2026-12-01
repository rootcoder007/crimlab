# Semi-continuous DNA mixture likelihood ratio (drop-out and drop-in)

The weight of a DNA profile, possibly a mixture of low template, for one
account of its contributors against another, from which alleles were
seen, allowing alleles of a contributor to drop out and foreign alleles
to drop in: the semi-continuous model (Gill et al. 2006; Gill and Haned
2013) that Weir (2020, section 11.4.1) describes. Peak heights are not
used
([`gmixlr()`](https://rootcoder007.github.io/crimlab/reference/gmixlr.md)
uses them); with no drop-out and no drop-in the ratio is that of
[`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md).

## Usage

``` r
semilr(
  alle,
  freq,
  ref = NULL,
  hp = NULL,
  nc,
  hd = NULL,
  d = 0.1,
  pc = 0.05,
  theta = 0
)
```

## Arguments

- alle:

  The alleles seen: a data frame with columns `locus` and `allele`. A
  marker of `freq` with no allele seen counts (everything dropped out).

- freq:

  The allele frequencies: a data frame with columns `locus`, `allele`
  and `freq`; every allele seen must be listed.

- ref:

  `NULL` (the default) for none, or reference profiles: a data frame
  with columns `id`, `locus`, `a1` and `a2`. Every profile typed at a
  marker conditions the unknowns' genotypes when `theta` is above 0.

- hp, hd:

  The ids of the profiles of `ref` that contribute under each account
  (`NULL`: none).

- nc:

  The number of contributors: one whole number from 1 to 5.

- d:

  The drop-out chance per allele copy: from 0, below 1 (default 0.1).

- pc:

  The drop-in chance per marker: from 0, below 1 (default 0.05).

- theta:

  The coancestry coefficient: from 0, below 1 (default 0).

## Value

A list: `lr`, `log10lr` and `locus`, a data frame (`locus`, `lp`, `ld`,
the likelihoods under each account, and `log10lr`).

## Setting and notation

At marker \\l\\: \\E\\ the set of alleles seen; contributors \\k = 1,
\dots, n_c\\, those of the account's list (`hp` or `hd`) with their
reference genotypes, the rest unknown people whose genotypes \\g\\ are
summed over; \\m_a(g)\\ the number of copies of allele \\a\\ among all
contributors. \\D\\ (`d`) is the chance that one copy of an allele drops
out, independently of the others (a homozygote drops out with \\D^2\\);
\\C\\ (`pc`) the drop-in chance, \\p_a\\ the frequencies. Alleles not
seen are taken together as one allele \\Q\\ of frequency \\1 - \sum\_{a
\in E} p_a\\, which is exact: all their copies must drop out whichever
they are.

## Estimator

\$\$P(E \mid g) = \Delta(g) \prod\_{a \in E,\\ m_a \> 0} (1 - D^{m_a})
\prod\_{a \notin E,\\ m_a \> 0} D^{m_a},\$\$ with the drop-in factor
\\\Delta(g) = 1 - C\\ when every allele seen is carried by a contributor
and \\\Delta(g) = \prod\_{a \in E,\\ m_a = 0} C p_a\\ otherwise: the
LRmix convention (Haned 2011): an allele seen that a contributor carries
is that contributor's, each allele seen that no contributor carries is a
drop-in. The marker's likelihood is \\L = \sum_g P(g) P(E \mid g)\\ with
\\P(g)\\ the product, over the unknowns' alleles drawn in turn, of the
sampling formula \$\$\frac{x_a \theta + (1 - \theta) p_a}{1 + (n -
1)\theta},\$\$ \\x_a\\ the copies of \\a\\ among the \\n\\ alleles of
every profile in `ref` typed at the marker and of the unknowns drawn
before, times 2 for each heterozygous unknown. Markers are independent:
\$\$\mathrm{LR} = \prod_l \frac{L_l(H_p)}{L_l(H_d)}.\$\$

## Algorithm, assumptions and limits

Exact enumeration of the unknowns' genotypes over the alleles seen and
\\Q\\: \\(K(K + 1)/2)^u\\ terms for \\K\\ such alleles and \\u\\
unknowns, refused above 2 million at a marker. \\D\\ and \\C\\ are
given, not estimated, the same for every contributor and marker;
integration over \\D\\ is not done. No relatives among the contributors,
no stutter, no degradation. The ratio weighs the two accounts only.
Assumptions: independent drop-out of copies, independent markers,
Hardy-Weinberg (or the coancestry formula) for the unknowns, and the
number of contributors known.

Errors: an allele seen that is not in `freq`; a contributor without a
genotype at a marker; more listed contributors than `nc`; too many
genotype combinations.

## References

Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, chapter 11, section 11.4.1. Chapman and Hall/CRC, Boca
Raton.
[doi:10.1201/9780367527709-11](https://doi.org/10.1201/9780367527709-11)

Gill, P., Brenner, C. H., Buckleton, J. S., Carracedo, A., Krawczak, M.,
Mayr, W. R., Morling, N., Prinz, M., Schneider, P. M. and Weir, B. S.
(2006). DNA commission of the International Society of Forensic
Genetics: recommendations on the interpretation of mixtures. *Forensic
Science International*, 160(2-3), 90-101.
[doi:10.1016/j.forsciint.2006.04.009](https://doi.org/10.1016/j.forsciint.2006.04.009)

Gill, P. and Haned, H. (2013). A new methodological framework to
interpret complex DNA profiles using likelihood ratios. *Forensic
Science International: Genetics*, 7(2), 251-263.
[doi:10.1016/j.fsigen.2012.11.002](https://doi.org/10.1016/j.fsigen.2012.11.002)

## See also

[`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md),
[`gmixlr()`](https://rootcoder007.github.io/crimlab/reference/gmixlr.md),
[`ncpost()`](https://rootcoder007.github.io/crimlab/reference/ncpost.md).

## Examples

``` r
# one marker: the suspect is ab, only a is seen
alle <- data.frame(locus = "L", allele = "a")
freq <- data.frame(locus = "L", allele = c("a", "b"), freq = c(0.1, 0.2))
ref <- data.frame(id = "S", locus = "L", a1 = "a", a2 = "b")
semilr(alle, freq, ref, hp = "S", nc = 1, d = 0.3, pc = 0.05)
#> $lr
#> [1] 4.441278
#> 
#> $log10lr
#> [1] 0.647508
#> 
#> $locus
#>   locus     lp        ld  log10lr
#> 1     L 0.1995 0.0449195 0.647508
#> 
```
