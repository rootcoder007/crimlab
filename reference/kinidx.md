# Kinship index

The weight of two DNA profiles for a stated relationship against no
relationship, locus by locus and overall. Loci are taken as independent;
there is no allowance for mutation; coancestry enters through `theta`.
See `proof("kinidx")`.

## Usage

``` r
kinidx(g1, g2, freq, rel = "parent", theta = 0)
```

## Arguments

- g1, g2:

  The two genotypes: two-column matrices of allele labels, one row per
  locus (row names name the loci), or two alleles for one locus.

- freq:

  The population frequencies of the alleles of `g1`, same shape. When
  `g1`, `g2` and `freq` all have row names, their rows are matched to
  `g1` by locus name (an error lists loci that differ); otherwise by
  position, so only names protect against a mismatch.

- rel:

  The relationship: `"parent"`, `"sibling"`, `"half"` (half siblings,
  grandparent or uncle) or `"cousin"`, or the three probabilities of
  sharing 0, 1 and 2 alleles by descent. Names are matched exactly, in
  lower case. Default `"parent"`.

- theta:

  The coancestry coefficient: one number from 0 up to, not including, 1
  (0, the default, ignores population structure).

## Value

A list: `locus`, a data frame with `locus` and `idx`; `log10idx`, the
base-10 logarithm of the combined index; and `post`, the probability of
the relationship at even prior odds.

Errors: genotypes or frequencies of different shapes, or loci whose
names differ; a frequency not above 0 and at most 1, or two different
frequencies for the alleles of a homozygote; a `rel` that is not one of
the names nor three probabilities from 0 that sum to 1; a `theta`
outside \\\[0, 1)\\.

## Details

With \\k_0, k_1, k_2\\ the probabilities that the two people share 0, 1
and 2 alleles identical by descent under the stated relationship, the
index at a locus is \$\$\mathrm{KI} = k_0 + k_1 \frac{P(G_2 \mid G_1,
1)}{P(G_2)} + k_2 \frac{P(G_2 \mid G_1, 2)}{P(G_2)},\$\$ with \\P(G_2)\\
the product-rule chance of the second genotype and \\P(G_2 \mid G_1,
j)\\ its chance given the first when \\j\\ alleles are shared by
descent. For \\G_1 = ab\\ with frequencies \\p_a, p_b\\, the second
ratio is \\1/(2 p_a p_b)\\ when \\G_2 = G_1\\ is heterozygous,
\\1/p_a^2\\ when it is the homozygote \\aa\\, and 0 otherwise; the first
adds, for each allele of \\G_1\\ that \\G_2\\ carries, \\1/(4 p)\\ (or
\\1/(2 p)\\ when \\G_2\\ is homozygous), with \\p\\ that allele's
frequency. The named relationships use \\(k_0, k_1, k_2)\\ = (0, 1, 0)
for parent and child, (1/4, 1/2, 1/4) for full siblings, (1/2, 1/2, 0)
for half siblings, grandparent or uncle, and (3/4, 1/4, 0) for first
cousins. The combined index is the product over loci, \\\mathrm{KI} =
\prod_l \mathrm{KI}\_l\\, and `post` is \\\mathrm{KI} / (1 +
\mathrm{KI})\\, the probability of the relationship when it and no
relationship were equally likely beforehand.

## Coancestry

With \\\theta\\ = `theta` above 0, the alleles of the two people that
are not identical by descent are drawn by the sampling formula \$\$\Pr(y
\mid n_y \text{ of } n) = \frac{n_y \theta + (1 - \theta) p_y}{1 +
(n - 1) \theta}\$\$ (Weir 2020, eq. 12.3), as Weir (2020, sec. 12.2.2.1)
does for related people in a structured population. For \\G_1 = ab\\ and
\\G_2 = cd\\, with \\\Pr(\cdot \mid S)\\ the formula after the alleles
\\S\\, \$\$\begin{aligned} P_0 &= m \Pr(c \mid ab) \Pr(d \mid abc), \\
P_1 &= \sum\_{(x, y)} \frac{n_x(ab)}{2} \Pr(y \mid ab), \\ \mathrm{KI}
&= k_0 + k_1 \frac{P_1}{P_0} + k_2 \frac{1(G_2 = G_1)}{P_0},
\end{aligned}\$\$ where \\m\\ is 2 for a heterozygous \\G_2\\ and 1
otherwise, the sum runs over the orderings \\(x, y)\\ of \\G_2\\ (one
for a homozygote: \\x\\ the allele shared by descent, \\y\\ the other),
and \\n_x(ab)\\ counts \\x\\ in \\G_1\\. With \\\theta = 0\\ this is the
index above. For example \\G_1 = uv\\, \\G_2 = uw\\ gives \\k_0 + k_1
(1 + 2\theta) / (4 \[\theta + (1 - \theta) p_u\])\\. The frequency of an
allele of \\G_2\\ that \\G_1\\ lacks cancels, so `freq` still holds only
those of `g1`.

The index weighs the DNA for one relationship against one alternative;
it is not the probability that the people are related, and `post`
depends on prior odds of 1 that a court or analyst may not accept.
Frequencies must come from a database for the relevant population; a
locus with a mutation between true relatives can give an index of 0.

The k-coefficients and the ratios of a relationship against unrelated
are Tables 12.1 to 12.3 of Weir (2020, ch. 12); sec. 12.2.2.1 there adds
population structure (\\\theta\\).

## Setting and notation

Two people with genotypes \\G_1\\ (`g1`) and \\G_2\\ (`g2`) at loci
\\l\\; \\p_a, p_b\\ the frequencies of the alleles of \\G_1\\ (`freq`);
\\(k_0, k_1, k_2)\\ of `rel`; \\\theta\\ the coancestry coefficient.
\\\mathrm{KI}\_l\\ the index of locus \\l\\, \\\mathrm{KI}\\ their
product.

## Algorithm

Closed forms locus by locus, the product as a sum of base-10 logarithms;
no iteration.

## Assumptions

Independent loci, Hardy-Weinberg proportions, no mutation, no relatives
other than the stated one, frequencies known without error.

## References

Evett, I. W. and Weir, B. S. (1998). *Interpreting DNA Evidence:
Statistical Genetics for Forensic Scientists*. Sinauer Associates,
Sunderland, MA. Chapter 7.

Weir, B. S., Anderson, A. D. and Hepler, A. B. (2006). Genetic
relatedness analysis: modern data and new challenges. *Nature Reviews
Genetics*, 7(10), 771-780.
[doi:10.1038/nrg1960](https://doi.org/10.1038/nrg1960)

Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H. and
Tackett, M. (eds.), *Handbook of Forensic Statistics*, ch. 12. Chapman
and Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
[doi:10.1201/9780367527709-12](https://doi.org/10.1201/9780367527709-12)

## See also

[`patidx()`](https://rootcoder007.github.io/crimlab/reference/patidx.md)
for paternity with the mother typed,
[`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md) for
a match with an unrelated person or (`rel`) a relative.

## Examples

``` r
kinidx(g1 = c(12, 14), g2 = c(12, 14), freq = c(0.1, 0.2), rel = "sibling")
#> $locus
#>   locus   idx
#> 1     1 8.375
#> 
#> $log10idx
#> [1] 0.9229848
#> 
#> $post
#> [1] 0.8933333
#> 
kinidx(g1 = c(12, 14), g2 = c(12, 15), freq = c(0.1, 0.2), rel = "half",
       theta = 0.03)$locus
#>   locus      idx
#> 1     1 1.543307
```
