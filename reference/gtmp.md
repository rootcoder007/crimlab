# Genotype match probability

The chance that an unrelated person from the same population shares a
DNA profile, locus by locus and overall. With `theta = 0` this is the
product rule (`p^2` for a homozygote, `2pq` for a heterozygote). A
positive `theta` applies the Balding-Nichols correction for shared
ancestry. That never makes a homozygote match rarer than the product
rule says; it can make a heterozygote match rarer when both alleles are
common. See `proof("gtmp")`.

## Usage

``` r
gtmp(p, q = NULL, hom = FALSE, theta = 0, rel = NULL, f = 0, w = NULL)
```

## Arguments

- p:

  Frequency of the first allele at each locus: numbers above 0 and at
  most 1, optionally named by locus, as a numeric vector, a 1-d table, a
  list of single numbers or a one-row data frame.

- q:

  Frequency of the second allele at each locus; not read where `hom` is
  `TRUE`. Named inputs are matched to `p` by locus name, unnamed ones by
  position (only names protect against a mismatch). `NULL`, the default,
  gives no second allele, which suits homozygous loci only.

- hom:

  `TRUE` where the genotype is homozygous: one value, or one per locus,
  matched to `p` by name when both are named.

- theta:

  The coancestry coefficient: one number from 0 up to, not including, 1.
  Default `0`.

- rel:

  `NULL` (an unrelated alternative source) or the relationship of the
  alternative source to the person, as in
  [`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md):
  `"parent"`, `"sibling"`, `"half"`, `"cousin"`, or the three
  probabilities of sharing 0, 1 and 2 alleles by descent.

- f:

  The inbreeding coefficient: one number from 0 to 1; above 0 only with
  `theta = 0` and no `rel`. Default `0`.

- w:

  `NULL`, or the proportions of the subpopulations of a mixed reference
  population: positive numbers that sum to 1, optionally named; `p` and
  `q` are then numeric matrices with one column per subpopulation (row
  names name the loci). Only with `theta = 0` and no `rel`.

## Value

A list: `locus`, a data frame with `locus`, `hom` and `mp`; `log10mp`,
the base-10 logarithm of the profile match probability; and `log10lr`,
the same with the sign changed, the weight of a single-source match
against the alternative source (unrelated, or the relative of `rel`).
With `w`, also `sub`, a data frame with `sub` (the names of `w`, else
the column names of `p`, else numbers), `w`, `log10mp` and `post` per
subpopulation.

Errors: a frequency not above 0 and at most 1, two frequencies of a
heterozygote that sum above 1, loci whose names differ, a `theta`
outside \\\[0, 1)\\, a `rel` as
[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md)
refuses it, an `f` outside \\\[0, 1\]\\ or above 0 with `theta` or
`rel`, a `w` that is not positive weights summing to 1, or `w` with
`theta` or `rel`, or `p`, `q` not matrices of its shape.

## Details

With \\p\\ and \\q\\ the allele frequencies and \\\theta\\ the
coancestry coefficient, the match probability at a locus is
\$\$\frac{\[2\theta + (1 - \theta) p\]\\\[3\theta + (1 - \theta)
p\]}{(1 + \theta)(1 + 2\theta)}\$\$ for a homozygote and
\$\$\frac{2\\\[\theta + (1 - \theta) p\]\\\[\theta + (1 - \theta)
q\]}{(1 + \theta)(1 + 2\theta)}\$\$ for a heterozygote (Balding and
Nichols 1994; National Research Council 1996, equations 4.10). The
profile's match probability is the product over loci, which assumes the
loci independent. Values of \\\theta\\ from 0.01 to 0.03 are usual for
large populations, higher for small or isolated ones.

The match probability is the chance of the profile in an unrelated
person; it is not the chance that the person who matches is innocent,
nor that someone else left the trace (see
[`lrpost()`](https://rootcoder007.github.io/crimlab/reference/lrpost.md)).

The two match probabilities are equations 11.3 of Weir (2020, ch. 11,
sec. 11.3.3), from the allelic sampling formula given there and as
equation 12.3 of Weir (2020, ch. 12).

## A relative as the alternative source

With `rel`, the alternative source is a relative of the person whose
profile matches, the relationship given by the probabilities \\k_0, k_1,
k_2\\ that the two share 0, 1 or 2 alleles identical by descent (the
names of
[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md):
parent, sibling, half, cousin). The four alleles of the two people
reduce to the sets that are not identical by descent, and the sampling
formula \\\Pr(u \mid n_u \text{ of } n) = \[n_u \theta + (1 - \theta)
p_u\] / \[1 + (n - 1) \theta\]\\ (Weir 2020, eq. 12.3) gives each set's
chance, so that \$\$P(uu \mid uu) = k_0 M\_{uu} + k_1 \frac{2\theta +
(1 - \theta) p}{1 + \theta} + k_2,\$\$ \$\$P(uv \mid uv) = k_0 M\_{uv} +
k_1 \frac{2\theta + (1 - \theta) (p + q)}{2 (1 + \theta)} + k_2,\$\$
with \\M\_{uu}\\ and \\M\_{uv}\\ the unrelated match probabilities above
(Weir 2020, sec. 12.2.2.1; checked by derivation from the sampling
formula). `mp` is then the chance that the relative has the profile, and
`log10lr` the weight of the evidence for the person against the relative
as the source. With \\\theta = 0\\ and full siblings a homozygote gives
\\(1 + p)^2 / 4\\, the ratio \\4 / (1 + p)^2\\ of Weir (2020, sec.
12.2.2). `rel = c(1, 0, 0)` gives the unrelated values. The loci are
still multiplied, which assumes that the relationship acts independently
at each locus.

## Inbreeding

With `f` above 0 (and \\\theta = 0\\, no `rel`), `mp` is the genotype
probability within a population with inbreeding coefficient \\f\\ (also
written \\F\_{IS}\\), Weir (2020, eq. 12.1): \$\$P\_{uu} = p^2 + f p
(1 - p), \quad P\_{uv} = 2 p q (1 - f).\$\$ It is the chance of the
genotype in a person of that population, not a match probability
conditional on the matching person's genotype; the combination of `f`
with \\\theta\\ or `rel` is not provided.

## A reference population of subpopulations

With `w`, the reference population is a mixture of \\S\\ subpopulations
in proportions \\w_s\\, and `p` and `q` are matrices with a row per
locus and a column per subpopulation. As in the Bayesian networks of
Dawid and Mortera (2020, sec. 8.7.2), the alternative source belongs to
one subpopulation for all loci, and given it the loci are independent,
so \$\$P = \sum_s w_s \prod_l P\_{l}(s),\$\$ with \\P_l(s)\\ the
product-rule probability (or that with `f`) at locus \\l\\ with the
frequencies of subpopulation \\s\\; this is not the product rule on
averaged frequencies. `log10mp` is \\\log\_{10} P\\, computed as \\m +
\log\_{10} \sum_s w_s 10^{L_s - m}\\ with \\L_s\\ the subpopulation's
log10 probability and \\m\\ their largest; `locus$mp` is the mixed
probability of each locus alone, \\\sum_s w_s P_l(s)\\, whose product is
not \\P\\; `sub` gives \\L_s\\ and the posterior \\w_s 10^{L_s} / \sum_t
w_t 10^{L_t}\\ of each subpopulation given the profile. `w` is not
combined with \\\theta\\ or `rel` here.

## Setting and notation

Loci \\l = 1, \dots, L\\; at each the profile's alleles of frequencies
\\p\\ (and \\q\\ for a heterozygote) in the reference population;
\\\theta\\ the coancestry coefficient (\\F\_{ST}\\), \\f\\ the
inbreeding coefficient, \\k_0, k_1, k_2\\ the identity-by-descent
probabilities of `rel`, \\w_s\\ the weights of the subpopulations. `mp`
is the match probability at a locus, `log10mp` the base-10 logarithm of
their product and `log10lr` its negative.

## Algorithm

Closed forms locus by locus; the product as a sum of base-10 logarithms
(and, with `w`, the log-sum-exp above), so that a profile of many loci
does not underflow.

## Assumptions

Hardy-Weinberg proportions within the (sub)population, independent loci,
frequencies known without error (their sampling error is not in the
result), and an alternative source drawn from the population given by
the frequencies (or the stated relative). The Balding-Nichols formula
assumes one \\\theta\\ for the population.

## References

Balding, D. J. and Nichols, R. A. (1994). DNA profile match probability
calculation: how to allow for population stratification, relatedness,
database selection and single bands. *Forensic Science International*,
64(2-3), 125-140.
[doi:10.1016/0379-0738(94)90222-4](https://doi.org/10.1016/0379-0738%2894%2990222-4)

National Research Council (1996). *The Evaluation of Forensic DNA
Evidence*. National Academy Press, Washington, DC. Chapter 4.
[doi:10.17226/5141](https://doi.org/10.17226/5141)

Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, chapter 11. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-11](https://doi.org/10.1201/9780367527709-11)

Weir, B. S. (2020). Kinship. In Banks, D., Kafadar, K., Kaye, D. H. and
Tackett, M. (eds.), *Handbook of Forensic Statistics*, ch. 12. Chapman
and Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
[doi:10.1201/9780367527709-12](https://doi.org/10.1201/9780367527709-12)

Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic
science. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.),
*Handbook of Forensic Statistics*, ch. 8. Chapman and Hall/CRC, Boca
Raton. ISBN 978-1-138-29540-7.
[doi:10.1201/9780367527709-8](https://doi.org/10.1201/9780367527709-8)

## See also

[`kinidx()`](https://rootcoder007.github.io/crimlab/reference/kinidx.md)
for relatives,
[`dbsrch()`](https://rootcoder007.github.io/crimlab/reference/dbsrch.md)
for a database trawl.

## Examples

``` r
gtmp(p = c(D3 = 0.1, vWA = 0.2), q = c(0.3, NA), hom = c(FALSE, TRUE),
     theta = 0.03)
#> $locus
#>   locus   hom         mp
#> 1    D3 FALSE 0.07467851
#> 2   vWA  TRUE 0.06607071
#> 
#> $log10mp
#> [1] -2.306795
#> 
#> $log10lr
#> [1] 2.306795
#> 
# the alternative source a full sibling
gtmp(p = 0.1, hom = TRUE, theta = 0.03, rel = "sibling")$locus
#>   locus  hom        mp
#> 1     1 TRUE 0.3329362
# two subpopulations, 70 and 30 percent
gtmp(p = cbind(a = c(0.1, 0.2), b = c(0.3, 0.1)),
     q = cbind(c(0.2, NA), c(0.1, NA)), hom = c(FALSE, TRUE),
     w = c(a = 0.7, b = 0.3))$sub
#>   sub   w   log10mp      post
#> 1   a 0.7 -2.795880 0.8615385
#> 2   b 0.3 -3.221849 0.1384615
```
