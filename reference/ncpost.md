# Posterior on the number of contributors to a DNA mixture

The probability of each number of unknown contributors to a mixture,
from the alleles seen at every marker, given the profiles of any
contributors taken as known, under the model of
[`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md):
every allele of every contributor is seen, nothing else is, people are
unrelated and markers independent. The number of contributors is
otherwise an assumption of every mixture ratio; this shows how far the
alleles alone constrain it (Dawid and Mortera 2020, section 8.6.1).

## Usage

``` r
ncpost(mix, freq, ref = NULL, known = NULL, xmax = 4, prior = NULL)
```

## Arguments

- mix:

  The alleles seen: a data frame with columns `locus` and `allele`, one
  row per allele per marker. Only these markers are used.

- freq:

  The allele frequencies: a data frame with columns `locus`, `allele`
  and `freq`; every allele of `mix` must be listed.

- ref:

  `NULL`, or reference profiles: a data frame with columns `id`,
  `locus`, `a1` and `a2`.

- known:

  The ids of `ref` taken as contributors (`NULL`: none).

- xmax:

  The largest number of unknown contributors: a whole number from 1
  to 10. Default 4.

- prior:

  `NULL` (uniform) or the prior of \\x_0, \dots, x\_{\max}\\:
  non-negative numbers with a positive sum.

## Value

A data frame: `x` (unknowns), `nc` (all contributors), `log10lik`
(\\\log\_{10} L(x)\\) and `post`.

Errors: an allele of `mix` not in `freq`; a known profile without a
genotype at a marker; more than 20 alleles to explain; every likelihood
0 (the alleles cannot be explained).

## Setting and notation

At marker \\l\\ the set \\E_l\\ of alleles seen, with summed frequency
\\P_l = \sum\_{a \in E_l} p_a\\; known contributors \\K\\ with the
alleles \\A_l(K)\\; \\U_l = E_l \setminus A_l(K)\\, the alleles left to
explain; \\x\\ unknown contributors, \\x = x_0, \dots, x\_{\max}\\,
\\x_0 = 0\\ with known contributors and 1 without; a prior \\\pi(x)\\,
uniform by default.

## Estimator

The probability that \\x\\ unrelated people carry only alleles of
\\E_l\\ and between them all of \\U_l\\ is, by inclusion and exclusion
(Weir et al. 1997), \$\$P_x(U_l) = \sum\_{T \subseteq U_l} (-1)^{\|T\|}
\Big(P_l - \sum\_{a \in T} p_a\Big)^{2x},\$\$ 0 when \\A_l(K)
\not\subseteq E_l\\. The likelihood is \\L(x) = \prod_l P_x(U_l)\\ and
the posterior \$\$P(x \mid E) = \frac{\pi(x) L(x)}{\sum\_{x'} \pi(x')
L(x')}.\$\$ Computed on the log scale.

## Algorithm

For each marker and each \\x\\, the sum runs over all \\2^{\|U_l\|}\\
subsets \\T\\ (at most 20 alleles to explain, else refused), and
\\P_x(U_l) = 0\\ at once when \\\|U_l\| \> 2x\\; a sum that rounding
leaves below 0 is set to 0. The \\\log\_{10}\\ likelihoods are added
over markers (\\-\infty\\ for a marker whose known alleles are not all
seen), the log prior added, the largest subtracted before
exponentiating, and the weights normalised. Nothing is iterated.
\\O(\sum_l 2^{\|U_l\|} \|U_l\| \cdot x\_{\max})\\ operations.

## Assumptions and limits

No drop-out, drop-in or peak heights (see
[`semilr()`](https://rootcoder007.github.io/crimlab/reference/semilr.md)
and
[`gmixlr()`](https://rootcoder007.github.io/crimlab/reference/gmixlr.md)
for those): a mixture with masked or dropped alleles makes too few
contributors look likely. No coancestry. The posterior depends on the
prior and on `xmax`.

## References

Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic
science. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.),
*Handbook of Forensic Statistics*, chapter 8, section 8.6.1. Chapman and
Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-8](https://doi.org/10.1201/9780367527709-8)

Weir, B. S., Triggs, C. M., Starling, L., Stowell, L. I., Walsh, K. A.
J. and Buckleton, J. (1997). Interpreting DNA mixtures. *Journal of
Forensic Sciences*, 42(2), 213-222.
[doi:10.1520/JFS14100J](https://doi.org/10.1520/JFS14100J)

## See also

[`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md),
[`ncntst()`](https://rootcoder007.github.io/crimlab/reference/ncntst.md),
[`semilr()`](https://rootcoder007.github.io/crimlab/reference/semilr.md).

## Examples

``` r
mix <- data.frame(locus = rep(c("D3", "vWA"), c(4, 3)),
                  allele = c(14, 15, 16, 17, 16, 17, 18))
freq <- data.frame(locus = rep(c("D3", "vWA"), c(4, 3)),
                   allele = c(14, 15, 16, 17, 16, 17, 18),
                   freq = c(0.1, 0.25, 0.25, 0.2, 0.2, 0.3, 0.2))
ncpost(mix, freq)
#>   x nc  log10lik      post
#> 1 1  1      -Inf 0.0000000
#> 2 2  2 -2.519418 0.2205569
#> 3 3  3 -2.184870 0.4765062
#> 4 4  4 -2.381587 0.3029370
```
