# Mixture likelihood ratio

The weight of a DNA mixture at one locus for one account of who
contributed against another. Each account names the alleles of the
mixture its known contributors do not explain and the number of unknown
contributors who must explain them. Peak heights, drop-out and
coancestry are not modelled. See `proof("mixlr")`.

## Usage

``` r
mixlr(p, np, xp, nd, xd)
```

## Arguments

- p:

  The population frequencies of the alleles in the mixture: named
  numbers above 0 with a sum of at most 1.

- np, nd:

  The alleles left unexplained under the first and the second account:
  names of `p` (or `character(0)`), at most 20.

- xp, xd:

  The number of unknown contributors under each account.

## Value

A named numeric vector: `num` (\\P\_{x_p}(U_p)\\), `den`
(\\P\_{x_d}(U_d)\\) and `lr`, their ratio (`Inf` or `NaN` when `den` is
0).

Errors: `p` unnamed, with repeated names, a value not above 0 and at
most 1, or a sum above 1; alleles that are not names of `p`, or more
than 20; a negative number of unknowns.

## Details

With no alleles to explain and one unknown, the denominator is the
chance a random person is not excluded from the mixture.

With \\P = \sum_i p_i\\ the summed frequency of the alleles in the
mixture, \\U\\ the alleles left unexplained and \\x\\ the number of
unknown contributors, the chance that \\x\\ unrelated people carry only
alleles of the mixture and between them every allele of \\U\\ is, by
inclusion and exclusion, \$\$P_x(U) = \sum\_{T \subseteq U} (-1)^{\|T\|}
\Big(P - \sum\_{j \in T} p_j\Big)^{2x},\$\$ (0 when \\U\\ has more than
\\2x\\ alleles), and \\\mathrm{LR} = P\_{x_p}(U_p) / P\_{x_d}(U_d)\\
(Weir et al. 1997). Combine loci by multiplying their ratios. A mixture
read without peak heights can be explained in more ways than the two
accounts compared; the ratio weighs only those two.

Weir (2020, ch. 11, sec. 11.2) discusses the probability of a random man
not excluded, which is `den` with no alleles to explain and one unknown.

## Setting and notation

At one locus, \\p_i\\ the frequencies of the alleles of the mixture
(`p`), \\P\\ their sum; for the prosecution (`np`, `xp`) and the defence
(`nd`, `xd`) accounts, \\x\\ the unknown contributors and \\U\\ the
alleles they must explain (names of `p`).

## Algorithm

The inclusion-exclusion sum over the \\2^{\|U\|}\\ subsets of \\U\\ (a
closed form).

## Assumptions

Unknown contributors unrelated to everyone and to each other, in
Hardy-Weinberg proportions, with no drop-out and no drop-in: every
allele of every contributor is in the mixture and every allele of the
mixture comes from a contributor.

## References

Weir, B. S., Triggs, C. M., Starling, L., Stowell, L. I., Walsh, K. A.
J. and Buckleton, J. (1997). Interpreting DNA mixtures. *Journal of
Forensic Sciences*, 42(2), 213-222.
[doi:10.1520/JFS14100J](https://doi.org/10.1520/JFS14100J)

Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, chapter 11. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-11](https://doi.org/10.1201/9780367527709-11)

## See also

[`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md) for
a single-source profile.

## Examples

``` r
# victim explains a and b; suspect would explain c and d
p <- c(a = 0.1, b = 0.2, c = 0.05, d = 0.15)
mixlr(p, np = character(0), xp = 0, nd = c("c", "d"), xd = 1)
#>      num      den       lr 
#>  1.00000  0.01500 66.66667 
```
