# Non-contributor test of a mixture likelihood ratio

How often an unrelated person who did not contribute to a DNA mixture
would get a likelihood ratio at least as large as the person of
interest's: the person of interest is replaced by people drawn from the
population, and the share whose ratio reaches the observed one is the
tail probability \\P(\mathrm{LR} \ge \mathrm{LR}\_{\mathrm{POI}} \mid
H_d)\\ (Gill and Haned 2013; Weir 2020, section 11.2; Kaye 2020, section
10.3.3). Under the model of
[`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md)
the distribution is computed exactly when it is small enough, by
simulation otherwise.

## Usage

``` r
ncntst(
  mix,
  freq,
  ref,
  poi,
  known = NULL,
  xp = 0,
  xd = 1,
  nsim = 10000,
  seed = NULL,
  level = 0.95,
  emax = 1e+06
)
```

## Arguments

- mix:

  The alleles seen: a data frame with columns `locus` and `allele`.

- freq:

  The allele frequencies: a data frame with columns `locus`, `allele`
  and `freq`.

- ref:

  Reference profiles: a data frame with columns `id`, `locus`, `a1` and
  `a2`.

- poi:

  The id of the person of interest in `ref`.

- known:

  The ids of undisputed contributors in `ref` (`NULL`: none).

- xp, xd:

  The numbers of unknown contributors under \\H_p\\ and \\H_d\\: whole
  numbers from 0 to 10; 0 and 1 by default.

- nsim:

  The number of draws when the exact distribution is too large. Default
  10000.

- seed:

  `NULL` (one is drawn from R's generator) or a whole number from 0 to
  2147483647.

- level:

  The confidence level of the interval of a simulated \\p\\. Default
  0.95.

- emax:

  The largest number of combinations enumerated exactly. Default `1e6`.

## Value

A list: `lr` and `log10lr` (the person of interest's), `p`, `lo`, `hi`,
`bound` (\\\min(1, 1/\mathrm{LR})\\), `mean`, `mthd`, `nsim` (0 when
exact), `seed` (`NULL` when exact) and `locus`, a data frame (`locus`,
`lr`, `mean`).

Errors: as
[`ncpost()`](https://rootcoder007.github.io/crimlab/reference/ncpost.md);
a person of interest or known contributor not in `ref`; a mixture that
the alleles of \\H_d\\ cannot explain.

## Setting and notation

At marker \\l\\: alleles seen \\E_l\\, summed frequency \\P_l\\;
undisputed known contributors \\K\\ with alleles \\A_l(K)\\; the person
of interest \\G\\. \\H_p\\: \\K\\, \\G\\ and \\x_p\\ unknowns; \\H_d\\:
\\K\\ and \\x_d\\ unknowns. With \\P_x(U)\\ as in
[`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md)
and
[`ncpost()`](https://rootcoder007.github.io/crimlab/reference/ncpost.md),
\$\$\mathrm{LR}\_l(g) = \frac{P\_{x_p}(E_l \setminus (A_l(K) \cup
g))}{P\_{x_d}(E_l \setminus A_l(K))}\\ 1\\A_l(K) \cup g \subseteq
E_l\\,\$\$ and \\\mathrm{LR}(g) = \prod_l \mathrm{LR}\_l(g_l)\\. The
test statistic is \\\mathrm{LR}\_{\mathrm{POI}} = \mathrm{LR}(G)\\, and
its reference distribution that of \\\mathrm{LR}(g)\\ for a random
unrelated genotype \\g\\, drawn in Hardy-Weinberg proportions
independently across markers.

## Test

\$\$p = P\\\mathrm{LR}(g) \ge \mathrm{LR}\_{\mathrm{POI}}\\,\$\$
one-sided, ties counted (a relative tolerance of \\10^{-9}\\). The bound
\\p \le 1/\mathrm{LR}\_{\mathrm{POI}}\\ holds whenever
\\E\[\mathrm{LR}(g)\] \le 1\\ (Markov's inequality), in particular when
\\x_d = x_p + 1\\, where \\E\[\mathrm{LR}(g)\] = 1\\ exactly; `mean`
reports \\E\[\mathrm{LR}(g)\] = \prod_l E\[\mathrm{LR}\_l\]\\, exact.
Method `"exact"`: when the product over markers of the numbers of
genotypes with a positive ratio is at most `emax`, every combination is
enumerated and \\p\\ is exact (`lo = hi = p`). Method `"sim"`: `nsim`
genotypes are drawn, marker by marker by the inverse of the distribution
function over the genotypes of positive ratio (alleles in order of first
appearance in `mix`, genotypes \\(i, j)\\, \\i \le j\\, by \\i\\ then
\\j\\) and then all others, from the uniforms of
[`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)
at `seed` (draw \\s\\, marker \\l\\ uses the \\((s - 1)L + l)\\-th), and
\\\hat p\\ is the share reaching the observed ratio with a two-sided
Clopper-Pearson interval at `level`.

## Algorithm

At each marker the genotypes \\g = (i, j)\\, \\i \le j\\, over the
alleles of \\E_l\\ are listed with their Hardy-Weinberg probabilities
\\p_i^2\\ or \\2 p_i p_j\\ (the frequencies of `freq`, not renormalised)
and their ratios \\\mathrm{LR}\_l(g)\\; only those with a positive ratio
are kept, so a genotype carrying an allele outside \\E_l\\ (ratio 0)
enters as the remaining probability \\1 - \sum\\. When
\\\mathrm{LR}\_{\mathrm{POI}} = 0\\, \\p = 1\\ with no computation.
Otherwise, when the product of the numbers of kept genotypes is at most
`emax`, the outer products of the ratios and of the probabilities over
markers are formed and \$\$p = \sum\_{g:\\ \mathrm{LR}(g) \ge (1 -
10^{-9}) \mathrm{LR}\_{\mathrm{POI}}} \prod_l P(g_l)\$\$ is summed
(memory and time proportional to that product). Else the simulated share
\\\hat p = k / B\\ with \\B\\ = `nsim` and \\k\\ the draws reaching
\\(1 - 10^{-9}) \mathrm{LR}\_{\mathrm{POI}}\\, and the interval
\\\[B\_{\alpha/2}(k, B - k + 1), B\_{1-\alpha/2}(k + 1, B - k)\]\\, 0 at
\\k = 0\\ and 1 at \\k = B\\, \\B_q(a, b)\\ the \\q\\ quantile of the
beta distribution and \\\alpha = 1 - \mathrm{level}\\.

## Assumptions

The
[`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md)
model: no drop-out or drop-in, no peak heights, no coancestry; the
alternative contributor is unrelated to the person of interest. The test
describes the ratio's behaviour for non-contributors; it is not the
probability that the person of interest did not contribute.

## References

Gill, P. and Haned, H. (2013). A new methodological framework to
interpret complex DNA profiles using likelihood ratios. *Forensic
Science International: Genetics*, 7(2), 251-263.
[doi:10.1016/j.fsigen.2012.11.002](https://doi.org/10.1016/j.fsigen.2012.11.002)

Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, chapter 11, section 11.2. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-11](https://doi.org/10.1201/9780367527709-11)

Kaye, D. H. (2020). Forensic statistics in the courtroom. In the same
handbook, chapter 10, section 10.3.3.
[doi:10.1201/9780367527709-10](https://doi.org/10.1201/9780367527709-10)

## See also

[`mixlr()`](https://rootcoder007.github.io/crimlab/reference/mixlr.md),
[`ncpost()`](https://rootcoder007.github.io/crimlab/reference/ncpost.md),
[`semilr()`](https://rootcoder007.github.io/crimlab/reference/semilr.md).

## Examples

``` r
mix <- data.frame(locus = "L", allele = c("a", "b", "c", "d"))
freq <- data.frame(locus = "L", allele = c("a", "b", "c", "d"),
                   freq = c(0.1, 0.2, 0.05, 0.15))
ref <- data.frame(id = c("V", "S"), locus = "L", a1 = c("a", "c"),
                  a2 = c("b", "d"))
ncntst(mix, freq, ref, poi = "S", known = "V", xp = 0, xd = 1)
#> $lr
#> [1] 66.66667
#> 
#> $log10lr
#> [1] 1.823909
#> 
#> $p
#> [1] 0.015
#> 
#> $lo
#> [1] 0.015
#> 
#> $hi
#> [1] 0.015
#> 
#> $bound
#> [1] 0.015
#> 
#> $mean
#> [1] 1
#> 
#> $mthd
#> [1] "exact"
#> 
#> $nsim
#> [1] 0
#> 
#> $seed
#> NULL
#> 
#> $locus
#>   locus       lr mean
#> 1     L 66.66667    1
#> 
```
