# Sampling uncertainty of a profile match probability

How much a profile's match probability could change because the allele
frequencies come from a database of limited size: the frequencies are
given the Dirichlet posterior of the database counts, the match
probability is computed for draws from it, and an upper quantile of the
draws gives a lower bound on the likelihood ratio (the approach Weir
2020, section 11.2, attributes to Beecham and Weir 2011, and Dawid and
Mortera 2020, section 8.7.1, describe as a Dirichlet posterior).

## Usage

``` r
alfreq(prof, cnt, theta = 0, a = 0.5, q = 0.99, nsim = 10000, seed = NULL)
```

## Arguments

- prof:

  The profile: a data frame with columns `locus`, `a1`, `a2`.

- cnt:

  The database counts: a data frame with columns `locus`, `allele` and
  `n` (whole numbers from 0); every marker of `prof` must appear.

- theta:

  The coancestry coefficient: from 0, below 1. Default `0`.

- a:

  The Dirichlet prior parameter: one positive number. Default `0.5`.

- q:

  The quantile of the match probability reported: in (0, 1). Default
  `0.99`.

- nsim:

  The number of posterior draws: 100 to 1e6. Default `10000`.

- seed:

  `NULL` (one is drawn from R's generator) or a whole number from 0 to
  2147483647.

## Value

A list: `mp`, `mean`, `up`, `log10lr`, `log10lo`; `locus`, a data frame
(`locus`, `a1`, `a2`, `mp`, `mean`, `up`, the marker's own figures);
`nsim`; `seed`, the seed used (drawn when `seed` is `NULL`).

## Details

Errors: `prof` with a marker twice or missing from `cnt`; counts not
whole numbers from 0; a marker with no count.

## Setting and notation

At marker \\l\\ the database holds \\n\_{lu}\\ copies of allele \\u\\
among \\N_l = \sum_u n\_{lu}\\; \\K_l\\ alleles are listed (a profile
allele not listed is added with count 0). With a symmetric Dirichlet
prior of parameter \\a\\ on the \\K_l\\ proportions, the posterior is
\\\mathrm{Dirichlet}(n\_{lu} + a)\\. Only the profile's alleles matter,
so the other alleles are merged into one category of parameter \\\sum
(n\_{lu} + a)\\ over them, which is exact for a Dirichlet. The profile's
match probability is \\\mathrm{MP} = \prod_l m_l(\pi_l)\\, \\m_l\\ the
Balding-Nichols formula of
[`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md) at
\\\theta\\.

## Estimators

`mp`: the match probability at the sample proportions \\n\_{lu} / N_l\\
(0, and the ratio infinite, for an allele unseen). `mean` and `up`: the
mean and the `q` quantile (type 7) of \\\mathrm{MP}\\ over `nsim`
posterior draws; `log10lr` is \\-\log\_{10} \mathrm{mp}\\ and `log10lo`
\\-\log\_{10} \mathrm{up}\\, the ratio not exceeded with posterior
probability `q`. For \\\theta = 0\\ the posterior mean is known exactly:
\\\alpha_u(\alpha_u + 1) / (\alpha_0(\alpha_0 + 1))\\ for a homozygote
and \\2\alpha_u\alpha_v / (\alpha_0(\alpha_0 + 1))\\ for a heterozygote,
\\\alpha_u = n_u + a\\, \\\alpha_0 = N + K a\\; the Monte Carlo mean
estimates it.

## Algorithm

Draw \\s\\ takes, for every marker in order and every category in order
(first allele, second allele if different, the rest), the next uniform
\\u\\ of
[`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)
at `seed` and the gamma variate \\G^{-1}(u; \alpha)\\; the proportions
are the variates over their sum. The command line draws the same
numbers.

## Assumptions

The database is a random sample of the relevant population; markers are
independent; the prior parameter \\a\\ matters for rare alleles (0.5,
the default, is Jeffreys's; 1 is uniform).

## References

Weir, B. S. (2020). DNA frequencies and probabilities. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, chapter 11, section 11.2. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-11](https://doi.org/10.1201/9780367527709-11)

Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic
science. In the same handbook, chapter 8, section 8.7.1.
[doi:10.1201/9780367527709-8](https://doi.org/10.1201/9780367527709-8)

## See also

[`gtmp()`](https://rootcoder007.github.io/crimlab/reference/gtmp.md),
[`hapmp()`](https://rootcoder007.github.io/crimlab/reference/hapmp.md).

## Examples

``` r
prof <- data.frame(locus = "L", a1 = "a", a2 = "b")
cnt <- data.frame(locus = "L", allele = c("a", "b", "c"),
                  n = c(20, 40, 140))
alfreq(prof, cnt, nsim = 2000, seed = 7)[c("mp", "up", "log10lo")]
#> $mp
#> [1] 0.04
#> 
#> $up
#> [1] 0.06548115
#> 
#> $log10lo
#> [1] 1.183884
#> 
```
