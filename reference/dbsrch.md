# Database search

What a match found by trawling a database is worth. `np` is the bound of
the second National Research Council report: the match probability times
the number of profiles searched. `any` is the exact chance of at least
one chance match among that many unrelated profiles, never above `np`.
`post` takes the other view (Balding and Donnelly): everyone else in the
database was excluded, so among `pop` possible sources with equal prior
the matching person's probability of being the source goes up, not down.
See `proof("dbsrch")`.

## Usage

``` r
dbsrch(mp, n, pop = NULL, prior = NULL, delta = NULL)
```

## Arguments

- mp:

  The profile match probability: one number above 0 and at most 1.

- n:

  The number of profiles searched, the match included.

- pop:

  `NULL`, or the number of possible sources, at least `n`.

- prior, delta:

  `NULL`, or (both together, not with `pop`) the prior probability that
  the matching person is the donor and that the donor is in the
  database: one number each, \\0 \< \pi \le \delta \< 1\\.

## Value

A named numeric vector: `np`, `any`; when `pop` or `prior` and `delta`
are given, `post`, `lrs`, `lrd` and `fac`; and `pair`.

Errors: `mp` not above 0 and at most 1; `n` below 1; `pop` below `n`;
`pop` with `prior` or `delta`; `prior` or `delta` alone or outside \\0
\< \pi \le \delta \< 1\\.

## Details

With \\m\\ the match probability, \\n\\ the profiles searched and \\N\\
the possible sources, \$\$\mathrm{np} = \min(1, n m), \quad \mathrm{any}
= 1 - (1 - m)^n, \quad \mathrm{post} = \frac{1}{1 + (N - n) m}.\$\$
`post` assumes every one of the \\N\\ possible sources was equally
likely beforehand and that the others are unrelated to the matching
person; relatives, or other evidence, change it. None of the three is
the chance that the matching person is innocent of the offence.

Sjerps (2020, ch. 14, secs. 14.2 and 14.4) derives `post`, whose odds
are \\1 / ((N - n) m)\\ under equal priors, and the expected count \\n
m\\ and the chance \\1 - (1 - m)^n\\ of at least one adventitious match.

## Prior, two pairs of hypotheses, and Dawid's factor

Following Sjerps (2020, sec. 14.2-14.3, after Dawid 2001), the evidence
\\E\\ is that one person, Smith, of the \\n\\ in the database matches
and the others do not; \\\pi\\ = `prior` is the prior probability that
Smith is the donor and \\\delta\\ = `delta` that the donor is in the
database (\\\pi \le \delta\\). For \\H_1\\: Smith is the donor, against
\\H_2\\: he is not, and for \\H_1'\\: the donor is in the database,
against \\H_2'\\: he is not, \$\$\mathrm{lrs} = \frac{1 - \pi}{(1 -
\delta) m}, \quad \mathrm{lrd} = \frac{\pi}{\delta m}, \quad
\mathrm{fac} = \frac{\pi / (1 - \pi)}{\delta / (1 - \delta)},\$\$ and
both pairs give the posterior odds \\\pi / ((1 - \delta) m)\\, so `post`
\\= 1 / (1 + (1 - \delta) m / \pi)\\. `fac`, at most 1, is the factor
moved from the prior odds to the likelihood ratio when the second pair
replaces the first: `lrd = fac * lrs`. With `pop` the priors are
uniform, \\\pi = 1/N\\ and \\\delta = n/N\\, which gives \\\mathrm{lrs}
= (N - 1)/((N - n) m)\\, \\\mathrm{lrd} = 1/(n m)\\ and the `post`
above. With \\n = N\\ (`delta` of 1), `lrs` is infinite and `post`

1.  The match probability is treated as known and the same for everyone;
    relatives and its estimation error are not allowed for.

## Matching pairs within the database

`pair` is the chance that a database of \\n\\ unrelated profiles, each
of profile probability \\m\\, holds at least one pair of matching
profiles (the birthday problem; Sjerps 2020, sec. 14.4):
\$\$\mathrm{pair} = 1 - \prod\_{k=1}^{n-1} (1 - k m) \approx 1 -
e^{-n(n-1)m/2}.\$\$ The product is computed exactly, as the sum of
\\\log(1 - k m)\\, for \\n\\ up to \\10^7\\; above that from the first
three terms of its series, \\-\sum_j m^j S_j / j\\ with \\S_j =
\sum\_{k\<n} k^j\\, whose omitted terms are below double precision
wherever `pair` is not already 1. `pair` is 1 when \\(n - 1) m \ge 1\\,
0 for \\n = 1\\, and `NA` when \\n\\ is not a whole number.

## Setting and notation

\\m\\ the profile's match probability, \\n\\ the database size, \\N\\
the possible sources (`pop`), \\\pi\\ and \\\delta\\ the priors of the
section above.

## Algorithm

Closed forms; `pair` by the sum of logarithms or the series above.

## References

National Research Council (1996). *The Evaluation of Forensic DNA
Evidence*. National Academy Press, Washington, DC. Chapter 5.
[doi:10.17226/5141](https://doi.org/10.17226/5141)

Balding, D. J. and Donnelly, P. (1996). Evaluating DNA profile evidence
when the suspect is identified through a database search. *Journal of
Forensic Sciences*, 41(4), 603-607.
[doi:10.1520/JFS13961J](https://doi.org/10.1520/JFS13961J)

Dawid, A. P. (2001). Comment on Stockmarr's "Likelihood ratios for
evaluating DNA evidence when the suspect is found through a database
search". *Biometrics*, 57(3), 976-978.
[doi:10.1111/j.0006-341X.2001.975_3_3.x](https://doi.org/10.1111/j.0006-341X.2001.975_3_3.x)

Sjerps, M. J. (2020). Probabilistic considerations when interpreting
database search and selection effects. In Banks, D., Kafadar, K., Kaye,
D. H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, ch. 14.
Chapman and Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
[doi:10.1201/9780367527709-14](https://doi.org/10.1201/9780367527709-14)

## Examples

``` r
dbsrch(mp = 1e-9, n = 5e6, pop = 3e7)
#>           np          any         post          lrs          lrd          fac 
#> 5.000000e-03 4.987521e-03 9.756098e-01 1.200000e+09 2.000000e+02 1.666667e-07 
#>         pair 
#> 1.000000e+00 
# a prior from other evidence; a database of 100000 profiles
dbsrch(mp = 1e-9, n = 1e5, prior = 1e-6, delta = 0.3)
#>           np          any         post          lrs          lrd          fac 
#> 1.000000e-04 9.999500e-05 9.993005e-01 1.428570e+09 3.333333e+03 2.333336e-06 
#>         pair 
#> 9.932628e-01 
```
