# Do two scores flag the same cases?

Two risk scores can rank a population almost alike and still disagree
about who is in the top one per cent, which is where a detention or
supervision decision is made. For each top share, `flgcmp()` forms the
set each score flags, reports how far the two sets overlap, and gives
the observed outcome rate of the cases flagged by both, by the first
only, by the second only and by each score as a whole: the comparison of
boosted trees with a logistic regression in Kleinberg et al. (2018,
Table II). With further scores (`more`) it also measures systemic
failure across the \\K\\ systems: the share of cases flagged by all of
them against the share independent systems with the same flag rates
would give, overall and by group, with a permutation test (algorithmic
monoculture: Kleinberg and Raghavan 2021; Barocas, Hardt and Narayanan
2023, ch. 8). It gives no intervals.

## Usage

``` r
flgcmp(
  a,
  b,
  y,
  top = c(0.01, 0.05, 0.1, 0.25),
  obs = NULL,
  w = NULL,
  more = NULL,
  grp = NULL,
  strata = NULL,
  nperm = 0,
  seed = NULL,
  narm = FALSE
)
```

## Arguments

- a:

  The first score: numbers, one per case; larger flags first.

- b:

  The second score: numbers, one per case.

- y:

  The outcome: 0 or 1 (or `FALSE`/`TRUE`), one per case; `NA` where it
  is unknown.

- top:

  The top shares: numbers above 0 and at most 1. Default
  `c(0.01, 0.05, 0.1, 0.25)`.

- obs:

  `NULL` (the outcome is known where `y` is not missing), or
  `TRUE`/`FALSE` per case: whether the outcome is known (released cases,
  say); `y` must not be missing where it is `TRUE`.

- w:

  `NULL` for equal weights, or one non-negative weight per case.

- more:

  `NULL`, or further scores: a numeric matrix or data frame, one column
  per system, one row per case.

- grp:

  `NULL`, or a group of each case (labels) for `sys`.

- strata:

  `NULL`, or the strata within which flags are permuted: labels.

- nperm:

  The permutations of the test of `sys`: a whole number from 0 (no
  test). Default `0`.

- seed:

  `NULL` (drawn from R's generator) or a whole number from 0.

- narm:

  `FALSE` refuses missing scores, weights, groups or strata; `TRUE`
  drops those cases.

## Value

A list of class `flgcmp`: `tab`, a data frame with one row per top share
(`top`, `na`, `nb`, `nab`, `ovl`, `both`, `aonly`, `bonly`, `a`, `b`,
`oboth`, `oaonly`, `obonly`, as defined above); `sys`, a data frame with
a row per top share and group (`top`, `grp` (`"all"` for all cases), `n`
the weight, `k` the systems, `all`, `indep`, `ratio`, `p`, `NA` without
`nperm`); `n`, the cases used; `ndrop`, the cases dropped by `narm`;
`seed` (`NULL` without permutations).

## Setting and notation

Cases \\i = 1, \dots, n\\ with weights \\w_i \ge 0\\ (1 when `w` is
`NULL`), scores \\a_i\\ and \\b_i\\ (a larger score flags first), an
outcome \\y_i \in \\0, 1\\\\ known for the cases with \\o_i = 1\\
(`obs`; by default those with a non-missing `y`), and \\W = \sum_i
w_i\\. Everything is a description of these \\n\\ cases: no population
quantity is estimated.

## Estimator

For a top share \\q\\ the cut of score \\a\\ is the largest value whose
upper tail holds a share \\q\\ of the weight, \$\$t_a(q) = \max\Big\\t :
\sum\_{i : a_i \ge t} w_i \ge q W\Big\\, \qquad A_q = \\i : a_i \ge
t_a(q)\\,\$\$ and likewise \\B_q\\ from \\b\\. With unit weights
\\t_a(q)\\ is the \\\lceil q n \rceil\\-th largest score. For a set
\\S\\ write \\W(S) = \sum\_{i \in S} w_i\\ and \$\$\bar y(S) =
\frac{\sum\_{i \in S} o_i w_i y_i}{\sum\_{i \in S} o_i w_i}.\$\$ The
table gives `na` \\= W(A_q)\\, `nb` \\= W(B_q)\\, `nab` \\= W(A_q \cap
B_q)\\, `ovl` \\= W(A_q \cap B_q) / W(A_q)\\, and the rates `both` \\=
\bar y(A_q \cap B_q)\\, `aonly` \\= \bar y(A_q \setminus B_q)\\, `bonly`
\\= \bar y(B_q \setminus A_q)\\, `a` \\= \bar y(A_q)\\ and `b` \\= \bar
y(B_q)\\; `oboth`, `oaonly` and `obonly` count the cases with a known
outcome and a positive weight behind the first three rates.

## Systemic failure across K systems

With the scores \\s^{(1)} = a\\, \\s^{(2)} = b\\ and the columns of
`more`, \\F_k\\ the set system \\k\\ flags at the top share \\q\\ (as
above) and, for a group \\g\\ of `grp` (and for all cases), \\W_g\\ its
weight, `sys` gives \$\$\mathrm{all} = \frac{W(\bigcap_k F_k \cap
g)}{W_g}, \qquad \mathrm{indep} = \prod\_{k=1}^K \frac{W(F_k \cap
g)}{W_g}, \qquad \mathrm{ratio} = \mathrm{all} / \mathrm{indep},\$\$ the
share flagged by every system and what it would be if the systems
flagged independently of each other at their own rates in that group.
With `nperm` above 0, each system's flags are permuted at random among
the cases of each stratum (`strata`), independently across systems,
`nperm` times, and \\p = (1 + \\\\b : \mathrm{all}^{(b)} \ge
\mathrm{all}\\) / (1 + \mathrm{nperm})\\ (ties within \\10^{-9}\\): the
one-sided test of the null hypothesis that, within strata, the systems'
flags are independent, exact in size as a randomisation test. Replicate
\\b\\ draws `cunif(K n, s_b)` (\\s_b\\ from `cunif(nperm, seed)` as in
[`jdgbal()`](https://rootcoder007.github.io/crimlab/reference/jdgbal.md));
system \\k\\ uses the \\k\\-th block of \\n\\ uniforms. With unequal
weights a permutation also moves weight between flagged and unflagged
cases, so the flag rates vary slightly across replicates. Kleinberg and
Raghavan's welfare analysis is not done.

## Variance, intervals and tests

No intervals. The permutation test of `sys` is described above. The
rates are binomial proportions on the counts reported, and the two sets
share cases, so an interval for a difference between `a` and `b` would
have to allow for the overlap.

## Algorithm

One sort of each score, \\O(n \log n)\\, then one pass per top share.

## Assumptions

None for the description itself. Read as evidence about the scores, the
rates rest on the cases with a known outcome standing for all the
flagged cases: where outcomes are seen only for the released, a rate
describes the flagged cases that were released (Kleinberg et al.
restrict the comparison to them), not the flagged cases that were
detained.

## Edge cases and conventions

Ties at the cut are all flagged, so a set can hold more than the share
\\q\\ (`na` and `nb` show how much); the rule does not depend on the
order of the rows. A rate with no known outcome is `NaN`. Cases with
weight 0 count for nothing. A missing score or weight is refused unless
`narm = TRUE`, which drops those cases; a missing `y` only marks the
outcome as unknown.

## Relation to other functions

[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md)
gives the error rates of one score at one cut by group;
[`sellab()`](https://rootcoder007.github.io/crimlab/reference/sellab.md),
[`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md)
and
[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md)
evaluate a release rule built on a score when outcomes are seen only for
the released.

## References

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

Kleinberg, J. and Raghavan, M. (2021). Algorithmic monoculture and
social welfare. *Proceedings of the National Academy of Sciences*,
118(22), e2018340118.
[doi:10.1073/pnas.2018340118](https://doi.org/10.1073/pnas.2018340118)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org/>

## See also

[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md),
[`sellab()`](https://rootcoder007.github.io/crimlab/reference/sellab.md),
[`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md),
[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md).

## Examples

``` r
set.seed(3)
x <- matrix(rnorm(2000), 1000)
p <- plogis(-1 + x[, 1] + x[, 1] * x[, 2])
y <- rbinom(1000, 1, p)
flgcmp(p, plogis(-1 + x[, 1]), y, top = c(0.05, 0.25))
#> flgcmp: 1000 cases
#>   top  na  nb nab   ovl      both     aonly     bonly    a     b oboth oaonly
#>  0.05  50  50  18 0.360 0.7777778 0.8125000 0.5312500 0.80 0.620    18     32
#>  0.25 250 250 172 0.688 0.6104651 0.5128205 0.2948718 0.58 0.512   172     78
#>  obonly
#>      32
#>      78
```
