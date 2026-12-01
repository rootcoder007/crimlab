# Randomisation test and interval for two arms

The randomisation test of a two-arm experiment that was completely
randomised, paired or randomised in blocks, with the interval for a
constant effect that the test gives when inverted.
[`blkprm()`](https://rootcoder007.github.io/crimlab/reference/blkprm.md)
runs the same test on a data frame: with every assignment enumerated,
its `stat = "strat"` and `"rank"` with `ci = TRUE` give the statistic
and interval of `stat = "diff"` and `"rank"` here, and twice the smaller
of its `pone` is the two-sided `p` here; its own `p` counts \\\|T^\*\|
\ge \|T\|\\, and it draws assignments with another generator.

## Usage

``` r
rndtst(
  y,
  tr,
  block = NULL,
  stat = c("diff", "rank", "ratio"),
  alt = c("two.sided", "greater", "less", "abs"),
  level = 0.95,
  nperm = 2000,
  seed = NULL
)
```

## Arguments

- y:

  The outcome: finite numbers, one per unit.

- tr:

  The treatment of each unit: 0 or 1 (or `FALSE`, `TRUE`).

- block:

  `NULL` (a completely randomised experiment) or the block (or pair) of
  each unit: labels.

- stat:

  `"diff"` (the difference in means), `"rank"` (in aligned ranks) or
  `"ratio"` (matched pairs with a 0/1 outcome: the exact McNemar test;
  see below). Default `"diff"`.

- alt:

  The alternative: `"two.sided"` (twice the smaller one-sided p-value),
  `"greater"` (the treated higher), `"less"`, or `"abs"` (the share of
  assignments with \\\|T\| \ge \|T_0\|\\). Default `"two.sided"`.

- level:

  The level of the interval for a constant effect: one number strictly
  between 0 and 1 (default 0.95).

- nperm:

  The most assignments enumerated, and the number drawn when there are
  more: a whole number from 1 to 1000000 (default 2000).

- seed:

  `NULL` (drawn from R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it) or a
  whole number from 0 to 2147483647; not used when every assignment is
  enumerated.

## Value

A list: `tab`, one row: `est` (the block-weighted difference in means of
`y`), `stat` (the observed statistic), `p`, `lo` and `hi` (the interval
for a constant effect, in the units of `y`); `design`; `stat`; `alt`;
`level`; `exact` (`TRUE` when every assignment was enumerated);
`nassign` (the assignments used); `seed` (`NA` with `exact`); and
`dist`, the statistic under each assignment used.

## Details

The test of Fisher (1935) and Pitman (1937) for an experiment that
assigned a treatment at random: the statistic is recomputed for every
assignment the design could have made, and the observed value is
compared with them. Nothing is assumed about the outcome's distribution;
the randomisation itself is the basis of the inference (Ernst 2004;
Taback 2022, ch. 3). The interval inverts the test under a constant
additive effect: it holds the effects \\\tau\\ for which the outcomes
with \\\tau\\ taken from the treated, \\y_i - \tau z_i\\, are not
rejected (Rosenbaum 2002, ch. 2).

The design is read from `block`: none, a completely randomised
experiment (`"complete"`); blocks of two units with one treated each, a
paired one (`"paired"`); other blocks, a randomised block design
(`"blocked"`). The assignments kept are those that leave each block with
its number of treated units. With \\m_b\\ units in block \\b\\,
\\n\_{1b}\\ of them treated, \\n\_{0b} = m_b - n\_{1b}\\ and \\N\\ units
in all, the statistic of an assignment \\z\\ and of values \\v\\ is the
block-weighted difference in means \$\$T(z, v) = \sum_b \frac{m_b}{N}
\left( \frac{1}{n\_{1b}} \sum\_{i \in b} z_i v_i - \frac{1}{n\_{0b}}
\sum\_{i \in b} (1 - z_i) v_i \right),\$\$ the difference in means of
the two arms without blocks, the mean of the pairs' differences with
pairs. `stat = "diff"` takes \\v = y\\; `"rank"` takes the aligned ranks
of Hodges and Lehmann (1962): the ranks over all units of \\y\\ less its
block's mean (the plain ranks, and the Wilcoxon rank-sum test, without
blocks).

When the design has at most `nperm` assignments (\\\prod_b
\binom{m_b}{n\_{1b}}\\) all are enumerated and the p-value is the share
at least as extreme as the observed one, the observed assignment
included. Otherwise `nperm` assignments are drawn, block by block the
units with the smallest of uniforms from
[`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)
at `seed` (the same draws in every language), and \\p = (1 + k) / (1 +
nperm)\\ with \\k\\ of them at least as extreme (Phipson and Smyth
2010). Values within \\10^{-9}(\|T\| + \max\|v\|)\\ of the observed one
count as at least as extreme. The two-sided p-value is twice the smaller
one-sided one, at most 1.

With `stat = "diff"` the statistic of \\y - \tau z\\ under an assignment
\\\pi\\ is \\a\_\pi - \tau b\_\pi\\, with \\a\_\pi = T(\pi, y)\\ and
\\b\_\pi = T(\pi, z) \le 1\\, so each one-sided p-value is a step
function of \\\tau\\ that jumps at \\\tau\_\pi = (a\_\pi - T_0) /
(b\_\pi - 1)\\: the ends of the interval are order statistics of the
\\\tau\_\pi\\, exactly. With `stat = "rank"` they are found by 60
bisections between \\\pm 2 (\max y - \min y)\\. The interval at `level`
is two-sided for `alt = "two.sided"` or `"abs"` (each end at \\(1 -
level) / 2\\) and one-sided otherwise.

`alt = "abs"` counts the assignments whose statistic is at least as
large in absolute value as the observed one, \$\$p = \frac{c + \\\\\pi :
\|T\_\pi\| \ge \|T_0\|\\}{N + c},\$\$ \\N\\ the assignments used and
\\c\\ 1 for random draws, 0 for complete enumeration; `"two.sided"` is
twice the smaller one-sided p-value. The two agree when the distribution
of the statistic is symmetric about 0 and every assignment is enumerated
(\\c = 0\\); with random draws (\\c = 1\\) `"abs"` is the Monte Carlo
estimate above, with its +1 in numerator and denominator, and need not
equal the two-sided value. `"abs"` is the count of Kaye (2020, sec.
2.8.2), whose glass data give 0.4462 by complete enumeration (the book's
0.44 is from 9,999 random permutations); `"two.sided"` gives 0.4888. It
is not offered for `stat = "ratio"`. When too few assignments exist to
reject anything, an end is infinite.

Errors: `y` not finite numbers; `tr` not 0 or 1, one per value of `y`;
`block` not labels, one per value; an arm, or a block's arm, empty;
`level` not strictly between 0 and 1; `nperm` not a whole number from 1
to 1000000, or `nperm` times the units above 10000000; `seed` not a
whole number from 0 to 2147483647; with `stat = "ratio"`, `y` not 0 or 1
or `block` not pairs.

**Notation.** Units \\i = 1, \dots, N\\, outcome \\y_i\\, arm \\z_i \in
\\0, 1\\\\, blocks \\b\\; \\T_0 = T(z, v)\\ the observed statistic;
\\\pi\\ an assignment of the design.

**Algorithm.** Enumeration or Monte Carlo as stated above; the interval
ends exactly from the jump points (`"diff"`) or by 60 bisections
(`"rank"`).

**Assumptions.** The assignment was randomised as the design says; the
test is exact for the sharp null of no effect for any unit, and the
interval assumes a constant additive effect.

## Matched pairs with a binary outcome (`stat = "ratio"`)

For a paired audit or correspondence study (two testers who differ in
the treatment apply to the same employer or landlord; `y` is 1 for a
callback), `stat = "ratio"` reports the ratio of the callback rates of
the two arms, `est` \\= \sum_i y\_{1i} / \sum_i y\_{0i}\\ (the arms have
one unit per pair), and the exact McNemar test (McNemar 1947). With
\\n\_{10}\\ the pairs where only the treated unit has a callback and
\\n\_{01}\\ those where only the control has one, the concordant pairs
add the same to both arms under every assignment, so the randomisation
distribution of the statistic under no effect is that of \\n\_{10}\\
given \\n_d = n\_{10} + n\_{01}\\: binomial with size \\n_d\\ and chance
1/2. `p` is \\\Pr(X \ge n\_{10})\\ for `"greater"`, \\\Pr(X \le
n\_{10})\\ for `"less"`, and twice the smaller, at most 1, for
`"two.sided"`, exactly, whatever `nperm`. `stat` is \\\hat\psi = n\_{10}
/ n\_{01}\\, the ratio of the two kinds of discordant pairs (the
conditional odds ratio of matched pairs), and `lo`, `hi` the interval
for \\\psi = \pi / (1 - \pi)\\ that inverts the same test for every
\\\pi\\, the chance that a discordant pair favours the treated unit: the
Clopper and Pearson (1934) interval for \\\pi\\,
\\\[B\_{\alpha/2}(n\_{10}, n\_{01} + 1), B\_{1 - \alpha/2}(n\_{10} + 1,
n\_{01})\]\\ with \\B_q\\ the beta quantile (one-sided at \\\alpha\\ for
the one-sided alternatives), mapped to \\\psi\\. It is not an interval
for the ratio of callback rates: that ratio, \\(p\_{11} + p\_{10}) /
(p\_{11} + p\_{01})\\, depends on the concordant pairs too, and no
interval is given for it. `dist` holds the null probabilities of
\\n\_{10} = 0, \dots, n_d\\, `nassign` the \\2^{\text{pairs}}\\
assignments the binomial sums over, and `exact` is `TRUE`.

For paired audit and correspondence studies, see Barocas, Hardt and
Narayanan (2023, ch. 7).

## References

Fisher, R. A. (1935). *The Design of Experiments*. Oliver and Boyd.
[doi:10.2134/agronj1935.00021962002700120010x](https://doi.org/10.2134/agronj1935.00021962002700120010x)

Pitman, E. J. G. (1937). Significance tests which may be applied to
samples from any populations. *Supplement to the Journal of the Royal
Statistical Society*, 4(1), 119-130.
[doi:10.2307/2984124](https://doi.org/10.2307/2984124)

Hodges, J. L. and Lehmann, E. L. (1962). Rank methods for combination of
independent experiments in analysis of variance. *The Annals of
Mathematical Statistics*, 33(2), 482-497.
[doi:10.1214/aoms/1177704575](https://doi.org/10.1214/aoms/1177704575)

Rosenbaum, P. R. (2002). *Observational Studies*, 2nd ed. Springer.
[doi:10.1007/978-1-4757-3692-2](https://doi.org/10.1007/978-1-4757-3692-2)

Ernst, M. D. (2004). Permutation methods: a basis for exact inference.
*Statistical Science*, 19(4), 676-685.
[doi:10.1214/088342304000000396](https://doi.org/10.1214/088342304000000396)

Phipson, B. and Smyth, G. K. (2010). Permutation p-values should never
be zero: calculating exact p-values when permutations are randomly
drawn. *Statistical Applications in Genetics and Molecular Biology*,
9(1), 39.
[doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)

Taback, N. (2022). *Design and Analysis of Experiments and Observational
Studies using R*, ch. 3. Chapman and Hall/CRC.
[doi:10.1201/9781003033691](https://doi.org/10.1201/9781003033691)

McNemar, Q. (1947). Note on the sampling error of the difference between
correlated proportions or percentages. *Psychometrika*, 12(2), 153-157.
[doi:10.1007/BF02295996](https://doi.org/10.1007/BF02295996)

Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
fiducial limits illustrated in the case of the binomial. *Biometrika*,
26(4), 404-413.
[doi:10.1093/biomet/26.4.404](https://doi.org/10.1093/biomet/26.4.404)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`blkprm()`](https://rootcoder007.github.io/crimlab/reference/blkprm.md)
for the test within blocks with its own draws;
[`rndalc()`](https://rootcoder007.github.io/crimlab/reference/rndalc.md)
for the randomisation lists;
[`pwrsim()`](https://rootcoder007.github.io/crimlab/reference/pwrsim.md)
for power.

## Examples

``` r
# ten units, five treated: 252 assignments, all enumerated
y <- c(12, 15, 9, 14, 18, 7, 10, 8, 11, 6)
tr <- c(1, 1, 1, 1, 1, 0, 0, 0, 0, 0)
rndtst(y, tr)$tab
#>   est stat          p lo  hi
#> 1 5.2  5.2 0.03174603  1 9.5
# six pairs (64 assignments)
rndtst(c(5, 3, 6, 4, 9, 6, 4, 4, 7, 5, 8, 5), rep(c(1, 0), 6),
       block = rep(1:6, each = 2), stat = "rank")$tab
#>   est     stat      p            lo hi
#> 1   2 5.833333 0.0625 -4.475587e-16  3
# more assignments than nperm: drawn
set.seed(2)
z <- rep(0:1, 20)
rndtst(rnorm(40) + 0.5 * z, z, nperm = 999, seed = 3)$tab
#>          est       stat     p        lo        hi
#> 1 -0.3758154 -0.3758154 0.256 -1.037204 0.2748619
try(rndtst(y, rep(1, 10)))
#> Error : rndtst: `tr` must hold treated and control units.
# a paired audit: callbacks of 40 pairs of testers
cb <- c(rep(c(1, 1), 8), rep(c(1, 0), 20), rep(c(0, 1), 8),
        rep(c(0, 0), 4))
rndtst(cb, rep(c(1, 0), 40), block = rep(1:40, each = 2),
       stat = "ratio")$tab
#>    est stat          p       lo       hi
#> 1 1.75  2.5 0.03569814 1.054788 6.562208
```
