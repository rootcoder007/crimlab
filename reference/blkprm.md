# Permutation test within blocks

The randomisation test of a treatment effect in a blocked (or
stratified, or matched) experiment: the treatment labels are permuted
within each block, so that every arrangement keeps each block's number
of treated units, as the design randomised them, and the observed
statistic is compared with its values over the arrangements (Rosenbaum
2002, ch. 2; Good 2005, sec. 3.6).

## Usage

``` r
blkprm(
  data,
  y,
  d,
  block,
  stat = c("diff", "strat", "rank"),
  alt = c("two.sided", "greater", "less"),
  nperm = 2000,
  exact = FALSE,
  seed = NULL,
  ci = FALSE,
  level = 0.95
)

# S3 method for class 'blkprm'
print(x, ...)
```

## Arguments

- data:

  A data frame, one row per unit.

- y:

  The name of the outcome column (numbers).

- d:

  The name of the treatment column: 0 or 1 (or `FALSE`, `TRUE`), both
  present.

- block:

  The name of the block column (labels).

- stat:

  `"diff"` (the difference in means, the default), `"strat"` (the
  block-weighted mean of the blocks' differences) or `"rank"` (`"strat"`
  in aligned ranks).

- alt:

  The alternative: `"two.sided"` (the default), `"greater"` (the treated
  higher) or `"less"`.

- nperm:

  The number of arrangements drawn: a whole number from 1 to 10000000
  (not used with `exact`). Default `2000`.

- exact:

  `TRUE` to enumerate every arrangement. Default `FALSE`.

- seed:

  `NULL` (drawn from R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it) or a
  whole number from 0 to 2147483647; not used with `exact`.

- ci:

  `TRUE` for the interval of a constant effect and the arrangements.
  Default `FALSE`.

- level:

  The level of the interval: one number strictly between 0 and 1.
  Default `0.95`.

- x:

  An object of class `blkprm`.

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html).

## Value

An object of class `blkprm`, a list: `est` (the observed statistic),
`p`, `nperm` (the arrangements used), `nge` (those at least as extreme),
`nblock`, `stat`, `alt`, `exact`, `dist` (the permuted values) and
`seed` (`NA` with `exact`); with `ci = TRUE` also `ci` (`lo`, `hi`),
`level`, `pone` (the one-sided p-values `greater` and `less`) and `z`, a
logical matrix with a column per arrangement in the order of `dist`,
`TRUE` for the units it treats.

## Details

`stat = "diff"` is the difference between the mean outcome of the
treated and of the controls over all units; `stat = "strat"` is the mean
over blocks of the blocks' own differences, weighted by the blocks'
sizes, the stratified estimate of the average effect (every block then
needs treated and control units). With `exact = TRUE` every arrangement
is enumerated (at most 1000000) and `p` is the share at least as extreme
as the observed value; otherwise `nperm` arrangements are drawn from the
package's generator and `p = (1 + k) / (1 + nperm)`, `k` of them at
least as extreme, which is never 0 (Phipson and Smyth 2010). Values
within `1e-9 (|T| + max|y|)` of the observed `T` count as at least as
extreme, so that arrangements equal to it in exact arithmetic are never
lost to rounding.

`stat = "rank"` is `"strat"` on the aligned ranks of Hodges and Lehmann
(1962): the ranks over all units (ties averaged) of \\y\\ less its
block's mean, the plain ranks with one block, so that the test is the
Wilcoxon rank-sum test without blocks and resists outlying outcomes.

`ci = TRUE` inverts the test into an interval for a constant additive
effect \\\tau\\: the values of \\\tau\\ for which the outcomes with
\\\tau\\ taken from the treated, \\y_i - \tau d_i\\, are not rejected
under the same arrangements (Rosenbaum 2002, ch. 2), by each one-sided
test at \\(1 - level) / 2\\ (`alt = "two.sided"`) or by the one of `alt`
at \\1 - level\\, the other end then infinite. Each one-sided p-value is
\\(c + k) / (M + c)\\ over the \\M\\ arrangements, \\c\\ 0 when they are
enumerated and 1 when drawn. For `"diff"` and `"strat"` the statistic of
\\y - \tau d\\ under an arrangement \\\pi\\ is \\A\_\pi - \tau B\_\pi\\
(\\A\_\pi\\ that of \\y\\, \\B\_\pi\\ that of \\d\\, at most 1), so the
ends are order statistics of \$\$\tau\_\pi = (A\_\pi - T) / (B\_\pi -
1)\$\$ over the arrangements other than the observed one, exactly; for
`"rank"` they are found by 60 bisections between \\\pm 2 (\max y - \min
y)\\. An end is infinite when too few arrangements exist to reject any
effect there. The interval goes with the one-sided p-values `pone`, not
with `p` (which counts \\\|T^\*\| \ge \|T\|\\): twice the smaller of
`pone` is the two-sided p-value that agrees with it.

With \\n\\ units, \\m_b\\ of them in block \\b\\, and \\\bar y\_{1b}\\,
\\\bar y\_{0b}\\ the block's treated and control means,
\$\$T\_{\mathrm{diff}} = \bar y_1 - \bar y_0, \qquad T\_{\mathrm{strat}}
= \sum_b \frac{m_b}{n} (\bar y\_{1b} - \bar y\_{0b}),\$\$ with \\\bar
y_1\\, \\\bar y_0\\ the means over all units. "At least as extreme" is
\\\|T\| \ge \|T\_{obs}\|\\ for `"two.sided"`, \\T \ge T\_{obs}\\ for
`"greater"` and \\T \le T\_{obs}\\ for `"less"`. The test needs no model
of the outcome: its only assumption is that treatment was assigned at
random within blocks, with the numbers treated fixed. Without that
design (an observational comparison), `p` is a description of how
unusual the split is, not a randomisation test.

Errors: `data` not a data frame; `y`, `d` or `block` not one column of
it; `d` not 0 or 1, or without both treated and control units; with
`"strat"`, a block without both; `stat` or `alt` not one of theirs;
`exact` with more than 1000000 arrangements; `nperm` not a whole number
from 1 to 10000000; `seed` out of range; `ci = TRUE` with the units
times the arrangements above 10000000 (every arrangement is kept).

For paired audit and correspondence studies, see Barocas, Hardt and
Narayanan (2023, ch. 7).

## Setting and notation

Units \\i = 1, \dots, n\\ in blocks \\b\\ of size \\m_b\\ with \\t_b\\
treated; \\d_i \in \\0, 1\\\\ the treatment (the \\D_i\\ of the shared
notation), \\y_i\\ the outcome; an arrangement \\\pi\\ permutes the
labels within every block, \\M = \prod_b \binom{m_b}{t_b}\\ of them in
all; \\T\\ the statistic and \\T\_{obs}\\ its observed value. The null
hypothesis is Fisher's sharp null, \\y_i(1) = y_i(0)\\ for every unit;
with `ci`, \\y_i(1) = y_i(0) + \tau\\.

## References

Rosenbaum, P. R. (2002). *Observational Studies*, 2nd ed. New York:
Springer.
[doi:10.1007/978-1-4757-3692-2](https://doi.org/10.1007/978-1-4757-3692-2)

Good, P. I. (2005). *Permutation, Parametric, and Bootstrap Tests of
Hypotheses*, 3rd ed. New York: Springer.
[doi:10.1007/b138696](https://doi.org/10.1007/b138696)

Phipson, B. and Smyth, G. K. (2010). Permutation p-values should never
be zero: calculating exact p-values when permutations are randomly
drawn. *Statistical Applications in Genetics and Molecular Biology*,
9(1), 39.
[doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)

Hodges, J. L. and Lehmann, E. L. (1962). Rank methods for combination of
independent experiments in analysis of variance. *The Annals of
Mathematical Statistics*, 33(2), 482-497.
[doi:10.1214/aoms/1177704575](https://doi.org/10.1214/aoms/1177704575)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`cemtch()`](https://rootcoder007.github.io/crimlab/reference/cemtch.md)
to form matched blocks.

## Examples

``` r
set.seed(4)
d <- data.frame(site = rep(1:6, each = 4), t = rep(c(1, 0, 1, 0), 6))
d$y <- d$site + 0.8 * d$t + rnorm(24, sd = 0.5)
blkprm(d, "y", "t", "site", nperm = 999, seed = 1)
#> blkprm: difference in means 0.9952, p = 0.001 (two.sided, 999 arrangements within 6 blocks)
blkprm(d[1:12, ], "y", "t", "site", stat = "strat", exact = TRUE)$p
#> [1] 0.01851852
# the interval, in aligned ranks
r <- blkprm(d[1:12, ], "y", "t", "site", stat = "rank", exact = TRUE,
            ci = TRUE)
c(r$ci, r$pone)
#>         lo         hi    greater       less 
#> 0.26594894 1.63272378 0.01388889 0.99074074 
try(blkprm(d, "y", "t", "site", nperm = 1e6, ci = TRUE))
#> Error : blkprm: with `ci = TRUE` the units times the arrangements must be at most 10000000.
```
