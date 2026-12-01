# Do judges' leniency rankings hold? Monotonicity checks

The decision rate of each judge (with a chi-square test that the rate is
the same for all, and its range), and two checks of the monotonicity a
judge-leniency design rests on.

## Usage

``` r
jmono(
  judge,
  d,
  y = NULL,
  grp = NULL,
  w = NULL,
  lo = NULL,
  hi = NULL,
  minn = 30,
  adj = "holm",
  alpha = 0.05
)
```

## Arguments

- judge:

  The judge of each case: labels.

- d:

  The decision of each case: 0 or 1 (or `FALSE`, `TRUE`).

- y:

  `NULL`, or the outcome of each case: numbers.

- grp:

  `NULL`, or the group of each case: labels.

- w:

  `NULL`, or a weight from 0 for each case (for the rates and outcome
  means; the tests use the counts).

- lo, hi:

  `NULL` (the smallest and largest outcome) or the bounds of the
  outcome.

- minn:

  The fewest cases a judge needs in a group to be compared there: one
  number from 0. Default `30`.

- adj:

  The adjustment of the p-values: `"none"`, `"bonferroni"`, `"holm"`,
  `"hochberg"`, `"BH"` or `"BY"`. Default `"holm"`.

- alpha:

  The level at which an adjusted p-value marks a reversal as
  significant. Default `0.05`.

## Value

An object of class `jmono`, a list: `judges` (`judge`, `n`, `rate`, with
`y` `outcome`; most lenient first); `homog` (`chisq`, `df`, `p`, `min`,
`max`); `slope`, with `y`, one row per pair (`j` the more lenient, `k`,
`dp`, `dy`, `bound`, `viol`, `late`); `sub`, with `grp`, a list of
`pairs` (`group`, `stricter`, `lenient`, their overall rates `rates`,
`ratel`, their group rates `grates`, `gratel`, their cases `ns`, `nl`,
`z`, `p`, `padj`, `reversed`, `signif`), `summary` (`pairs`, `reversed`,
`share`, `signif`, `refuted` the pairs significantly reversed, `judges`
in them) and `slopes` (`group`, `judges`, `cases`, `slope`); and
`alpha`. The pairs grow as the square of the judges.

## Details

- With outcomes `y` in `[lo, hi]`: if judges are nested (a stricter
  judge detains everyone a more lenient one detains), the outcome means
  of two judges differ by at most `(hi - lo)` times the difference in
  their rates: \\\|\bar y_j - \bar y_k\| \le (hi - lo)\\\|\bar d_j -
  \bar d_k\|\\. Every pair is checked; a violation refutes the nesting
  of that pair. The ratio `late`, \\(\bar y_j - \bar y_k) / (\bar d_j -
  \bar d_k)\\, is the effect on the marginal cases between them.

- With groups of cases `grp`: nested judges are ordered the same way in
  every group. For each pair of judges with at least `minn` cases in a
  group, the stricter judge overall should not be more lenient there;
  `z` is the pooled two-proportion statistic of the lenient judge's
  group rate over the stricter's, its one-sided p-value is adjusted over
  all comparisons, and `slopes` regresses each group's rates on the
  overall ones (Frandsen, Lefgren and Leslie 2023).

See `proof("jmono")`.

Comparing release rules across judges of different leniency, as
Kleinberg et al. (2018, sec. IV.B) do, rests on another assumption: that
judges who release the same share of a cell release people who are alike
on average in what the data do not show. These checks do not test it.

## Setting and notation

Judges \\j\\, \\k\\; \\\bar d_j\\ and \\\bar y_j\\ the (weighted)
decision rate and mean outcome of judge \\j\\; \\\[lo, hi\]\\ the range
of the outcome; groups \\g\\ of cases.

## Algorithm

Rates by judge; every pair of judges for the bound; for each group and
pair with at least `minn` cases each, the pooled two-proportion \\z\\,
its one-sided normal p-value and
[`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html); the slopes
by weighted least squares of the group rates on the overall rates.
\\O(J^2 G)\\ for \\J\\ judges and \\G\\ groups.

## Assumptions

The checks are necessary conditions of nested (monotone) judges under
random assignment: passing them does not establish monotonicity. The z
tests assume independent cases (large-sample).

## References

Frandsen, B. R., Lefgren, L. J. and Leslie, E. C. (2023). Judging judge
fixed effects. *American Economic Review*, 113(1), 253-277.
[doi:10.1257/aer.20201860](https://doi.org/10.1257/aer.20201860)

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

## Examples

``` r
set.seed(9)
j <- sample(paste0("J", 1:6), 1200, TRUE)
len <- c(J1 = 0.2, J2 = 0.3, J3 = 0.35, J4 = 0.4, J5 = 0.5, J6 = 0.6)
d <- rbinom(1200, 1, len[j])
g <- sample(c("adult", "youth"), 1200, TRUE)
r <- jmono(j, d, grp = g)
r$sub$summary
#>       pairs    reversed       share      signif     refuted      judges 
#> 30.00000000  1.00000000  0.03333333  0.00000000  0.00000000  0.00000000 
```
