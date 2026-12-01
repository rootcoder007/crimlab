# Calibration audit of a predictive-policing ranking

Does the order in which an algorithm ranks areas by predicted risk match
the order of what was later recorded there, and does the disagreement
follow the areas' demographic make-up? `calaud()` ranks the areas both
ways, measures the agreement by Spearman's correlation, and gives each
group the mean gap between its areas' two ranks, with a permutation
test. It generalises the district-level analysis of the SciencesPo
predictive-policing study of Chicago (Lacherade et al. 2021) to any
place: the five columns of the audit are `area`, `risk`, `outcome`,
`group` and `population`.

## Usage

``` r
calaud(
  area,
  risk = NULL,
  outcome = NULL,
  group = NULL,
  population = NULL,
  nperm = 999,
  seed = NULL
)
```

## Arguments

- area:

  The area of each record: labels; or a data frame with columns `area`,
  `risk`, `outcome`, `group` and optionally `population`, the other
  arguments then left out. A `clpre` list from
  [`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md)
  is taken too: its elements fill the arguments by name.

- risk:

  The risk the algorithm predicts for each record: finite numbers
  (`NULL` when `area` is a data frame or a `clpre` list).

- outcome:

  The recorded outcome of each record (a 0 or 1, or a count): finite
  numbers.

- group:

  The group of each record (or area): labels.

- population:

  `NULL` (an area's rate is its mean outcome), or the population of each
  area: positive, one per record (the same within an area) or one per
  area named by area.

- nperm:

  The number of permutations: a whole number from 0 (none). Default
  `999`.

- seed:

  `NULL` to draw the seed of the bootstrap (or the permutations) from
  R's generator, so that
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it, or one
  whole number from 0.

## Value

A list: `areas`, a data frame with one row per area (sorted by label):
`area`, `n` (records), `risk`, `rate`, `group`, `riskrk`, `raterk` and
`gap`; `groups`, one row per group: `group`, `n` (areas), `gap` (mean)
and `p` (`NaN` without areas or permutations); `spear`, a named vector:
`rho`, `s` (Spearman's statistic, the sum of squared rank differences),
`pex`, `t` and `pt`; `ties` (`TRUE` when either ranking has ties);
`between`, `ss` and `p`; and `nperm`.

## Details

Records are rolled up to areas first: an area's risk is the mean over
its records, its rate the mean outcome (or, with `population`, the
summed outcome per head), and its group the most frequent label among
its records (the first in order on ties). One record per area is the
per-area audit itself. Rank 1 is the highest; tied values share the mean
of their ranks. An area's gap is its outcome rank minus its risk rank:
positive when the algorithm ranks it as riskier than its recorded
outcome warrants, negative when less risky.

Spearman's rho is Pearson's correlation of the two rankings (Spearman
1904). `pex` is its two-sided p-value by algorithm AS 89 (Best and
Roberts 1975): exact for nine areas or fewer, from the Edgeworth series
up to 1289, and `NA` when either ranking has ties; `pt` is the
large-sample one from the t distribution, as
[`stats::cor.test()`](https://rdrr.io/r/stats/cor.test.html) gives them.
A group's mean gap is tested against shuffling the groups across the
areas, `nperm` times; `between` tests all groups at once by the
between-group sum of squares of the gaps (the gaps sum to 0).

Errors: neither a data frame of the columns nor `risk`, `outcome` and
`group`; a data frame without the four columns; no record; arguments of
different lengths, or `risk` or `outcome` not finite; fewer than three
areas; `population` not positive, not one value within an area, not one
per record or per area, naming an area twice or missing one; `nperm` not
a whole number from 0; `seed` out of range.

## Setting and notation

Records are rolled up to areas \\j = 1, \dots, m\\; groups \\h\\; \\B\\
permutations. With \\R_j\\ and \\Q_j\\ the risk and outcome ranks of
area \\j\\ of \\m\\, the gap is \\g_j = Q_j - R_j\\, Spearman's
statistic \\S = \sum_j (R_j - Q_j)^2\\, \\\rho\\ the Pearson correlation
of the ranks (equal to \\1 - 6 S / (m^3 - m)\\ without ties; with ties,
mid-ranks, \\S\\ still the sum of squared gaps and \\\rho\\ the
tie-corrected form, so `stats::cor.test(method = "spearman")`, which
reports \\(m^3 - m)(1 - \rho) / 6\\ as its S, differs there) and \\t =
\rho \sqrt{(m - 2) / (1 - \rho^2)}\\ on \\m - 2\\ degrees of freedom.
With \\m_h\\ the areas of group \\h\\ and \\\bar g_h\\ their mean gap,
`between` is \\SS = \sum_h m_h \bar g_h^2\\. A group's `p` is \\(1 + G)
/ (1 + B)\\, \\B\\ = `nperm` and \\G\\ the permutations whose group sum
of gaps is at least the observed one in absolute value; `between`'s `p`
is the same with \\SS\\.

## Algorithm

\(1\) Roll-up by area as above. (2) Ranks by
[`rank()`](https://rdrr.io/r/base/rank.html) of the negated values (ties
averaged). (3) \\\rho\\, `pex` by AS 89 and `pt`. (4) The group sums of
the gaps; then \\B\\ times the group labels of the areas are shuffled (a
permutation of the \\m\\ labels, drawn at `seed`) and the sums and
\\SS\\ recomputed; values within rounding of the observed one count as
at least as large. \\O(B m)\\.

## Assumptions

The permutation test treats the areas' group labels as exchangeable
under the null of no association between group and gap; areas that are
spatially correlated (neighbours alike in group and gap) make it too
liberal. The ranking comparison ignores how much the values differ: two
areas a rank apart may be nearly equal.

The audit compares the algorithm with the records, not with crime: a
recorded outcome follows where the police looked as well as what
happened, so a group's areas can look over-predicted because their
incidents were recorded less, or under-predicted because they were
recorded more (see
[`fairsim()`](https://rootcoder007.github.io/crimlab/reference/fairsim.md)).
A gap says the two orders disagree for that group's areas; it does not
say which order is right or why.

## References

Spearman, C. (1904). The proof and measurement of association between
two things. *American Journal of Psychology*, 15(1), 72-101.
[doi:10.2307/1412159](https://doi.org/10.2307/1412159)

Best, D. J. and Roberts, D. E. (1975). Algorithm AS 89: the upper tail
probabilities of Spearman's rho. *Journal of the Royal Statistical
Society, Series C (Applied Statistics)*, 24(3), 377-379.
[doi:10.2307/2347111](https://doi.org/10.2307/2347111)

Lacherade, P., Szabo, B., Krikava, J. and Aeby, M. (2021). Predictive
policing in the City of Chicago. Group project, Decoding Biases in AI,
Sciences Po. <https://github.com/marquito95/Predictive-policing-Chicago>

## See also

[`scrdsp()`](https://rootcoder007.github.io/crimlab/reference/scrdsp.md)
for the spread of the scores themselves,
[`fairsim()`](https://rootcoder007.github.io/crimlab/reference/fairsim.md)
for recorded outcomes that follow enforcement, and
[`stats::cor.test()`](https://rdrr.io/r/stats/cor.test.html).

## Examples

``` r
set.seed(3)
d <- fairsim(4000, nareas = 24, bias = 0.5, seed = 1)
# the recorded outcome is `det`: the incidents that were detected
r <- calaud(d$area, d$risk, d$det, d$group, nperm = 499, seed = 1)
r$groups
#>   group  n gap     p
#> 1     A 12 -12 0.002
#> 2     B 12  12 0.002
r$spear
#>           rho             s           pex             t            pt 
#> -7.400000e-01  4.002000e+03  5.640811e-05 -5.160381e+00  3.575934e-05 
```
