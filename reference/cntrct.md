# Contraction of a lenient decision-maker's released set

Outcomes are seen only for the cases a decision-maker released, so a
rule that would release someone the decision-maker detained cannot be
scored. A rule that only detains more of those the most lenient
decision-makers released can: `cntrct()` starts from the released set of
the most lenient leniency group, detains more of it in order of a
priority score (predicted risk), and compares the release and outcome
rates it reaches with those of each stricter group, at the same
detention and at the same outcome rate (Kleinberg et al. 2018, IV.B,
Figure V, Tables III and VI, Figure VI). Decision-makers can be judges,
magistrates, caseworkers or any other people who decide; the leniency
groups are given (`len`) or formed within cells from `dm` and `strata`.

## Usage

``` r
cntrct(
  y,
  rel,
  pri,
  len = NULL,
  dm = NULL,
  strata = NULL,
  q = 5,
  minj = NULL,
  ref = NULL,
  grp = NULL,
  bins = 20,
  w = NULL,
  nboot = 0,
  seed = NULL,
  level = 0.95,
  narm = FALSE
)
```

## Arguments

- y:

  The outcome: 0 or 1 (or `FALSE`/`TRUE`), one per case; read only where
  `rel` is `TRUE` (elsewhere it may be `NA`).

- rel:

  Released: `TRUE`/`FALSE` (or 1/0), one per case.

- pri:

  The priority for detention: numbers, one per case; larger is detained
  first (predicted risk).

- len:

  `NULL`, or the leniency group of each case: labels (`NA` for none).

- dm:

  `NULL`, or the decision-maker of each case: labels. Needed to form the
  groups when `len` is `NULL`, and for intervals.

- strata:

  `NULL` (one cell), or the cell of each case within which cases are
  assigned as if at random: labels.

- q:

  The number of leniency groups formed in each cell: a whole number
  from 2. Default `5`.

- minj:

  The fewest decision-makers a cell needs for groups: `NULL` (`q`) or a
  whole number from 2.

- ref:

  `NULL` (the most lenient group), or the label of the reference group.

- grp:

  `NULL` (no columns on a group of cases), or two groups of cases (race,
  say): labels; the second in sorted order is the one followed.

- bins:

  The bins of `marg`: a whole number from 1. Default `20`.

- w:

  `NULL` for equal weights, or one non-negative weight per case.

- nboot:

  The bootstrap replicates: a whole number from 0. Default `0`.

- seed:

  `NULL` (drawn from R's generator) or a whole number from 0: the seed
  of the bootstrap.

- level:

  The level of the intervals: one number in (0, 1). Default `0.95`.

- narm:

  `FALSE` refuses missing values; `TRUE` drops those cases. Default
  `FALSE`.

## Value

A list of class `cntrct`: `curve`, a data frame (`jail` \\x\\,
`release`, `crime` \\C(x)\\, `random`, and with `grp` `fjail` \\B(x)\\);
`cmp`, a data frame with a row per other group (`grp`, `n` its weight,
`rel` \\R_h\\, `crime` \\C_h\\, `djail` \\\Delta_h\\, `dcrime` \\C_L -
C_h\\, `cjail`, `rcrime`, `xcrime`, `jratio`, `cratio`, `random`,
`tail`, `intail`, and with `grp` `fjail`, `fshare`, `frule`, `fcrime`,
`xcap`, `ccap`); `marg`, a data frame (`bin`, `grp`, `n`, `rate`, `diff`
the reference rate less the group's); `ci`, with `nboot`, a data frame
(`grp`, `stat`, `est`, `lo`, `hi`), else `NULL`; `ref`, `nl` \\N_L\\,
`rl` \\R_L\\, `cl` \\C_L\\; `ncase` the cases in groups, `nout` those in
none, `ncell` the cells without groups, `ndrop` the cases dropped by
`narm`; `nboot`, `level` and `seed` (`NULL` without replicates).

## Setting and notation

Cases \\i = 1, \dots, n\\ with weights \\w_i \ge 0\\ (1 when `w` is
`NULL`), the decision \\r_i = 1\\ for released (`rel`), the outcome
\\y_i \in \\0, 1\\\\ (failure: a new arrest, a missed court date) seen
when \\r_i = 1\\, a priority \\s_i\\ (`pri`; larger is detained first)
and a leniency group \\g_i \in \\1, \dots, G\\\\ (or none). For a group
\\h\\ write \\N_h = \sum\_{g_i = h} w_i\\ for its cases heard, \$\$R_h =
\frac{1}{N_h} \sum\_{g_i = h} w_i r_i, \qquad C_h = \frac{1}{N_h}
\sum\_{g_i = h} w_i r_i y_i\$\$ for its release rate and its outcome
rate per case heard (not per case released, so that rules with different
release rates compare). The reference group \\L\\ is `ref`, by default
the most lenient (the largest \\R_h\\; group `"1"` when the groups are
formed here). The estimands are those of the cases at hand: the outcome
rate a stricter rule applied to \\L\\'s caseload would give; they speak
for the other groups only under the assumptions below.

## Estimator

Order \\L\\'s released cases by \\s\\ from the largest; cases with equal
\\s\\ form one block, detained together in equal proportion. Detaining
released cases of total weight \\k\\ gives the jailing increase \\x = k
/ N_L\\, the release rate \\R_L - x\\ and \$\$C(x) = \frac{1}{N_L}
\Big(\sum\_{i \in L} w_i r_i y_i - \sum\_{i \in L,\\ \mathrm{detained}}
w_i y_i\Big),\$\$ a function that is linear within each block and is
given (`curve`) at the block ends, \\0 \le x \le R_L\\; `random` is its
expectation when the detained are drawn at random from \\L\\'s released,
\\C_L (1 - x / R_L)\\. For each stricter group \\h\\ (\\\Delta_h = R_L -
R_h \> 0\\): \$\$\begin{aligned} \mathrm{cjail} &= C(\Delta_h), &
\mathrm{rcrime} &= C_L - C(\Delta_h), \\ \mathrm{xcrime} &= \min\\x :
C(x) \le C_h\\, & \mathrm{jratio} &= \mathrm{xcrime} / \Delta_h, \\
\mathrm{cratio} &= \frac{C_L - C(\Delta_h)}{C_L - C_h}, &
\mathrm{random} &= C_L (1 - \Delta_h / R_L): \end{aligned}\$\$ the
outcome rate at the same detention as \\h\\, the jailing needed for
\\h\\'s outcome rate, and their ratios to what \\h\\ achieved (Table
III: a `jratio` below 1 or a `cratio` above 1 means the rule does better
than \\h\\). Since \\C(R_L) = 0\\, `xcrime` always exists. Misranking
(Figure VI): with \\c_h\\ the priority of the block at which the
contraction reaches \\\Delta_h\\ and \\T_h = \\i : s_i \ge c_h\\\\,
`tail` is the share \\N_L^{-1} \sum\_{i \in L \cap T_h} w_i\\ of \\L\\'s
caseload in that top tail of priority, and `intail` the share of \\h\\'s
extra detention that lies in it, \$\$\frac{1}{\Delta_h}
\Big(\frac{1}{N_h} \sum\_{g_i = h,\\ i \in T_h} w_i (1 - r_i) -
\frac{1}{N_L} \sum\_{i \in L \cap T_h} w_i (1 - r_i)\Big).\$\$ `marg`
gives, in `bins` bins of equal weight of \\s\\ over all cases in groups
(bin 1 the lowest), each group's release rate and its difference from
\\L\\'s.

With `grp` (two groups of cases, the second in sorted order, \\b_i =
1\\, the one followed), the judges' extra detention of that group per
case heard is \\\mathrm{fjail} = N_h^{-1} \sum\_{g_i = h} w_i (1 - r_i)
b_i - N_L^{-1} \sum\_{i \in L} w_i (1 - r_i) b_i\\, `fshare` \\=
\mathrm{fjail} / \Delta_h\\; the rule's, \\B(x)\\ (the detained of group
2 per case heard of \\L\\), at the same detention (`frule` \\=
B(\Delta_h)\\) and at the same outcome rate (`fcrime` \\=
B(\mathrm{xcrime})\\); and the rule stopped at whichever comes first of
the judges' total or group-2 detention (Table VI), `xcap` \\=
\min(\Delta_h, \min\\x : B(x) \ge \mathrm{fjail}\\)\\ and its outcome
rate `ccap` \\= C(\mathrm{xcap})\\.

## Variance and intervals

Kleinberg et al. give no standard errors for these simulations. With
`nboot` above 0 (an addition, not in the paper), the decision-makers are
resampled with replacement within each cell (`strata`), as many as the
cell holds, each case's weight multiplied by the times its
decision-maker is drawn; the leniency group of every case is kept as in
the data (the intervals are conditional on the groups). `ci` holds the
percentile interval (type-7 quantiles at \\(1 - \mathrm{level}) / 2\\
and \\(1 + \mathrm{level}) / 2\\ of the finite replicates, `NA` with
fewer than two) of `cjail`, `xcrime`, `jratio` and `cratio`. Replicate
\\b\\ draws its units by the uniforms of
[`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)
at a seed of its own, \\\lfloor 2^{52} u_b \rfloor\\ with \\u_b\\ the
\\b\\-th of `cunif(nboot, seed)`, so the command line and Python give
the same replicates. No test is made.

## Algorithm

One sort of the reference group's released cases, \\O(n \log n)\\; the
comparisons read the piecewise linear curve. The bootstrap repeats the
computation `nboot` times.

## Assumptions

The comparison with group \\h\\ is a like-for-like one only if (a) the
groups hear cases drawn from the same distribution (quasi-random
assignment within cells: check with
[`jdgbal()`](https://rootcoder007.github.io/crimlab/reference/jdgbal.md))
and (b) decision-makers of different leniency select alike on what the
data do not show (Kleinberg et al.'s \\\bar z_1(x, l) = \bar z_2(x,
l)\\: check by calibrating a model trained on \\L\\'s released within
each stricter group, as
[`rskval()`](https://rootcoder007.github.io/crimlab/reference/rskval.md)
can). Neither follows from the result. The groups are pooled over cells
as in the paper; groups whose cases are spread over cells unlike \\L\\'s
compare caseloads of a different mix. The outcome of a detained case is
taken as 0 (incapacitation), as in the paper.

## Edge cases and conventions

Ties in `pri` are detained as one block (linear interpolation within
it); the result does not depend on the order of the rows. A group with
\\R_h \ge R_L\\ is not stricter: its comparisons are `NA`. A reference
group that releases no case gives a curve of one point. Missing `rel`,
`pri`, `w`, `dm`, `strata` or `grp`, or a missing `y` of a released
case, is refused unless `narm = TRUE`, which drops those cases
(`ndrop`); `y` of a detained case is not read. A case with no leniency
group (missing `len`, or in a cell with fewer than `minj`
decision-makers) takes no part (`nout`).

## Leniency groups

Without `len`, the groups are formed from `dm`, `rel` and `strata`: in
each cell the \\J\\ decision-makers of positive weight are ordered by
weighted release rate, largest first (equal rates by label in byte
order), and the one in position \\p\\ gets group \\\lceil q p / J
\rceil\\ (group 1 the most lenient); a cell with fewer than `minj`
decision-makers (default `q`) gets no group (`ncell` counts them).
Kleinberg et al. use within-cell quintiles in cells of five judges or
more; their exact construction is not published in the text, and this
rule (quantile groups of the decision-makers, not of the cases) is this
package's.

## Relation to other functions

[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md)
evaluates a rule that may release cases the decision-maker detained,
under an imputation and a sensitivity bound;
[`sellab()`](https://rootcoder007.github.io/crimlab/reference/sellab.md)
gives the assumption-free interval for such a rule;
[`jdgdsp()`](https://rootcoder007.github.io/crimlab/reference/jdgdsp.md)
measures the disparity between decision-makers;
[`jdgdm()`](https://rootcoder007.github.io/crimlab/reference/jdgdm.md)
uses the contraction's companion, reranking, to decompose the gap.

## References

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

Lakkaraju, H., Kleinberg, J., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2017). The selective labels problem: evaluating algorithmic
predictions in the presence of unobservables. *Proceedings of the 23rd
ACM SIGKDD International Conference on Knowledge Discovery and Data
Mining*, 275-284.
[doi:10.1145/3097983.3098066](https://doi.org/10.1145/3097983.3098066)

## See also

[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md),
[`sellab()`](https://rootcoder007.github.io/crimlab/reference/sellab.md),
[`jdgbal()`](https://rootcoder007.github.io/crimlab/reference/jdgbal.md),
[`jdgdsp()`](https://rootcoder007.github.io/crimlab/reference/jdgdsp.md),
[`jdgdm()`](https://rootcoder007.github.io/crimlab/reference/jdgdm.md).

## Examples

``` r
set.seed(2)
n <- 3000
cell <- sample(paste0("c", 1:6), n, TRUE)
dm <- paste0(cell, "-", sample(1:5, n, TRUE))
risk <- runif(n)
len <- 0.5 + 0.08 * as.numeric(substring(dm, 4))
rel <- runif(n) < len * (1.2 - risk)
y <- ifelse(rel, rbinom(n, 1, risk / 2), NA)
r <- cntrct(y, rel, risk, dm = dm, strata = cell)
r$cmp[, c("grp", "djail", "dcrime", "rcrime", "xcrime", "jratio")]
#>   grp      djail     dcrime     rcrime     xcrime    jratio
#> 1   2 0.03683106 0.02154527 0.01710420 0.04127213 1.1205796
#> 2   3 0.07957210 0.02235794 0.03641882 0.04208480 0.5288889
#> 3   4 0.12579876 0.01607238 0.05614568 0.03579923 0.2845754
#> 4   5 0.17659808 0.04102556 0.06980273 0.09413633 0.5330541
```
