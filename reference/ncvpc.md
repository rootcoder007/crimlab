# Percentages of NCVS victimisations with a characteristic

The percentage of the victimisations of a type of crime that have a
characteristic (reported to the police, committed with a weapon), by
collection year (or pooled years) and by a characteristic of the victim,
with its Taylor or replication standard error, the logit interval and
the reliability flag of the Bureau of Justice Statistics.

## Usage

``` r
ncvpc(
  inc,
  pop,
  chr,
  val = 1,
  type = "violent",
  by = NULL,
  year = NULL,
  abroad = FALSE,
  cap = 10,
  level = 0.95,
  pool = NULL,
  var = c("tsl", "brr", "jkn"),
  fay = 0,
  cvmax = 30,
  ygrp = c(1993, 1997, 2006, 2016, Inf),
  est = c("vic", "incident"),
  na = c("denominator", "drop")
)
```

## Arguments

- inc:

  The incident file: `IDHH`, `IDPER`, `YEARQ`, `WGTVICCY`, `V4016` to
  `V4019`, `V4529` and `V4022`.

- pop:

  The person file (for personal crimes: `IDPER`, `YEARQ`, `WGTPERCY`,
  `V2117`, `V2118`) or the household file (for property crimes: `IDHH`,
  `YEARQ`, `WGTHHCY`, `V2117`, `V2118`).

- chr:

  The name of the column of `inc` that holds the characteristic
  (`"V4399"`, reported to the police, say).

- val:

  The codes of `chr` that have the characteristic: numbers (a labelled
  value `"(1) Yes"` is read as its code). `NULL` (or `"all"`, the form
  the command line and the other languages take) gives the whole
  distribution: the percentage of each code found in the victimisations
  of the type, one after the other. 1 by default.

- type:

  The type of crime: one of the names above (`"violent"` by default), or
  `V4529` codes.

- by:

  `NULL` or the name of a column of `pop` whose values are the domains
  (sex, age group, region): a characteristic of the person or household.
  A characteristic of the incident (a weapon, the place) is not a column
  of `pop`: give `inc` cut to the incidents that have it, and the rate
  is that of such victimisations in the whole population.

- year:

  `NULL` (every collection year of `pop`) or the years, each estimated
  on its own.

- abroad:

  `TRUE` keeps the victimisations outside the United States.

- cap:

  The most victimisations a series counts for: a whole number from 6, 10
  by default (BJS since 2012).

- level:

  The confidence level of the intervals. Default `0.95`.

- pool:

  `NULL`, or the years to pool: a vector of years (one estimate) or a
  list of them (one estimate each, named by the list's names or else by
  their years, `"2009-2011"`).

- var:

  `"tsl"` (Taylor linearisation, the default), `"brr"` (balanced
  repeated replication) or `"jkn"` (the stratified delete-one
  jackknife).

- fay:

  Fay's coefficient \\k\\ for `var = "brr"`: from 0 (included, the
  default) to 1 (excluded).

- cvmax:

  The largest percent relative standard error of an estimate not
  flagged: 30 by default.

- ygrp:

  The first year of each Year Group and the year after the last:
  increasing whole numbers, the last `Inf` for a group without an end.
  Default `c(1993, 1997, 2006, 2016, Inf)`.

- est:

  `"vic"` (the default), percentages of victimisations, or `"incident"`,
  percentages of incidents.

- na:

  `"denominator"` (the default): a victimisation whose `chr` is missing
  stays in the denominator; `"drop"`: it is left out.

## Value

A data frame with a row per year (or pool) and domain (and, with
`val = NULL`, per code, in the column `val` after the year): `year` (or
`pool`), `group` (with `by`), `pc` (percent), `se`, `lo`, `hi`, `cv`,
`rse`, `nvic` (the victimisations of the denominator, with their
series), `df`, `flag` and `zero` (a percentage of 0); attribute
`"unmatched"` as for
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md).

## Details

With \\v_l\\ the series-adjusted victimisation weight of victimisation
\\l\\ (see
[`ncvjn()`](https://rootcoder007.github.io/crimlab/reference/ncvjn.md)),
\\D\\ the victimisations of the type in the domain and \\A\\ those of
them whose column `chr` holds one of the codes `val`, the percentage is
\$\$P = 100 \hat p, \qquad \hat p = \frac{\sum\_{l \in A, D}
v_l}{\sum\_{l \in D} v_l}\$\$ (Shook-Sa, Couzens and Berzofsky 2015,
section 3.1.2). A victimisation whose `chr` is another code counts in
the denominator only. One whose `chr` is missing (no code: `NA`, or text
that is not a labelled value) does too with `na = "denominator"`, the
default, which gives the percentages of BJS's bulletins (of all
victimisations of the type); `na = "drop"` leaves it out of the
denominator as well, and of `nvic`, the listwise deletion of the worked
examples of the guide's appendix F (a Stata `subpop` on the non-missing
values): the two differ in the third digit where few values are missing.
A residue code of the file (8 or 9, say) is a code, not a missing value:
recode it to `NA` first to leave it out. As for
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md),
the victimisations are summed onto the interview that reported them,
\\y_i\\ those with the characteristic and \\x_i\\ all of the type, so
that the person or household file gives every first-stage unit (the
guide's dummy records, its section 2.1); the linearised values of the
ratio are \\z_i = (y_i - \hat p x_i) / \sum_D x_i\\ in the domain and 0
outside it, and their Taylor variance is that of
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
(Williams et al. 2015, section 2.2.2), here by
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md).
`var = "brr"`, `var = "jkn"` (a replicate that keeps none of a domain's
victimisations gives `NaN` there too), `pool` and the Year Groups `ygrp`
are those of
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md).
With `fay = 0` a half-sample that keeps none of a small domain's
victimisations has no percentage, and the standard error is then `NaN`:
Fay's coefficient above 0 keeps every unit in every half-sample, the
reason BJS uses it for rare outcomes (Tapp and Coen 2025, Methodology).
A year whose interviews lack `V2117` or `V2118` (2016, and part of 1993)
has its percentage without a standard error, with a warning, as in
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md).

The interval is the logit-transform interval of Williams et al. (2015,
section 4.1): with \\s\\ the standard error of \\\hat p\\, \\z =
\log(\hat p / (1 - \hat p))\\, \\s_z = s / (\hat p (1 - \hat p))\\ and
\\q\\ Student's t at `level` on the design's degrees of freedom
(Williams et al. use 1.96), the limits are \$\$\frac{100}{1 + e^{-(z - q
s_z)}}, \qquad \frac{100}{1 + e^{-(z + q s_z)}},\$\$ their \\100
e^{z}/(1 + e^{z})\\ written so that it does not overflow; they stay
within 0 and 100, and a percentage of exactly 0 or 100 gives the point 0
or 100.

`rse` is the percent relative standard error of \\\log P\\ when \\P \le
50\\ and of \\\log(100 - P)\\ when \\P \> 50\\, with \\S\\ the standard
error of \\P\\: \$\$100 \frac{S}{P\\ \|\log(P / 100)\|}, \qquad 100
\frac{S}{(100 - P)\\ \|\log(1 - P / 100)\|}\$\$ (Williams et al. 2015,
section 3.4). `flag` marks an estimate with `rse` above `cvmax` or not
defined (a percentage of 100, or of a domain without a victimisation),
or with 10 or fewer victimisations in the denominator counted with their
series (`nvic`): the rule of Williams et al. (2015, section 3.4 and
exhibit 5) and the guide (section 4.2) with `cvmax = 30`. A percentage
of 0 has no relative standard error and is not flagged for it: `zero`
marks it instead, the "rounds to zero" column of the guide's table F-2
(Shook-Sa, Couzens and Berzofsky 2015, appendix F, example 8B), an
estimate the guide says should not be displayed (BJS prints a dash, its
section 4). Only an estimate of exactly 0 is marked: whether a small one
rounds to 0 depends on the digits of the table that shows it. `cv` is
the plain percent relative standard error of \\P\\, which these sources
set aside for percentages because it grows without bound near 0. A
domain without a victimisation of the type has no percentage: its row
holds `NaN` and is flagged.

`est = "incident"` gives the percentage of incidents instead, each
victimisation weighted by its incident weight (`SERIES_IWEIGHT`, see
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)):
the percentages of incidents by the characteristics of the offenders,
say, of BJS's bulletins (Tapp and Coen 2025, table 11).

With `val = NULL` the percentages of a year and domain are those of one
distribution: with `na = "drop"` they sum to 100, with
`na = "denominator"` to 100 less the share of the victimisations without
a code. Each has its own standard error; a code that no victimisation of
a domain carries has 0 there.

Notation, algorithm and assumptions: those of
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md),
with the ratio \\\hat p\\ linearised as \\z_i = (y_i - \hat p x_i) /
X\\, \\x_i\\ the victimisations of the type of interview \\i\\ and \\X\\
their total; a missing code is assumed missing at random within the
domain under `na = "drop"`.

Errors: those of
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md);
`chr` not one piece of text or not a column of `inc`; `val` not numbers;
with `val = NULL`, no code of `chr` in the victimisations of the type.

## References

Shook-Sa, B., Couzens, G. L. and Berzofsky, M. (2015). *User's Guide to
National Crime Victimization Survey (NCVS) Direct Variance Estimation*.
NCJ 249474. Bureau of Justice Statistics, Washington, DC.

Williams, R., Heller, D., Couzens, G. L., Shook-Sa, B., Berzofsky, M.,
Smiley-McDonald, H. and Krebs, C. (2015). *Evaluation of Direct Variance
Estimation, Estimate Reliability, and Confidence Intervals for the
National Crime Victimization Survey*. NCJ 249242. Bureau of Justice
Statistics, Washington, DC.

Tapp, S. N. and Coen, E. J. (2025). *Criminal Victimization, 2024*. NCJ
310547. Bureau of Justice Statistics, Washington, DC.

## See also

[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
for rates and totals,
[`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md)
for percentages from published variance functions,
[`ncvplt()`](https://rootcoder007.github.io/crimlab/reference/ncvplt.md)
to draw them.

## Examples

``` r
set.seed(3)
np <- 400
pop <- data.frame(
  IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
  seq_len(np)), YEARQ = 2010.1, WGTPERCY = runif(np, 800, 1600),
  V2117 = rep(1:10, length.out = np),
  V2118 = rep(1:2, each = 10, length.out = np),
  V3018 = sample(c("(1) Male", "(2) Female"), np, TRUE)
)
v <- sample(np, 80)
inc <- data.frame(
  IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = 2010.1,
  WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
  V4019 = NA, V4529 = sample(1:20, 80, TRUE), V4022 = 3,
  V4399 = sample(c("(1) Yes", "(2) No"), 80, TRUE)
)
# the percentage of violent victimisations reported to the police
ncvpc(inc, pop, "V4399", 1)
#>   year       pc       se       lo       hi       cv      rse nvic df  flag
#> 1 2010 60.35433 4.973118 48.92915 70.75144 8.239869 13.55822   80 10 FALSE
#>    zero
#> 1 FALSE
ncvpc(inc, pop, "V4399", 1, by = "V3018")
#>   year      group       pc       se       lo       hi       cv      rse nvic df
#> 1 2010   (1) Male 67.61116 7.507581 49.30188 81.75514 11.10406 20.56096   36 10
#> 2 2010 (2) Female 54.30115 8.133991 36.40384 71.15293 14.97941 22.72913   44 10
#>    flag  zero
#> 1 FALSE FALSE
#> 2 FALSE FALSE
# every code of the column in one call
ncvpc(inc, pop, "V4399", val = NULL)
#>   year val       pc       se       lo       hi        cv      rse nvic df  flag
#> 1 2010   1 60.35433 4.973118 48.92915 70.75144  8.239869 13.55822   80 10 FALSE
#> 2 2010   2 39.64567 4.973118 29.24856 51.07085 12.543914 13.55822   80 10 FALSE
#>    zero
#> 1 FALSE
#> 2 FALSE
```
