# NCVS estimates for states and other areas, with BJS's evaluation criteria

Victimisation rates, totals or percentages of the National Crime
Victimization Survey (NCVS) for each area of a column of the caller's
file (a state, or any other area), pooled over years, with Taylor
standard errors, the evaluation criteria of the Bureau of Justice
Statistics (BJS) for state-level estimates, a verdict per area, the
mitigation the guide recommends, and the tests of differences between
areas and over time: the method of the guide of Moore and Berzofsky
(2023), which accompanies *Criminal Victimization in the 22 Largest
States, 2017-2019* (Kena and Morgan 2023).

## Usage

``` r
ncvst(
  inc,
  pop,
  by = NULL,
  type = "violent",
  est = c("rate", "total", "pc"),
  chr = NULL,
  val = 1,
  pool = NULL,
  abroad = FALSE,
  cap = 10,
  level = 0.95,
  cvmax = 50,
  nmin = 10,
  ci = c("log", "wald"),
  ygrp = NULL,
  cov = NULL,
  rsp = NULL,
  rrmin = 70,
  rbmax = NULL,
  test = FALSE,
  var = c("tsl", "jkn")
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

- by:

  The name of the column of `pop` holding the area of each interview
  (the state on a restricted-use file).

- type:

  The type of crime: one of the names above (`"violent"` by default), or
  `V4529` codes.

- est:

  `"rate"` (the default), the rate per 1,000; `"total"`, the annual
  average number of victimisations; or `"pc"`, the percentage with the
  characteristic `chr`.

- chr, val:

  For `est = "pc"`, the column of `inc` and its codes, as in
  [`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md).

- pool:

  `NULL` (every year of `pop`, pooled) or the years pooled for one
  estimate per area, or a list of them (one period each, named by the
  list's names or by their years).

- abroad:

  `TRUE` keeps the victimisations outside the United States.

- cap:

  The most victimisations a series counts for: a whole number from 6, 10
  by default (BJS since 2012).

- level:

  The confidence level of the intervals. Default `0.95`.

- cvmax:

  The relative standard error (percent) from which an estimate is
  flagged: 50 by default.

- nmin:

  An estimate on `nmin` or fewer sample cases is flagged: 10 by default
  (15 in a Census Research Data Center).

- ci:

  `"log"` (the default) or `"wald"`, the interval of a rate or total as
  in
  [`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md);
  a percentage has the logit interval of
  [`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md).

- ygrp:

  `NULL` (the guide's strata, `V2117` as it is) or the Year Groups of
  [`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md).

- cov:

  `NULL` or a data frame of the coverage of critical subdomains: `area`,
  `sub` (the subdomain), `wt` (the sum of the NCVS weights) and `ctl`
  (the population control).

- rsp:

  `NULL` or a data frame of the response of critical subdomains: `area`,
  `var` (the characteristic), `lvl` (its level), `elig` (the eligible
  sample) and `resp` (the respondents).

- rrmin:

  The response rate (percent) below which a subdomain is flagged: 70 by
  default.

- rbmax:

  `NULL` (relative bias not assessed) or the largest absolute percent
  relative bias not flagged.

- test:

  `TRUE` to test the differences between areas and periods.

- var:

  `"tsl"` (the default, the guide's linearisation) or `"jkn"`, the
  stratified delete-one jackknife of
  [`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md),
  for the standard errors and the tests (the difference again in each
  replicate of the stacked file; \\t\\ and \\p\\ on the same degrees of
  freedom).

## Value

A list. `est`, a data frame with a row per period and area: `pool` (the
label of the years), `group` (the area), `rate`, `total` or `pc`, `se`,
`lo`, `hi`, `cv` (the percent RSE), `rse` (for `pc`, that of
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md)),
`nvic` (the sample cases), `n` (the interviews, not for `pc`), `df`,
`flag` (flagged by 2.4, 2.5 or 2.6), `ny` (the years pooled), `top`
(percent), `cov`, `rr` and `rb` (a flagged subdomain, `NA` not
assessed), `small`, `hirse` and `outl` (the flags of 2.4 to 2.6), `vrd`,
`mit` and `asd`. `cov`, `NULL` or a row per row of the argument: `area`,
`sub`, `wt`, `ctl`, `ratio`, `code` and `flag`. `rsp`, `NULL` or a row
per row of the argument: `area`, `var`, `lvl`, `elig`, `resp`, `rr`
(percent), `code`, `rrf` (flagged), `pr`, `ps`, `rb` (percent) and `rbf`
(flagged, `NA` without `rbmax`). `cmp`, `NULL` or a row per test: `a`
and `b` (the periods), `ga` and `gb` (the areas), `ea`, `sea`, `eb`,
`seb`, `diff`, `se`, `t`, `df` and `p`. Attribute `"unmatched"` as for
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md).

## Details

State identifiers are not on the NCVS public-use files: the guide's
analyses run on the restricted-use files, at the Census Bureau or in a
Census Research Data Center, under its disclosure review (Moore and
Berzofsky 2023, section 1, p. 4 and table 1). `ncvst()` works on any
area column `by` of `pop`: the state of a restricted-use file, or an
area the user's own file carries. The guide's rules for states are: the
22 states of the sample boost only (direct estimates for other states,
and for areas within states, are not recommended), years from 2017 on
(2016 not used), and at least 3 years pooled (introduction, pp. 1-2;
section 1, pp. 3-4; table 1). `ncvst()` does not refuse other areas or
years; `ny` gives the years of each estimate. The column names are those
of the public files as
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
reads them; table D.1 to D.3 of the guide (appendix D, pp. 42-45) gives
the restricted-use names: `UCF_PSEUDOSTR` and `UCF_HALFSAMPCD` are
`V2117` and `V2118`, and `HHWEIGHT` and `PERSONWEIGHT` divided by 2 are
`WGTHHCY` and `WGTPERCY` (section 4.1, pp. 12-13): give the halved
weights.

**Estimates** (section 4). With \\w_i\\ the collection-year weight of
person or household interview \\i\\ (`WGTPERCY` or `WGTHHCY`), \\v_l\\
the series-adjusted victimisation weight of victimisation \\l\\
(`WGTVICCY` times its series count, see
[`ncvjn()`](https://rootcoder007.github.io/crimlab/reference/ncvjn.md)),
\\A\\ the interviews of area \\a\\ in the years pooled, \\n_Y\\ the
number of years pooled, \\L_A\\ the victimisations of the type (in the
United States, unless `abroad`) reported in them and \\K_A\\ those of
them with the characteristic `chr`, the rate per 1,000 (section 4.3,
steps 1 to 5, pp. 14-17), the annual average number of victimisations
(section 4.4, p. 17) and the percentage (section 4.5, pp. 19-21) are
\$\$R_a = 1000 \frac{\sum\_{l \in L_A} v_l}{\sum\_{i \in A} w_i}, \qquad
T_a = \frac{1}{n_Y} \sum\_{l \in L_A} v_l, \qquad P_a = 100
\frac{\sum\_{l \in K_A} v_l}{\sum\_{l \in L_A} v_l}.\$\$ The rate is the
guide's mean of the analysis variable \\1000 y_i / w_i\\ with weight
\\w_i\\, \\y_i\\ the victimisations of interview \\i\\ times their
victimisation weight (the victimisation adjustment factor of step 4; the
guide carries one victimisation weight per interview, as the files do).
The variance is the Taylor linearisation the guide uses (section 4.2, p.
14): with \\z_i\\ the linearised values of the estimate (0 outside the
area), \\Z\_{hj}\\ their sum in first-stage unit \\j\\ of stratum \\h\\
and \\\bar Z_h\\ their mean over its \\n_h\\ units, \$\$\widehat V =
\sum_h \frac{n_h}{n_h - 1} \sum\_{j = 1}^{n_h} (Z\_{hj} - \bar
Z_h)^2,\$\$ the area a domain of the whole sample of the years (the
guide's `domain` statement),
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
computing it as for
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md).
The strata are `V2117` and the first-stage units `V2118` as they are in
the years pooled (the guide's
`strata PSEUDOSTRATA; cluster HALFSAMPLE;`, section 4.3.1, step 5, p.
16); with `ygrp` they are the Year Groups' strata of
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
instead. The guide adds a dummy record of positive weight for each
first-stage unit to the incident file for totals and percentages
(sections 4.4 and 4.5, steps 2 and 3) so that a unit without a
victimisation of the type stays in the variance; here the person or
household file supplies every unit, as in
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md),
and the result is the same.

How this differs from
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
with `by`, which gives the same rates and percentages and the same
standard errors where the rules coincide (one year, or years of one Year
Group): the guide's strata are the pseudo-strata of the years pooled
with no Year Group (section 4.3.1), where
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
takes the years from 2016 on as one Year Group; a total is the annual
average, the series-adjusted weight divided by the number of years
(section 4.4, p. 17), where
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
gives the total over the years; the relative standard error is \\100 s /
\hat\theta\\ for every kind of estimate (section 2.5), where
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md)
flags a percentage by that of its log; the flags are those of section 2
below, not the bound of 30 of the direct-variance guide; and the tests
use Student's t on the design's degrees of freedom, as the guide's
`diffmeans` does, where
[`ncvdf()`](https://rootcoder007.github.io/crimlab/reference/ncvdf.md)
uses the normal.

**Evaluation criteria** (section 2, pp. 5-9, summarised in its table 2),
each reported per area, `NA` when what it needs is not given (then the
criterion is not assessed, never guessed):

- 2.1 coverage (pp. 5-6): from `cov`, a row per area and critical
  subdomain with \\W\\, the sum of the NCVS weights of the subdomain in
  the area and years (`wt`), and \\N\\, the population control of a
  gold-standard source such as the American Community Survey (`ctl`),
  the coverage ratio is \\c = W / N\\. The guide summarises it on the
  scale of its tables A.1 and A.2 (p. 30): -3 below 0.5, -2 from 0.5 to
  below 0.75, -1 from 0.75 to below 0.90, 0 from 0.90 to 1.1, 1 above
  1.1 to 1.25, 2 above 1.25 to 1.5, 3 above 1.5. A subdomain is flagged
  when its code is not 0, a ratio outside 0.90 to 1.1 (the guide's
  "coverage ratios are near 1", and "undercoverage by more than 10%", p.
  6).

- 2.2 response rates (pp. 6-7): from `rsp`, a row per area,
  characteristic `var` and level `lvl` with the eligible sample \\e\\
  (`elig`) and the respondents \\r\\ (`resp`), the response rate is
  \\100 r / e\\, on the scale of tables A.3 and A.4 (p. 32): 1 below
  50%, 2 from 50 to below 60, 3 from 60 to below 70, 4 from 70 to below
  80, 5 from 80. It is flagged below `rrmin`, 70 by default: the guide
  finds rates "70% or higher for most states and subdomains" and asks
  for caution with low ones, without a bound of its own. Person-level
  rates within responding households understate the overall rate, the
  product of the household and person rates (p. 6): give the counts that
  fit the analysis.

- 2.3 relative bias (p. 7): within area and `var`, with \\p_r = 100 r_k
  / \sum_k r_k\\ the percentage of the respondents and \\p_s = 100 e_k /
  \sum_k e_k\\ that of the sample at level \\k\\, \$\$\mathrm{RB} = 100
  \frac{p_r - p_s}{p_s},\$\$ the guide's comparison of the respondents
  with the overall sample (its example: 48% of respondents and 50% of
  the sample male give -4%); the levels of a `var` must partition the
  sample. The guide gives no bound: it is flagged at \\\|\mathrm{RB}\|
  \>\\ `rbmax` only when `rbmax` is given, and is otherwise not assessed
  (its values are still reported).

- 2.4 unweighted sample size (p. 7): `small` when the estimate rests on
  `nmin` or fewer sample cases, 10 by default (BJS's convention), 15
  within a Census Research Data Center because of its rounding rules.
  The sample cases are the victimisations of the estimate (of the
  denominator for a percentage) with their series counts, as the
  direct-variance guide counts them (Shook-Sa, Couzens and Berzofsky
  2015, section 4; the state guide does not define them).

- 2.5 standard error and relative standard error (pp. 7-8): `cv`, \\100
  s / \hat\theta\\, and `hirse` when it is `cvmax` or more, 50 by
  default ("an RSE of 50% or greater", p. 8; the Census Bureau flags 30%
  or more, and 10 or 30 may be used), or not defined (an estimate of 0).

- 2.6 outliers (pp. 8-9): with \\y_i\\ the series-adjusted victimisation
  weights of interview \\i\\ (one respondent in one reporting period) in
  the area, `top` is the largest share of one respondent,
  \$\$\mathrm{top} = 100 \frac{\max\_{i \in A} y_i}{\sum\_{i \in A}
  y_i}\$\$ (of the victimisations of the type, also for a percentage);
  `outl` when it is 20 or more ("flag estimates where one respondent
  within a reporting period contributes 20% or more"), and the verdict
  `"pause"` at 50 or more ("give pause to presenting an estimate"). The
  guide's example, 12 victimisations of weight 1,500 among 60,000, is
  30%.

**Verdict** (sections 2.7 and 3.1, pp. 9-10). The guide gives no
decision table: it asks for "a holistic view". `vrd` takes its words:
`"pause"` for an outlier of 50% or more; else `"flag"` (`flag` true) for
a small sample, a high RSE or an outlier of 20% or more, the estimates
the guide says to flag; else `"caution"` for poor coverage, low response
rates or a large relative bias, the cases where it asks the analyst to
"exercise caution"; else `"none"`. `asd` lists the criteria assessed, by
section. `mit` gives the mitigation strategies of section 3.2 (p. 10) in
the order of its table 3 (p. 11): for coverage, response rates and
relative bias, collapse subdomains (1) then exclude the state, crime
type or subdomain (2), including more years being "unlikely to be
effective"; for a small sample, a high RSE and outliers, more years (1),
collapse (2), exclude (3). For several issues each strategy takes its
best rank among them (ties in the table's order), a reading of the
table, which the guide says may change with the goals of the analysis.
After a strategy the criteria are evaluated again (p. 10). `ncvst()`
applies none of them; the model-based estimates of appendix C (p. 41;
Fay 2021) are another method, not applied here.

**Tests** (section 5, pp. 22-26), with `test = TRUE`: every pair of
areas in each period (section 5.2) and, with several periods, every pair
of periods within each area (section 5.3). The difference
\\\hat\theta_a - \hat\theta_b\\ has the variance of the linearised
values of \\a\\ less those of \\b\\, \$\$\widehat V(\hat\theta_a -
\hat\theta_b) = \widehat V(\hat\theta_a) + \widehat V(\hat\theta_b) - 2
\widehat C(\hat\theta_a, \hat\theta_b),\$\$ the covariance from the
first-stage units the two share (the guide's `diffmeans`). Two areas are
two domains of one sample; two periods are compared on the guide's
stacked file (section 5.3, step 5): the interviews of each period, those
of the years both share included twice, each copy in its period, so that
overlapping periods and the panel's repeated interviews give their
covariance through the shared units. \\t = (\hat\theta_a - \hat\theta_b)
/ \sqrt{\widehat V}\\ and \\p = 2 P(T\_{d} \> \|t\|)\\ on the design's
degrees of freedom \\d\\ (first-stage units less strata). The guide
prescribes no adjustment for multiple comparisons and none is made. A
percentage of an area without a victimisation of the type has no test:
its row holds `NaN`.

The coverage and response tables apply to every period; give one call
per period when they differ. Interviews whose area is missing stay in
the design and have no row.

Notation, algorithm and assumptions: areas \\g\\ of `by` as domains of
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
and
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md),
the criteria computed from their estimates in one pass; the evaluation
assumes the national design yields valid area variances (enough
first-stage units in the area), which is what the coverage criteria
check.

Errors: those of
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
and
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md);
a year whose interviews lack `V2117` or `V2118`; `by` missing or no area
code; `chr` missing for `est = "pc"`; `cov` or `rsp` not a data frame
with their columns, a weight or count not a number, a control or
eligible count not positive, more respondents than eligible; `cvmax` not
positive, `nmin` or `rbmax` below 0, `rrmin` outside 0 to 100.

## References

Moore, A. and Berzofsky, M. (2023). *National Crime Victimization
Survey: State-Level Analysis User's Guide*. NCJ 306142. RTI
International, for the Bureau of Justice Statistics, Washington, DC.
March 2023.

Kena, G. and Morgan, R. E. (2023). *Criminal Victimization in the 22
Largest U.S. States, 2017-2019*. NCJ 305402. Bureau of Justice
Statistics, Washington, DC.

Shook-Sa, B., Couzens, G. L. and Berzofsky, M. (2015). *User's Guide to
National Crime Victimization Survey (NCVS) Direct Variance Estimation*.
NCJ 249474. Bureau of Justice Statistics, Washington, DC.

Moore, A., Zimmer, S., Berzofsky, M., Trotta, M. and Krebs, C. (2023).
*National Crime Victimization Survey: Validation of State-Level
Estimates*. NCJ 305403. RTI International.

Fay, R. E. (2021). *Constructing and Disseminating Small Area Estimates
from the National Crime Victimization Survey, 2007-2018*. NCJ 300603.
Westat, Rockville, MD, for the Bureau of Justice Statistics, Washington,
DC.

## See also

[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md),
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md)
and
[`ncvdf()`](https://rootcoder007.github.io/crimlab/reference/ncvdf.md)
for national estimates and tests;
[`ncvplt()`](https://rootcoder007.github.io/crimlab/reference/ncvplt.md)
draws `est` over the periods, the flagged ones marked.

## Examples

``` r
set.seed(4)
np <- 720
pop <- data.frame(
  IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
  seq_len(np)), YEARQ = rep(2017:2019 + 0.1, each = np / 3),
  WGTPERCY = runif(np, 800, 1600), V2117 = rep(1:6, length.out = np),
  V2118 = rep(1:2, each = 6, length.out = np),
  AREA = rep(c("A", "B", "C"), each = 12, length.out = np)
)
v <- sample(np, 90)
inc <- data.frame(
  IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
  WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
  V4019 = NA, V4529 = sample(1:20, 90, TRUE), V4022 = 3
)
# the three years pooled, one rate per area, with the criteria
r <- ncvst(inc, pop, "AREA")
r$est[, c("group", "rate", "se", "cv", "nvic", "top", "vrd", "mit")]
#>   group     rate       se       cv nvic      top  vrd mit
#> 1     A 233.2455 64.06382 27.46626   28 4.727483 none    
#> 2     B 301.0760 37.32395 12.39685   35 3.688316 none    
#> 3     C 233.0524 40.07252 17.19464   27 4.724789 none    
# with the coverage and response of two subdomains, and the tests
cov <- data.frame(area = c("A", "A", "B"), sub = c("male", "female",
                  "male"), wt = c(95, 120, 99), ctl = 100)
rsp <- data.frame(area = "A", var = "sex", lvl = c("male", "female"),
                  elig = c(50, 50), resp = c(30, 40))
r <- ncvst(inc, pop, "AREA", cov = cov, rsp = rsp, rbmax = 10,
           test = TRUE)
r$est[, c("group", "cov", "rr", "rb", "vrd", "mit", "asd")]
#>   group   cov   rr   rb     vrd                mit                     asd
#> 1     A  TRUE TRUE TRUE caution collapse > exclude 2.1 2.2 2.3 2.4 2.5 2.6
#> 2     B FALSE   NA   NA    none                            2.1 2.4 2.5 2.6
#> 3     C    NA   NA   NA    none                                2.4 2.5 2.6
r$rsp
#>   area var    lvl elig resp rr code   rrf       pr ps        rb  rbf
#> 1    A sex   male   50   30 60    3  TRUE 42.85714 50 -14.28571 TRUE
#> 2    A sex female   50   40 80    5 FALSE 57.14286 50  14.28571 TRUE
r$cmp
#>           a         b ga gb       ea      sea       eb      seb        diff
#> 1 2017-2019 2017-2019  A  B 233.2455 64.06382 301.0760 37.32395 -67.8304734
#> 2 2017-2019 2017-2019  A  C 233.2455 64.06382 233.0524 40.07252   0.1931799
#> 3 2017-2019 2017-2019  B  C 301.0760 37.32395 233.0524 40.07252  68.0236533
#>         se            t df         p
#> 1 84.32226 -0.804419493  6 0.4518421
#> 2 61.06700  0.003163408  6 0.9975785
#> 3 52.15574  1.304240884  6 0.2399466
# 2017-2018 against 2018-2019 within each area, on the stacked file
ncvst(inc, pop, "AREA", pool = list(2017:2018, 2018:2019),
      test = TRUE)$cmp
#>           a         b ga gb       ea      sea       eb      seb       diff
#> 1 2017-2018 2017-2018  A  B 271.3080 86.42299 288.1205 62.08435 -16.812558
#> 2 2017-2018 2017-2018  A  C 271.3080 86.42299 262.9216 42.09950   8.386342
#> 3 2017-2018 2017-2018  B  C 288.1205 62.08435 262.9216 42.09950  25.198900
#> 4 2018-2019 2018-2019  A  B 242.6134 65.44076 296.3214 53.47715 -53.707989
#> 5 2018-2019 2018-2019  A  C 242.6134 65.44076 237.1889 62.59266   5.424521
#> 6 2018-2019 2018-2019  B  C 296.3214 53.47715 237.1889 62.59266  59.132511
#> 7 2017-2018 2018-2019  A  A 271.3080 86.42299 242.6134 65.44076  28.694596
#> 8 2017-2018 2018-2019  B  B 288.1205 62.08435 296.3214 53.47715  -8.200836
#> 9 2017-2018 2018-2019  C  C 262.9216 42.09950 237.1889 62.59266  25.732775
#>          se           t df         p
#> 1 117.12012 -0.14354969  6 0.8905559
#> 2  68.23129  0.12291050  6 0.9061917
#> 3  83.99619  0.30000050  6 0.7742989
#> 4 102.52392 -0.52385812  6 0.6191557
#> 5  77.50088  0.06999303  6 0.9464737
#> 6  68.14324  0.86776777  6 0.4188706
#> 7  30.67757  0.93536076  6 0.3857026
#> 8  62.34796 -0.13153336  6 0.8996531
#> 9  55.40823  0.46442154  6 0.6587197
```
