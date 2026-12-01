# Test of the difference between two NCVS estimates

Whether two victimisation rates, totals, prevalences, numbers of
incidents or percentages of the National Crime Victimization Survey
differ: two years, two poolings of years, or two groups of victims in
the same years, with the covariance of the two estimates taken from the
design.

## Usage

``` r
ncvdf(
  inc,
  pop,
  a,
  b,
  type = "violent",
  by = NULL,
  grp = NULL,
  est = c("rate", "total", "prev", "incident", "pc"),
  abroad = FALSE,
  cap = 10,
  ygrp = c(1993, 1997, 2006, 2016, Inf),
  prev = c("ovam", "old", "oiam"),
  tis = NULL,
  var = c("tsl", "jkn"),
  chr = NULL,
  val = 1,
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

- a, b:

  The years of the two estimates: one year each, or the years pooled for
  each.

- type:

  The type of crime: one of the names above (`"violent"` by default), or
  `V4529` codes.

- by:

  `NULL` or the name of a column of `pop` whose values are the domains
  (sex, age group, region): a characteristic of the person or household.
  A characteristic of the incident (a weapon, the place) is not a column
  of `pop`: give `inc` cut to the incidents that have it, and the rate
  is that of such victimisations in the whole population.

- grp:

  `NULL`, or with `by` the group compared (one label) or the groups of
  `a` and of `b` (two labels).

- est:

  `"rate"` (the default), `"total"`, `"prev"`, `"incident"` or `"pc"`,
  the percentage with the characteristic `chr`.

- abroad:

  `TRUE` keeps the victimisations outside the United States.

- cap:

  The most victimisations a series counts for: a whole number from 6, 10
  by default (BJS since 2012).

- ygrp:

  The first year of each Year Group and the year after the last:
  increasing whole numbers, the last `Inf` for a group without an end.
  Default `c(1993, 1997, 2006, 2016, Inf)`.

- prev:

  For `est = "prev"`, the method: `"ovam"` (the default), `"old"` or
  `"oiam"`.

- tis:

  For `prev = "oiam"`, the name of the column of `pop` holding the time
  in sample of the interview, 1 to 7 (the documents name no variable:
  take it from the codebook of the year's file; the files from the first
  quarter of 2015 on call it `TIS`). A column with another value in an
  interview of the estimate is refused.

- var:

  `"tsl"` (the default), the Taylor variance of the difference, or
  `"jkn"`, the stratified delete-one jackknife of
  [`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md):
  the difference is computed again in each replicate, so the covariance
  of the two estimates is in it.

- chr, val, na:

  For `est = "pc"`, the column of `inc`, its codes and the treatment of
  missing ones, as in
  [`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md).

## Value

A data frame with a row per comparison: `a` and `b` (the labels of the
years), `ga` and `gb` (the groups, with `by`), `ea` and `eb` (the rates
per 1,000, totals, prevalences or percentages in percent or numbers of
incidents), `sea` and `seb` (their standard errors), `diff`
(\\\hat\theta_a - \hat\theta_b\\), `se` (its standard error), `z` and
`p`.

## Details

The hypothesis is \\H_0: \theta_a = \theta_b\\ against \\\theta_a \neq
\theta_b\\, tested by \$\$z = \frac{\|\hat\theta_a -
\hat\theta_b\|}{\sqrt{\widehat V(\hat\theta_a - \hat\theta_b)}}\$\$
against the standard normal, \\p = 2 \Phi(-z)\\ (Williams et al. 2015,
sections 2.5 and 2.6). The variance of the difference is estimated
directly: the two estimates are domains of one Taylor linearisation over
the interviews of the years of `a` and `b` (see
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)),
each interview's linearised value that of \\a\\ less that of \\b\\, so
that \\\widehat V(\hat\theta_a - \hat\theta_b) = \widehat
V(\hat\theta_a) + \widehat V(\hat\theta_b) - 2 \widehat C(\hat\theta_a,
\hat\theta_b)\\ with the covariance the shared first-stage units carry.
The strata are those of the Year Groups of `ygrp`, as for pooled years
in
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md):
years of one group share their first-stage units and are correlated
(2004 and 2005), years of different groups are independent (2001 and
2011); 2005 and 2006, across the phase-in of a new sample, are in
different groups, the approximation the sources make (Williams et al.
2015, section 2.2). Two groups in the same single year need no Year
Group. BJS notes that its estimates for 2006 should not be compared to
other years (Tapp and Coen 2025, figure 1); the test does not refuse
them.

Without `by` the two estimates are those of the years `a` and `b`; with
`by` and no `grp`, one row per group compares the group in `a` with
itself in `b`; with `grp` of two groups, `grp[1]` in `a` is compared
with `grp[2]` in `b`, which may be the same years (two groups of one
year, as in the guide to generalised variance functions, section 3.1).

`est = "prev"` compares two prevalences (percent), the domains of one
linearisation with the prevalence weights of `prev` built year by year
(see
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)),
as BJS's bulletins test the prevalence of one year against another
("significantly different from", Tapp and Coen 2025, figure 3);
`est = "incident"` two numbers of incidents. `est = "pc"` compares two
percentages of
[`ncvpc()`](https://rootcoder007.github.io/crimlab/reference/ncvpc.md)
(the victimisations of the type whose `chr` is among `val`, with its
`na`): the two ratios are domains of the same linearisation, \\z_i =
(y_i - \hat p x_i) / \sum x_i\\ within each, so that the covariance of
two years of one Year Group is in the standard error of the difference;
a percentage of a domain without a victimisation of the type has no
test, a row of `NaN`.

The degrees of freedom of the design (first-stage units less strata) are
counted on the interviews of the years compared. A program that first
deletes the records with a missing value (Stata's listwise deletion, in
the guide's appendix F) may count fewer units and so other degrees of
freedom; the normal test of this page does not use them.

Notation, algorithm and assumptions: the two estimates and their
difference are linearised on one file of the interviews of both periods
(or groups), so their covariance through shared first-stage units enters
\\\mathrm{Var}(\hat\theta_a - \hat\theta_b)\\; one pass, no iteration;
the z test is asymptotic and assumes the design of
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md).

Errors: those of
[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md);
`a` or `b` not whole numbers; `grp` without `by`, or not one or two
labels; `a` and `b` sharing a year for the same group (an estimate
compared with itself); an estimate without an interview of positive
weight; a year whose interviews lack `V2117` or `V2118` (2016, and part
of 1993: there is no standard error to test with).

## References

Williams, R., Heller, D., Couzens, G. L., Shook-Sa, B., Berzofsky, M.,
Smiley-McDonald, H. and Krebs, C. (2015). *Evaluation of Direct Variance
Estimation, Estimate Reliability, and Confidence Intervals for the
National Crime Victimization Survey*. NCJ 249242. Bureau of Justice
Statistics, Washington, DC.

Shook-Sa, B., Couzens, G. L. and Berzofsky, M. (2015). *User's Guide to
National Crime Victimization Survey (NCVS) Direct Variance Estimation*.
NCJ 249474. Bureau of Justice Statistics, Washington, DC.

Tapp, S. N. and Coen, E. J. (2025). *Criminal Victimization, 2024*. NCJ
310547. Bureau of Justice Statistics, Washington, DC.

## See also

[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
for the estimates,
[`ncvgvf()`](https://rootcoder007.github.io/crimlab/reference/ncvgvf.md)
for the test from published variance functions,
[`ncvplt()`](https://rootcoder007.github.io/crimlab/reference/ncvplt.md)
to compare p-values.

## Examples

``` r
set.seed(3)
np <- 600
pop <- data.frame(
  IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
  seq_len(np)), YEARQ = rep(c(2004.1, 2005.1, 2011.1), each = np / 3),
  WGTPERCY = runif(np, 800, 1600), V2117 = rep(1:10, length.out = np),
  V2118 = rep(1:2, each = 10, length.out = np),
  V3018 = sample(c("(1) Male", "(2) Female"), np, TRUE)
)
v <- sample(np, 90)
inc <- data.frame(
  IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
  WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
  V4019 = NA, V4529 = sample(1:20, 90, TRUE), V4022 = 3
)
# 2004 and 2005 share their first-stage units; 2011 is independent
ncvdf(inc, pop, 2004, 2005)
#>      a    b       ea      sea       eb      seb      diff       se        z
#> 1 2004 2005 276.5393 48.39636 357.8399 28.85422 -81.30059 62.45413 1.301765
#>           p
#> 1 0.1929968
ncvdf(inc, pop, c(2004, 2005), 2011, est = "total")
#>           a    b       ea      sea       eb      seb     diff       se        z
#> 1 2004-2005 2011 151949.9 11691.45 67587.41 16121.57 84362.47 19914.69 4.236192
#>              p
#> 1 2.273419e-05
ncvdf(inc, pop, 2004, 2011, est = "prev")
#>      a    b       ea      sea       eb      seb      diff       se          z
#> 1 2004 2011 27.65393 4.063088 27.39336 5.410231 0.2605733 6.766039 0.03851194
#>           p
#> 1 0.9692795
ncvdf(inc, pop, 2011, 2011, by = "V3018",
      grp = c("(1) Male", "(2) Female"))
#>      a    b       ga         gb       ea      sea       eb      seb    diff
#> 1 2011 2011 (1) Male (2) Female 321.0073 88.24864 221.2568 61.83569 99.7505
#>         se       z         p
#> 1 90.24824 1.10529 0.2690339
```
