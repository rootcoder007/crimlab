# Rates and proportions by group: ratios and differences

The rate (events over exposure) or the proportion (events over trials)
of each group, and its ratio to and difference from a reference group,
with approximate and exact intervals. Rows that share a group are
pooled: give one row per group, or one per case (0/1 outcomes with
`n = 1`, the default for proportions), or anything between.

## Usage

``` r
grprr(
  x,
  n = NULL,
  grp = NULL,
  ref = NULL,
  type = "rate",
  per = 1,
  level = 0.95
)
```

## Arguments

- x:

  The events: numbers from 0; or a `clpre` list from
  [`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md).

- n:

  The exposure (person-time, population) of each row for rates, or the
  trials for proportions: positive numbers; `NULL` for one trial per row
  (proportions only).

- grp:

  `NULL` (each row is a group, named by the names of `x`) or the group
  of each row: labels.

- ref:

  The reference group: a label or a position; the first group by
  default. Only with `grp`.

- type:

  `"rate"` (events over exposure, the default) or `"prop"` (a
  proportion).

- per:

  The rates and differences are given per `per` units of `n` (1e5 for
  rates per 100,000, 100 for percentages): one positive number. Default
  1.

- level:

  The confidence level of the intervals: one number strictly between 0
  and 1 (default 0.95).

## Value

An object of class `grprr`, a list: `rates`, a data frame with one row
per group (`group`, `x`, `n`, `rate`, `lo`, `hi` the approximate
interval, `elo`, `ehi` the exact one, `rep`); `cmp`, one row per group
but the reference (`group`, `ratio`, `lo`, `hi`, `elo`, `ehi`, `diff`,
`dlo`, `dhi`); `ref`, `type`, `per` and `level`.

## Details

Notation: for group \\g\\ write \\x_g\\ for its events, \\n_g\\ for its
exposure (or trials) and \\r_g = x_g / n_g\\ for its rate (or
proportion); the reference group is \\0\\, \\z\\ is the normal quantile
of `level` and \\\alpha = 1 - \\ `level`.

For a rate the approximate interval is \\r_g \exp(\mp z / \sqrt{x_g})\\
and the exact one Garwood's Poisson interval, \\\[G\_{\alpha/2}(x_g),
G\_{1-\alpha/2}(x_g + 1)\] / n_g\\ with \\G_q(a)\\ the \\q\\ quantile of
a gamma distribution of shape \\a\\ (lower limit 0 when \\x_g = 0\\), as
[`stats::poisson.test()`](https://rdrr.io/r/stats/poisson.test.html).
The ratio \\R = r_g / r_0\\ has the log-normal interval \$\$R
\exp\left(\mp z \sqrt{1 / x_g + 1 / x_0}\right)\$\$ and the exact
interval conditional on the total count: with \\\[p_L, p_U\]\\ the
Clopper-Pearson interval of \\x_g\\ successes in \\x_g + x_0\\ trials,
\\\[p_L n_0 / ((1 - p_L) n_g), p_U n_0 / ((1 - p_U) n_g)\]\\, as the
two-sample
[`stats::poisson.test()`](https://rdrr.io/r/stats/poisson.test.html).
The difference \\r_g - r_0\\ has the Wald interval with variance \\x_g /
n_g^2 + x_0 / n_0^2\\.

For a proportion the approximate interval is Wilson's score interval,
\$\$\frac{r_g + z^2 / (2 n_g) \mp z \sqrt{r_g (1 - r_g) / n_g + z^2 / (4
n_g^2)}}{1 + z^2 / n_g},\$\$ cut to \\\[0, 1\]\\, and the exact one
Clopper-Pearson's beta-quantile interval
([`stats::binom.test()`](https://rdrr.io/r/stats/binom.test.html)). The
ratio's interval is log-normal with Katz et al.'s variance \\1 / x_g - 1
/ n_g + 1 / x_0 - 1 / n_0\\, with no exact interval (`NA`). The
difference has Newcombe's hybrid score interval: with \\\[l_g, u_g\]\\
and \\\[l_0, u_0\]\\ the Wilson limits, \$\$\left\[d - \sqrt{(r_g -
l_g)^2 + (u_0 - r_0)^2},\\ d + \sqrt{(u_g - r_g)^2 + (r_0 -
l_0)^2}\right\],\$\$ \\d = r_g - r_0\\. With a zero count the log-normal
intervals are `NA`: no continuity correction is made. Rates, limits and
differences are multiplied by `per`; ratios are not.

`rep` is a group's share of the events over its share of the exposure
(or the trials), \\(x_g / \sum_h x_h) / (n_g / \sum_h n_h)\\: over 1
when the group is over-represented among the events, as in a comparison
of who is placed in segregation with who is in custody.

The change in a rate from one period to the next is a comparison of two
groups: give the periods as `grp` and the earlier one as `ref`, and
`ratio` is the later rate over the earlier, `100 (ratio - 1)` the
percent change, with the exact interval conditional on the two counts.

Algorithm: the rows are pooled by group (sums of \\x\\ and \\n\\), then
every quantity is a closed form or a quantile of the gamma, beta or
normal distribution; nothing is iterated. Assumptions: for rates the
counts are Poisson with the exposure fixed and known; for proportions
binomial; groups independent of one another. Overdispersion (events that
cluster in people or places) makes every interval too narrow.

The intervals describe chance variation in the counts. A ratio above 1
says the group's recorded rate is higher; it does not say why (how
events are recorded, who is counted in the exposure, and differences in
the groups' situations all move it), and it says nothing about any one
person in the group.

Errors: a negative, missing or infinite count; an exposure that is not
positive and finite; `n` missing for rates; a count above its trials for
proportions; `ref` naming no group; `type` not `"rate"` or `"prop"`;
`per` not one positive number; `level` not strictly between 0 and 1.

Swapping the groups changes the sign of the rate difference:
`proof("grprr")`.

## References

Garwood, F. (1936). Fiducial limits for the Poisson distribution.
*Biometrika*, 28(3-4), 437-442.
[doi:10.1093/biomet/28.3-4.437](https://doi.org/10.1093/biomet/28.3-4.437)

Wilson, E. B. (1927). Probable inference, the law of succession, and
statistical inference. *Journal of the American Statistical
Association*, 22(158), 209-212.
[doi:10.1080/01621459.1927.10502953](https://doi.org/10.1080/01621459.1927.10502953)

Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
fiducial limits illustrated in the case of the binomial. *Biometrika*,
26(4), 404-413.
[doi:10.1093/biomet/26.4.404](https://doi.org/10.1093/biomet/26.4.404)

Katz, D., Baptista, J., Azen, S. P. and Pike, M. C. (1978). Obtaining
confidence intervals for the risk ratio in cohort studies. *Biometrics*,
34(3), 469-474. [doi:10.2307/2530610](https://doi.org/10.2307/2530610)

Newcombe, R. G. (1998). Interval estimation for the difference between
independent proportions: comparison of eleven methods. *Statistics in
Medicine*, 17(8), 873-890.
[doi:10.1002/(SICI)1097-0258(19980430)17:8\<873::AID-SIM779\>3.0.CO;2-I](https://doi.org/10.1002/%28SICI%291097-0258%2819980430%2917%3A8%3C873%3A%3AAID-SIM779%3E3.0.CO%3B2-I)

## See also

[`dastd()`](https://rootcoder007.github.io/crimlab/reference/dastd.md)
when the groups differ in age or another make-up;
[`sirex()`](https://rootcoder007.github.io/crimlab/reference/sirex.md)
for observed against expected counts;
[`tabrpt()`](https://rootcoder007.github.io/crimlab/reference/tabrpt.md).

## Examples

``` r
# use-of-force incidents per 1,000 contacts by perceived race
grprr(c(white = 120, black = 95, other = 30),
      c(white = 60000, black = 21000, other = 15000), per = 1000)
#> grprr: rates per 1000, 95% intervals
#>  group   x     n    rate       lo       hi      elo      ehi       rep
#>  white 120 60000 2.00000 1.672347 2.391849 1.658199 2.391510 0.7836735
#>  black  95 21000 4.52381 3.699754 5.531409 3.660032 5.530123 1.7725948
#>  other  30 15000 2.00000 1.398372 2.860470 1.349392 2.855124 0.7836735
#> against white:
#>  group    ratio        lo       hi       elo      ehi    diff        dlo
#>  black 2.261905 1.7281381 2.960535 1.7096642 2.985434 2.52381  1.5462750
#>  other 1.000000 0.6702691 1.491938 0.6468078 1.502337 0.00000 -0.8001519
#>        dhi
#>  3.5013441
#>  0.8001519
# proportions from one row per case
grprr(c(1, 0, 0, 1, 1, 0, 1, 1), grp = c(1, 1, 1, 1, 2, 2, 2, 2),
      type = "prop")
#> grprr: proportions, 95% intervals
#>  group x n rate        lo        hi        elo       ehi rep
#>      1 2 4 0.50 0.1500390 0.8499610 0.06758599 0.9324140 0.8
#>      2 3 4 0.75 0.3006418 0.9544127 0.19412045 0.9936905 1.2
#> against 1:
#>  group ratio        lo       hi elo ehi diff        dlo       dhi
#>      2   1.5 0.4837821 4.650854  NA  NA 0.25 -0.3195573 0.6552867
```
