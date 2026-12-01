# Response-time percentiles and the share within a target

Percentiles of response times (or of any durations: call answering,
travel, time to clear) by group, each with a distribution-free
confidence interval from order statistics, and the share of responses
within a target time with its exact interval: "the 90th percentile of
priority-1 response is 7.4 minutes (6.9 to 8.1)", "82 per cent within 7
minutes".

## Usage

``` r
rtpct(
  x,
  p = c(0.5, 0.9),
  tgt = NULL,
  grp = NULL,
  type = 7,
  level = 0.95,
  narm = FALSE
)
```

## Arguments

- x:

  The times: numbers from 0.

- p:

  The probabilities of the percentiles: numbers in (0, 1). Default
  `c(0.5, 0.9)`.

- tgt:

  `NULL` (the default: no share is computed), or the target time: one
  number from 0.

- grp:

  `NULL` (one group), or the group of each time: labels.

- type:

  The quantile type of
  [`stats::quantile()`](https://rdrr.io/r/stats/quantile.html): 7 or 1
  (default 7).

- level:

  The level of the intervals: one number in (0, 1) (default 0.95).

- narm:

  `TRUE` to drop missing times (and their groups' labels). Default
  `FALSE`.

## Value

A list of class `rtpct`: `tab`, a data frame with a row per group and
percentile (`grp`, `p`, `n`, `q`, `lo`, `hi`, `l` and `u` the ranks of
the limits, `cover`); with `tgt`, `tgt`, a data frame with a row per
group (`grp`, `n`, `k`, `share`, `lo`, `hi`); `type`, `level`, `miss`
(times dropped).

## Setting and estimators

In a group, \\n\\ times \\x_1, \dots, x_n\\, taken as a sample from a
distribution \\F\\, with order statistics \\x\_{(1)} \le \dots \le
x\_{(n)}\\. The estimate of the \\p\\ quantile \\\xi_p\\ is R's
[`quantile()`](https://rdrr.io/r/stats/quantile.html) of `type` 7 (the
default: \\(1 - g) x\_{(j)} + g\\ x\_{(j+1)}\\ with \\j + g = 1 + (n -
1)p\\) or 1 (the nearest rank \\x\_{(\lceil np \rceil)}\\, the usual
"90th percentile" of a dispatch report).

## Interval

For a continuous \\F\\, the number \\B\\ of observations below \\\xi_p\\
is binomial \\(n, p)\\, so \\P(x\_{(l)} \le \xi_p \le x\_{(u)}) = P(l
\le B \le u - 1)\\. With \\l = Q_B(\alpha/2)\\ and \\u = Q_B(1 -
\alpha/2) + 1\\ (binomial quantiles), \$\$\mathrm{cover} = F_B(u - 1) -
F_B(l - 1) \ge 1 - \alpha,\$\$ the exact coverage, reported in `cover`.
When \\l = 0\\ there is no lower order statistic (`lo` is `NA`, the
interval is one-sided), and when \\u \> n\\ no upper one (`hi` is `NA`):
a sample too small for a two-sided interval at that level. With ties the
coverage is at least `cover` (Hahn and Meeker 1991 give the
construction).

The share within the target \\\tau\\ is \\\hat\pi = k/n\\, \\k = \\\\x_i
\le \tau\\\\, with the Clopper-Pearson interval \\\[B(\alpha/2; k, n -
k + 1), B(1 - \alpha/2; k + 1, n - k)\]\\ (0 and 1 at \\k = 0\\ and \\k
= n\\).

## Assumptions

The times are independent draws from one distribution in each group: a
sample of the period, not a census that would need no interval. A
mixture of priorities, shifts or districts is a different distribution
from each of its parts: give them as groups. Times recorded in whole
minutes are ties (the interval stays valid, conservatively).

Errors: `x` not numeric or below 0; a missing time without `narm`; `grp`
not one label per time; `p` not in (0, 1); `tgt` not one number from 0;
`type` not 1 or 7; `level` outside (0, 1); a group without times.

## References

Hahn, G. J. and Meeker, W. Q. (1991). *Statistical Intervals: A Guide
for Practitioners*. Wiley, New York.

Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
fiducial limits illustrated in the case of the binomial. *Biometrika*,
26(4), 404-413.
[doi:10.1093/biomet/26.4.404](https://doi.org/10.1093/biomet/26.4.404)

## See also

[`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md)
for shares and rates by group with comparisons,
[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md) for
the answering delays a queue produces.

## Examples

``` r
set.seed(2)
rt <- rgamma(400, shape = 4, rate = 0.6)
pr <- sample(c("P1", "P2"), 400, replace = TRUE)
rtpct(rt, p = c(0.5, 0.9), tgt = 7, grp = pr)
#> rtpct: percentiles with distribution-free 95% intervals (type 7)
#>  grp   p   n      q     lo     hi   l   u  cover
#>   P1 0.5 202  6.462  5.842  6.889  87 116 0.9590
#>   P1 0.9 202 12.219 11.067 13.542 173 191 0.9664
#>   P2 0.5 198  5.890  5.515  6.599  85 114 0.9610
#>   P2 0.9 198 11.446 10.686 12.880 170 187 0.9573
#> within 7:
#>  grp   n   k  share     lo     hi
#>   P1 202 118 0.5842 0.5129 0.6529
#>   P2 198 119 0.6010 0.5292 0.6698
```
