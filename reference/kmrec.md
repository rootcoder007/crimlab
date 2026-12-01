# Kaplan-Meier survival and recurrence

Estimates the share still without an event at each time since the start
(release, placement, a case opening, the last incident at a place) by
Kaplan-Meier, by group, with Greenwood's standard error and the
log-scale interval of
[`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html)
(its default), each group's median (where the curve sits at exactly 1/2,
halfway to its next fall, as `survfit()` does), and the log-rank test
between groups
([`survival::survdiff()`](https://rdrr.io/pkg/survival/man/survdiff.html)).
Each product step is a factor in \\\[0, 1\]\\, so the curve starts at
most 1 and never rises (`proof("kmrec")`).

## Usage

``` r
kmrec(
  time,
  event = NULL,
  grp = NULL,
  unit = NULL,
  end = NULL,
  level = 0.95,
  w = NULL
)
```

## Arguments

- time:

  Durations from 0, or with `unit` the times of events: finite numbers
  from 0.

- event:

  `NULL` (every duration ends in an event) or 1 for an event and 0 for a
  censored duration (logical or numbers); not read with `unit`.

- grp:

  `NULL`, or the group of each time: labels. With `unit` it must be the
  same for every time of a unit.

- unit:

  `NULL`, or the unit of each event time: labels.

- end:

  With `unit`, `NULL` or the end of observation: one number at or after
  every time.

- level:

  The confidence level: one number strictly between 0 and 1. Default
  `0.95`.

- w:

  `NULL`, or the number of durations each row stands for: whole numbers
  from 1, one per row (not with `unit`).

## Value

An object of class `kmrec`, a list: `km`, one row per group and distinct
time (`grp`, `time`, `nrisk`, `nevent`, `ncens`, `surv`, `se`, `lo`,
`hi`, `cumhaz`); `med`, one row per group (`grp`, `n`, `events`,
`median`, `NA` when the curve never reaches 1/2); `lr`, `NULL` for one
group, otherwise the log-rank `stat`, `df` and `p`; `n`, the durations;
and `level`.

## Details

In symbols, with \\n_j\\ at risk and \\d_j\\ events at the distinct
times \\t_j\\, \$\$\hat S(t) = \prod\_{t_j \le t} \Big(1 -
\frac{d_j}{n_j}\Big), \quad \mathrm{se}(t) = \hat S(t) \sqrt{\sum\_{t_j
\le t} \frac{d_j}{n_j (n_j - d_j)}},\$\$ and the interval is \\\hat S(t)
\exp(\pm z\\ \mathrm{se}(t) / \hat S(t))\\, cut at 1, with \\z\\ the
normal quantile of `level`. The log-rank statistic is \\(O - E)^\top
V^{-} (O - E)\\ over the groups' observed and expected events, on the
number of groups less one degrees of freedom. Censoring is taken as
unrelated to the risk of the event; a curve of recorded events
(rearrests, readmissions) is a curve of what was recorded, not of
behaviour.

The column `cumhaz` is the Nelson-Aalen estimate of the cumulative
hazard (Nelson 1972; Aalen 1978), \$\$\hat H(t) = \sum\_{t_j \le t}
\frac{d_j}{n_j},\$\$ as `survival::survfit(ctype = 1)` gives it
(`cumhaz`); with the event indicator it is the covariate that White and
Royston (2009) recommend for imputing a variable missing in survival
data. No variance of it is computed. It is not \\-\log \hat S(t)\\,
which is larger after every event, since \\-\log(1 - a) \> a\\ for \\0
\< a \< 1\\; the two are close while each \\d_j / n_j\\ is small.

Durations are given directly (`time`, with `event` 0 where a duration
was cut short), or, with `unit`, `time` holds the times of events and
the durations are the gaps between one unit's consecutive events (time
to a repeat incident at a place, a repeat admission of a person); with
`end` each unit's last gap, from its last event to `end`, enters as
censored, so units with long quiet spells count.

`w` gives the number of durations each row stands for (a table of
durations by their counts): the result is exactly that of the rows
repeated `w` times, so \\n_j\\ and \\d_j\\ above are sums of `w` and `n`
in the result is \\\sum w\\. It is a frequency, not a sampling weight:
the standard errors and the test treat every copy as an observed
duration. Not read with `unit`.

## Setting and notation

Durations \\T_i\\ with event indicators \\\delta_i\\ (`event`), groups
\\g\\; the distinct event times \\t_j\\, the at-risk counts \\n_j\\ and
events \\d_j\\ (sums of `w`); \\\hat S\\, \\\hat H\\ the survival and
cumulative hazard; \\O\\, \\E\\, \\V\\ the observed and expected events
and their covariance in the log-rank test.

## Algorithm

One sort and one pass per group for the curves (closed forms); the
log-rank sums over the pooled distinct times, \\V^-\\ a generalised
inverse.

## Assumptions

Independent durations and non-informative censoring (censoring unrelated
to the risk of the event); the intervals and the test are large-sample.

## References

Kaplan, E. L. and Meier, P. (1958). Nonparametric estimation from
incomplete observations. *Journal of the American Statistical
Association*, 53(282), 457-481.
[doi:10.1080/01621459.1958.10501452](https://doi.org/10.1080/01621459.1958.10501452)

Maltz, M. D. (1984). *Recidivism*. Academic Press, Orlando, FL.

Greenwood, M. (1926). *A Report on the Natural Duration of Cancer*.
Reports on Public Health and Medical Subjects, 33. Ministry of Health.
His Majesty's Stationery Office, London.

Nelson, W. (1972). Theory and applications of hazard plotting for
censored failure data. *Technometrics*, 14(4), 945-966.
[doi:10.1080/00401706.1972.10488991](https://doi.org/10.1080/00401706.1972.10488991)

Aalen, O. (1978). Nonparametric inference for a family of counting
processes. *The Annals of Statistics*, 6(4), 701-726.
[doi:10.1214/aos/1176344247](https://doi.org/10.1214/aos/1176344247)

White, I. R. and Royston, P. (2009). Imputing missing covariate values
for the Cox model. *Statistics in Medicine*, 28(15), 1982-1998.
[doi:10.1002/sim.3618](https://doi.org/10.1002/sim.3618)

Mantel, N. (1966). Evaluation of survival data and two new rank order
statistics arising in its consideration. *Cancer Chemotherapy Reports*,
50(3), 163-170.

## Examples

``` r
kmrec(c(3, 8, 8, 12, 20, 24), event = c(1, 1, 0, 1, 0, 1),
      grp = c("a", "a", "a", "b", "b", "b"))
#> kmrec: 6 durations
#>  grp n events median
#>    a 3      2      8
#>    b 3      2     24
#> log-rank chi-square 2.469388 on 1 df, p 0.1160831
# repeat incidents at three places, watched to day 100
kmrec(c(2, 9, 30, 5, 70, 11, 12, 13),
      unit = rep(c("p", "q", "r"), c(3, 2, 3)), end = 100)$med
#>   grp n events median
#> 1 all 8      5     43
# durations tabulated with their counts
kmrec(c(3, 8, 12), event = c(1, 0, 1), w = c(4, 2, 5))$km
#>   grp time nrisk nevent ncens      surv        se        lo       hi    cumhaz
#> 1 all    3    11      4     0 0.6363636 0.1450407 0.4070976 0.994746 0.3636364
#> 2 all    8     7      0     2 0.6363636 0.1450407 0.4070976 0.994746 0.3636364
#> 3 all   12     5      5     0 0.0000000        NA        NA       NA 1.3636364
```
