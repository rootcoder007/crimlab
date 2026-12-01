# Rates between stages of the justice pipeline

Cases moving from one stage to the next (charges to convictions,
admissions to releases) take time, so a rate of this period's outflow
over this period's inflow mixes cohorts. `jpipe()` divides the numerator
summed over a window by the denominator summed over the same window
moved back by the lag between the stages.

## Usage

``` r
jpipe(num, den, win = 12, lag = 0, grp = NULL)
```

## Arguments

- num:

  The counts of the later stage, in time order: numbers from 0.

- den:

  The counts of the earlier stage: numbers from 0, one per `num`.

- win:

  The window, in periods: a whole number from 1. Default `12`.

- lag:

  The lag between the stages, in periods: a whole number from 0. Default
  `0`.

- grp:

  `NULL` (one group), or the group of each period (each group in time
  order): labels.

## Value

A data frame of class `jpipe` with one row per period, the groups in
label order: `group` (`"all"` when `grp` is `NULL`), `index` (the period
within its group), `num` and `den` (the window sums, `NA` until a full
window), `rate`.

## Details

With window \\w\\ and lag \\\ell\\, the rate at period \\t\\ is \$\$r_t
= \frac{\sum\_{s = t - w + 1}^{t} y_s}{\sum\_{s = t - \ell - w + 1}^{t -
\ell} x_s},\$\$ \\y\\ the later stage (`num`) and \\x\\ the earlier
(`den`), within a group; `NA` until both windows are full, or where the
denominator is 0. The rate is a ratio of flows, not the share of one
cohort that moved on: it is close to that share only when the lag is
right and the flows are steady.

Errors: `num` or `den` below 0, or of different lengths; `win` not a
whole number from 1; `lag` not a whole number from 0; `grp` not one
label per period.

## Setting and notation

Periods \\t = 1, \dots, T\\ within a group (the rows of the group in the
order given), \\y_t\\ the later stage (`num`), \\x_t\\ the earlier
(`den`), \\w\\ = `win`, \\\ell\\ = `lag`. The numerator window is full
from \\t = w\\ and the denominator window from \\t = w + \ell\\; `num`
and `den` of the result are the two sums, each `NA` until its window is
full.

## Algorithm

Rows are grouped by label (groups in label order, the order within a
group kept: a stable sort), and in each group the two sums are carried
along, adding the term that enters and subtracting the one that leaves
(compensated sums), \\O(T)\\. A denominator of 0 gives `NA`. Periods are
taken as consecutive: a missing period must be a row of 0, not left out.

## Assumptions

The rate estimates the share of the earlier stage that reaches the later
one when every case moves after exactly \\\ell\\ periods and the flows
are steady; with a spread of delays it is a weighted mix of cohorts, and
a ratio above 1 is possible.

## Examples

``` r
jpipe(num = c(5, 7, 6, 9, 8, 10), den = c(20, 22, 19, 25, 24, 26),
      win = 3, lag = 1)
#> jpipe: lagged rates between stages
#>  group index num den      rate
#>    all     1  NA  NA        NA
#>    all     2  NA  NA        NA
#>    all     3  18  NA        NA
#>    all     4  22  61 0.3606557
#>    all     5  23  66 0.3484848
#>    all     6  27  68 0.3970588
```
