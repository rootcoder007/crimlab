# Segregation placements under the Mandela Rules

The United Nations Standard Minimum Rules for the Treatment of Prisoners
(the Mandela Rules) define solitary confinement as 22 hours or more a
day without meaningful human contact (Rule 44), and prolonged solitary
confinement, which Rule 43 prohibits, as more than 15 consecutive days
of it. `mndla()` classifies each placement and gives the share that
meets the rules, overall and by group (a year, a region), with three
denominators that answer different questions:

## Usage

``` r
mndla(
  days,
  id = NULL,
  by = NULL,
  w = NULL,
  thr = 15,
  hours = NULL,
  miss = NULL,
  alert = NULL,
  amin = 2,
  elig = NULL,
  excl = NULL,
  level = 0.95
)
```

## Arguments

- days:

  The length of each stay in days: numbers from 0.

- id:

  `NULL`, or the person of each stay: labels.

- by:

  `NULL`, or the group of each stay: labels.

- w:

  `NULL`, or the count each row stands for: numbers from 0.

- thr:

  The days beyond which a stay is prolonged: one number from 0. Default
  15.

- hours, miss:

  `NULL`, or the average hours out of cell (from 0) and the percentage
  of days without four hours out (0 to 100) of each stay.

- alert:

  `NULL`, or alerts on each stay: one column or several (a matrix, data
  frame or list), each `TRUE`/`FALSE`, 0/1 or `"yes"`/`"no"`.

- amin:

  The alerts at which a stay qualifies whatever its length: a whole
  number from 1. Default 2.

- elig, excl:

  `NULL`, or for each stay `TRUE` when it may qualify (`elig`) or when
  contact meeting the rules was recorded (`excl`), in the forms `alert`
  takes.

- level:

  The level of the exact intervals: one number between 0 and

  1.  Default 0.95.

## Value

An object of class `mndla`, a list: `tab`, a data frame with one row per
group (then `"all"`) and denominator (`group`, `den`, `n`, `k` those
that qualify, `share`, `lo` and `hi` the Clopper-Pearson interval for
whole counts, and with `hours` `sol` and `tor`, the stays in each
class); `cls`, the class of each stay (0, 1 or 2); `alerts`, the count
of alerts on each stay (with `alert`); and `rule`, `"duration"` or
`"rule44"`.

## Details

- `stays`: the share of placements;

- `people`: the share of people with at least one qualifying placement;

- `cumul`: the share of people whose days in segregation add up to more
  than `thr`, counting the stays that may qualify: not those `excl`
  marks (contact meeting the rules), nor those `elig` leaves out.

With only the length of each stay, a stay qualifies when it is longer
than `thr` days, and with `alert`, also when it carries at least `amin`
alerts (mental health, suicide risk). With `hours` (the average hours
out of cell a day) and `miss` (the percentage of days without the four
hours out of cell the law requires), the operational definition of
Sprott and Doob (2021, Table 19): a stay with at most 2 hours out and
every day missed is solitary confinement (class 1) up to `thr` days and
torture (class 2) beyond. `elig` restricts the qualifying stays (to
stays with an alert, say, as a proxy for the absence of contact) and
`excl` removes those where meaningful contact was recorded. Rows of an
aggregate table enter with their counts as `w`; the people denominators
then need ids.

**Setting and notation.** Rows \\i = 1, \dots, n\\ with \\d_i\\ the days
(`days`), \\w_i\\ the count (`w`, 1 without it), \\a_i\\ the number of
alerts (the sum over the columns of `alert`), \\u_i\\ the hours out of
cell (`hours`), \\m_i\\ the percentage of days missed (`miss`), \\e_i
\in \\0, 1\\\\ the `elig` value (1 without `elig`), \\x_i \in \\0, 1\\\\
the `excl` value (0 without `excl`), \\\tau\\ = `thr` and \\a_0\\ =
`amin`. The class of row \\i\\ is \$\$c_i = \begin{cases} 1\\d_i \> \tau
\text{ or } a_i \ge a_0\\ & \text{duration rule,} \\ 1\\u_i \le 2,\\ m_i
\ge 100\\\\(1 + 1\\d_i \> \tau\\) & \text{with hours,} \end{cases}\$\$
then set to 0 when \\x_i = 1\\ or \\e_i = 0\\ (the alert term only with
`alert`; \\m_i \ge 100\\ means every day missed). A stay qualifies when
\\c_i \> 0\\.

**The three shares.** In each group the share is \\k / n\\. For `stays`,
\\n = \sum_i w_i\\ over the rows of the group and \\k = \sum_i w_i
1\\c_i \> 0\\\\ (and `sol`, `tor` the sums of \\w_i\\ with \\c_i = 1\\
and \\c_i = 2\\). A person with stays in two groups is counted in each,
and once in `"all"`. Row \\i\\ stands for \\w_i\\ stays (1 without `w`)
of \\d_i\\ days each. A person is counted once, however many rows or
stays they have; rows with \\w_i = 0\\ stand for no stay and are left
out of the people denominators. `people` counts a person with at least
one qualifying row. `cumul` adds up, over the rows \\i\\ of person \\p\\
in the group (consecutive stays or not), \$\$D_p = \sum\_{i \in p,\\ w_i
\> 0,\\ e_i = 1,\\ x_i = 0} w_i d_i,\$\$ and counts the person when
\\D_p \> \tau\\: a row of 6 days with `w = 3` adds 18 days, as three
rows of 6 days do. The alert rule plays no part in `cumul`. `lo` and
`hi` are the exact (Clopper-Pearson) interval \$\$\mathrm{lo} =
B\_{\alpha/2}(k, n - k + 1), \quad \mathrm{hi} = B\_{1-\alpha/2}(k + 1,
n - k),\$\$ with \\B_q(a, b)\\ the \\q\\ quantile of the beta
distribution, \\\alpha = 1 -\\ `level`, `lo` = 0 when \\k = 0\\ and `hi`
= 1 when \\k = n\\; they are `NA` when \\n\\ or \\k\\ is not a whole
number (fractional weights), and `share` is `NA` when \\n = 0\\.

**Algorithm.** One pass classifies the rows and adds the stay counts of
each group and of all; the people counts sort the rows by (group, id)
and by id (a heap sort, \\O(n \log n)\\) and add each person's days with
compensated summation. Nothing is iterated. The classes compare \\d_i\\
with \\\tau\\ strictly (a stay of exactly `thr` days is not prolonged)
and \\u_i \le 2\\ inclusively. Missing values in `days`, `w`, `hours` or
`miss` are refused.

**Assumptions.** Each row is one placement (or \\w_i\\ alike); the
shares describe the placements recorded, so they are not estimates of a
population share, and the interval is the exact binomial interval for
\\k\\ of \\n\\ independent trials, which treats the stays (or people) as
a sample from a process; stays of one person are not independent, so the
`stays` interval is too narrow when people have many stays.

Sprott and Doob (2021) left out stays of one day before Table 19; drop
them first to reproduce their counts. The classes rest on what the
records say about hours out of cell and contact; a record that leaves
out contact, or counts time in a yard alone as time out, moves a stay
between classes. The result measures the placements, as recorded,
against the rules; it is not a legal finding about any person or any
decision.

Errors: an argument without one value per stay, a negative day count or
weight, `hours` without `miss` (or the reverse), `miss` outside 0 to
100, `alert` together with `hours`, an alert, `elig` or `excl` value
that is not `TRUE`/`FALSE`, 0/1 or `"yes"`/`"no"`, `amin` not a whole
number from 1, `thr` below 0, `level` outside (0, 1).

## References

United Nations (2015). *United Nations Standard Minimum Rules for the
Treatment of Prisoners (the Nelson Mandela Rules)*. General Assembly
resolution 70/175. <https://docs.un.org/A/RES/70/175>

Sprott, J. B. and Doob, A. N. (2021). *Solitary Confinement, Torture,
and Canada's Structured Intervention Units*. University of Toronto,
Centre for Criminology and Sociolegal Studies, 23 February 2021.

## Examples

``` r
set.seed(6)
d <- data.frame(id = sample(1:80, 150, TRUE), yr = sample(2021:2022, 150,
                TRUE), days = rgeom(150, 0.08) + 1)
mndla(d$days, d$id, d$yr)$tab
#>   group    den   n  k     share        lo        hi
#> 1  2021  stays  78 26 0.3333333 0.2305852 0.4491667
#> 2  2021 people  49 22 0.4489796 0.3066538 0.5976946
#> 3  2021  cumul  49 25 0.5102041 0.3633783 0.6557526
#> 4  2022  stays  72 20 0.2777778 0.1786429 0.3959058
#> 5  2022 people  47 18 0.3829787 0.2450682 0.5362006
#> 6  2022  cumul  47 24 0.5106383 0.3606447 0.6592430
#> 7   all  stays 150 46 0.3066667 0.2340520 0.3871003
#> 8   all people  68 38 0.5588235 0.4331781 0.6791799
#> 9   all  cumul  68 43 0.6323529 0.5066791 0.7461021
# the rule of Rules 43 and 44 with hours out of cell
mndla(c(5, 20, 30), hours = c(1, 1.5, 3), miss = c(100, 100, 40))$tab
#>   group   den n k     share         lo        hi sol tor
#> 1   all stays 3 2 0.6666667 0.09429932 0.9915962   1   1
```
