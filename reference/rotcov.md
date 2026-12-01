# Cover produced by a shift rotation

The officers on duty in every hour when squads work a rotation of days
on and off, given as the runs of days on and off
(`runs = c(2, 2, 3, 2, 2, 3)`) or one 0/1 value per day of the cycle:
the cover by hour of day and of week over a whole number of cycles, the
hours each officer works a week on average, the squads a pattern needs
for round-the-clock cover, and against a required number on duty, the
staff-hours short and in surplus.

## Usage

``` r
rotcov(
  pat = NULL,
  len = 12,
  start = 7,
  off = 0,
  size = 1,
  need = NULL,
  runs = NULL,
  pre = NULL,
  pfile = NULL,
  presets = NULL
)
```

## Arguments

- pat:

  `NULL`, or the cycle day by day: 0 (off) and 1 (on).

- len:

  The shift length: one whole number of hours from 1 to 24. Default 12.

- start:

  The start hour of each squad's shift: whole numbers from 0 to 23.
  Default 7.

- off:

  The day of the pattern each squad is on at day 0: whole numbers
  from 0. Default 0.

- size:

  The officers in each squad: numbers from 0. Default 1.

- need:

  `NULL`, or the officers required on duty: one number, 24 (by hour of
  day) or 168 (by hour of week).

- runs:

  `NULL`, or the cycle as runs of days on and off, starting with days
  on: whole positive numbers, an even count.

- pre:

  `NULL`, the name of a user's preset (see
  [`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md))
  or a named list of values: the values are used for the arguments the
  call does not give.

- pfile:

  `NULL`, or a user's file of presets (see
  [`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md)).

- presets:

  `NULL`, or presets for this call only: a named list of named lists of
  values (see
  [`opsreg()`](https://rootcoder007.github.io/crimlab/reference/opsreg.md)).

## Value

A list of class `rotcov`: `cov`, the officers on duty in each of the
\\24H\\ hours; `hod`, a data frame by hour of day (`hour`, `min`,
`mean`, `max`); `how`, the mean cover by hour of week (168 values);
`pat`; `days` (\\H\\); `wkh` (\\\bar w\\); `nsq` (\\n\\); with `need`,
`short` and `surp` (staff-hours a week).

## Setting and formulas

A pattern is a 0/1 vector \\p_0, \dots, p\_{C-1}\\ over a cycle of \\C\\
days (1 = a day on). Squad \\k\\ has \\m_k\\ officers (`size`), starts
its shift at hour \\s_k\\ (`start`), works \\L\\ hours (`len`) and is
\\o_k\\ days into the pattern on day 0 (`off`): it is on duty in the
hours \\\[24 t + s_k, 24 t + s_k + L)\\ of every day \\t\\ with
\\p\_{(t + o_k) \bmod C} = 1\\. The cover is computed over \\H =
\mathrm{lcm}(C, 7)\\ days, after which both the pattern and the week
repeat, with hours past the end wrapped to the start. An officer's
average week is \$\$\bar w = L \cdot \frac{\sum_d p_d}{C} \cdot 7\$\$
hours (42 for 12-hour shifts on any pattern with half its days on), and
one officer on duty around the clock takes \\n = (C / \sum_d p_d) (24 /
L)\\ squads of one. With `need` (one number, 24 by hour of day or 168 by
hour of week from Monday 00:00 when day 0 is a Monday), `short` is
\\\sum_h \max(r_h - c_h, 0)\\ and `surp` \\\sum_h \max(c_h - r_h, 0)\\
over the \\24H\\ hours, divided by \\H/7\\ to give staff-hours per week.

## Patterns and assumptions

`runs` gives the cycle as alternating runs of days on and off, starting
with a run on: \\r_1\\ on, \\r_2\\ off, \\r_3\\ on, ..., an even count
of whole positive numbers so that the cycle closes after an off run;
`pat` gives it day by day. Patterns often called by names, which
agencies use for different schedules (check the roster): five on, two
off, `runs = c(5, 2)` (7 days); four on, four off, `c(4, 4)` (8); five
on, three off, `c(5, 3)` (8); the 14-day rotation often called 2-2-3 or
Pitman, `c(2, 2, 3, 2, 2, 3)`. These names have no defining source at
hand and are not shipped. Shipped presets (`pre`), each a schedule a
published report describes, as Amendola et al. (2011) report them:
`amd5x8`, `runs = c(5, 2)`, `len = 8` (7-day cycle, 40 hours a week:
"five consecutive, 8-hour shifts, followed by two days off", p. iv);
`jax10`, `c(5, 4, 5, 4, 6, 4)`, `len = 10` (28 days, 40 hours a week:
the 10-hour schedule of Jacksonville, Florida, p. 2); `pd7x8`,
`c(7, 2, 7, 2, 7, 3)`, `len = 8` (28 days, 42 hours a week) and
`pd4x12`, `c(4, 4)`, `len = 12` (8 days, 42 hours a week), the 8- and
12-hour schedules of Pierce and Dunham (1992) as described on p. 29.
Agencies vary: check the roster. A schedule of 10.75-hour shifts (four
on, four off, p. 30) needs shifts in whole hours here and is not
shipped. See
[`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md)
for a user's own named rotations. The defaults `len = 12` and
`start = 7` are plain choices. Arithmetic only: legal limits on hours,
rest between shifts and overtime rules are not checked.

Errors: neither or both of `pat` and `runs`; `pat` not a 0/1 vector with
a day on; `runs` not an even count of whole positive numbers; `len` not
a whole number from 1 to 24; `start` not whole hours from 0 to 23; `off`
not whole numbers from 0; `size` below 0; lengths of `start`, `off` and
`size` that do not recycle; `need` not of length 1, 24 or 168 or below
0.

## References

Amendola, K. L., Weisburd, D., Hamilton, E. E., Jones, G. and Slipka, M.
(2011). *The Impact of Shift Length in Policing on Performance, Health,
Quality of Life, Sleep, Fatigue, and Extra-Duty Employment*. Final
report, National Institute of Justice award 2005-FS-BX-0057. Police
Foundation, Washington, DC. NCJ 237330.

## See also

[`shmin()`](https://rootcoder007.github.io/crimlab/reference/shmin.md)
for the fewest shifts covering a curve,
[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md).

## Examples

``` r
# the 14-day 2-2-3 rotation, 12-hour shifts: two day and two night squads
r <- rotcov(runs = c(2, 2, 3, 2, 2, 3), len = 12, start = c(7, 7, 19, 19),
            off = c(0, 7, 0, 7))
range(r$cov)
#> [1] 1 1
r$wkh
#> [1] 42
# five on, two off, 8-hour shifts, five squads staggered by a day
rotcov(runs = c(5, 2), len = 8, start = 8, off = 0:4, size = 2,
       need = 8)$hod
#>    hour min     mean max
#> 1     0   0 0.000000   0
#> 2     1   0 0.000000   0
#> 3     2   0 0.000000   0
#> 4     3   0 0.000000   0
#> 5     4   0 0.000000   0
#> 6     5   0 0.000000   0
#> 7     6   0 0.000000   0
#> 8     7   0 0.000000   0
#> 9     8   6 7.142857  10
#> 10    9   6 7.142857  10
#> 11   10   6 7.142857  10
#> 12   11   6 7.142857  10
#> 13   12   6 7.142857  10
#> 14   13   6 7.142857  10
#> 15   14   6 7.142857  10
#> 16   15   6 7.142857  10
#> 17   16   0 0.000000   0
#> 18   17   0 0.000000   0
#> 19   18   0 0.000000   0
#> 20   19   0 0.000000   0
#> 21   20   0 0.000000   0
#> 22   21   0 0.000000   0
#> 23   22   0 0.000000   0
#> 24   23   0 0.000000   0
```
