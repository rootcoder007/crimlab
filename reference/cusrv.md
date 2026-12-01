# CUSUM surveillance of counts

Watches a series of counts for a rise above what is expected: the
cumulative sum (Page 1954) \$\$s_t = \max(0, s\_{t-1} + z_t - k), \qquad
s_0 = 0,\$\$ of the standardised excess \\z_t\\ raises an alarm where
\\s_t \ge h\\. The expected counts \\m_t\\ are given (`expd`), or are
the mean of the counts before `start`, the first period watched. With
\\y_t\\ the count, \$\$z_t = \frac{y_t - m_t}{\sqrt{m_t}}, \quad z_t =
\frac{y_t - 3 m_t + 2 \sqrt{y_t m_t}}{2 \sqrt{m_t}}, \quad z_t =
\frac{3}{2}\\ \frac{y_t^{2/3} - m_t^{2/3}}{m_t^{1/6}}\$\$ for `"std"`,
Rossi's transform (`"rossi"`, Rossi et al. 1999) and Anscombe's
(`"anscombe"`); `"none"` takes \\z_t = y_t\\, for `k` and `h` on the
count scale. With `reset` the sum starts again from 0 after an alarm.
Rossi's and Anscombe's transforms bring Poisson counts nearer to normal
when \\m_t\\ is small, so the usual choices of \\k\\ (often 0.5) and
\\h\\ (4 or 5) on the normal scale apply. An alarm is a signal to look
at the counts, not a finding that something changed.

## Usage

``` r
cusrv(
  y,
  expd = NULL,
  start = NULL,
  k = 1.04,
  h = 2.26,
  trans = "std",
  reset = FALSE
)
```

## Arguments

- y:

  The counts: numbers from 0.

- expd:

  `NULL` (default; the mean of the counts before `start`), or the
  expected count of each period: positive numbers. With `expd` every
  period is watched and `start` is not used.

- start:

  Without `expd`, the first period watched: one whole number from 2. The
  default `NULL` needs `expd`.

- k:

  The reference value subtracted each period: one number (default 1.04).

- h:

  The decision limit: one positive number (default 2.26).

- trans:

  The standardisation: `"std"`, `"rossi"`, `"anscombe"` or `"none"`
  (default `"std"`).

- reset:

  `TRUE` to start again after each alarm (default `FALSE`).

## Value

A data frame, one row per period watched: `i`, its position; `y`;
`expd`; `z`; the sum `s`; and `alarm`.

## Details

Errors: counts below 0 or not finite; `expd` not positive; neither
`expd` nor `start`; `start` beyond the counts; counts before `start` all
0; `k` not finite; `h` not positive.

**Notation.** Periods \\t\\ watched from `start`, counts \\y_t\\,
expected counts \\m_t\\, reference value \\k\\ and decision interval
\\h\\.

**Algorithm.** One pass, the recursion above.

**Assumptions.** Poisson counts with the expected means when nothing has
changed (the transforms are for Poisson counts); independent periods;
the in-control run length depends on \\k\\ and \\h\\ and is not computed
here.

## References

Page, E. S. (1954). Continuous inspection schemes. *Biometrika*,
41(1-2), 100-115.
[doi:10.1093/biomet/41.1-2.100](https://doi.org/10.1093/biomet/41.1-2.100)

Rossi, G., Lampugnani, L. and Marchi, M. (1999). An approximate CUSUM
procedure for surveillance of health events. *Statistics in Medicine*,
18(16), 2111-2122.
[doi:10.1002/(SICI)1097-0258(19990830)18:16\<2111::AID-SIM171\>3.0.CO;2-Q](https://doi.org/10.1002/%28SICI%291097-0258%2819990830%2918%3A16%3C2111%3A%3AAID-SIM171%3E3.0.CO%3B2-Q)

## Examples

``` r
y <- c(10, 12, 9, 11, 10, 13, 19, 22, 25, 12)
cusrv(y, start = 6)
#>    i  y expd         z        s alarm
#> 1  6 13 10.4 0.8062258 0.000000 FALSE
#> 2  7 19 10.4 2.6667468 1.626747 FALSE
#> 3  8 22 10.4 3.5970073 4.183754  TRUE
#> 4  9 25 10.4 4.5272678 7.671022  TRUE
#> 5 10 12 10.4 0.4961389 7.127161  TRUE
cusrv(y, expd = rep(11, 10), trans = "rossi", reset = TRUE)
#>     i  y expd          z        s alarm
#> 1   1 10   11 -0.3051028 0.000000 FALSE
#> 2   2 12   11  0.2982325 0.000000 FALSE
#> 3   3  9   11 -0.6181361 0.000000 FALSE
#> 4   4 11   11  0.0000000 0.000000 FALSE
#> 5   5 10   11 -0.3051028 0.000000 FALSE
#> 6   6 13   11  0.5904378 0.000000 FALSE
#> 7   7 19   11  2.2483195 1.208320 FALSE
#> 8   8 22   11  3.0321034 3.200423  TRUE
#> 9   9 25   11  3.7939546 2.753955  TRUE
#> 10 10 12   11  0.2982325 0.000000 FALSE
```
