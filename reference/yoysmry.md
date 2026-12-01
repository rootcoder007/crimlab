# Summarise a change table

One row per series (per group of a grouped table): the first and last
period with a value, the values there, the change from the first to the
last in percent, the compound rate per step, and how many of the
period-to-period changes went up, down or nowhere.

## Usage

``` r
yoysmry(x, lag = 1)
```

## Arguments

- x:

  A change table
  ([`yoypx()`](https://rootcoder007.github.io/crimlab/reference/yoypx.md)).

- lag:

  The periods per step, in the units of the periods: the `lag` the table
  was made with (default 1).

## Value

A data frame of class `yoysmry`: `group` (for a grouped table), `from`,
`to`, `first`, `last`, `totalpct`, `cagrpct`, `periods`, `up`, `down`
and `flat`.

## Details

The series are put in period order first. `totalpct` and `cagrpct` are
`NA` unless the first value is positive (a compound rate out of zero
does not exist). With \\v_1\\ and \\v_m\\ the first and the last value
present and \\t_1\\ and \\t_m\\ their periods, \$\$\mathrm{totalpct} =
100 \left(\frac{v_m}{v_1} - 1\right), \qquad \mathrm{cagrpct} = 100
\left(\left(\frac{v_m}{v_1}\right)^{1/s} - 1\right), \qquad s =
\frac{t_m - t_1}{\mathrm{lag}},\$\$ so \\s\\ is the span of the periods
in steps of `lag`, whatever periods are missing between: a doubling from
2019 to 2023 is \\s = 4\\ and \\100 (2^{1/4} - 1) = 18.92\\ percent a
step. When the periods are not numbers (a table built by hand with dates
or labels) they have no span, and \\s = (m - 1) / \mathrm{lag}\\ with
\\m\\ the number of values present: the values are taken as consecutive.
`cagrpct` is `NA` when \\s = 0\\ (one value) or a period is missing.
`up`, `down` and `flat` count the changes above, below and equal to 0.

**Notation.** Values \\v_1, \dots, v_m\\ of a series in period order,
\\s\\ the number of lag steps.

**Algorithm.** Closed form per series.

**Assumptions.** None of a model: the compound growth rate is the
constant rate that joins the first and last values, whatever the path
between.

## See also

[`yoypx()`](https://rootcoder007.github.io/crimlab/reference/yoypx.md),
[`yoywr()`](https://rootcoder007.github.io/crimlab/reference/yoywr.md).

## Examples

``` r
# simulated police-reported counts of two offences
d <- data.frame(year = rep(2019:2023, 2),
                offence = rep(c("Assault", "Robbery"), each = 5),
                n = c(812, 845, 790, 901, 954, 120, 131, 98, 105, 140))
yoysmry(yoypx(d$n, d$year, d$offence))
#> yoysmry: 2 series
#>    group from   to first last totalpct  cagrpct periods up down flat
#>  Assault 2019 2023   812  954 17.48768 4.111352       5  3    1    0
#>  Robbery 2019 2023   120  140 16.66667 3.928988       5  3    1    0
```
