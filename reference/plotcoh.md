# Outcome by adoption cohort

The mean outcome of each adoption cohort by time since its adoption,
smoothed by a moving average and scaled to 1 in the period before
adoption: a look, before any model, at whether the cohorts moved
together before the policy. The period before adoption is shaded.

## Usage

``` r
plotcoh(
  y,
  unit,
  time,
  first,
  win = c(-12, 12),
  ma = 3,
  norm = TRUE,
  ...,
  main = NULL,
  col = NULL,
  pal = NULL
)
```

## Arguments

- y:

  The outcome: numbers, one per row, for `plotcoh()`.

- unit, time:

  The unit and the period of each row; `time` numbers.

- first:

  The period the unit of each row is first treated, `NA` for a unit
  never treated (those are not drawn).

- win:

  The periods before and after adoption to show: two whole numbers, the
  first -1 or below and the second 0 or above. Default `c(-12, 12)`.

- ma:

  The periods in the moving average: a whole number from 1 (no
  smoothing) to 100, 3 by default.

- norm:

  `TRUE` (the default) to divide each cohort by its value in the period
  before adoption.

- ...:

  Passed to the base-graphics call that draws the frame.

- main:

  `NULL` (a default title) or one string.

- col:

  `NULL` (the palette) or colours.

- pal:

  `NULL` (the session palette, see
  [`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md))
  or a palette name for
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

## Value

Invisibly, a data frame of the points drawn: `cohort`, `evtm` (periods
since adoption) and `value`.

## Details

A cohort is the units first treated in the same period. Its mean in a
period is over its units observed then; the moving average is over that
period and the `ma - 1` periods before it in which the cohort is
observed, so the first `ma - 1` periods of a cohort have no value. With
\\g\\ the cohort's first period and \\\bar y\_{g,t}\\ the smoothed mean,
the point drawn at \\e = t - g\\ periods since adoption is \$\$v\_{g,e}
= \bar y\_{g,t} / \bar y\_{g,g-1}\$\$ with `norm`, and \\\bar y\_{g,t}\\
without it. With `norm`, a cohort whose period before adoption is not in
the window, or is 0, has no values. Paths that already part before
adoption warn that a difference-in-differences comparison of these
cohorts rests on a weak parallel-trends assumption; paths that move
together do not prove it.

Notation and algorithm: units \\i\\ observed at periods \\t\\ with
outcome \\y\_{it}\\ and first treated period \\g_i\\; cohort \\g\\ is
\\\\i : g_i = g\\\\, its raw mean at \\t\\ is over its units observed at
\\t\\, the smoothed mean the plain average of the raw means of that
period and the `ma - 1` periods before it in which the cohort is
observed, and only \\e = t - g\\ inside `win` is kept. Rows with a
missing or non-finite value are dropped; never-treated units are not
drawn. The assumption a difference-in-differences on these cohorts needs
is parallel trends: the plot shows the observed paths, not the untreated
counterfactual after adoption.

## Examples

``` r
d <- expand.grid(year = 2012:2024, town = LETTERS[1:12])
i <- match(d$town, LETTERS)
d$first <- rep(c(2018, 2021, NA), each = 4)[i]
d$rate <- 30 + i + 0.5 * (d$year - 2012) + sin(seq_len(156)) -
  4 * (!is.na(d$first) & d$year >= d$first)
plotcoh(d$rate, d$town, d$year, d$first, win = c(-4, 3), ma = 1)
```
