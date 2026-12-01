# Year-over-year change in a published series

The change of each period against the period `lag` before it, within
groups (an agency, a region): the difference, the percent change (or,
for percentages, the change in points), and for counts the exact
interval of the percent change, from the conditional binomial of the
count now among both, the exact two-sided p-value of no change (as
[`stats::binom.test()`](https://rdrr.io/r/stats/binom.test.html)), and
the p-values adjusted for the number of comparisons (as
[`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)). With
`rnd`, the counts are taken as rounded, and the envelope of the change
they allow is added, with a percent interval that covers both.

## Usage

``` r
yoypx(
  x,
  prd,
  by = NULL,
  lag = 1,
  units = "count",
  minbase = 0,
  level = 0.95,
  rnd = NULL,
  kind = "nearest",
  adj = "BH",
  alpha = 0.05
)
```

## Arguments

- x:

  The values: counts from 0, or numbers (`units` other than `"count"`).

- prd:

  The period of each row: numbers (a year, a month index); the earlier
  period is `prd - lag`.

- by:

  `NULL` (one group), or the group of each row: labels.

- lag:

  How many periods back: one positive number. Default `1`.

- units:

  `"count"`, `"continuous"` or `"percent"`. Default `"count"`.

- minbase:

  Changes from an earlier value below this are flagged: one number
  from 0. Default `0`.

- level:

  The level of the intervals: one number between 0 and 1 (default 0.95).

- rnd:

  `NULL` (the counts are exact: no envelope), or the rounding base of
  the counts.

- kind:

  `"nearest"` or `"random"` rounding. Default `"nearest"`.

- adj:

  The adjustment of the p-values: `"none"`, `"bonferroni"`, `"holm"`,
  `"hochberg"`, `"BH"` or `"BY"`. Default `"BH"`.

- alpha:

  The level at which `signif` marks an adjusted p-value. Default `0.05`.

## Value

A data frame of class `yoypx` with one row per group and period (in that
order): `group` (with `by`), `prd`, `value`, `prev`, `change`, `pctchg`
(`ppchg` for percentages), `flag`; for counts also `pctlo`, `pctup`,
`p`, `padj`, `signif`, and with `rnd` `envlo`, `envup`, `envplo`,
`envpup` (the envelope of the change and of the percent change) and
`cpctlo`, `cpctup` (the percent change interval that covers both).
`pctchg`, `pctlo` and `pctup` are in percent; `flag` is `NA` where
nothing is flagged.

## Details

Rows that share a group and a period are summed (counts) or averaged. A
flag marks a change with no earlier period, an earlier period of 0, or
one below `minbase`.

With \\x_1\\ the value now and \\x_0\\ the value `lag` periods before in
the same group, `change` is \\x_1 - x_0\\ and `pctchg` is \\100 (x_1 -
x_0) / x_0\\. For counts, the two are taken as Poisson with means
\\\lambda_1\\ and \\\lambda_0\\; given their sum, \\x_1\\ is binomial
with \\\pi = \lambda_1 / (\lambda_1 + \lambda_0)\\ (Przyborowski and
Wilenski 1940). The Clopper and Pearson (1934) limits of \\\pi\\ at
level \\1 - \alpha\\, \$\$\pi_L = B(\alpha/2; x_1, x_0 + 1), \quad \pi_U
= B(1 - \alpha/2; x_1 + 1, x_0),\$\$ with \\B(q; a, b)\\ the \\q\\
quantile of the beta distribution (\\\pi_L = 0\\ when \\x_1 = 0\\,
\\\pi_U = 1\\ when \\x_0 = 0\\), give `pctlo` and `pctup` as \\100 (\pi
/ (1 - \pi) - 1)\\, an upper end of `Inf` when \\\pi_U = 1\\. `p` is the
exact two-sided binomial p-value of \\\pi = 1/2\\ (no change), as
[`stats::binom.test()`](https://rdrr.io/r/stats/binom.test.html). The
interval and the test assume the two periods have the same exposure
(population, length): for a change in rate, compare rates, not counts.
`padj` adjusts the p-values of all the changes together, by `adj`
(Benjamini and Hochberg 1995 for the default `"BH"`). With `rnd`,
`envlo` to `envpup` are the bounds of
[`pbbnd()`](https://rootcoder007.github.io/crimlab/reference/pbbnd.md)
on the change, and `cpctlo`, `cpctup` the wider of the exact interval
and that envelope.

A significant change says the count moved by more than chance alone
would make likely; it does not say why. A flagged row (a small or zero
base) gives a percent change that is unstable or undefined.

Errors: `x` not numbers (counts from 0 for `"count"`); `prd` not one
number per row; `by` not one label per row; `lag` not above 0; `minbase`
below 0; `level` or `alpha` not between 0 and 1; `units`, `kind` or
`adj` not one of theirs; `rnd` not above 0, or given with `units` other
than `"count"`; a period and the one before adding up to more than
\\2^{53}\\.

## Setting and notation

Groups \\g\\ (`by`), periods \\t\\ (`prd`), the value \\x\_{gt}\\
(summed for counts, averaged otherwise over rows of the same group and
period), \\x_1 = x\_{gt}\\ and \\x_0 = x\_{g,t - \ell}\\ with \\\ell\\ =
`lag`; \\\alpha = 1 -\\ `level` for the interval and `alpha` for
`signif`.

## Algorithm

Rows are aggregated by group and period, each period matched to the one
exactly `lag` before in its group (none: the row is flagged), the change
and percent change computed, and for counts the Clopper-Pearson limits
by beta quantiles and the two-sided binomial p-value (the sum of the
probabilities of the outcomes no more likely than the observed one, as
[`binom.test()`](https://rdrr.io/r/stats/binom.test.html)), then
[`p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) over all rows with
a p-value. Closed forms; \\O(n \log n)\\ for the grouping.

## References

Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
fiducial limits illustrated in the case of the binomial. *Biometrika*,
26(4), 404-413.
[doi:10.1093/biomet/26.4.404](https://doi.org/10.1093/biomet/26.4.404)

Przyborowski, J. and Wilenski, H. (1940). Homogeneity of results in
testing samples from Poisson series. *Biometrika*, 31(3-4), 313-323.
[doi:10.1093/biomet/31.3-4.313](https://doi.org/10.1093/biomet/31.3-4.313)

Benjamini, Y. and Hochberg, Y. (1995). Controlling the false discovery
rate: a practical and powerful approach to multiple testing. *Journal of
the Royal Statistical Society: Series B (Methodological)*, 57(1),
289-300.
[doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

## See also

[`pbbnd()`](https://rootcoder007.github.io/crimlab/reference/pbbnd.md)
for the bounds of rounded cells,
[`stats::binom.test()`](https://rdrr.io/r/stats/binom.test.html) and
[`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html).

## Examples

``` r
d <- data.frame(year = rep(2019:2023, 2),
                svc = rep(c("A", "B"), each = 5),
                n = c(120, 131, 98, 105, 140, 30, 28, 41, 25, 33))
yoypx(d$n, d$year, d$svc, rnd = 5)
#> yoypx: change on the earlier period
#>  group  prd value prev change     pctchg              flag      pctlo
#>      A 2019   120   NA     NA         NA no earlier period         NA
#>      A 2020   131  120     11   9.166667              <NA> -15.436293
#>      A 2021    98  131    -33 -25.190840              <NA> -43.017280
#>      A 2022   105   98      7   7.142857              <NA> -19.421106
#>      A 2023   140  105     35  33.333333              <NA>   2.787153
#>      B 2019    30   NA     NA         NA no earlier period         NA
#>      B 2020    28   30     -2  -6.666667              <NA> -46.269451
#>      B 2021    41   28     13  46.428571              <NA> -11.610446
#>      B 2022    25   41    -16 -39.024390              <NA> -64.464747
#>      B 2023    33   25      8  32.000000              <NA> -23.859990
#>       pctup          p      padj signif envlo envup     envplo    envpup
#>          NA         NA        NA     NA    NA    NA         NA        NA
#>   41.033275 0.52799664 0.7039955  FALSE     6    16   4.897959  13.61702
#>   -2.059398 0.03423381 0.1369352  FALSE   -38   -28 -28.464419 -21.78988
#>   42.569190 0.67377407 0.7700275  FALSE     2    12   1.990050  12.56545
#>   73.399950 0.02963430 0.1369352  FALSE    30    40  27.906977  39.02439
#>          NA         NA        NA     NA    NA    NA         NA        NA
#>   61.661111 0.89568321 0.8956832  FALSE    -7     3 -21.538462  10.90909
#>  145.863553 0.14803218 0.2960644  FALSE     8    18  26.229508  70.58824
#>    2.692906 0.06401750 0.1707133  FALSE   -21   -11 -48.275862 -28.57143
#>  131.538008 0.35814330 0.5730293  FALSE     3    13  10.909091  57.77778
#>      cpctlo     cpctup
#>          NA         NA
#>  -15.436293  41.033275
#>  -43.017280  -2.059398
#>  -19.421106  42.569190
#>    2.787153  73.399950
#>          NA         NA
#>  -46.269451  61.661111
#>  -11.610446 145.863553
#>  -64.464747   2.692906
#>  -23.859990 131.538008
```
