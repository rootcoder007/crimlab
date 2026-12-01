# Trend in a series: rate ratio, Mann-Kendall and Theil-Sen

Measures the trend in a short series of counts (admissions, incidents or
placements per year) three ways. The Poisson log-linear model \$\$\log
\mu_t = b_0 + b_1 (x_t - \bar x) + \log e_t\$\$ gives the rate ratio per
unit of `x`, \\\exp(b_1)\\ (0.85: a fall of 15% a period), with the
exposure \\e_t\\ (`expo`) as offset so that the trend is in the rate.
With the Pearson dispersion \\\hat\phi = \sum_t (y_t - \hat\mu_t)^2 /
\hat\mu_t / (n - 2)\\, the interval is \\\exp(b_1 \pm q\\ \mathrm{se})\\
with \\q\\ the normal quantile of the `level` and a normal p-value; when
\\\hat\phi \> 1.5\\ they are the quasi-Poisson ones (\\\mathrm{se}\\
times \\\sqrt{\hat\phi}\\, \\q\\ and the p-value from Student's \\t\\ on
\\n - 2\\). The fit takes the steps of
[`stats::glm()`](https://rdrr.io/r/stats/glm.html).

## Usage

``` r
trndrr(y, x = NULL, expo = NULL, seas = NULL, alt = "both", level = 0.95)
```

## Arguments

- y:

  The counts, in period order: numbers from 0, not all 0, at least 3.

- x:

  `NULL` for the periods 1, 2, ..., or the periods: strictly increasing
  numbers (years, say).

- expo:

  `NULL` (default; no offset, the trend in the counts) or the exposure
  of each period (population, person-days): positive numbers.

- seas:

  `NULL` (default; no test of the seasons) or the season of each count
  (month, day of week): labels, two or more.

- alt:

  The alternative of the Mann-Kendall test: `"both"`, `"up"` or `"down"`
  (default `"both"`).

- level:

  The confidence level: one number strictly between 0 and 1. Default
  `0.95`.

## Value

An object of class `trndrr`, a list: `rr`, the rate ratio row (`rr`,
`lo`, `hi`, `p`, the log slope `b` and its `se`, the dispersion `disp`,
`over` when the quasi-Poisson interval was used); `mk` (`s`, its
variance `var`, `tau`, `p`, `exact`); `sen` (`slope`, `int`, `lo`, `hi`,
`clamp`); `yoy` (`x`, `y`, the change `chg` and per cent change `pct` on
the period before); `seas`, `NULL` or a list of `tab` (`season`, `n`,
`expd`; one row per season, in numeric order for numbers, in the order
of the levels for a factor, sorted for text), `stat`, `df` and `p`;
`fitted`, the Poisson fitted counts; `n`, `alt` and `level`.

## Details

Mann-Kendall's rank test and the Theil-Sen slope make no distributional
assumption. With \\y_1, \dots, y_n\\ in period order, \\g_u\\ the size
of the \\u\\-th group of tied values and \\m = n(n - 1)/2\\ pairs, \$\$S
= \sum\_{i \< j} \mathrm{sign}(y_j - y_i), \quad \mathrm{Var}(S) =
\frac{n(n - 1)(2n + 5) - \sum_u g_u (g_u - 1)(2 g_u + 5)}{18}, \quad
\tau = \frac{S}{m}.\$\$ The p-value is exact over every ordering of the
observed values up to 8 periods (ties kept) and otherwise normal with
the continuity correction, \\Z = (S - \mathrm{sign}(S)) /
\sqrt{\mathrm{Var}(S)}\\. The Theil-Sen slope is the median of the \\m\\
pairwise slopes \\(y_j - y_i) / (x_j - x_i)\\, the intercept the median
of \\y_t - \hat b x_t\\, and Sen's (1968) interval runs from the
\\M_1\\-th to the \\M_2\\-th ordered slope, \\M_1 = \lfloor (m - C)/2
\rfloor\\, \\M_2 = \lceil (m + C)/2 \rceil + 1\\, \\C = q
\sqrt{\mathrm{Var}(S)}\\. Negating the series negates \\S\\, so rises
and falls are treated alike (`proof("trndrr")`). The tests assume
independent periods; a series with autocorrelation gives p-values that
are too small (Hamed and Rao 1998).

`yoy` holds the change on the period before. With `seas` the totals
\\N_g\\ of the \\G\\ seasons are tested for equality, \\X^2 = \sum_g
(N_g - \bar N)^2 / \bar N\\ on \\G - 1\\ degrees of freedom, \\\bar N\\
the mean total; so give every season the same number of periods (and no
exposure enters this test). Given the counts of one cycle with each
season once (incidents by month of the year, by day of the week or by
hour of the day), that test is the one that the counts are spread evenly
over the cycle, as `chisq.test(y)`.

When every count falls in the first or the last period the likelihood
rises without bound: the rate ratio is 0 or `Inf`, with `NA` for the
rest of its row, and a warning. Sen's interval needs enough periods:
`clamp` is `TRUE` when an end had to be the extreme slope.

**Notation.** Periods \\t = 1, \dots, n\\ with counts \\y_t\\, times
\\x_t\\ (1, 2, ... by default) and exposures \\e_t\\; \\\mu_t\\ the
fitted mean.

**Algorithm.** The Poisson fit by iteratively reweighted least squares,
the steps and convergence rule of
[`stats::glm()`](https://rdrr.io/r/stats/glm.html); the exact
Mann-Kendall law by enumerating the orderings (at most 8 periods); the
rest closed form.

**Assumptions.** Independent periods (see above); a log-linear trend in
the rate for the rate ratio; the quasi-Poisson switch at \\\hat\phi \>
1.5\\ is a rule of thumb, not a test.

## References

Sen, P. K. (1968). Estimates of the regression coefficient based on
Kendall's tau. *Journal of the American Statistical Association*,
63(324), 1379-1389.
[doi:10.1080/01621459.1968.10480934](https://doi.org/10.1080/01621459.1968.10480934)

Hamed, K. H. and Rao, A. R. (1998). A modified Mann-Kendall trend test
for autocorrelated data. *Journal of Hydrology*, 204(1-4), 182-196.
[doi:10.1016/S0022-1694(97)00125-X](https://doi.org/10.1016/S0022-1694%2897%2900125-X)

## See also

[`stpcp()`](https://rootcoder007.github.io/crimlab/reference/stpcp.md)
for a step change,
[`xcser()`](https://rootcoder007.github.io/crimlab/reference/xcser.md)
to correlate two series;
[`exptrnd()`](https://rootcoder007.github.io/crimlab/reference/exptrnd.md)
for the Cochran-Armitage test of a trend in proportions across ordered
groups.

## Examples

``` r
y <- c(402, 377, 390, 368, 331, 310, 305)
trndrr(y, 2017:2023)
#> trndrr: 7 periods
#> rate ratio per period 0.9523448 (95% 0.9337437 to 0.9713165), p 1.223921e-06
#> Mann-Kendall S -19, p 0.002777778; Theil-Sen slope -17.75
# a rate: counts over a growing population
trndrr(c(20, 25, 30, 33), expo = c(1000, 1500, 2500, 2600))$rr
#>          rr        lo       hi          p          b         se      disp  over
#> 1 0.8494552 0.7109716 1.014913 0.07234571 -0.1631601 0.09079901 0.4268193 FALSE
# equal totals by quarter?
trndrr(c(5, 9, 7, 4, 6, 10, 8, 5), seas = rep(1:4, 2))$seas
#> $tab
#>   season  n expd
#> 1      1 11 13.5
#> 2      2 19 13.5
#> 3      3 15 13.5
#> 4      4  9 13.5
#> 
#> $stat
#> [1] 4.37037
#> 
#> $df
#> [1] 3
#> 
#> $p
#> [1] 0.2241485
#> 
```
