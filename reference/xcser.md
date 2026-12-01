# Correlation of two series, at lags

Correlates two series period by period: Pearson's r with Fisher's
interval and the t-test p-value of
[`stats::cor.test()`](https://rdrr.io/r/stats/cor.test.html), and the
cross-correlations at lags \\-K, \dots, K\\ as
[`stats::ccf()`](https://rdrr.io/r/stats/acf.html) estimates them:
\$\$r_k = \frac{\sum_t (x\_{t + k} - \bar x)(y_t - \bar y)}{\sqrt{\sum_t
(x_t - \bar x)^2 \sum_t (y_t - \bar y)^2}},\$\$ the sum over the \\n -
\|k\|\\ pairs that exist, with the means and sums of squares over all
\\n\\ periods (so \\r_k\\ shrinks towards 0 at long lags). The default
\\K\\ is [`ccf()`](https://rdrr.io/r/stats/acf.html)'s, \\\lfloor 10
\log\_{10}(n / 2) \rfloor\\, at most \\n - 1\\. Fisher's interval is
\\\tanh(\mathrm{atanh}(r) \pm z / \sqrt{n - 3})\\. Two named series are
matched by name (the periods both have, in the order of `x`), so counts
from two sources for the same years line up whatever years each covers.
With `dif` the changes from one period to the next are correlated
instead of the levels: two series that both trend correlate in level
whether or not they move together. Every correlation lies in \\\[-1,
1\]\\ (Cauchy-Schwarz, `proof("xcser")`). A correlation between two
series, even at a lag, does not show that one drives the other.

## Usage

``` r
xcser(x, y, lagmax = NULL, dif = FALSE, level = 0.95)
```

## Arguments

- x, y:

  The series: finite numbers, of one length, or both named by period. A
  series whose values are all the same is refused: its correlation with
  anything, at every lag, is undefined (0 / 0;
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html) gives `NA` and
  [`stats::ccf()`](https://rdrr.io/r/stats/acf.html) `NaN`).

- lagmax:

  `NULL` (default; the \\K\\ of
  [`ccf()`](https://rdrr.io/r/stats/acf.html) above) or the largest lag:
  one whole number from 0, below the number of periods.

- dif:

  `TRUE` to correlate the period-to-period changes (default `FALSE`).

- level:

  The confidence level: one number strictly between 0 and 1. Default
  `0.95`.

## Value

An object of class `xcser`, a list: `cor` (`r`, `lo`, `hi`, `p`, `n`);
`ccf` (`lag`, `r`); `common`, the periods matched by name (`NULL`
without names); and `level`.

## Details

Errors: series of different lengths without names; fewer than three
periods in common; a constant series; `lagmax` not below the periods.

The changes and the lags are taken in the order of the values, so they
are per period only when the periods are consecutive. When the names are
numbers (years, say), `dif = TRUE` refuses common periods that are not
evenly spaced (2019, 2020, 2022): a change over a gap is not a change
from one period to the next. Unnamed series, and names that are not
numbers, are taken as consecutive.

**Notation.** The matched periods \\t = 1, \dots, n\\ with values
\\x_t\\, \\y_t\\ (their changes with `dif`).

**Algorithm.** Closed form; the t-test p-value of \\r \sqrt{(n - 2)/(1 -
r^2)}\\ on \\n - 2\\ degrees of freedom.

**Assumptions.** Fisher's interval and the t-test assume independent
bivariate normal pairs; serial correlation in the series makes both too
narrow.

## Examples

``` r
a <- c("2019" = 120, "2020" = 98, "2021" = 105, "2022" = 130, "2023" = 141)
b <- c("2018" = 50, "2019" = 61, "2020" = 44, "2021" = 52, "2022" = 66,
       "2023" = 70)
xcser(a, b)
#> xcser: 5 periods; r 0.9840288 (95% 0.7719537 to 0.9989935), p 0.002417117
#>  lag          r
#>   -3 -0.3061542
#>   -2 -0.4281115
#>   -1  0.1949278
#>    0  0.9840288
#>    1  0.3245041
#>    2 -0.4603044
#>    3 -0.3987087
xcser(a, b, dif = TRUE)$cor
#>           r        lo        hi          p n
#> 1 0.9734683 0.1922192 0.9994666 0.02653166 4
```
