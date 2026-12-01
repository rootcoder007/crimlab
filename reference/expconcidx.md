# Concentration index of exposure by income

Measures whether exposure to pollution is concentrated among
lower-income or higher-income people. The index runs from -1 (all the
exposure borne by the poorest) through 0 (exposure shared evenly across
income) to +1 (all of it borne by the richest); environmental-justice
analyses report it next to the burden.

## Usage

``` r
expconcidx(data, expo, income)

# S3 method for class 'expconcidx'
print(x, ...)
```

## Arguments

- data:

  A data frame with one row per person or area.

- expo, income:

  Column names (single strings): the exposure (a non-negative
  concentration) and the income measure (numeric).

- x:

  An object of class `expconcidx`.

- ...:

  Not used here.

## Value

A list of class `expconcidx` with `concidx` (a number in \\\[-1, 1\]\\),
`interpretation` (a sentence), `expomean`, `citation` and `extra`, a
list with `n` (rows used), `cov_h_R` (the covariance) and `curve`, a
data frame of the concentration curve: `population`, the cumulative
population share, poorest first, and `exposure`, the cumulative share of
total exposure.

## Details

Wagstaff, Paci and van Doorslaer (1991): \$\$CI = \frac{2}{\mu} \\
\mbox{cov}(h_i, R_i) = \frac{2}{n \mu} \sum_i (h_i - \mu)(R_i - \bar
R)\$\$ with \\h_i\\ the exposure, \\\mu\\ its mean, \\R_i = (rank_i -
0.5) / n\\ the fractional income rank (tied incomes share their average
rank, so the index does not depend on row order) and the population
covariance. Negative values mean lower-income units bear more exposure.
Both columns must be numeric: a factor or character income is refused
rather than ranked by its level codes, and exposures must be
non-negative.

Rows with a missing exposure or income are dropped. The interpretation
calls an index below -0.01 a burden on the poor, above 0.01 a burden on
the rich, and anything between an even distribution. Income only needs
an order: an amount, a quintile number or a rank all give the same
index.

## Setting and notation

Units \\i = 1, \dots, n\\ (the complete rows), exposure \\h_i \ge 0\\,
income \\u_i\\; \\rank_i\\ the mid-rank of \\u_i\\ (ties take the mean
of their ranks), \\R_i = (rank_i - 1/2) / n\\, \\\bar R\\ its mean
(1/2), \\\mu = \bar h\\. The concentration curve is the points \\(k / n,
\sum\_{j \le k} h\_{(j)} / \sum_j h_j)\\, \\k = 1, \dots, n\\, with the
units ordered by income and, among equal incomes, by exposure.

## Algorithm

Sort by income (stable), assign mid-ranks, compute the means with a
second correcting pass and the covariance with divisor \\n\\ (long
double sums), then \\CI = 2\\\mathrm{cov} / \mu\\; sort again with
exposure as the second key for the curve. \\O(n \log n)\\. Refused: an
exposure that is 0 everywhere (\\\mu = 0\\) and a single income level
(no ranking).

## Assumptions

Each row is one person or an area with the same weight: rows of areas of
different populations are not weighted by population here (repeat the
rows, or use people). No standard error is given (no delta-method or
regression-based variance is implemented). The index measures
association with the income order, not that income causes the exposure.

## References

Wagstaff, A., Paci, P. and van Doorslaer, E. (1991). On the measurement
of inequalities in health. *Social Science and Medicine*, 33(5),
545-557.
[doi:10.1016/0277-9536(91)90212-U](https://doi.org/10.1016/0277-9536%2891%2990212-U)

## Examples

``` r
d <- data.frame(exposure = c(30, 25, 20, 15, 10), income = 1:5)
ci <- expconcidx(d, "exposure", "income")
ci$concidx
#> [1] -0.2
ci$interpretation
#> [1] "CI = -0.2000. Pro-poor exposure burden: lower-income individuals bear disproportionately higher pollution."
try(expconcidx(data.frame(exposure = 1:3, income = c("a", "b", "c")),
               "exposure", "income"))
#> Error : expconcidx: `income` must be numeric, got character.
```
