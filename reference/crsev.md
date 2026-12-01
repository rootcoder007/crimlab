# Severity-weighted crime index

Police-reported crime weighted by seriousness, as the Crime Severity
Index of Statistics Canada is built (Wallace et al. 2009): each
offence's count is multiplied by its weight (there, the incarceration
rate of the offence times its mean prison sentence in days), the
products are summed for each unit (a city, a neighbourhood) and period,
divided by the population and expressed against a base cell as 100.

## Usage

``` r
crsev(
  x,
  off,
  w,
  unit = NULL,
  time = NULL,
  pop = NULL,
  per = 1e+05,
  base = NULL,
  sent = NULL
)
```

## Arguments

- x:

  The counts: numbers from 0, one per row.

- off:

  The offence of each row: labels.

- w:

  The weight of each offence: numbers from 0, named by offence (names of
  offences that do not occur are ignored) or in the order of the
  offences (a factor's levels, or the sorted labels).

- unit:

  `NULL` or the unit of each row: labels.

- time:

  `NULL` or the period of each row: labels.

- pop:

  `NULL` or the population of each row's unit and period, the same on
  all its rows: positive numbers.

- per:

  The rates are per `per` people: one positive number.

- base:

  `NULL`, or the row of the result whose index is 100.

- sent:

  `NULL`, or the mean sentence of each offence in the same form as `w`;
  the weights are then `w * sent` (an incarceration rate times a mean
  sentence length).

## Value

An object of class `crsev`, a list: `tab`, a data frame with one row per
unit and period (in the order of the units, then the periods): `unit`
and `time` when given, `count` (the counts summed), `sev` (the weighted
sum), with `pop` also `pop`, `rate` and `srate` (the count and the
weighted sum per `per` people), and with `base` also `idx` (`srate`, or
`sev` without `pop`, as 100 times its ratio to the base row's); `w`, the
weights used (`off`, `w`); `per` and `base`.

## Details

Give one row per unit, period and offence (rows that repeat a unit,
period and offence add up); an offence with no row in a cell counts 0
there. Beside the weighted rate the plain count rate shows whether the
mix of offences moved, not only their number.

For cell \\c\\ (a unit and period) with counts \\x\_{co}\\ of offence
\\o\\, weights \\w_o\\ (times \\s_o\\ with `sent`) and population
\\P_c\\, \$\$\mathrm{sev}\_c = \sum_o w_o x\_{co}, \qquad
\mathrm{srate}\_c = \mathrm{per} \cdot \mathrm{sev}\_c / P_c, \qquad
\mathrm{idx}\_c = 100\\ \mathrm{srate}\_c / \mathrm{srate}\_b,\$\$ \\b\\
the base row (`sev` in place of `srate` without `pop`; `idx` is `NA`
when the base is 0). Statistics Canada's own index uses its published
weights, updated every five years, and a fixed base year; an index from
other weights is comparable only with itself.

Errors: `x` below 0, or `off`, `unit`, `time`, `pop` not one value per
row; `w` or `sent` below 0, unnamed and not one per offence, or missing
an offence that occurs; `pop` not positive or not constant within a
cell; `per` not above 0; `base` not a row of the result.

## Setting and notation

Cells \\c\\ (unit by period), offences \\o\\, counts \\x\_{co}\\ (rows
of a cell and offence summed), weights \\w_o\\ (times \\s_o\\),
population \\P_c\\ and `per`; \\b\\ the base cell; `count` is \\\sum_o
x\_{co}\\ and `rate` \\\mathrm{per} \sum_o x\_{co} / P_c\\.

## Algorithm

Rows are summed by cell and offence, the weights matched by name (or
position), the sums and rates formed, and the index taken against the
base row. Closed forms.

## Assumptions

The weights stand for seriousness; with sentencing weights they carry
the sentencing practice of the period they come from. Counts of
different offences recorded under different rules (the most serious
violation of an incident) are added as they are.

## References

Wallace, M., Turner, J., Matarazzo, A. and Babyak, C. (2009). *Measuring
Crime in Canada: Introducing the Crime Severity Index and Improvements
to the Uniform Crime Reporting Survey*. Statistics Canada, catalogue
85-004-X. <https://www150.statcan.gc.ca/n1/en/catalogue/85-004-X2009001>

## See also

[`zcomp()`](https://rootcoder007.github.io/crimlab/reference/zcomp.md)
for an index of standardised counts.

## Examples

``` r
d <- data.frame(city = rep(c("A", "B"), each = 2),
                off = rep(c("theft", "robbery"), 2),
                n = c(10, 2, 8, 3), pop = 1000)
crsev(d$n, d$off, c(theft = 1, robbery = 50), unit = d$city,
      pop = d$pop, base = 1)
#> crsev: severity-weighted counts and rates per 1e+05, index 100 at row 1
#>  unit count sev  pop rate srate      idx
#>     A    12 110 1000 1200 11000 100.0000
#>     B    11 158 1000 1100 15800 143.6364
```
