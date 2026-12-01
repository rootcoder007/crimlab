# Constant reporters of a reporting panel

The units (agencies reporting to a national crime statistics programme,
say) that report at least `minrep` months in every year from `y0` to
`y1`. A year without a record of the unit, or with too few months,
disqualifies it, whatever other units do that year. Counts over time are
comparable only on such a constant panel; a trend from all reporters
mixes change in crime with change in who reports.

## Usage

``` r
rptc(unit, year, rep, y0, y1, minrep = 12)
```

## Arguments

- unit:

  The unit of each record: labels, no missing values.

- year:

  The year of each record: whole numbers.

- rep:

  The months reported in each record: whole numbers.

- y0, y1:

  The first and last years, `y0 <= y1`, from 0.

- minrep:

  The fewest months that count as reporting: a whole number from 0
  (default 12).

## Value

A data frame with one row per unit (sorted): `unit` and `const` (`TRUE`
for a constant reporter).

## Details

With records \\(u_r, t_r, m_r)\\ (unit, year, months reported), unit
\\u\\ is a constant reporter when \$\$\forall t \in \\y_0, \dots,
y_1\\\\ \exists r : u_r = u,\\ t_r = t,\\ m_r \ge \mathrm{minrep},\$\$
so one qualifying record in a year suffices even when another record of
the same unit and year falls short (records are not summed), and records
outside \\\[y_0, y_1\]\\ are ignored. Units appear once each, sorted; no
imputation is made for the months not reported (Maltz 1999 discusses
imputation).

**Notation.** Records \\r\\ with unit \\u_r\\, year \\t_r\\ and months
\\m_r\\, as in the display above.

**Algorithm.** A table of units by years in \\\[y_0, y_1\]\\ is marked
from each qualifying record in one pass; a unit is constant when every
year of its row is marked.

**Assumptions.** A month reported is taken as complete; the months a
unit reports need not be the same months each year. The function does
not judge whether the reports are complete, only whether enough months
were reported.

## References

Maltz, M. D. (1999). *Bridging Gaps in Police Crime Data*. Bureau of
Justice Statistics, NCJ 176365.
<https://bjs.ojp.gov/content/pub/pdf/bgpcd.pdf>

## Examples

``` r
rptc(unit = c("a", "a", "b", "b", "b"), year = c(2020, 2021, 2020, 2021,
     2021), rep = c(12, 12, 12, 6, 12), y0 = 2020, y1 = 2021)
#>   unit const
#> 1    a  TRUE
#> 2    b  TRUE
```
