# Placement volatility events by fiscal year

The year-over-year table of placement volatility (Ruhela 2026, Appendix
E, Table E15) from the person-year table: for each fiscal year the
regional changes (`vm` summed), placements, person-years, the rates of
changes per 1,000 placements and per 1,000 person-years with exact
Poisson intervals, each year's share of all changes, and the percent
changes from the previous year of the count and of both rates. With
\\n\\ the year's changes, \\E\\ its placements (or person-years) and
\\\alpha = 1 - level\\, the rate and its exact (Garwood 1936) interval
are \$\$1000 \\ \frac{n}{E}, \qquad \Big\[\\ 1000 \\
\frac{G^{-1}(\alpha/2; n)}{E}, \\ 1000 \\ \frac{G^{-1}(1 - \alpha/2; n +
1)}{E} \\\Big\],\$\$ \\G^{-1}(p; s)\\ the \\p\\ quantile of the gamma
distribution of shape \\s\\ and scale 1, so a count of 0 has lower limit
0. The percent change of a value \\v\\ is \\100 (v_t / v\_{t-1} - 1)\\,
`NA` in the first year. A year with no placement is refused: its rate
per placement has no denominator.

## Usage

``` r
cxyoy(x, level = 0.95, ...)
```

## Arguments

- x:

  A person-year table from
  [`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md),
  or what
  [`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md)
  takes (a data frame of the release or a table key).

- level:

  The confidence level of the gamma intervals of both rates: one number
  strictly between 0 and 1. Default `0.95`.

- ...:

  Passed to
  [`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md)
  when `x` is not a person-year table.

## Value

A data frame of class `cxyoy`, one row per fiscal year: `year`, `vm`,
`np`, `py`, `rnp`, `rnplo`, `rnphi` (per 1,000 placements), `rpy`,
`rpylo`, `rpyhi` (per 1,000 person-years), `share`, `dvm`, `drnp`,
`drpy` (percent changes from the previous year).

## Details

The two rates can disagree in direction: placements per person-year move
too, and the placement denominator absorbs their growth.

## Setting and notation

Fiscal years \\t\\, changes \\n_t\\, placements and person-years
\\E_t\\, \\\alpha\\ as above; the share of a year is \\n_t / \sum_s
n_s\\.

## Algorithm

Sums by year, the rates, the gamma quantiles
([`qgamma()`](https://rdrr.io/r/stats/GammaDist.html)) for the limits,
and the percent changes from the year before in the table's order.
Closed forms.

## Assumptions

The interval treats the year's changes as a Poisson count with the
denominator fixed; changes cluster in people (one person moved many
times), which makes the counts overdispersed and the intervals too
narrow.

`proof("cxyoy")` names the machine-checked theorems behind this measure.

## References

Ruhela, V. S. (2026). rmoriebricklayer: Reproducible Data Capsules with
Provenance. R package version 1.1.1.
[doi:10.32614/CRAN.package.rmoriebricklayer](https://doi.org/10.32614/CRAN.package.rmoriebricklayer)

Ruhela, V. S. (2026). Alert complexity and placement volatility in
Ontario restrictive confinement data. Major research paper, Centre for
Criminology and Sociolegal Studies, University of Toronto.

Garwood, F. (1936). Fiducial limits for the Poisson distribution.
*Biometrika*, 28(3-4), 437-442.
[doi:10.1093/biomet/28.3-4.437](https://doi.org/10.1093/biomet/28.3-4.437)

## See also

[`cxvol()`](https://rootcoder007.github.io/crimlab/reference/cxvol.md),
[`otpyr()`](https://rootcoder007.github.io/crimlab/reference/otpyr.md)

## Examples

``` r
p <- data.frame(year = rep(2024:2026, c(50, 60, 70)), vm = rpois(180, 0.2),
                np = rpois(180, 20) + 1)
cxyoy(p)
#> cxyoy: regional changes per fiscal year
#>  year vm   np py   rnp rnplo rnphi   rpy rpylo rpyhi  share     dvm   drnp
#>  2024 16 1064 50 15.04 8.595 24.42 320.0 182.9 519.7 0.3556      NA     NA
#>  2025 14 1218 60 11.49 6.284 19.29 233.3 127.6 391.5 0.3111 -12.500 -23.56
#>  2026 15 1493 70 10.05 5.623 16.57 214.3 119.9 353.4 0.3333   7.143 -12.59
#>     drpy
#>       NA
#>  -27.083
#>   -8.163
```
