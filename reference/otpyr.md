# Person-year table of a restrictive confinement release

Reduces a placement-level release of Ontario's restrictive confinement
records (table a01 of the open data, one row per person, fiscal year,
pair of regions and alert configuration, with a count of placements) to
one row per person and fiscal year, carrying placement volatility
([`plcvol()`](https://rootcoder007.github.io/crimlab/reference/plcvol.md)),
alert complexity
([`alrtcx()`](https://rootcoder007.github.io/crimlab/reference/alrtcx.md))
and the covariates of Ruhela (2026): gender, age group, fiscal year and
regional cluster (the regions the person-year's records name, sorted and
joined by `" + "`).

## Usage

``` r
otpyr(
  x,
  cols = NULL,
  years = NULL,
  ord = "region",
  keep = c("100", "010", "110", "011", "111", "000"),
  base = getOption("crimlab.data", "https://data.crimlab.dev")
)
```

## Arguments

- x:

  A data frame, or the key of a table of the open data service.

- cols:

  The column names: a named character vector with any of `year`, `id`,
  `ra`, `rb`, `gender`, `age`, `mh`, `sr`, `sw`, `np` (the placements of
  the row), overriding the defaults.

- years:

  `NULL` for every fiscal year in `x`, or the years to keep.

- ord:

  The order of the records for
  [`plcvol()`](https://rootcoder007.github.io/crimlab/reference/plcvol.md)
  (default `"region"`).

- keep:

  The alert configurations counted by
  [`alrtcx()`](https://rootcoder007.github.io/crimlab/reference/alrtcx.md):
  three-digit codes of the flags `mh`, `sr`, `sw` in that order, 1 for
  yes (default the six of the release,
  `c("100", "010", "110", "011", "111", "000")`).

- base:

  The data service, for a key (see
  [`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)).

## Value

A data frame of class `otpyr`, one row per person-year, in the order
[`plcvol()`](https://rootcoder007.github.io/crimlab/reference/plcvol.md)
gives them: `id` (the identifier of the release), `year` (the fiscal
year), `n` (rows of the release), `np` (placements, the sum of the
column `np`), `within`, `across` and `vm` (the changes of region within
a record, between records, and their sum, as
[`plcvol()`](https://rootcoder007.github.io/crimlab/reference/plcvol.md)
counts them), `ac` (distinct alert configurations among `keep`), `cx` (1
when `ac` is 2 or more, else 0) and `anyal` (1 when any record carries
an alert), as
[`alrtcx()`](https://rootcoder007.github.io/crimlab/reference/alrtcx.md)
counts them, `gender` and `age` (those of the person-year's first row)
and `rc` (the regional cluster). Attributes: `years` (the fiscal years
kept), `drop` (the rows dropped) and `ord`. Printing shows, per fiscal
year, the person-years and the means of `cx` and `vm`.

The counts describe records, not people: a high volatility or complexity
is a feature of how placements were recorded in a year, not a finding
about the person behind an identifier. Without the internet, or when the
publisher does not answer, a message saying why and an invisible `NULL`
(no error).

## Details

`x` is the table, or a key of the open data service read by
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md).
Columns are found by `cols`, whose defaults are the names the release
has always used, matched without regard to case or underscores, so the
publisher's `end_fiscal_year` finds `EndFiscalYear`. The fiscal years
are those in the data; `years` keeps some of them. Identifiers are
reassigned every fiscal year in the release, so the person-year is the
unit, never the person.

Rows missing any column used are dropped and counted (attribute `drop`);
an alert flag that is neither yes nor no (nor 1 or 0) is a missing one.
Alert complexity counts the six configurations the release shows
(`keep`), as the published analysis does.

**Setting and notation.** A release row \\r\\ carries a person-year
\\(i, t)\\ (identifier and fiscal year), the regions \\A_r\\ at
placement and \\B_r\\ of the most recent placement, the flags
\\(f\_{r1}, f\_{r2}, f\_{r3})\\ of `mh`, `sr`, `sw` and the placement
count \\N_r\\ (`np`). For the rows \\R\_{it}\\ of person-year \\(i,
t)\\, \\n = \|R\_{it}\|\\, \\\mathrm{np} = \sum\_{r \in R\_{it}} N_r\\,
`within`, `across`, `vm` are \\v\\ of
[`plcvol()`](https://rootcoder007.github.io/crimlab/reference/plcvol.md)
and `ac`, `cx`, `anyal` those of
[`alrtcx()`](https://rootcoder007.github.io/crimlab/reference/alrtcx.md)
on the same rows, and \$\$\mathrm{rc} =
\mathrm{join}\big(\mathrm{sort}\\A_r, B_r : r \in R\_{it}\\, \text{" +
"}\big)\$\$ (the distinct regions, sorted bytewise); `gender` and `age`
are those of the first row of the person-year. The printed yearly means
are \\\bar{\mathrm{cx}}\_t\\ and \\\bar v_t\\ over the person-years of
year \\t\\; the pooled mean over years is \\\sum_t m_t \bar v_t / \sum_t
m_t\\, \\m_t\\ the person-years of year \\t\\, that is the mean over all
person-years: `proof("otpyr")`.

**Algorithm.** The columns are matched, the rows with any used column
missing (or a flag in none of the accepted forms) dropped, so both
counts see the same rows;
[`plcvol()`](https://rootcoder007.github.io/crimlab/reference/plcvol.md)
and
[`alrtcx()`](https://rootcoder007.github.io/crimlab/reference/alrtcx.md)
run on the kept rows with the key (identifier, year), and their
person-years must agree. One ordering of the rows, \\O(n \log n)\\;
nothing is estimated, so there is no variance.

**Assumptions.** An identifier names one person within a fiscal year
only (the release reassigns them); rows of the release are complete
records of placements. The release has no dates, so `across` rests on
the order `ord` imposes.

The release is the Ontario Ministry of the Solicitor General's, in the
Ontario Data Catalogue under the Open Government Licence - Ontario (see
[`ckanres()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md));
the package holds none of it. With a key, `x` is loaded by
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
(its requests, checks and errors); with a data frame nothing is fetched.

## References

Ruhela, V. S. (2026). rmoriebricklayer: Reproducible Data Capsules with
Provenance. R package version 1.1.1.
[doi:10.32614/CRAN.package.rmoriebricklayer](https://doi.org/10.32614/CRAN.package.rmoriebricklayer)

Ruhela, V. S. (2026). Alert complexity and placement volatility in
Ontario restrictive confinement data. Major research paper, Centre for
Criminology and Sociolegal Studies, University of Toronto.

## Examples

``` r
d <- data.frame(
  EndFiscalYear = c(2025, 2025, 2025, 2026, 2026),
  UniqueIndividual_ID = c("a", "a", "b", "a", "c"),
  Region_AtTimeOfPlacement = c("East", "West", "East", "North", "East"),
  Region_MostRecentPlacement = c("East", "West", "East", "East", "East"),
  Gender = "Male", Age_Category = "25 to 49",
  MentalHealth_Alert = c("Yes", "No", "No", "No", "Yes"),
  SuicideRisk_Alert = "No", SuicideWatch_Alert = "No",
  Number_Of_Placements = c(3, 1, 2, 4, 1)
)
otpyr(d)
#> otpyr: 4 person-years, fiscal years 2025-2026 (2)
#>  year py  cx  vm
#>  2025  2 0.5 0.5
#>  2026  2 0.0 0.5
```
