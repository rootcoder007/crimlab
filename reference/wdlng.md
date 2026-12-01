# Reshape a wide panel to one row per person and period, and back

A panel survey is often released wide: one row per person and one column
per item and period, the period written in the column's name, as
`DESTROY_CY14`, `ASSAULT_CY15` (an item, a separator `"_"`, a prefix
`"CY"` and the period, here the calendar year in which the respondent
was 14 and 15 in the recidivism file of the National Longitudinal Survey
of Youth 1997, ICPSR 34562). `wdlng()` turns such a table into one row
per person and period, with one column per item: the form that
[`crcar()`](https://rootcoder007.github.io/crimlab/reference/crcar.md)
and
[`gbtrj()`](https://rootcoder007.github.io/crimlab/reference/gbtrj.md)
take. With `long = FALSE` it does the reverse.

## Usage

``` r
wdlng(
  d,
  id,
  sep = "_",
  prefix = "CY",
  pos = c("end", "start"),
  long = TRUE,
  time = "time",
  keep = NULL,
  codes = TRUE
)
```

## Arguments

- d:

  The panel: a data frame.

- id:

  The name of the column that identifies a person.

- sep:

  The text between the item and the prefix of the period (default
  `"_"`).

- prefix:

  The text before the period's digits (default `"CY"`; `""` for none).

- pos:

  `"end"` (the period at the end of the name, the default) or `"start"`.

- long:

  `TRUE` (the default) for wide to long, `FALSE` for long to wide.

- time:

  The name of the period column: made in the long result, read when
  `long = FALSE` (default `"time"`).

- keep:

  `NULL` or the names of columns measured once per person, repeated on
  each of the person's rows.

- codes:

  `TRUE` (the default) turns labelled codes such as `"(0) No"` into
  their numbers, in the item columns and the `keep` columns alike;
  `FALSE` keeps the text everywhere.

## Value

With `long = TRUE`, a data frame of one row per person and period, in
the order of the persons and then of the periods: `id`, `time`, the
`keep` columns, then one column per item in the order of their first
column; attribute `"unparsed"` (character, the names left out; empty
when none). `time` is numeric; a code column is numeric, any other item
column keeps its type. Persons are in their order in `d`. With
`long = FALSE`, a data frame of one row per person: `id`, `keep`, then
for each item one column per period.

## Details

A column's name is read as `<item><sep><prefix><period>` (`pos = "end"`,
the default) or `<prefix><period><sep><item>` (`pos = "start"`), the
period being one or more digits, read as a number (so `"04"` is the
period 4). `sep` and `prefix` are plain text, not patterns, and either
may be empty. A column whose name does not have that form, and is
neither `id` nor in `keep`, is left out and listed in the attribute
`"unparsed"` of the result: a variable measured once (sex, year of
birth) belongs in `keep`, which repeats it on every row of the person.

Every person gets a row for every period found in any column name; an
item not measured in a period (a question asked in some years only) is
`NA` there, so missing periods stay visible. With `codes = TRUE` (the
default) a text column whose values are all labelled codes, as
`"(1) Yes"`, or empty, becomes the numbers of the codes, an empty value
`NA`: the form of the ICPSR text exports.

Back to wide (`long = FALSE`), each column other than `id`, `time` and
`keep` becomes one column per period, named in the same pattern (the
period written as R writes the number); `keep` takes each person's first
value.

Errors: `d` not a data frame; `id`, `time` or a `keep` name that is not
a column; `sep` or `prefix` not one piece of text; no column whose name
has the pattern; two columns for one item and period; an item named as
`id`, `time` or a `keep` column; a person with two rows for one period
(`long = FALSE`); `time` not numeric.

## References

United States Department of Justice, Office of Justice Programs, Bureau
of Justice Statistics (2014). *Recidivism in the National Longitudinal
Survey of Youth 1997 - Standalone Data (Rounds 1 to 13)*, ICPSR 34562,
version 1. Inter-university Consortium for Political and Social
Research.
[doi:10.3886/ICPSR34562.v1](https://doi.org/10.3886/ICPSR34562.v1)

## See also

[`crcar()`](https://rootcoder007.github.io/crimlab/reference/crcar.md)
and
[`gbtrj()`](https://rootcoder007.github.io/crimlab/reference/gbtrj.md)
for the long form;
[`trnmat()`](https://rootcoder007.github.io/crimlab/reference/trnmat.md)
for moves between states.

## Examples

``` r
d <- data.frame(
  PUBID = 1:3, SEX = c("(1) Male", "(2) Female", "(1) Male"),
  DESTROY_CY14 = c("(0) No", "(1) Yes", ""),
  DESTROY_CY15 = c("(1) Yes", "(0) No", "(0) No"),
  ASSAULT_CY15 = c("(0) No", "", "(1) Yes")
)
l <- wdlng(d, id = "PUBID", keep = "SEX")
l
#>   PUBID time SEX DESTROY ASSAULT
#> 1     1   14   1       0      NA
#> 2     1   15   1       1       0
#> 3     2   14   2       1      NA
#> 4     2   15   2       0      NA
#> 5     3   14   1      NA      NA
#> 6     3   15   1       0       1
attr(wdlng(d, id = "PUBID"), "unparsed")
#> [1] "SEX"
wdlng(l, id = "PUBID", keep = "SEX", long = FALSE)
#>   PUBID SEX DESTROY_CY14 DESTROY_CY15 ASSAULT_CY14 ASSAULT_CY15
#> 1     1   1            0            1           NA            0
#> 2     2   2            1            0           NA           NA
#> 3     3   1           NA            0           NA            1
try(wdlng(d, id = "ID"))
#> Error : wdlng: no column named ID.
```
