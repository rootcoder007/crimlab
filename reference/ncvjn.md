# Join the household, person and incident files of the NCVS

The National Crime Victimization Survey (NCVS) of the United States
comes as three files: one record per household per interview, one per
person aged 12 or older per interview, one per victimisation reported. A
household is identified by `IDHH`, a person by `IDPER`, and an interview
(a reporting period: households are interviewed every six months for
three years) by `YEARQ`, the year and quarter; a household or person
record is unique only with `YEARQ` (Shook-Sa, Couzens and Berzofsky
2015, section 1). `ncvjn()` joins them at the unit asked for and
attaches the weights of that unit under plain names, with the series
count of the Bureau of Justice Statistics (BJS).

## Usage

``` r
ncvjn(
  inc,
  per = NULL,
  hh = NULL,
  unit = c("incident", "person", "household"),
  cap = 10
)
```

## Arguments

- inc:

  The incident file: a data frame with `IDHH`, `IDPER`, `YEARQ`,
  `WGTVICCY` and `V4016` to `V4019`.

- per:

  `NULL` or the person file: `IDHH`, `IDPER`, `YEARQ`, `WGTPERCY`.

- hh:

  `NULL` or the household file: `IDHH`, `YEARQ`, `WGTHHCY`.

- unit:

  `"incident"` (the default), `"person"` or `"household"`.

- cap:

  The most victimisations a series counts for: a whole number from 6, 10
  by default (BJS since 2012).

## Value

A data frame at the unit, with the weights named above, and the
attribute `"unmatched"`: a named count, for `unit = "incident"` the
incidents without a person record (`per`) and without a household record
(`hh`); for the other units the incidents without a record of the unit
(`inc`) and, for `"person"`, the person records without a household
record (`hh`).

## Details

`unit = "incident"`: a row per record of `inc`, with the columns of the
person record (`IDPER`, `YEARQ`) and of the household record (`IDHH`,
`YEARQ`) that `inc` does not already have. `unit = "person"`: a row per
record of `per`, with its household's columns and `nvic` and `vwt`, the
series-adjusted count of the person's victimisations in that interview
and the sum of their series-adjusted weights (0 without any).
`unit = "household"`: a row per record of `hh`, with `nvic` and `vwt`
over every victimisation reported in the household in that interview,
personal ones included.

The weights (collection-year weights, the ones BJS uses for annual
estimates): `whh`, the household weight `WGTHHCY`; `wper`, the person
weight `WGTPERCY`; `wvic`, the victimisation weight `WGTVICCY`; `nser`,
the series count; and `wser = wvic * nser`, the series-adjusted
victimisation weight. A series is six or more similar victimisations the
respondent cannot tell apart, recorded once; BJS counts it as the number
reported (`V4016`), at most `cap` (10), and as 6 when the number is not
known (`V4016` 997 or 998). A record is not a series when `V4017` is 1
or 8, `V4018` 2 or 8, or `V4019` 1 or 8 (Shook-Sa, Couzens and Berzofsky
2015, appendix A; Lauritsen et al. 2012). In symbols, the series count
and the series-adjusted weight of victimisation \\l\\ are \$\$s_l =
\begin{cases} 1 & \textrm{not a series,} \\ \min(V4016_l, \mathrm{cap})
& \textrm{a series, } V4016_l \textrm{ known,} \\ 6 & \textrm{a series,
} V4016_l \textrm{ 997, 998 or missing,} \end{cases} \qquad w^{ser}\_l =
\mathrm{WGTVICCY}\_l \\ s_l.\$\$ With the concatenated file of ICPSR
38604, `wser` equals its `SERIES_WEIGHT`; its `SERIES_IWEIGHT`, when
present, is kept as `winc`. For `unit = "person"` and `"household"`,
`year` is the collection year, the year of `YEARQ`; the incident unit
has no `year` column.

Coded variables may be numbers or the labelled text of the ICPSR exports
(`"(1) 1-5 incidents (not a \"series\")"`): the number in brackets is
the code.

Notation, algorithm and assumptions: records \\l\\ of `inc` matched to
interviews by (`IDHH`, `IDPER`, `YEARQ`) or (`IDHH`, `YEARQ`); one keyed
merge, nothing estimated. It assumes the keys identify interviews as the
codebook says and that the series rule above is BJS's for the years
joined.

Errors: a table that is not a data frame; a key or weight column
missing; `per` missing for `unit = "person"`, `hh` for
`unit = "household"`; `cap` not a whole number from 6.

## References

Shook-Sa, B., Couzens, G. L. and Berzofsky, M. (2015). *User's Guide to
National Crime Victimization Survey (NCVS) Direct Variance Estimation*.
NCJ 249474. Bureau of Justice Statistics, Washington, DC.

Lauritsen, J. L., Owens, J. G., Planty, M., Rand, M. R. and Truman, J.
L. (2012). *Methods for Counting High-Frequency Repeat Victimizations in
the National Crime Victimization Survey*. NCJ 237308. Bureau of Justice
Statistics, Washington, DC.

United States, Bureau of Justice Statistics (2023). *National Crime
Victimization Survey, Concatenated File, \[United States\], 1992-2022*.
ICPSR 38604, version 1. Inter-university Consortium for Political and
Social Research.
[doi:10.3886/ICPSR38604.v1](https://doi.org/10.3886/ICPSR38604.v1)

## See also

[`ncvrt()`](https://rootcoder007.github.io/crimlab/reference/ncvrt.md)
for victimisation rates;
[`rptvic()`](https://rootcoder007.github.io/crimlab/reference/rptvic.md)
for repeat victimisation.

## Examples

``` r
hh <- data.frame(IDHH = c("h1", "h2"), YEARQ = 2022.1,
                 WGTHHCY = c(1500, 1700))
per <- data.frame(IDHH = c("h1", "h1", "h2"), IDPER = c("p1", "p2", "p3"),
                  YEARQ = 2022.1, WGTPERCY = c(1400, 1600, 1800))
inc <- data.frame(
  IDHH = c("h1", "h1", "h2"), IDPER = c("p1", "p1", "p3"),
  YEARQ = 2022.1, WGTVICCY = c(2800, 2800, 3600),
  V4016 = c(1, 12, 1), V4017 = c("(1) 1-5 incidents", "(2) 6 or more",
  "(1) 1-5 incidents"), V4018 = c(NA, "(1) Similar", NA),
  V4019 = c(NA, "(2) No (is a series)", NA), V4529 = c(17, 20, 56)
)
ncvjn(inc, per, hh)
#>   IDHH IDPER  YEARQ WGTVICCY V4016             V4017       V4018
#> 1   h1    p1 2022.1     2800     1 (1) 1-5 incidents        <NA>
#> 2   h1    p1 2022.1     2800    12     (2) 6 or more (1) Similar
#> 3   h2    p3 2022.1     3600     1 (1) 1-5 incidents        <NA>
#>                  V4019 V4529 wvic nser  wser WGTPERCY wper WGTHHCY  whh
#> 1                 <NA>    17 2800    1  2800     1400 1400    1500 1500
#> 2 (2) No (is a series)    20 2800   10 28000     1400 1400    1500 1500
#> 3                 <NA>    56 3600    1  3600     1800 1800    1700 1700
ncvjn(inc, per, hh, unit = "person")
#>   IDHH IDPER  YEARQ WGTPERCY wper nvic   vwt WGTHHCY  whh year
#> 1   h1    p1 2022.1     1400 1400   11 30800    1500 1500 2022
#> 2   h1    p2 2022.1     1600 1600    0     0    1500 1500 2022
#> 3   h2    p3 2022.1     1800 1800    1  3600    1700 1700 2022
try(ncvjn(inc, unit = "person"))
#> Error : ncvjn: `per` is needed for unit "person".
```
