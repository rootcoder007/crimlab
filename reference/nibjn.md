# Join the segments of NIBRS into one table

The National Incident-Based Reporting System (NIBRS) records each
incident in segments: the incident, its offenses, victims, offenders,
arrestees and property, each a table of the FBI's bulk files for a state
and year
([`fbiblk()`](https://rootcoder007.github.io/crimlab/reference/fbiblk.md)).
`nibjn()` joins them into one table at the unit of the analysis, with
the names of the offenses, and counts the rows that did not find their
partner. Counts at one unit do not carry to another: an incident with
two offenses and three victims is one incident, two offenses and, by the
victim-offense table, as many victim-offense pairs as the agency linked;
the FBI's README in each download warns not to assume that every offense
of an incident has every victim.

## Usage

``` r
nibjn(tabs, unit = c("offense", "incident", "victim"))
```

## Arguments

- tabs:

  The tables of one download: a named list of data frames. Nothing is
  fetched: the files are read by the caller
  ([`fbiblk()`](https://rootcoder007.github.io/crimlab/reference/fbiblk.md)
  gives their address).

- unit:

  `"offense"` (the default), `"incident"` or `"victim"`.

## Value

A data frame at the unit, one row per row of the unit's table
(`incident`, `offense`, or `victim_offense` for `"victim"`) in that
table's order: its own columns with their types as given, then the
offense's name columns (character), the counts (`noff`, `nvic`, `nofr`,
`narr`, `nprop`: integer numbers of rows of that segment with the same
key) and the columns of the joined tables. The attribute `unmatched` is
a named integer vector, in the order `incident`, `offense`, `victim`,
`label`, `segment`. For `"offense"` and `"victim"` the attribute `nolab`
(integer, equal to `unmatched["label"]`) is also left on the result.

## Details

`tabs` is a named list of data frames, read from the CSV files of one
download; the names are the file names without `.csv`, in any case, with
or without the `NIBRS_` prefix: `incident`, `offense`, `victim`,
`offender`, `arrestee`, `property`, `offense_type` and `victim_offense`
are used (others are ignored). Column names are read in lower case. The
keys are those of the FBI's database: `incident_id` links every segment
to its incident, `offense_id` and `victim_id` link `victim_offense` to
the offense and the victim, and `offense_code` links an offense to its
name in `offense_type`; in the files before the code was carried on the
offense (2010, for one) the offense has `offense_type_id`, which
`offense_type` turns into the code.

The units. `"incident"`: a row per incident, with the numbers of its
offenses, victims, offenders, arrestees and property records (`noff`,
`nvic`, `nofr`, `narr`, `nprop`), each only when `tabs` holds that
segment. `"offense"`: a row per offense, with its incident's columns,
its name, `crime_against` and `offense_category_name`, the number of its
victims (`nvic`, by `victim_offense` when given, else by `victim`) and
the incident's numbers of offenders and arrestees (`nofr`, `narr`), each
again only when `tabs` holds the table it is counted from. `"victim"`: a
row per victim-offense pair, with the victim's, the offense's and the
incident's columns and the offense's name. A column whose name the table
already has (`data_year`) is kept from the unit's own table; a pair
whose victim is missing takes its `incident_id` from its offense, and so
the incident's columns.

The attribute `unmatched` counts the rows left without a partner:
`incident` (rows of the unit whose incident is not in `incident`),
`offense` and `victim` (victim-offense pairs whose offense or victim is
missing), `label` (offenses whose code `offense_type` does not name) and
`segment` (rows of `victim`, `offender`, `arrestee` and `property` whose
incident is not in `incident`). A count above 0 is a download cut short,
a mix of years, or a table from another state.

Errors: `tabs` not a named list of data frames; a table the unit needs
missing (`incident` for every unit, `offense` for `"offense"`,
`offense`, `victim` and `victim_offense` for `"victim"`); a key column
missing; a key that repeats in the table it identifies; `unit` not one
of the three.

Offense is the FBI's spelling, in its codes, its names and the tables of
its files, and so in the units and columns here; the package writes
offence elsewhere.

## References

Federal Bureau of Investigation (2025). *2025.0 National Incident-Based
Reporting System User Manual* (document date 06/23/2025). Criminal
Justice Information Services Division, Uniform Crime Reporting Program.

Kaplan, J. (2025). *Decoding FBI Crime Data: Uniform Crime Reporting
(UCR) Program Data: An Opinionated Guide to FBI Data*.
<https://ucrbook.com/>

Maltz, M. D. and Targonski, J. (2002). A note on the use of county-level
UCR data. *Journal of Quantitative Criminology*, 18(3), 297-318.
[doi:10.1023/A:1016060020848](https://doi.org/10.1023/A%3A1016060020848)

## See also

[`fbiblk()`](https://rootcoder007.github.io/crimlab/reference/fbiblk.md)
for the files;
[`fbiget()`](https://rootcoder007.github.io/crimlab/reference/fbiget.md)
for the counts the interface serves.

## Examples

``` r
tabs <- list(
  NIBRS_incident = data.frame(incident_id = c(1, 2), agency_id = 7,
                              incident_hour = c(12, 3)),
  NIBRS_OFFENSE = data.frame(offense_id = c(11, 12, 21),
                             incident_id = c(1, 1, 2),
                             offense_code = c("13A", "290", "23H")),
  NIBRS_OFFENSE_TYPE = data.frame(
    offense_code = c("13A", "23H", "290"),
    offense_name = c("Aggravated Assault", "All Other Larceny",
                     "Destruction/Damage/Vandalism of Property"),
    crime_against = c("Person", "Property", "Property"),
    offense_category_name = c("Assault Offenses",
                              "Larceny/Theft Offenses",
                              "Destruction/Damage/Vandalism of Property")
  ),
  NIBRS_VICTIM = data.frame(victim_id = c(101, 201),
                            incident_id = c(1, 2), age_num = c(34, 61)),
  NIBRS_VICTIM_OFFENSE = data.frame(victim_id = c(101, 101, 201),
                                    offense_id = c(11, 12, 21))
)
nibjn(tabs)
#>   offense_id incident_id offense_code                             offense_name
#> 1         11           1          13A                       Aggravated Assault
#> 2         12           1          290 Destruction/Damage/Vandalism of Property
#> 3         21           2          23H                        All Other Larceny
#>   crime_against                    offense_category_name nvic agency_id
#> 1        Person                         Assault Offenses    1         7
#> 2      Property Destruction/Damage/Vandalism of Property    1         7
#> 3      Property                   Larceny/Theft Offenses    1         7
#>   incident_hour
#> 1            12
#> 2            12
#> 3             3
nibjn(tabs, "victim")
#>   victim_id offense_id incident_id age_num offense_code
#> 1       101         11           1      34          13A
#> 2       101         12           1      34          290
#> 3       201         21           2      61          23H
#>                               offense_name crime_against
#> 1                       Aggravated Assault        Person
#> 2 Destruction/Damage/Vandalism of Property      Property
#> 3                        All Other Larceny      Property
#>                      offense_category_name agency_id incident_hour
#> 1                         Assault Offenses         7            12
#> 2 Destruction/Damage/Vandalism of Property         7            12
#> 3                   Larceny/Theft Offenses         7             3
nibjn(tabs, "incident")
#>   incident_id agency_id incident_hour noff nvic
#> 1           1         7            12    2    1
#> 2           2         7             3    1    1
try(nibjn(tabs[-1]))
#> Error : nibjn: `tabs` has no table `incident`, which unit "offense" needs.
```
