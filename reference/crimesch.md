# Put an incident table into crimlab's internal form

Takes a table of recorded offences carrying the eleven columns that open
crime data tables use and returns it in the form every model in the
package reads: one row per offence, the date a `Date`, the three count
columns integers, the four descriptors text, the coordinates numbers,
and a WKT `POINT` from
[`ptwkt()`](https://rootcoder007.github.io/crimlab/reference/ptwkt.md).

## Usage

``` r
crimesch(d)
```

## Arguments

- d:

  A data frame with the eleven columns above. Further columns are
  allowed and are carried through unchanged.

## Value

A data frame with one row per offence and these columns, in this order:

- `uid`, character: the source's identifier of the offence.

- `date`, `Date`: `date_single`, or the date `year`, `month` and `day`
  name, or `NA`.

- `year`, `month`, `day`, integer.

- `offence_against`, `offence_group`, `offence_code`, `location_type`,
  character.

- `longitude`, `latitude`, numeric, `NA` where the source has none.

- `geometry`, character: WKT `POINT` from
  [`ptwkt()`](https://rootcoder007.github.io/crimlab/reference/ptwkt.md),
  `NA` where a coordinate is missing.

The columns of `d` not named above follow these, unchanged.

## Details

The eleven columns are `uid`, `year`, `month`, `day`, `date_single`,
`offence_against`, `offence_group`, `offence_code`, `location_type`,
`longitude` and `latitude`, in that order. They are Matt Ashby's, from
the `crimedata` package (MIT licensed); crimlab takes the names and
gives him the credit, and nothing else: it neither imports nor suggests
that package, and no code here calls it.

A column of the eleven that is absent is an error naming it, and every
absent column is named at once, before anything is converted: a table of
eight, or of eleven other columns under familiar names, is refused
rather than filled in with a guess. So is a column that does not hold
what its name says, such as a longitude of `"north"`.

The date is `date_single` wherever that column gives one, and otherwise
the date the `year`, `month` and `day` columns name together; a row with
neither gives `NA`, not a guess at the year's first of January. Both
forms are in the source because a table merged from several publishers
has both: one agency records a single date, another only the three
parts.

## See also

[`ptwkt()`](https://rootcoder007.github.io/crimlab/reference/ptwkt.md),
which the geometry column comes from.

## Examples

``` r
d <- data.frame(
  uid = "a1", year = 2020L, month = 1L, day = 5L,
  date_single = as.Date("2020-01-05"),
  offence_against = "person", offence_group = "violent",
  offence_code = "11", location_type = "street",
  longitude = -73.95, latitude = 40.8
)
crimesch(d)
#>   uid       date year month day offence_against offence_group offence_code
#> 1  a1 2020-01-05 2020     1   5          person       violent           11
#>   location_type longitude latitude            geometry
#> 1        street    -73.95     40.8 POINT (-73.95 40.8)
```
