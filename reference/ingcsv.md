# Read a delimited table from a file, with its record

`ingcsv()` reads a delimited table (comma separated, RFC 4180, or gzip
of one) by the same reader
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
uses, and attaches the provenance record of what was read: the path, the
size and SHA-256 of the bytes, the parser and its version, the columns
and the rows.

## Usage

``` r
ingcsv(path, cols = NULL)
```

## Arguments

- path:

  one file: a delimited table, or a gzip of one.

- cols:

  the columns to keep, matched without regard to case or underscores as
  [`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
  matches them. `NULL` keeps all.

## Value

A data frame of the columns asked for, with the attribute `"prov"`. Its
columns are character, integer or double as the values allow, by the
same rule
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
applies: a column becomes numeric only when every value in it is a plain
decimal number a number holds exactly as written.

## Details

The record is the attribute `"prov"`, the same shape the data service's
tables carry, so a table from a file and a table from the service are
described the same way, and
[`custseal()`](https://rootcoder007.github.io/crimlab/reference/custkey.md)
can tie either to a sealed folder.

## Examples

``` r
f <- tempfile(fileext = ".csv")
writeLines(c("id,score", "1,0.5", "2,0.7"), f)
x <- ingcsv(f)
attr(x, "prov")$sha256
#> [1] "eb33eb7b924f3f182fa6fe684a12e80013c309e7dea2705b64ecfdff07c8662a"
```
