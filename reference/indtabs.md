# The tables of the data service about Indigenous peoples

Lists the tables of the project's open data service drawn from
Statistics Canada's tables on Indigenous peoples and from the 2021
Census Indigenous Population Profile, with their descriptions, sizes and
licences, optionally those whose description matches a pattern.
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
loads one by its key.

## Usage

``` r
indtabs(
  pat = NULL,
  base = getOption("crimlab.data", "https://data.crimlab.dev")
)
```

## Arguments

- pat:

  A regular expression matched against the descriptions without regard
  to case, or `NULL` (the default: all tables).

- base:

  The address of the service, or of a mirror of it (a folder holding
  `manifest.json` and `<db>/<table>.csv.gz`, which may be a `file://`
  address). The default is `getOption("crimlab.data")`, or the project's
  service when that is not set.

## Value

A data frame with a row per table: `key` (character, the
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
key), `rows` (numeric, the table's row count as the manifest states it),
`description`, `licence` and `source` (character, from the manifest;
`""` where it states none). Without the internet, or when the publisher
does not answer, a message saying why and an invisible `NULL` (no
error).

## Details

Only openly licensed tables of aggregates are mirrored. The data of the
First Nations Information Governance Centre (the First Nations Regional
Health Survey and its companions) are governed by the OCAP principles of
ownership, control, access and possession, and are not; they are asked
for from the Centre.

Errors: `pat` not one non-empty string or not a valid regular
expression; those of
[`odls()`](https://rootcoder007.github.io/crimlab/reference/odtab.md).

The list is read from the service's manifest, one GET of
`<base>/manifest.json` (waiting at most 60 seconds), and filtered to the
keys starting `statcan_indigenous/` or `census2021_ipp/`; when the
service cannot be reached the call stops with an error and returns
nothing. No table is downloaded.

## Other languages

The function is in the command line (`crimlab indtabs ...`) and in the
Python, Go, Rust, Java and JavaScript bindings, by the same name and
arguments. There the request it makes and the reading of each answer are
the package's C++ code (cli/jweb.inc; R keeps its own reading and base
R's download functions, and reference cases check that both give the
same result from the same answers). The bytes are moved by each
language's standard library (Python `urllib`, Go `net/http`, Java
`java.net.http`, JavaScript `fetch()`); the command line and the Rust
crate fetch over https through noqtis when built with it, else through
the system's libcurl, loaded when needed, else refuse with "built
without HTTPS support: install noqtis and rebuild, or pass a saved
response" (`crimlab -V` names the transport). Each also runs from saved
answers (`crimlab -r FILE`, the argument `resp`) and from a fetch
function of the caller's. Each sends the User-Agent
`crimlab/<version> (+https://crimlab.dev)` and no other header of its
own, verifies certificates and host names, follows redirects only to the
same host and never from https to http, and keeps nothing but what R
keeps. noqtis speaks TLS 1.3 only: until it speaks TLS 1.2 its transport
cannot reach the hosts that offer nothing newer (Statistics Canada's
www150.statcan.gc.ca and the Socrata portals of New York City, Chicago
and Los Angeles, as of November 2026); libcurl and the standard
libraries can. R's fetching of a large file in chunks that a later call
continues is R's alone: elsewhere a file comes in one request, tried
again as R tries it.

## References

Statistics Canada (2023). *Indigenous Population Profile, 2021 Census of
Population*. Catalogue no. 98-510-X. Ottawa.

Statistics Canada. *Statistics Canada Open Licence*.
<https://www.statcan.gc.ca/en/reference/licence>

## See also

[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
and
[`odls()`](https://rootcoder007.github.io/crimlab/reference/odtab.md);
[`indiex()`](https://rootcoder007.github.io/crimlab/reference/indiex.md)
for the tables by subject.

## Examples

``` r
# \donttest{
# needs the internet
t <- indtabs("mental health")
t[, c("key", "rows")]
#>                               key    rows
#> 1 statcan_indigenous/tbl_41100011   38016
#> 2 statcan_indigenous/tbl_41100021  117936
#> 3 statcan_indigenous/tbl_41100067   84084
#> 4 statcan_indigenous/tbl_41100080 2675400
# }
try(indtabs(pat = ""))
#> Error : indtabs: `pat` must be one non-empty string.
```
