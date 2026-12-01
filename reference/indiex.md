# Statistics Canada tables on Indigenous peoples, by subject

The tables of the project's open data service that hold what is most
often asked for about First Nations people, Metis and Inuit: health
indicators, perceived mental health, wellbeing, suicidal thoughts, the
census counts of population and of households, life expectancy and
infant mortality. `indiex()` finds the tables of one subject among those
[`indtabs()`](https://rootcoder007.github.io/crimlab/reference/indtabs.md)
lists, and with `load = TRUE` loads the first.

## Usage

``` r
indiex(
  name = c("health", "mentalhealth", "wellbeing", "suicide", "censuspop", "censushh",
    "lifeexp", "infantmort"),
  load = FALSE,
  base = getOption("crimlab.data", "https://data.crimlab.dev")
)
```

## Arguments

- name:

  The subject: `"health"`, `"mentalhealth"`, `"wellbeing"`, `"suicide"`,
  `"censuspop"`, `"censushh"`, `"lifeexp"` or `"infantmort"` (default
  `"health"`). The rule: the rows of
  [`indtabs()`](https://rootcoder007.github.io/crimlab/reference/indtabs.md)
  whose description matches, without regard to case, the regular
  expression of the subject: `health`
  `"health indicator|chronic condition|health characteristic"`,
  `mentalhealth` `"mental health"`, `wellbeing`
  `"well-?being|life satisfaction"`, `suicide` `"suicid"`, `censuspop`
  `"population|identity"`, `censushh` `"household|dwelling"`, `lifeexp`
  `"life expectancy"`, `infantmort` `"infant mortal"`; for `censuspop`
  and `censushh` only the keys starting `census2021_ipp/` are kept.
  "First" is the first in the manifest's order.

- load:

  `FALSE` (default) lists; `TRUE` loads the first table found, with
  [`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md).

- base:

  The address of the service, or of a mirror of it (a folder holding
  `manifest.json` and `<db>/<table>.csv.gz`, which may be a `file://`
  address). The default is `getOption("crimlab.data")`, or the project's
  service when that is not set.

## Value

The rows of
[`indtabs()`](https://rootcoder007.github.io/crimlab/reference/indtabs.md)
for the subject (same columns); with `load = TRUE`, the first of those
tables as
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
returns it. Without the internet, or when the publisher does not answer,
a message saying why and an invisible `NULL` (no error).

## Details

The package holds no data: the tables are Statistics Canada's, mirrored
by the service under the Statistics Canada Open Licence and loaded and
checked by
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md).
A subject is matched by words in a table's description, so a table the
service adds later is found without a new release; a subject with no
table there gives a data frame of no rows.

Errors: `name` not one of the subjects; `load` not `TRUE` or `FALSE`;
with `load`, a subject with no table; those of
[`indtabs()`](https://rootcoder007.github.io/crimlab/reference/indtabs.md)
and
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md).

## Other languages

The function is in the command line (`crimlab indiex ...`) and in the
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

[`indtabs()`](https://rootcoder007.github.io/crimlab/reference/indtabs.md),
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md);
[`sctidy()`](https://rootcoder007.github.io/crimlab/reference/sctidy.md)
and
[`scests()`](https://rootcoder007.github.io/crimlab/reference/scests.md)
to read a Statistics Canada table once loaded.

## Examples

``` r
# \donttest{
# needs the internet
indiex("mentalhealth")[, c("key", "rows")]
#>                               key    rows
#> 1 statcan_indigenous/tbl_41100011   38016
#> 2 statcan_indigenous/tbl_41100021  117936
#> 3 statcan_indigenous/tbl_41100067   84084
#> 4 statcan_indigenous/tbl_41100080 2675400
x <- indiex("lifeexp", load = TRUE)
# }
try(indiex("weather"))
#> Error : indiex: `name` must be one of "health", "mentalhealth", "wellbeing", "suicide", "censuspop", "censushh", "lifeexp", "infantmort", not "weather".
```
