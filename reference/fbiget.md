# Counts from the FBI's Crime Data Explorer

Asks the interface (API) of the FBI's Crime Data Explorer for counts and
rates of crime by month, of the nation, a state or an agency, and
returns them as a tidy table. The counts are those the FBI publishes; as
works of the United States government they are not subject to copyright
in the United States (17 U.S.C. 105), and the Explorer's own terms apply
to the use of the interface. `what` is one of the interface's groups:
`"summarized"` (offenses and clearances of the Summary Reporting
System), `"arrest"`, `"hate"` (hate crime by bias), `"nibrs"` (offenses
of the National Incident-Based Reporting System), `"shr"` (expanded
homicide data), `"property"` (expanded property data, the supplement to
Return A), `"pe"` (police employees, by year) and `"agency"` (the
agencies of a state, with their ORI codes).

## Usage

``` r
fbiget(
  what = c("summarized", "arrest", "hate", "nibrs", "shr", "property",
    "pe", "agency"),
  place = NULL,
  offense = NULL,
  from = NULL,
  to = from,
  type = c("counts", "totals"),
  key = NULL,
  wait = 60
)
```

## Arguments

- what:

  The group of the interface: `"summarized"` (the default), `"arrest"`,
  `"hate"`, `"nibrs"`, `"shr"`, `"property"`, `"pe"` or `"agency"`.

- place:

  `NULL` (the nation), a state's postal abbreviation (`"VT"`) or an
  agency's ORI (`"VT0090200"`, as `"agency"` lists).

- offense:

  The offense (or bias) code, as above. `NULL` (the default) means
  `"all"` for `"arrest"` and `"hate"` and is refused for the other
  groups that need a code.

- from, to:

  The first and last years (`to` is `from` by default); not used for
  `"agency"`.

- type:

  `"counts"` (the default) or `"totals"`, for the groups that take it.

- key:

  The api.data.gov key; `NULL` reads `FBI_API_KEY`.

- wait:

  The seconds to wait for the answer. Default `60`.

## Value

A data frame: for `"agency"` a row per agency with the fields the
interface gives (`ori`, `agency_name`, `agency_type_name`, `counties`,
`is_nibrs`, `nibrs_start_date`, `latitude`, `longitude`, ...); otherwise
`table`, `series`, `period`, `year`, `month` (`NA` for a year) and
`value`. The attribute `source` holds `url` (without the key) and
`fetched` (the time, UTC). When the download fails (no internet, the key
refused, no answer in time), a message saying why and an invisible
`NULL` (no error).

## Details

The interface needs a key: a free one from api.data.gov
(<https://api.data.gov/signup/>), given as `key` or, better, in the
environment variable `FBI_API_KEY` (in `~/.Renviron`). The key is sent
as the `X-Api-Key` header, never in the address; it is not printed, not
kept, and not in any message or in the `source` attribute. It goes only
to <https://api.usa.gov>: R's download follows any redirect with the
header, so each address is first asked without the key, and one that
redirects is refused with the key never sent.

The offense codes are those of the interface's documentation (its
OpenAPI description on the Explorer's "API" page): for `"summarized"`
`"V"` (violent crime), `"P"` (property crime), `"HOM"`, `"RPE"`,
`"ROB"`, `"ASS"`, `"BUR"`, `"LAR"`, `"MVT"`, `"ARS"`; for `"arrest"`
`"all"` or an arrest offense code (`"11"` murder and nonnegligent
homicide, ...); for `"hate"` `"all"` or a bias code (`"12"` anti-Black
or African American, ...); for `"nibrs"` a NIBRS offense code (`"13A"`
aggravated assault, `"23H"` all other larceny, ...); for `"property"` an
expanded property offense code. `"arrest"` and `"hate"` take `"all"`
when `offense` is `NULL`. A code the interface does not know is refused
by it (400).

The answer is a set of series, each a value by month (`"01-2022"`) or by
year: its rows are flattened to `table` (where the series sits in the
answer, as `"offenses/rates"` or `"actuals"`), `series` (its name, as
`"Vermont Offenses"`), `period`, `year`, `month` and `value`. Rates are
per 100,000 people, as the answer's own headers say, and the answer
carries the population covered by the reporting agencies
(`"tooltips/Percent of Population Coverage"`, `"populations/..."`): a
count of a state where agencies do not all report is a count of those
that do (Maltz and Targonski 2002).

Errors: `what` or `type` not one of the choices; `place` not a state
abbreviation or an ORI, or not a state for `"agency"`; `offense` missing
where it is needed, given where it is not used, or not a code; `from` or
`to` not a year of four digits, or `from` after `to`; no key, or a key
that is not letters, digits, - and \_; the interface that refuses the
key (403) or the request (400), cannot be reached or answers with
something that is not JSON.

Offense is the FBI's spelling, in its codes, its names and the tables of
its files, and so in the argument `offense`; the package writes offence
elsewhere.

## Other languages

The function is in the command line (`crimlab fbiget ...`) and in the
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
own (and `X-Api-Key`, the key, sent to api.usa.gov only), verifies
certificates and host names, follows redirects only to the same host and
never from https to http, and keeps nothing but what R keeps. noqtis
speaks TLS 1.3 only: until it speaks TLS 1.2 its transport cannot reach
the hosts that offer nothing newer (Statistics Canada's
www150.statcan.gc.ca and the Socrata portals of New York City, Chicago
and Los Angeles, as of November 2026); libcurl and the standard
libraries can. R's fetching of a large file in chunks that a later call
continues is R's alone: elsewhere a file comes in one request, tried
again as R tries it.

## References

Federal Bureau of Investigation. *Crime Data Explorer*, and its API
documentation (the "API" page of the Explorer).
<https://cde.ucr.cjis.gov/>

api.data.gov. *Developer Manual*.
<https://api.data.gov/docs/developer-manual/>

Maltz, M. D. and Targonski, J. (2002). A note on the use of county-level
UCR data. *Journal of Quantitative Criminology*, 18(3), 297-318.
[doi:10.1023/A:1016060020848](https://doi.org/10.1023/A%3A1016060020848)

Kaplan, J. (2025). *Decoding FBI Crime Data: Uniform Crime Reporting
(UCR) Program Data: An Opinionated Guide to FBI Data*.
<https://ucrbook.com/>

## See also

[`fbiblk()`](https://rootcoder007.github.io/crimlab/reference/fbiblk.md)
for the bulk files;
[`nibjn()`](https://rootcoder007.github.io/crimlab/reference/nibjn.md)
to join NIBRS tables;
[`srcls()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
for other publishers.

## Examples

``` r
if (FALSE) { # \dontrun{
# needs the internet and a key in FBI_API_KEY
v <- fbiget("summarized", "VT", "V", from = 2022)
head(v)
attr(v, "source")
a <- fbiget("agency", "VT")
fbiget("pe", "VT", from = 2020, to = 2022)
} # }
try(fbiget("nibrs", "VT", from = 2022))
#> Error : fbiget: `offense` is needed for what = "nibrs".
```
