# Tables of the open data service

`odls()` lists the tables of the project's open data service and
`odtab()` loads one by its key, as the service serves it at the time of
the call. Everything about a table (its address, rows, columns and
SHA-256) is read from the service's manifest at run time, so a table
that its publisher has replaced is loaded as it is now, with no new
release of crimlab.

## Usage

``` r
odtab(
  key,
  cols = NULL,
  refresh = FALSE,
  base = getOption("crimlab.data", "https://data.crimlab.dev")
)

odls(base = getOption("crimlab.data", "https://data.crimlab.dev"))
```

## Arguments

- key:

  A table's key, as `odls()` lists it.

- cols:

  The names of the columns to keep, or `NULL` (all).

- refresh:

  `TRUE` downloads the table again even when the cache holds a copy that
  matches.

- base:

  The address of the service, or of a mirror of it (a folder holding
  `manifest.json` and `<db>/<table>.csv.gz`, which may be a `file://`
  address). The default is `getOption("crimlab.data")`, or the project's
  service when that is not set.

## Value

`odls()` a data frame with a row per table: `key` (character), `rows`
(numeric, as the manifest lists it), `bytes` (numeric, of the gzip file;
`NA` where the manifest does not say), `sha256` (character, 64
lower-case hexadecimal digits; `NA` for a table that cannot be checked)
and `columns`, a list of character vectors of the column names.
`odtab()` the table as a data frame, its columns character, integer or
double as described above, in the file's order (or in the order of
`cols`). The table carries the record of what was read as the attribute
`"prov"`: the address, size and SHA-256 of the file, the reader and its
version, the columns and the rows
([`custseal()`](https://rootcoder007.github.io/crimlab/reference/custkey.md)
uses it). Without the internet, or when the publisher does not answer, a
message saying why and an invisible `NULL` (no error).

## Details

A downloaded file is used only when its SHA-256 is the one the manifest
lists. When it is not, the manifest is read once more (the table may
have been replaced between the two requests) and, if the file still does
not match, it is deleted and `odtab()` stops. A table the manifest lists
without a SHA-256 cannot be checked and is not loaded.

Tables are kept in `tools::R_user_dir("crimlab",` `"cache")`. A kept
file is used again only while its SHA-256 is the one the manifest lists
now; otherwise, or with `refresh = TRUE`, the table is downloaded again.
On POSIX, the cache folder is held open while a table is read or
written, so replacing its name does not redirect that work. The bytes
kept are the bytes whose SHA-256 was checked. Windows uses the previous
path-based handling, without that protection against path swaps.

The file is read as CSV (RFC 4180): fields separated by commas, a field
in double quotes may hold commas, line breaks and doubled quotes, lines
end in LF or CRLF, a byte order mark is skipped. A blank line is a row
of a table of one column (its value missing), and is skipped in a wider
table, as [`read.csv()`](https://rdrr.io/r/utils/read.table.html) skips
it. Bytes that are not valid UTF-8 are kept as text, each written `<xx>`
(its value in hexadecimal), so no value is lost and none is in an
invalid encoding.

The columns are those of the file, named as served (an empty or a
repeated name too). `cols` picks some of them, matched without regard to
case or underscores (`"case_id"` finds `"CaseID"`), so that a
publisher's respelling of a name does not break a call; an exact name is
preferred.

The values are those the file holds. Every column is read as text; an
empty field and the text `NA` are missing values. A column becomes
numbers only when every value in it is a plain decimal number that a
number holds exactly as written: digits with at most a leading minus, a
decimal point and an exponent, no leading zero, at most 15 significant
digits, and not so large or so small that a number cannot hold it
(`"1e400"`, `"1e-400"` and `"1e-320"` stay text). So identifiers such as
`"007"` (not the same as `"7"`), long identifiers, dates and codes such
as `"F"` stay text, and no column becomes logical. A column of whole
numbers within R's integer range is integer, any other numeric column
double.

Errors: a key the manifest does not list; a table listed without a
SHA-256; a file that does not match it; a line with more or fewer fields
than the header, a quote inside a field that is not in quotes, a quoted
field never closed, text after a closing quote or a NUL byte (each
naming the line); a table whose number of rows is not the one the
manifest lists; a column the table does not have, or a name that matches
more than one; a service that cannot be reached, answers with an error
or does not answer in time (60 seconds for the manifest, 600 for a
table, or `getOption("timeout")` if longer).

## Other languages

The function is in the command line (`crimlab odtab ...`) and in the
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

## Large files and poor connections

Downloads made by `odtab()`,
[`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md),
[`ovrget()`](https://rootcoder007.github.io/crimlab/reference/ovrget.md)
and the other functions that fetch data are retried and resumed as
follows. A request that times out, loses its connection or meets a busy
server (429 or 5xx) is tried again, after a pause that doubles each
time, with some randomness, up to a minute (longer if the server asks
for it with Retry-After); a request the server refuses outright (400,
401, 403, 404, 410) is not. A file of more than one chunk (8 MiB) from a
server that serves byte ranges is fetched in chunks, four at a time,
into part files beside the destination (named `.crimlab-*`); each is
checked for its length, and the file appears only when all are there and
joined. When a download stops (an error, a lost connection, `Ctrl-C`),
calling the function again continues it: the chunks already complete are
kept, also in a later session, unless the server now serves another
version of the file (another ETag or size), which is then fetched from
the start. Four options change this: `crimlab.dl.chunk` (bytes in a
chunk; `Inf` or `0` for no chunks), `crimlab.dl.pool` (chunks at once, 1
to 8; 1 for one after the other), `crimlab.dl.retries` (tries after the
first, default 5) and `crimlab.dl.wait` (the longest pause in seconds,
default 60), as in `options(crimlab.dl.chunk = Inf)`.

## Requests and licence

`odls()` makes one GET of `<base>/manifest.json`; `odtab()` that one
and, unless a matching copy is kept, a GET of
`<base>/<db>/<table>.csv.gz` (`db` and `table` from the table's entry in
the manifest), written to a part file in the cache folder and kept only
when its SHA-256 matches. When the service cannot be reached the call
stops with an error and returns nothing; a kept copy is not used without
the manifest. The tables are their publishers', mirrored under the
licence each publisher states (the manifest's `meta` of a table names
it, as
[`indtabs()`](https://rootcoder007.github.io/crimlab/reference/indtabs.md)
shows); read it before redistributing a table. The package itself holds
no table.

## References

National Institute of Standards and Technology (2015). *Secure Hash
Standard (SHS)*. Federal Information Processing Standards Publication
180-4, section 6.2 (SHA-256).
[doi:10.6028/NIST.FIPS.180-4](https://doi.org/10.6028/NIST.FIPS.180-4)

Shafranovich, Y. (2005). *Common Format and MIME Type for
Comma-Separated Values (CSV) Files*. Request for Comments 4180. RFC
Editor. [doi:10.17487/RFC4180](https://doi.org/10.17487/RFC4180)

Yergeau, F. (2003). *UTF-8, a transformation format of ISO 10646*.
Request for Comments 3629. RFC Editor.
[doi:10.17487/RFC3629](https://doi.org/10.17487/RFC3629)

## Examples

``` r
# offline: a mirror of one table in a temporary folder, read through a
# file:// address, with the cache in the temporary folder too (the
# guard: a file:// address of a Windows path is not tried here)
if (.Platform$OS.type != "windows") {
  m <- file.path(tempdir(), "odmirror")
  dir.create(file.path(m, "demo"), recursive = TRUE)
  f <- file.path(m, "demo", "cases.csv.gz")
  con <- gzfile(f, "w")
  writeLines(c("id,n", "007,3", "012,5"), con)
  close(con)
  sha <- srcget(paste0("file://", f), tempfile())$sha256
  writeLines(paste0('{"datasets": [{"key": "demo/cases", "db": "demo", ',
                    '"table": "cases", "rows": 2, "sha256": "', sha,
                    '", "columns": ["id", "n"]}]}'),
             file.path(m, "manifest.json"))
  old <- Sys.getenv("R_USER_CACHE_DIR", NA)
  Sys.setenv(R_USER_CACHE_DIR = tempdir())
  odls(paste0("file://", m))
  x <- odtab("demo/cases", base = paste0("file://", m))
  str(x) # "007" stays text; n is integer
  if (is.na(old)) Sys.unsetenv("R_USER_CACHE_DIR") else
    Sys.setenv(R_USER_CACHE_DIR = old)
}
#> 'data.frame':    2 obs. of  2 variables:
#>  $ id: chr  "007" "012"
#>  $ n : int  3 5
#>  - attr(*, "prov")=List of 7
#>   ..$ source_uri    : chr "file:///tmp/RtmpVvWem8/odmirror/demo/cases.csv.gz"
#>   ..$ bytes         : int 37
#>   ..$ sha256        : chr "50bb2791efe7e5d779166e451a2a29280edacea01381c25d729785be9d0ae5b1"
#>   ..$ parser        : chr "clab_csv"
#>   ..$ parser_version: chr "0.1.1"
#>   ..$ columns       : chr [1:2] "id" "n"
#>   ..$ rows          : int 2
#>   ..- attr(*, "class")= chr "crimlab_prov"
# \donttest{
# the project's service: needs the internet (offline: a message, NULL)
tabs <- odls()
if (!is.null(tabs)) {
  print(head(tabs[, c("key", "rows")]))
  x <- odtab(tabs$key[!is.na(tabs$sha256)][1L])
  str(x)
}
#>                                   key   rows
#> 1       a2aj_onca/onca_decisions_meta  24204
#> 2 aha_hospital_beds/aha_hospital_beds   2613
#> 3               austin_311/austin_311 200000
#> 4   austin_bikeshare/austin_bikeshare 100000
#> 5           austin_crime/austin_crime 100000
#> 6           austin_waste/austin_waste 100000
#> 'data.frame':    24204 obs. of  15 variables:
#>  $ citation          : chr  "2024 ONCA 4" "2017 ONCA 899" "2017 ONCA 908" "2017 ONCA 889" ...
#>  $ name              : chr  "R. v. Drake" "Crawford v. Mori" "R. v. Budimirovic" "Fenwick v. Concierge Auctions, ULC" ...
#>  $ date              : chr  "2024-01-02" "2017-11-22" "2017-11-24" "2017-11-21" ...
#>  $ docket            : chr  "C69227" "C63888" "C61797, M48509" "C63800" ...
#>  $ subject           : chr  "Criminal" "Civil" "Criminal" "Civil" ...
#>  $ panel_judges      : chr  "van Rensburg, Katherine; George, Jonathon C.; Favreau, Lise G." "Sharpe, Robert J.; Epstein, Gloria Jean; van Rensburg, Katherine" "Watt, David; Hourigan, C. William; Miller, Bradley" "Doherty, David H.; LaForme, Harry Smith; Paciocco, David M." ...
#>  $ n_panel           : int  3 3 3 3 3 3 3 3 3 3 ...
#>  $ trial_judge       : chr  "Heather McArthur" "M. McKelvey" NA "Anne M. Mullins" ...
#>  $ lower_court       : chr  "Superior Court of Justice" "Superior Court of Justice" NA "Superior Court of Justice" ...
#>  $ appeal_from       : chr  "sentence" NA NA NA ...
#>  $ outcome           : chr  "dismissed" "dismissed" NA "allowed" ...
#>  $ n_cases_cited     : int  3 0 0 5 5 0 0 0 1 1 ...
#>  $ citing_cases_count: int  1 0 1 0 1 0 0 0 0 2 ...
#>  $ url               : chr  "https://coadecisions.ontariocourts.ca/coa/coa/en/item/21988/index.do" "https://coadecisions.ontariocourts.ca/coa/coa/en/item/16261/index.do" "https://coadecisions.ontariocourts.ca/coa/coa/en/item/16260/index.do" "https://coadecisions.ontariocourts.ca/coa/coa/en/item/16259/index.do" ...
#>  $ on_appeal_from    : chr  "the sentence imposed on July 3, 2020 by Justice Heather McArthur of the Superior Court of Justice, with reasons"| __truncated__ "the order of Justice M. McKelvey of the Superior Court of Justice, dated May 15, 2017." NA "the judgment of Justice Anne M. Mullins of the Superior Court of Justice, dated April 25, 2017, with reasons re"| __truncated__ ...
#>  - attr(*, "prov")=List of 7
#>   ..$ source_uri    : chr "https://data.crimlab.dev/a2aj_onca/onca_decisions_meta.csv.gz"
#>   ..$ bytes         : int 1635539
#>   ..$ sha256        : chr "e72769842889b4f14601b5d8380c48a559f5e4e85dbffed73f1401823b4d49ec"
#>   ..$ parser        : chr "clab_csv"
#>   ..$ parser_version: chr "0.1.1"
#>   ..$ columns       : chr [1:15] "citation" "name" "date" "docket" ...
#>   ..$ rows          : int 24204
#>   ..- attr(*, "class")= chr "crimlab_prov"
# }
```
