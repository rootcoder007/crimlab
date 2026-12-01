# Fetch one police oversight report

Downloads a director's report of Ontario's Special Investigations Unit
by its report number, as the page the Unit serves, to a file.
[`ovrtxt()`](https://rootcoder007.github.io/crimlab/reference/ovrtxt.md)
then gives its text and
[`ovrpar()`](https://rootcoder007.github.io/crimlab/reference/ovrpar.md)
codes it into fields.

## Usage

``` r
ovrget(drid, dest, lang = c("en", "fr"), over = FALSE, wait = 120)
```

## Arguments

- drid:

  The report number: one positive whole number.

- dest:

  The file to write.

- lang:

  `"en"` (the default) or `"fr"`.

- over:

  `TRUE` replaces `dest` when it exists; `FALSE` (default) refuses.

- wait:

  The seconds to wait for the page, one positive number (default 120).

## Value

As
[`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md):
invisibly, a list of `path`, `bytes`, `sha256` and `url`. Without the
internet, or when the publisher does not answer, a message saying why
and an invisible `NULL` (no error).

## Details

The report number is the `drid` in the address of a report's page. The
Unit publishes each report in English and in French. The request is one
GET of `https://www.siu.on.ca/<lang>/directors_report_details.php?drid=`
`<drid>`, through
[`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md);
the page is saved as served, and nothing checks that it holds a report
(a number with no report gives whatever page the Unit serves for it).
The page is the Unit's: its use is governed by the terms stated on the
Unit's site; the package holds no report. When the site cannot be
reached, the call stops with the error of
[`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
and leaves no file at `dest`.

Errors: `drid` not one positive whole number; `lang` not `"en"` or
`"fr"`; those of
[`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md).

## Other languages

The function is in the command line (`crimlab ovrget ...`) and in the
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

Special Investigations Unit Act, 2019, S.O. 2019, c. 1, Sched. 5
(Ontario).

Special Investigations Unit. *Director's reports*.
<https://www.siu.on.ca/en/directors_reports.php>

## See also

[`ovrtxt()`](https://rootcoder007.github.io/crimlab/reference/ovrtxt.md),
[`ovrpar()`](https://rootcoder007.github.io/crimlab/reference/ovrpar.md);
[`srcls()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md)
for other sources.

## Examples

``` r
# \donttest{
# needs the internet
f <- ovrget(1234, tempfile(fileext = ".html"))
if (!is.null(f)) {
  page <- paste(readLines(f$path, warn = FALSE), collapse = "\n")
  substr(ovrtxt(page), 1, 200)
}
#> [1] "Special Investigations Unit -- Director's Report Details, Case Number: 21-OSA-009\n\nCareers\n\nSitemap\n\nFrançais\n\n1.800.787.8529\n\nThe Unit\n\nThe Unit\n\nWhat We Can Investigate\n\nInvestigative Process\n\nOur S"
# }
try(ovrget(0, tempfile()))
#> Error : ovrget: `drid` must be one positive report number (the drid of the report's address).
```
