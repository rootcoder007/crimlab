# Ask whether a newer release exists

Asks the project's release page once, now, for the number of the latest
release, and says whether it is newer than the installed package.
Nothing is sent but that request (a limit of two seconds), and nothing
is kept.

## Usage

``` r
updchk()
```

## Value

Invisibly, a list: `current` (character, the installed version),
`latest` (character, the latest release, `NA` when the page could not be
reached) and `newer` (logical, `TRUE` when `latest` is above `current`;
`FALSE` when `latest` is `NA`). One line is printed.

## Details

Attaching the package in an interactive session asks too, at most once a
day, unless the notice has been turned off (see the section "Notice of a
newer release" of
[crimlab-package](https://rootcoder007.github.io/crimlab/reference/crimlab-package.md)).

The request is one HTTP HEAD of
`https://github.com/rootcoder007/crimlab/releases/latest`
([`curlGetHeaders()`](https://rdrr.io/r/base/curlGetHeaders.html),
redirects not followed, `timeout` 2 seconds); the version is read from
the `Location` header (`.../releases/tag/v<x.y.z>`) and compared with
[`utils::compareVersion()`](https://rdrr.io/r/utils/compareVersion.html).
Any failure (no network, a timeout, an answer without that header) gives
`latest = NA` and no error or warning.

## Other languages

The function is in the command line (`crimlab updchk ...`) and in the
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

## Examples

``` r
# \donttest{
# needs the internet
updchk()
#> crimlab 0.1.0 is the latest release
# }
```
