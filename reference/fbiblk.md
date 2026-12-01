# The FBI's bulk files of crime data

Lists, and with `dir` downloads, the files of the FBI's Crime Data
Explorer (its "Documents & Downloads"; works of the United States
government, not subject to copyright in the United States, 17 U.S.C.
105; the copies listed by `"alt"` carry the terms of their own
publishers): the NIBRS incident files of a state and year (`"nibrs"`),
the master files of the Summary Reporting System (`"srs"`: Return A,
arrests, arson, cargo theft, hate crime, human trafficking, law
enforcement employees, NIBRS flat files, the Supplementary Homicide
Reports and the Supplement to Return A), the hate crime files (`"hate"`)
and the files of Law Enforcement Officers Killed and Assaulted
(`"leoka"`). `"alt"` lists, without asking the internet, the
research-ready copies kept elsewhere: the series of the National Archive
of Criminal Justice Data at ICPSR and Jacob Kaplan's concatenated files
at openICPSR. Those need the user's own sign-in, and the package
downloads none of them.

## Usage

``` r
fbiblk(
  set = c("nibrs", "srs", "hate", "leoka", "alt"),
  state = NULL,
  year = NULL,
  dir = NULL,
  over = FALSE,
  wait = 600
)
```

## Arguments

- set:

  `"nibrs"` (the default), `"srs"`, `"hate"`, `"leoka"` or `"alt"`.

- state:

  `NULL` (all), or the states of the NIBRS files: postal abbreviations
  such as `"VT"`.

- year:

  `NULL` (all), or the years.

- dir:

  `NULL` (list only), or the folder to download the files listed into.

- over:

  `TRUE` replaces a file already in `dir`.

- wait:

  The seconds to wait for the file, one positive number (default 600;
  `getOption("timeout")` when that is longer).

## Value

A data frame with a row per file: `set`, `file` (the collection:
`"incident"` for NIBRS, the master file's id, the LEOKA collection),
`state` (`NA` but for NIBRS), `year`, `key` (the file's name on the
FBI's storage), `url` and `bytes` (`NA` until downloaded); with `dir`,
also `path` and `sha256`. For `"alt"`: `title`, `publisher`, `doi` and
`url`. Without the internet, or when the publisher does not answer, a
message saying why and an invisible `NULL` (no error).

## Details

The list is read at every call from the indexes the Crime Data
Explorer's page reads (`assets/JSON/downloads/` and
`assets/JSON/participation.json` of the web application), so a year the
FBI adds is listed without a new release. A NIBRS file is listed for
each year from a state's first year of NIBRS data (not before 1985, as
the page lists them) to the page's publication year, less the years the
page says have no data. The files themselves are on the FBI's storage
behind addresses signed for 15 minutes: `url` is the address of the
Explorer's service that signs one, and a download asks it first. A
listed file the service does not hold is refused.

The files are the FBI's, published as public information; the copies at
ICPSR and openICPSR are under their own terms. Data of agencies that
report part of the year, or not at all, are a known trap of these files
(Maltz and Targonski 2002): read the documentation of each.

Errors: `set` not one of the five; `state` not two-letter state
abbreviations, or given for a set other than `"nibrs"`; `year` not whole
numbers; `dir` not a folder that exists; the Explorer that cannot be
reached or answers with something else; those of
[`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md).

## Other languages

The function is in the command line (`crimlab fbiblk ...`) and in the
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

Federal Bureau of Investigation. *Crime Data Explorer: Documents &
Downloads*. <https://cde.ucr.cjis.gov/>

Kaplan, J. (2025). *Decoding FBI Crime Data: Uniform Crime Reporting
(UCR) Program Data: An Opinionated Guide to FBI Data*.
<https://ucrbook.com/>

Maltz, M. D. and Targonski, J. (2002). A note on the use of county-level
UCR data. *Journal of Quantitative Criminology*, 18(3), 297-318.
[doi:10.1023/A:1016060020848](https://doi.org/10.1023/A%3A1016060020848)

## See also

[`nibjn()`](https://rootcoder007.github.io/crimlab/reference/nibjn.md)
to join the tables of a NIBRS file;
[`fbiget()`](https://rootcoder007.github.io/crimlab/reference/fbiget.md)
for the counts of the Explorer's interface;
[`srcget()`](https://rootcoder007.github.io/crimlab/reference/ckanres.md).

## Examples

``` r
fbiblk("alt")[, c("publisher", "doi")]
#>           publisher             doi
#> 1      NACJD, ICPSR            <NA>
#> 2      NACJD, ICPSR            <NA>
#> 3 Kaplan, openICPSR 10.3886/E100707
#> 4 Kaplan, openICPSR 10.3886/E118281
#> 5 Kaplan, openICPSR 10.3886/E102263
#> 6 Kaplan, openICPSR 10.3886/E103500
#> 7 Kaplan, openICPSR 10.3886/E100699
#> 8 Kaplan, openICPSR 10.3886/E102180
# \donttest{
# needs the internet
f <- fbiblk("nibrs", state = "VT", year = 2022)
g <- fbiblk("nibrs", state = "VT", year = 2022, dir = tempdir())
g$sha256
#> [1] "7e5b168919390294e3a7f25459ca917552c70e79fce01ba4fa06567a7af92146"
fbiblk("srs", year = 2023)[, c("file", "key")]
#>                 file                                                       key
#> 1              arson                         master_files/arson/arson-2023.zip
#> 2                asr                             master_files/asr/asr-2023.zip
#> 3        cargo-theft             master_files/cargo-theft/cargo-theft-2023.zip
#> 4         hate-crime               master_files/hate-crime/hate-crime-2023.zip
#> 5  human-trafficking master_files/human-trafficking/human-trafficking-2023.zip
#> 6                 pe                               master_files/pe/pe-2023.zip
#> 7              nibrs                         master_files/nibrs/nibrs-2023.zip
#> 8               reta                           master_files/reta/reta-2023.zip
#> 9                shr                             master_files/shr/shr-2023.zip
#> 10              supp                           master_files/supp/supp-2023.zip
# }
try(fbiblk("srs", state = "VT"))
#> Error : fbiblk: `state` is for the set "nibrs" only.
```
