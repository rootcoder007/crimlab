# Open data from the publisher's portal

Police services, courts and corrections ministries publish through a few
kinds of portal. These functions ask a portal where a dataset's files
are now, and download one. `ckanres()` lists the files of a CKAN dataset
and `ckanls()` searches a CKAN portal; `socres()` describes a Socrata
dataset and gives the address of its CSV export; `arcres()` describes an
ArcGIS feature layer and gives the address of a query for its rows;
`srcget()` downloads an address to a file and returns its size and
SHA-256, to be recorded with the analysis; `scres()` gives the address
of a Statistics Canada table. `srcls()` lists sources the package knows
by a short key (see Details), and `srcurl()` resolves one of them.

## Usage

``` r
ckanres(portal, id)

ckanls(portal, q, rows = 50L)

socres(domain, id)

arcres(layer)

srcget(url, dest, over = FALSE, wait = 600)

srcls()

srcurl(key)

scres(pid, lang = c("en", "fr"))
```

## Arguments

- portal:

  The address of a CKAN portal, such as `"https://data.ontario.ca"`.

- id:

  A dataset's identifier on its portal: a CKAN package name or id, a
  Socrata four-by-four (`"ijzp-q8t2"`).

- q:

  Search words, one string.

- rows:

  The most datasets `ckanls()` returns, a whole number from 1 to 1000
  (default 50).

- domain:

  The host of a Socrata portal, such as `"data.cityofchicago.org"`.

- layer:

  The address of an ArcGIS feature layer, ending in its number
  (`.../FeatureServer/0`).

- url:

  The address to download.

- dest:

  The file to write.

- over:

  `TRUE` replaces `dest` when it exists; `FALSE` (default) refuses.

- wait:

  The seconds to wait for the file, one positive number (default 600;
  `getOption("timeout")` when that is longer).

- key:

  A source's key, as `srcls()` lists it.

- pid:

  The number of a Statistics Canada table: eight digits, with or without
  the hyphens of `"35-10-0177-01"` (the last two digits, the view, are
  not part of it).

- lang:

  `"en"` (the default) or `"fr"`: the language of the file.

## Value

`ckanres()` a data frame with a row per file: `name`, `format`, `url`
and `modified` (character, as the portal writes them; `modified` is the
last-modified time, else the creation time, as text) and `bytes`
(numeric; `NA` where the portal does not say). `ckanls()` a data frame
with a row per dataset: `id` and `title` (character), `files` (integer,
their number) and `licence` (character, the portal's licence title).
`socres()` and `arcres()` a list: `name` (character), `url` (the CSV
export, or the GeoJSON query of every row and field), `columns`
(character, their names), `updated` (a `POSIXct`, or `NA`), and for a
layer `rows` and `max` (numeric: the row count and the most rows one
query returns). `srcget()`, invisibly, a list: `path` (character),
`bytes` (numeric, file size), `sha256` (character, 64 hexadecimal
digits) and `url`. `scres()` the address of the table's zipped CSV file
(one string). `srcls()` a data frame: `key`, `publisher`, `what`, `kind`
(`"ckan"`, `"socrata"`, `"arcgis"`, `"statcan"`, `"url"` or `"page"`),
`portal` and `id`. `srcurl()` one address: for a CKAN dataset the first
CSV file's (else the first file's), for a page or a portal its own.
Without the internet, or when the publisher does not answer, a message
saying why and an invisible `NULL` (no error).

## Details

Nothing is cached and nothing about a dataset is fixed in the package: a
file the publisher has replaced is the one found. The files are the
publisher's, under the licence the publisher states on its portal
(`ckanls()` gives it for a CKAN dataset); read it before redistributing
a file. As stated by the publishers in November 2026: the City of
Toronto's datasets are under the Open Government Licence - Toronto,
Ontario's under the Open Government Licence - Ontario, Montreal's under
Creative Commons Attribution 4.0, Statistics Canada's under the
Statistics Canada Open Licence, the United Kingdom's police data under
the Open Government Licence v3.0 and the Los Angeles crime data under
the Creative Commons CC0 1.0 public domain dedication; the Chicago data
refer to the City of Chicago's terms of use, and the New York City
datasets name no licence in their metadata (see the portal's terms). A
licence can change: the portal's statement is the one that applies.

The sources of `srcls()`. In Canada: the Toronto Police Service's public
safety data (ArcGIS layers: major crime indicators, homicides,
shootings, neighbourhood crime rates, race-based data on use of force
and on arrests and strip searches, Mental Health Act apprehensions), the
City of Toronto's police annual statistical report and Montreal's
criminal acts (CKAN), Ontario's data on people in custody (the Jahn
settlement data), on use of force in correctional institutions and on
people under correctional supervision (CKAN), Statistics Canada's tables
of police-reported crime, the crime severity index, homicide, hate
crime, adult criminal courts and correctional services, the director's
reports of Ontario's Special Investigations Unit (one page each:
[`ovrget()`](https://rootcoder007.github.io/crimlab/reference/ovrget.md))
and the Vancouver Police Department's crime data, which is behind a form
that accepts its terms. In the United States: the police departments of
New York City, Chicago and Los Angeles (Socrata), the Crime Data
Explorer of the Federal Bureau of Investigation and the National Crime
Victimization Survey (pages). Elsewhere: the latest archive of the
United Kingdom's street-level crime, outcomes and stop and search (over
a gigabyte), Eurostat's police-recorded offences, and the open datasets
of the New South Wales Bureau of Crime Statistics and Research (a page).
The last rows are portals to search with `ckanls()`: Canada, Ontario,
Toronto, Montreal, the United Kingdom and Australia. A source with no
file of its own (a page, a portal) resolves to its address.

An ArcGIS layer returns at most `max` rows to one query (the layer's own
limit, 1000 or 2000 as a rule): `arcres()` reports that limit and the
layer's row count, and a larger layer is read in pages by adding
`&resultOffset=` to the address.

Errors: a `portal`, `domain`, `layer` or `url` that is not one `http://`
or `https://` address (a `domain` may be a bare host name); an `id`, `q`
or `key` that is not one non-empty string; a `pid` that is not a table
number; a portal that cannot be reached, does not answer in time or
answers with an error; an answer that is not what that kind of portal
sends; a dataset the portal does not have; a `dest` that is not one file
path, or that exists without `over = TRUE`; a `key` `srcls()` does not
list.

## Other languages

The function is in the command line (`crimlab ckanres ...`) and in the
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

## Requests

Each call makes these HTTP GET requests and nothing else (no key, no
cookie, no cache): `ckanres()` `<portal>/api/3/action/package_show?id=`;
`ckanls()` `<portal>/api/3/action/package_search?q=&rows=`; `socres()`
`https://<domain>/api/views/<id>.json`; `arcres()` `<layer>?f=json` and
`<layer>/query?where=1=1&returnCountOnly=true&f=json`; `scres()`
`https://www150.statcan.gc.ca/t1/wds/rest/getFullTableDownloadCSV/`
`<pid>/<lang>`; `srcurl()` the request of its source's kind (none for a
page or a portal); `srcget()` `url` itself, written in a new folder
beside `dest` that only the user can open and renamed to `dest` only
when complete. A metadata request waits at most 60 seconds. When a
portal is unreachable, slow or answers with an error or with something
that is not its JSON, the call stops with an error naming the host;
nothing is returned and no file is left at `dest`. `srcls()` makes no
request.

## Large files and poor connections

`srcget()` tries a failed request again and fetches a large file in
chunks that a later call continues; see this section of
[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md).

## References

Wilkinson, M. D., Dumontier, M., Aalbersberg, I. J., Appleton, G., et
al. (2016). The FAIR Guiding Principles for scientific data management
and stewardship. *Scientific Data*, 3, 160018.
[doi:10.1038/sdata.2016.18](https://doi.org/10.1038/sdata.2016.18)

CKAN Association. *CKAN API guide*.
<https://docs.ckan.org/en/latest/api/>

Tyler Technologies. *Socrata Open Data API: API endpoints*.
<https://dev.socrata.com/docs/endpoints>

Esri. *ArcGIS REST APIs*. <https://developers.arcgis.com/rest/>

Statistics Canada. *Web Data Service (WDS) user guide*.
<https://www.statcan.gc.ca/en/developers/wds/user-guide>

Eurostat. *Web services: access to the data by API (SDMX 2.1)*.
<https://ec.europa.eu/eurostat/web/main/data/web-services>

## See also

[`odtab()`](https://rootcoder007.github.io/crimlab/reference/odtab.md)
for the tables the project's service mirrors and checks;
[`ovrget()`](https://rootcoder007.github.io/crimlab/reference/ovrget.md)
for one oversight report.

## Examples

``` r
srcls()[, c("key", "publisher", "kind")]
#>                    key                                   publisher    kind
#> 1              tps-mci                      Toronto Police Service  arcgis
#> 2        tps-homicides                      Toronto Police Service  arcgis
#> 3        tps-shootings                      Toronto Police Service  arcgis
#> 4            tps-rates                      Toronto Police Service  arcgis
#> 5              tps-uof                      Toronto Police Service  arcgis
#> 6          tps-arrests                      Toronto Police Service  arcgis
#> 7              tps-mha                      Toronto Police Service  arcgis
#> 8   toronto-asr-crimes                             City of Toronto    ckan
#> 9  toronto-asr-arrests                             City of Toronto    ckan
#> 10     montreal-crimes                           Ville de Montreal    ckan
#> 11         siu-reports      Special Investigations Unit of Ontario    page
#> 12           vpd-crime                 Vancouver Police Department    page
#> 13        ontario-jahn   Ontario Ministry of the Solicitor General    ckan
#> 14         ontario-uof   Ontario Ministry of the Solicitor General    ckan
#> 15 ontario-supervision   Ontario Ministry of the Solicitor General    ckan
#> 16       statcan-crime                           Statistics Canada statcan
#> 17         statcan-csi                           Statistics Canada statcan
#> 18    statcan-homicide                           Statistics Canada statcan
#> 19        statcan-hate                           Statistics Canada statcan
#> 20      statcan-courts                           Statistics Canada statcan
#> 21  statcan-admissions                           Statistics Canada statcan
#> 22     statcan-custody                           Statistics Canada statcan
#> 23     nypd-complaints             New York City Police Department socrata
#> 24 nypd-complaints-ytd             New York City Police Department socrata
#> 25        nypd-arrests             New York City Police Department socrata
#> 26    nypd-arrests-ytd             New York City Police Department socrata
#> 27           nypd-hate             New York City Police Department socrata
#> 28          cpd-crimes                   Chicago Police Department socrata
#> 29         cpd-arrests                   Chicago Police Department socrata
#> 30         lapd-crimes               Los Angeles Police Department socrata
#> 31             fbi-cde             Federal Bureau of Investigation    page
#> 32            bjs-ncvs                Bureau of Justice Statistics    page
#> 33           uk-police                Home Office (data.police.uk)     url
#> 34      eurostat-crime                                    Eurostat     url
#> 35          nsw-bocsar NSW Bureau of Crime Statistics and Research    page
#> 36       portal-canada                        Government of Canada    ckan
#> 37      portal-ontario                       Government of Ontario    ckan
#> 38      portal-toronto                             City of Toronto    ckan
#> 39     portal-montreal                           Ville de Montreal    ckan
#> 40           portal-uk            Government of the United Kingdom    ckan
#> 41    portal-australia                       Australian Government    ckan
# \donttest{
# needs the internet
f <- ckanres("https://data.ontario.ca",
             "jahn-settlement-data-inmates-ontario")
head(f[, c("name", "format", "modified")])
#>                                                                                name
#> 1                                        Restrictive Confinement – Detailed Dataset
#> 2                                                    Segregation – Detailed Dataset
#> 3                                                 Segregation – Detailed Total Days
#> 4                     Segregation Placements - Alerts and Hold Flags by Institution
#> 5 Segregation Placements - Maximum, Median and Mode Consecutive Durations by Region
#> 6                   Segregation Placements - Distribution of Placements by Duration
#>   format                   modified
#> 1    CSV 2026-10-30T17:22:27.205798
#> 2    CSV 2026-10-30T17:45:42.547583
#> 3    CSV 2026-10-30T17:38:25.388816
#> 4    CSV 2026-10-30T17:42:15.152471
#> 5    CSV 2026-10-30T17:49:54.476133
#> 6    CSV 2026-10-30T17:54:19.059821
s <- socres("data.cityofchicago.org", "dpt3-jri9")
s$columns
#>  [1] "CB_NO"                  "CASE NUMBER"            "ARREST DATE"           
#>  [4] "RACE"                   "CHARGE 1 STATUTE"       "CHARGE 1 DESCRIPTION"  
#>  [7] "CHARGE 1 TYPE"          "CHARGE 1 CLASS"         "CHARGE 2 STATUTE"      
#> [10] "CHARGE 2 DESCRIPTION"   "CHARGE 2 TYPE"          "CHARGE 2 CLASS"        
#> [13] "CHARGE 3 STATUTE"       "CHARGE 3 DESCRIPTION"   "CHARGE 3 TYPE"         
#> [16] "CHARGE 3 CLASS"         "CHARGE 4 STATUTE"       "CHARGE 4 DESCRIPTION"  
#> [19] "CHARGE 4 TYPE"          "CHARGE 4 CLASS"         "CHARGES STATUTE"       
#> [22] "CHARGES DESCRIPTION"    "CHARGES TYPE"           "CHARGES CLASS"         
#> [25] "Boundaries - ZIP Codes" "Community Areas"        "Zip Codes"             
#> [28] "Census Tracts"          "Wards"                 
g <- srcget(srcurl("tps-homicides"), tempfile(fileext = ".geojson"))
g$sha256
#> [1] "99cc7ca698f8281f7f493322776c3d98057c2f1b3d0450afc56f20770863324e"
scres("35-10-0177-01")
#> [1] "https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip"
# }
try(srcurl("nowhere"))
#> Error : srcurl: `nowhere` is not a key of srcls().
```
