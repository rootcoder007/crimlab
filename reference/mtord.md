# Read the Ontario Ministry of Transportation's provincial traffic volumes

Reads the CSV layout of the Ministry's "Traffic volume" data for the
provincial highways (AADT, SADT, SAWDT, WADT, DHV, directional split,
trucks, by LHRS section and year) into short-named numeric columns that
[`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md),
[`trfgr()`](https://rootcoder007.github.io/crimlab/reference/trfgr.md),
[`crtrt()`](https://rootcoder007.github.io/crimlab/reference/crtrt.md)
and
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md)
take: numbers written with thousands commas are read as numbers, `N/A`
as missing, the rows of year 9999 (connecting links, transfers,
overlaps, non-assumed sections, which carry no volumes) are left out and
counted, and each section gets a key from its LHRS number and offset.

## Usage

``` r
mtord(file = NULL, keep9999 = FALSE, text = NULL)
```

## Arguments

- file:

  The path of the CSV file.

- keep9999:

  `TRUE` to keep the rows of year 9999.

- text:

  In place of `file`: the file's contents, as one string, its lines (a
  character vector) or its bytes (a raw vector).

## Value

A list of class `mtord`: `tab`, a data frame with a row per section and
year: `key` (LHRS and offset, `"10000+0.000"`), `lhrs`, `offset`,
`year`, `hwy`, `sfx`, `htype`, `desc`, `stn`, `region`, `len`, `cllen`,
`desc2`, `pdcs`, `ptype`, `dhv`, `dsplit`, `ddir`, `aadt`, `sadt`,
`sawdt`, `wadt`, `trk`, `aadtt`, `alpha`, `count`, `counted`; `nread`
(rows in the file), `n9999` (rows of year 9999 left out), `ndup` (rows
whose LHRS key and year repeat), `nna` (rows with no AADT, kept as
`NA`), `gaps` (years inside the range of the file with no row at all).

## Layout and meaning (Ministry metadata, version 2.0, 2022)

The columns read, by their names in the file: `LHRS` (Linear Highway
Referencing System section), `Offset` (km from the LHRS node), `Year`,
`Hwy No`, `Hwy No Suffix`, `Hwy. Type` (FWY, KING, SEC, TERT),
`Description`, `Station #`, `Region`, `Length` (km),
`Conn. Link Length`, `Secondary Description`, `PDCS #`, `Pattern Type`
(one of 14 seasonal patterns, UNCL or NEW), `DHV %` (design hour volume,
the 30th highest hour, as a share of AADT), `Design Hr. Dir Split %`
(the peak direction's share of the design hour),
`Design Hr. Dir Split Higher Volume Direction`, `AADT` (1 January to 31
December, two-way), `SADT` (July and August), `SAWDT` (July and August
weekdays), `WADT` (January to March and December), `Truck %` (vehicles
over 12.49 m, from short counts, carried forward when not counted),
`Truck AADTT`, `Alpha Code` (source and status of the AADT) and
`Count Code` (0 new section, 1 to 3 and 6 trended, 4, 5, 8, 9 from
counts or other data, 7 non-counted sub-section). `counted` is `TRUE`
for count codes 4, 5, 8 and 9. Columns missing from a file are refused;
others are ignored.

## Rows the reader treats deliberately

Year 9999 rows are, by the metadata, connecting links, highway
transfers, overlaps and non-assumed sections no longer under the
Ministry's jurisdiction, with no volumes: they are left out (and
counted) unless `keep9999 = TRUE`. A year with no rows (2020 in the
Ministry's 1988-2024 file) is reported in `gaps` and not filled: no
interpolation is made. Volumes `N/A` stay missing (`nna`);
[`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md)
propagates them and
[`trfgr()`](https://rootcoder007.github.io/crimlab/reference/trfgr.md)
leaves them out. When one LHRS key (LHRS and offset) holds more than one
section, its rows repeat a year: then every row of such a key gets the
station number appended (`"17320+0.000/443"`), and if that still repeats
a year, `#1`, `#2` in file order; a warning says how many keys and rows
(the 1988-2024 file has one such key, 72 rows, two sections of different
length and station).

## Source and licence

The file is the "Traffic Volumes 1988-2024 (CSV)" of the Ministry's
library portal (<https://www.library.mto.gov.on.ca>, Technical
Publications, page "MTO Traffic Volume Data" at
`/SydneyPLUS/TechPubs/Portal/tp/tvSplash.aspx`), with the "Traffic
Volume Metadata Information" PDF beside it. When the page was read (29
November 2026) it showed no terms of use, licence or copyright statement
and linked to none; it notes that Highway 407 ETR is not contained in
the data. The user obtains the file from that portal under its terms;
the package bundles none of it. (The Ontario Data Catalogue's older
"Traffic volume" dataset, 1998-2010, states the Open Government
Licence - Ontario; that statement is not assumed for the portal's file.)
`mtosamp.csv` in the package's `extdata` folder is a synthetic file of
12 rows in the same layout, for the examples; its numbers are invented.

`text` reads the same file from its contents instead of a path, for a
build with no file system (the WebAssembly build of the JavaScript
binding): its text, its lines (joined by newlines) or its bytes (a raw
vector; in JavaScript a `Uint8Array`). `mtord(text = readLines(f))`
returns what `mtord(f)` does.

Errors: neither or both of `file` and `text`; `file` not one readable
path; `text` not text or bytes; a needed column missing (named); a value
that is not a number, `N/A` or empty in a numeric column (its column and
line).

## References

Ontario Ministry of Transportation (2022). *Average Annual Daily Traffic
(AADT): Metadata for the Provincial Volumes Report*, version 2.0 (file
"Traffic Volume Metadata Information - Jul 2021").

## See also

[`trfx()`](https://rootcoder007.github.io/crimlab/reference/trfx.md),
[`trfgr()`](https://rootcoder007.github.io/crimlab/reference/trfgr.md),
[`crtrt()`](https://rootcoder007.github.io/crimlab/reference/crtrt.md),
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md).

## Examples

``` r
f <- system.file("extdata", "mtosamp.csv", package = "crimlab")
if (nzchar(f)) {
  m <- mtord(f)
  x <- trfx(m$tab$aadt, m$tab$len, year = m$tab$year)
  tapply(x$vkt, m$tab$year, sum, na.rm = TRUE)
}
#>     2021     2022     2023     2024 
#> 41239525 42359710 24883145 39985500 
```
