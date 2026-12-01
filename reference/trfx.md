# Traffic exposure, design volumes and collision rates of road sections

From the annual volumes of road sections (the Ontario Ministry of
Transportation's provincial volumes, read by
[`mtord()`](https://rootcoder007.github.io/crimlab/reference/mtord.md),
or any agency's counts): vehicle-kilometres travelled, the design-hour
and directional design-hour volumes, truck volumes, seasonal ratios and,
with collision counts, collision rates per million vehicle-kilometres;
for intersections, million entering vehicles and the rate per million
entering vehicles.

## Usage

``` r
trfx(
  aadt = NULL,
  len = NULL,
  year = NULL,
  days = 365,
  dhv = NULL,
  dsplit = NULL,
  trk = NULL,
  sadt = NULL,
  sawdt = NULL,
  wadt = NULL,
  n = NULL,
  yrs = 1,
  tev = NULL
)
```

## Arguments

- aadt:

  Average annual daily traffic: numbers from 0 (or `NA`). Default
  `NULL`: needed with `len` unless `tev` is given.

- len:

  Section length in km: numbers from 0 (default `NULL`, as `aadt`).

- year:

  `NULL` (default; `days` days in every year), or the year of each row
  (leap years have 366 days).

- days:

  The days of a year without `year`: one number (default 365).

- dhv, dsplit, trk:

  `NULL` (default; their columns are left out), or the DHV percentage,
  the design-hour directional split percentage and the truck percentage
  of each row.

- sadt, sawdt, wadt:

  `NULL` (default; their ratios are left out), or the seasonal volumes
  of each row.

- n:

  `NULL` (default; no rate), or the collisions of each row over `yrs`
  years.

- yrs:

  The years the collisions cover: one positive number (default 1).

- tev:

  `NULL` (default; road sections), or the total entering vehicles per
  day of each intersection (in place of `aadt` and `len`).

## Value

A data frame with a row per section: for sections `vkt`, `mvkm`, and
with the optional inputs `dhvv`, `ddhv`, `aadtt`, `rsadt`, `rsawdt`,
`rwadt`, `rate`; for intersections `mev` and `rate`.

## Definitions

For section \\i\\ with average annual daily traffic \\A_i\\ (two-way, 1
January to 31 December), length \\L_i\\ km and \\D_i\\ days in the year
(366 in a leap year when `year` is given, else `days`):
\$\$\mathrm{VKT}\_i = A_i L_i D_i, \qquad \mathrm{MVKM}\_i =
\mathrm{VKT}\_i / 10^6,\$\$ as the MTO metadata defines the exposure of
its collision rate (collisions per MVKM). The design hour volume is
\\\mathrm{DHV} = K A\\ with \\K\\ the DHV percentage over 100 (the 30th
highest hourly volume of the year as a share of AADT), the directional
design hour volume \\\mathrm{DDHV} = K D A\\ with \\D\\ the design-hour
directional split over 100 (the peak direction's share of the design
hour; MTO: "must not be applied to AADT"), the truck volume
\\\mathrm{AADTT} = A\\T/100\\ with \\T\\ the truck percentage, and the
seasonal ratios SADT/AADT, SAWDT/AADT and WADT/AADT. With \\n_i\\
collisions over \\y\\ years (`yrs`), the rate is \\n_i /
(y\\\mathrm{MVKM}\_i)\\. For an intersection with total entering
vehicles per day \\\mathrm{TEV}\_i\\ (`tev`, in place of `aadt` and
`len`), \\\mathrm{MEV}\_i = \mathrm{TEV}\_i\\ y\\ 365 / 10^6\\ and the
rate is \\n_i / \mathrm{MEV}\_i\\ (Highway Safety Manual, chapter 4,
equations 4-2 and 4-3, where the 365 days are fixed).

## Assumptions

AADT is an estimate: MTO counts about a third of its sections each year
and trends the others (`count` of
[`mtord()`](https://rootcoder007.github.io/crimlab/reference/mtord.md)),
so exposures of trended years carry that error, which no interval here
includes. The rate assumes collisions proportional to exposure; they are
not (rates fall with volume on many roads), so compare rates of sections
of similar volume and type, or use
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md)
with a safety performance function. Intervals for rates come from
[`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md)
with `n` the collisions and the exposure `mvkm` (times `yrs`).

Errors: an argument not numeric or below 0 (missing values are allowed
and propagate, as `N/A` in the MTO file does); neither `aadt` with `len`
nor `tev`, or both; lengths that differ; `days` not in \[1, 366\]; `yrs`
not positive; `year` not whole numbers.

## References

Ontario Ministry of Transportation (2022). *Average Annual Daily Traffic
(AADT): Metadata for the Provincial Volumes Report*, version 2.0.

American Association of State Highway and Transportation Officials
(2010). *Highway Safety Manual*, 1st edition, chapter 4 (network
screening). AASHTO, Washington, DC. Equations 4-2 and 4-3 (and 4-8,
4-9).

## See also

[`mtord()`](https://rootcoder007.github.io/crimlab/reference/mtord.md)
to read the MTO file,
[`crtrt()`](https://rootcoder007.github.io/crimlab/reference/crtrt.md)
for critical rates,
[`ebsafe()`](https://rootcoder007.github.io/crimlab/reference/ebsafe.md),
[`trfgr()`](https://rootcoder007.github.io/crimlab/reference/trfgr.md),
[`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md)
for intervals.

## Examples

``` r
trfx(aadt = c(19800, 5200), len = c(0.23, 4.1), year = c(1988, 2024),
     dhv = c(10, 12), dsplit = c(70, 55), trk = c(21.8, 8), n = c(3, 4))
#>    aadt  len days     vkt     mvkm dhvv   ddhv  aadtt      rate
#> 1 19800 0.23  366 1666764 1.666764 1980 1386.0 4316.4 1.7998949
#> 2  5200 4.10  366 7803120 7.803120  624  343.2  416.0 0.5126155
trfx(tev = 22000, n = 34, yrs = 3)
#>     tev   mev     rate
#> 1 22000 24.09 1.411374
```
