# Spatial-temporal moving average

For each event, the mean centre of the `span` events centred on it in
time order (ties in input order), the window shortened at the ends of
the series: the spatial-temporal moving average of the CrimeStat IV
manual (Levine 2013, chapter 12, "Space-Time Analysis", pp.
12.13-12.14), which defines it as "the moving mean center of M
observations", the span M centred on each observation in order of
occurrence, with fewer observations at the ends (span 5: three at the
first and last, four at the second and next-to-last). With the events
sorted by `t` as \\1, \dots, n\\ and \\h = (\mathrm{span} - 1) / 2\\,
\$\$\bar x_i = \frac{1}{\|W_i\|} \sum\_{j \in W_i} x_j, \qquad W_i =
\\\max(1, i - h), \dots, \min(n, i + h)\\,\$\$ and likewise \\\bar
y_i\\. The manual allows an even span (the window then falls between two
events) and recommends an odd one; here the span must be odd. The manual
describes the mean centre in projected coordinates; with `lonlat = TRUE`
the mean centre is that of
[`cgstat()`](https://rootcoder007.github.io/crimlab/reference/cgstat.md).
It traces how the centre of a series of incidents moves over time, a
descriptive device; it tests nothing.

## Usage

``` r
stmavg(x, y = NULL, t, span = 5, lonlat = FALSE)
```

## Arguments

- x, y:

  The points: `x` and `y` numeric vectors of equal length; or `x` a
  matrix or data frame with columns named `x` and `y` (or `X` and `Y`,
  as `sf::st_coordinates()` names them, or `lon` and `lat` with
  `lonlat = TRUE`) and `y` `NULL`; or `x` an sf or sfc object of POINT
  geometries, whose coordinate reference system must agree with
  `lonlat`. An unnamed two-column matrix is read as `x` then `y`; other
  columns are never taken by position. Vectors given separately (`x`,
  `y`, and `w` or `t` where a function takes them) are matched by name
  when every one is named and no name repeats, as elsewhere in the
  package; otherwise by position. No missing or infinite values.

- t:

  The time of each event: finite numbers (for dates,
  [`as.numeric()`](https://rdrr.io/r/base/numeric.html) of them, in days
  or seconds).

- span:

  The window: one odd whole number from 1 (CrimeStat's default is 5).

- lonlat:

  `FALSE` (the default) when `x` and `y` are planar coordinates in one
  length unit; `TRUE` when they are longitude and latitude in degrees,
  which are then projected to metres by
  [`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
  about their own centre, and centres are returned in degrees. It is
  never guessed.

## Value

A data frame with one row per event, in input order: `mx`, `my` (the
window's mean centre, in degrees when `lonlat = TRUE`) and `n` (events
in the window).

## Details

With the events sorted by time, \\t\_{(1)} \le \dots \le t\_{(n)}\\
(ties in input order), \\h = (\mathrm{span} - 1)/2\\ and \\W_q =
\\\max(1, q - h), \dots, \min(n, q + h)\\\\, the event of rank \\q\\
gets \$\$(\bar x_q, \bar y_q) = \frac{1}{\|W_q\|} \sum\_{l \in W_q}
(x\_{(l)}, y\_{(l)}), \qquad n_q = \|W_q\|,\$\$ returned in input order.
Windows are counts of events, not spans of time: unequal gaps between
events are not taken into account. Algorithm: one sort and running
windows, \\O(n \log n + n \cdot \mathrm{span})\\. Assumption: the events
belong to one series and the order in time is the order of interest.
With `lonlat = TRUE` the means are taken on the
[`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
projection and returned in degrees.

## References

Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the
Analysis of Crime Incident Locations* (version 4.0). NCJ 242960. Ned
Levine & Associates, Houston, TX, and the National Institute of Justice,
Washington, DC.

## Examples

``` r
stmavg(x = 1:7, y = c(1, 1, 2, 3, 5, 8, 13), t = 7:1, span = 3)
#>    mx        my n
#> 1 1.5  1.000000 2
#> 2 2.0  1.333333 3
#> 3 3.0  2.000000 3
#> 4 4.0  3.333333 3
#> 5 5.0  5.333333 3
#> 6 6.0  8.666667 3
#> 7 6.5 10.500000 2
```
