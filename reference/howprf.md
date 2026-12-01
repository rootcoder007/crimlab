# Demand by hour of the week

The mean number of calls (incidents, arrests, stops) in each of the 168
hours of the week, Monday 00:00 first, with an exact Poisson interval,
each hour's share of the week and its ratio to the average hour: the
profile from which shifts and dispatch staffing are planned
([`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md),
[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md),
[`shmin()`](https://rootcoder007.github.io/crimlab/reference/shmin.md)).

## Usage

``` r
howprf(
  time,
  w = NULL,
  tz = 0,
  from = NULL,
  to = NULL,
  level = 0.95,
  narm = FALSE
)
```

## Arguments

- time:

  The times of the events: date-times (`POSIXct`) or seconds since
  1970-01-01 00:00 UTC.

- w:

  `NULL`, or the count of each time: numbers from 0.

- tz:

  The offset of local time from UTC in hours: one number (-5 for Eastern
  Standard Time). Default `0` (UTC).

- from, to:

  `NULL`, or the start and end of the window: date-times or seconds (the
  end excluded).

- level:

  The level of the intervals. Default `0.95`.

- narm:

  `TRUE` to drop events with a missing time (counted in `miss`); `FALSE`
  (the default) refuses them.

## Value

A list of class `howprf`: `tab`, a data frame of 168 rows, Monday 00:00
first: `how` (0 to 167), `day` (`"Mon"` to `"Sun"`), `hour`, `n`
(\\x_h\\), `expo` (\\e_h\\, hours observed), `mean`, `lo`, `hi`, `share`
and `ratio`; `tot` (events), `weeks` (\\\sum e_h / 168\\), `from`, `to`
(seconds), `miss`, `level`.

## Setting and estimator

Events at times \\t_i\\ (seconds since 1970-01-01 00:00 UTC, as a
date-time carries them) with counts \\w_i\\ (1 each by default) are
observed over a window \\\[F, E)\\. Local time is \\t_i + 3600\\z\\ for
a fixed offset of \\z\\ hours (`tz`); hour \\k = \lfloor (t + 3600
z)/3600 \rfloor\\ of the epoch falls on day \\\lfloor k/24 \rfloor\\,
whose weekday from Monday is \\(\lfloor k/24\rfloor + 3) \bmod 7\\ (1
January 1970 was a Thursday), and its hour of week is \\h = 24 \cdot
\text{weekday} + k \bmod 24\\. With \\x_h\\ the events in hour of week
\\h\\ and \\e_h\\ the number of clock hours of the window that are hour
\\h\\ (its exposure: the weeks observed, which may differ by one between
hours when the window is not whole weeks), \$\$\hat m_h = x_h / e_h,
\qquad \hat s_h = x_h / \sum_g x_g, \qquad \hat r_h = \hat m_h \Big/
\frac{\sum_g x_g}{\sum_g e_g}.\$\$ The interval of \\\hat m_h\\ is
Garwood's exact Poisson interval, \\\[\tfrac{1}{2}\chi^2\_{2x,\alpha/2},
\tfrac{1}{2}\chi^2\_{2x+2, 1-\alpha/2}\] / e_h\\ (lower limit 0 when \\x
= 0\\), computed as gamma quantiles; with weights that are not whole
numbers it is the interval of counts and only approximate.

## Assumptions

The interval takes the count of each hour of week to be Poisson given
its exposure, the same rate in every week of the window: a trend, a
holiday or a season inside the window widens the real uncertainty beyond
it (look at
[`sndcmp()`](https://rootcoder007.github.io/crimlab/reference/sndcmp.md)
or fit
[`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md)
with week and holiday terms when the window is long). The window should
hold whole weeks; by default it runs from the Monday 00:00 (local)
before the first event to the Monday 00:00 after the last, so the first
and last weeks count as observed in full. Daylight-saving changes are
not followed (one fixed offset).

Errors: `time` not date-times or numbers; a missing time without `narm`;
`w` not one count from 0 per time; `tz` not one number in \[-24, 24\];
`from` not before `to`, or events outside the window; `level` outside
(0, 1).

## References

Garwood, F. (1936). Fiducial limits for the Poisson distribution.
*Biometrika*, 28(3-4), 437-442.
[doi:10.1093/biomet/28.3-4.437](https://doi.org/10.1093/biomet/28.3-4.437)

## See also

[`grprr()`](https://rootcoder007.github.io/crimlab/reference/grprr.md)
for rates by any grouping,
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
and
[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md)
for the staff the profile calls for.

## Examples

``` r
set.seed(1)
t0 <- as.POSIXct("2026-01-05", tz = "UTC") # a Monday
tt <- t0 + sort(runif(2000, 0, 8 * 7 * 86400))
p <- howprf(tt)
head(p$tab)
#>   how day hour  n expo  mean        lo       hi  share ratio
#> 1   0 Mon    0 12    8 1.500 0.7750719 2.620198 0.0060 1.008
#> 2   1 Mon    1  9    8 1.125 0.5144216 2.135600 0.0045 0.756
#> 3   2 Mon    2 21    8 2.625 1.6249164 4.012591 0.0105 1.764
#> 4   3 Mon    3  7    8 0.875 0.3517954 1.802834 0.0035 0.588
#> 5   4 Mon    4 15    8 1.875 1.0494233 3.092527 0.0075 1.260
#> 6   5 Mon    5 15    8 1.875 1.0494233 3.092527 0.0075 1.260
p$weeks
#> [1] 8
# the busiest hours of the week
p$tab[order(-p$tab$mean)[1:5], c("day", "hour", "mean", "lo", "hi")]
#>     day hour  mean       lo       hi
#> 133 Sat   12 2.875 1.822503 4.313912
#> 11  Mon   10 2.750 1.723410 4.163533
#> 3   Mon    2 2.625 1.624916 4.012591
#> 37  Tue   12 2.625 1.624916 4.012591
#> 155 Sun   10 2.625 1.624916 4.012591
```
