# Patrol interval: how often a patrol passes, and the officers it takes

The patrol interval of the Police Allocation Manual (Stenzel 1993): the
average time before a patrol unit on uncommitted (free) patrol passes a
given point of the road network (a stranded motorist, a resident's
street), from the road length, the units on patrol, their speed and the
share of their time on free patrol; or the other way round, the units
and on-duty officers per day a target interval needs.

## Usage

``` r
ptintv(miles, units = NULL, speed, fu = 1, pi = NULL, wc = 168, slen = 8)
```

## Arguments

- miles:

  The road length: positive numbers (miles or km).

- units:

  `NULL`, or the units on uncommitted patrol: positive numbers (gives
  the interval).

- speed:

  The patrol speed per hour, in the unit of `miles`.

- fu:

  The share of time on uncommitted patrol: numbers in (0, 1\]. Default
  1.

- pi:

  `NULL`, or the target interval in hours (gives the units).

- wc:

  The hours of cover a week: numbers in (0, 168\]. Default 168.

- slen:

  The shift length in hours: numbers in (0, 24\]. Default 8.

## Value

A data frame with a row per case: `miles`, `speed`, `fu`, and `units`
and `pi` (one of them computed), and with `pi` given also `npp`, the
on-duty officers per day.

## Formulas

With road length \\M\\ (miles or km), \\N\\ units on duty, patrol speed
\\S\\ (miles or km per hour), and the share \\f_u\\ of each unit's time
on uncommitted patrol (minutes per hour \\m_u/60\\), \$\$\mathrm{PI} =
\frac{M}{N S f_u}\$\$ hours (Appendix D.2, formula D.2.1: the time all
units together take to drive every road once). For a target
\\\mathrm{PI}\\ with cover of \\W\\ hours a week (168 for round the
clock), the units needed are \\N = M W / (S f_u \mathrm{PI}\\ 168)\\
(D.2.10 and D.2.12) and the on-duty officers per day with shifts of
\\L\\ hours \\N\_{pp} = N\cdot 24/L\\ (D.2.13), which with \\f_u = 1\\
is the Manual's \\M W/(7 S L\\ \mathrm{PI})\\ (D.2.14). Multiply by a
relief factor
([`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md))
for the officers to assign. Arithmetic only.

## Assumptions

The Manual's: free patrol spread at random and evenly over all roads of
one type, and only free patrol counted (a unit on a call that passes the
motorist is not). Give each road type its own call (the Manual's field
test used intervals from about 2 hours on primary roads to a week on
residential streets). Units are one-officer units.

Errors: `miles` or `speed` not positive; `fu` not in (0, 1\]; neither or
both of `units` and `pi`; `units` or `pi` not positive; `wc` not in (0,
168\]; `slen` not in (0, 24\]; lengths that do not recycle.

## References

Stenzel, W. W. (1993). *Police Personnel Allocation Manual: User's
Guide. Determination of the Number and Allocation of Personnel for
Patrol and Traffic Services for Municipal Law Enforcement Agencies*,
version M3.0, appendix D.2. National Highway Traffic Safety
Administration, U.S. Department of Transportation. NCJ 154019.

## See also

[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md)
for officers from calls for service,
[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md).

## Examples

``` r
# 120 miles of arterials, 3 units at 20 mph on free patrol 40% of time
ptintv(120, units = 3, speed = 20, fu = 0.4)
#>   miles speed  fu units pi
#> 1   120    20 0.4     3  5
# units and officers per day for a 2-hour interval, 24/7
ptintv(120, speed = 20, fu = 0.4, pi = 2)
#>   miles speed  fu pi units  npp
#> 1   120    20 0.4  2   7.5 22.5
```
