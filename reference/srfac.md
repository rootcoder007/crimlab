# Shift-relief factor: officers to assign for each one on duty

How many officers a post needs on the roster so that one is working it
every day, once days off, leave, training, court and sickness are taken
out: the shift-relief factor of Wilson and Weiss (2014) from the hours
off per officer, or that of the Police Allocation Manual (Stenzel 1993)
from the paid week less benefit and temporary-assignment hours; with the
officers a post needs to be covered around the clock and, given a wage,
what a shortfall of hours costs at overtime and at straight time.

## Usage

``` r
srfac(
  len = 8,
  off = NULL,
  aww = NULL,
  days = 365,
  cover = 24,
  posts = 1,
  wage = NULL,
  otx = 1.5,
  short = 0,
  pre = NULL,
  pfile = NULL,
  presets = NULL
)
```

## Arguments

- len:

  The shift length in hours: numbers in (0, 24\], one per scheme
  (default 8).

- off:

  The hours off per officer per year (summed over their kinds): numbers
  from 0, one per scheme. No default: `NULL` is refused unless a preset
  sets it.

- aww:

  `NULL` (Wilson and Weiss: \\A = D L - T\\), or the paid hours of the
  average week (Police Allocation Manual: \\A = D W/7 - T\\): positive
  numbers.

- days:

  The days in the year: one number in \[1, 366\] (default 365).

- cover:

  The hours a day a post is covered: numbers in (0, 24\] (default 24).

- posts:

  The posts: numbers from 0 (default 1).

- wage:

  `NULL` (the default: no costs), or the hourly wage: numbers from 0.

- otx:

  The overtime premium: numbers from 0 (default 1.5).

- short:

  The hours a year to be covered beyond the roster: numbers from 0 (with
  `wage`). Default 0.

- pre:

  `NULL`, the name of a preset (see
  [`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md))
  or a named list of values: the values are used for the arguments the
  call does not give.

- pfile:

  `NULL`, or a user's file of presets (see
  [`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md)).

- presets:

  `NULL`, or presets for this call only: a named list of named lists of
  values (see
  [`opsreg()`](https://rootcoder007.github.io/crimlab/reference/opsreg.md)).

## Value

A list of class `srfac`: `tab`, a data frame with a row per scheme:
`len`, `off`, `need` (\\H\\, hours a post needs a year), `avail`
(\\A\\), `srf`, `nper` (officers per post at `cover` hours a day),
`nall` (for all `posts`) and, with `wage`, `ot` and `st` (the cost of
`short` hours at overtime and at straight time) and `fte`; `form`
(`"ww"` or `"pam"`), `days`.

## Setting and formulas

For a scheme with shifts of \\L\\ hours on \\D\\ days a year (365), the
hours one post (one officer on duty on one shift every day) needs in a
year are \\H = D L\\. The hours an officer is available for it are, as
Wilson and Weiss (2014, ch. 3) count them, \\A = D L - T\\ with \\T\\
the total hours off per officer per year (regular days off, vacation,
holidays, sick leave, training, court and the like, summed in `off`),
or, as the Police Allocation Manual counts them (worksheet 8.2), \\A =
D\\W/7 - T\\ with \\W\\ the paid hours of the average week (`aww`) and
\\T\\ the benefit hours off plus the on-duty hours of temporary
assignments away from patrol. The relief factor is \$\$\mathrm{SRF} =
\frac{H}{A} = \frac{D L}{A},\$\$ the officers to assign per officer on
duty. A post covered \\h\\ hours a day (24 for round-the-clock cover)
takes \\h/L\\ shifts a day and so \\N = \mathrm{SRF}\\ h / L\\ officers,
and `posts` such posts take `posts` times as many. With a wage \\w\\ per
hour, a shortfall of \\S\\ hours a year costs \\S w m\\ at overtime with
premium \\m\\ (`otx`, 1.5 for time and a half) and \\S w\\ at straight
time, which is \\S/A\\ officers' worth of available hours (`fte`); the
comparison leaves out benefits and the other costs of an officer, which
the analyst adds.

Worked cases of the sources: eight-hour shifts with 1,222.5 hours off,
\\2920/1697.5 = 1.72\\; ten-hour, 1,950.5 off, \\3650/1699.5 = 2.15\\;
twelve-hour, 2,704 off, \\4380/1676 = 2.61\\ (Wilson and Weiss 2014,
tables 3.5 to 3.7); a 40-hour week with 275.2 benefit and 138.7
temporary-assignment hours, \\2920/1671.81 = 1.747\\ (Stenzel 1993,
worksheet 8.2); the Manual's state version (1991, p. 21): 1,770 on-duty
hours, 8-hour shifts, an SRF of 1.65; Fritsch, Liederbach and Taylor
(2009, pp. 51-52): 1,550 net hours of 2,086 contracted, "almost six"
officers for one position around the clock (\\8760/1550 = 5.65\\). The
tests reproduce each.

## Assumptions

Averages over officers and over the year: the factor says nothing of
which days are short (holidays, summer leave), and an agency's own leave
records give a truer \\T\\ than entitlements (Wilson and Weiss assume
all leave is used, which errs toward more officers). The two sources
differ in what \\T\\ holds: in Wilson and Weiss it includes the regular
days off of the shift pattern, in the Manual these are already out of
the paid week. Arithmetic only: no variance is computed.

## Defaults and presets

The defaults are plain choices, not standards: 8-hour shifts, 365 days,
cover around the clock (24), overtime at time and a half (1.5). The
hours off are the agency's own; `pre` names a sourced example (`ww8`,
`ww10`, `ww12`, `pam93`: see
[`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md))
or a user's own.

Errors: an argument not numeric or not finite; `len` not in (0, 24\];
`off` below 0; `aww` not positive; `days` not in \[1, 366\]; `cover` not
in (0, 24\]; `posts`, `wage`, `otx` or `short` below 0; lengths that do
not recycle; available hours \\A \le 0\\ for a scheme (named).

## References

Wilson, J. M. and Weiss, A. (2014). *A Performance-Based Approach to
Police Staffing and Allocation*. Office of Community Oriented Policing
Services, U.S. Department of Justice, Washington, DC. ISBN
978-1-932582-60-4.

Fritsch, E. J., Liederbach, J. and Taylor, R. W. (2009). *Police Patrol
Allocation and Deployment*. Pearson Prentice Hall, Upper Saddle River,
NJ. ISBN 978-0-13-513183-1 (net annual work hours and the relief factor,
pp. 51-52).

Stenzel, W. W. (1993). *Police Personnel Allocation Manual: User's
Guide. Determination of the Number and Allocation of Personnel for
Patrol and Traffic Services for Municipal Law Enforcement Agencies*,
version M3.0. National Highway Traffic Safety Administration, U.S.
Department of Transportation (prepared by the Traffic Institute,
Northwestern University). NCJ 154019.

## See also

[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md)
for officers from workload,
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
for staff from a queue target.

## Examples

``` r
# the three schemes of Wilson and Weiss (2014), tables 3.5 to 3.7
srfac(c(8, 10, 12), c(1222.5, 1950.5, 2704))
#> srfac: shift-relief factor (Wilson and Weiss), 365 days a year
#>  len  off need avail   srf  nper  nall
#>    8 1222 2920  1698 1.720 5.161 5.161
#>   10 1950 3650  1700 2.148 5.154 5.154
#>   12 2704 4380  1676 2.613 5.227 5.227
# the Police Allocation Manual's worksheet 8.2, and the cost of
# 2,000 hours of shortfall at $50 an hour
srfac(8, 275.2 + 138.7, aww = 40, wage = 50, short = 2000)$tab
#>   len   off need    avail      srf     nper     nall     ot    st      fte
#> 1   8 413.9 2920 1671.814 1.746605 5.239816 5.239816 150000 1e+05 1.196305
```
