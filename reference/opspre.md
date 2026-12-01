# Named settings of the operations functions: shipped and the user's own

Lists the named settings ("presets") that
[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md),
[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md),
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
and
[`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md)
accept through their `pre` argument, with the values each sets and its
source, and checks a user's file of settings. Every setting is only a
shorthand: the same call with the values given as arguments gives the
same result, and an argument given in the call always overrides the
preset's value.

## Usage

``` r
opspre(generic = NULL, pfile = NULL)
```

## Arguments

- generic:

  `NULL` (all), or the function whose settings to list.

- pfile:

  `NULL`, or a user's file of settings (see the section); left `NULL`,
  the option `crimlab.opsfile` or the environment variable
  `CRIMLAB_OPSFILE` names it when set.

## Value

A data frame with a row per preset and argument: `preset`, `generic`,
`arg`, `value` (as text), `note`, `source`, `from` (`"shipped"` or
`"user"`).

## The files

The shipped settings are the rows of `ops.tsv` in the installed
package's `presets` folder; a user's own are rows of a file of the same
layout, named by the argument `pfile` of each function, or else by the
option `crimlab.opsfile` (R) or the environment variable
`CRIMLAB_OPSFILE` (R and every other language). The layout is
tab-separated text with the header `preset`, `generic`, `arg`, `value`,
`note`, `source` and one row per preset and argument; lines starting
with `#` are comments. A `value` is a number, numbers separated by
commas (a vector: the on and off run lengths of a rotation, say), or a
word (`by` of
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)).
Checked on loading, each refused in words naming the file and line: the
header; a `generic` that is not one of the four; an `arg` that the
generic does not take; a value that is not numbers where the argument
takes numbers; for `runs` of
[`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md),
numbers that are not whole and positive or are not an even count (on and
off runs alternate, so the cycle closes after an off run); the same
preset and argument twice in one file. A user's preset with the name of
a shipped one replaces it (all its rows), with a message.

## What is shipped, and why

Only settings that a source defines.
[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md):
`ww8`, `ww10`, `ww12` (shift length and hours off of Wilson and Weiss
2014, tables 3.5 to 3.7, notional data the report gives for
illustration) and `pam93` (the Police Allocation Manual's worksheet 8.2
example).
[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md):
`iacp` (one third of time on calls, the IACP model as Wilson and Weiss
2014, p. 35 report it), `delaware` (25 per cent and a relief factor of
1.8, their Delaware, Ohio example), `icma60` (the 60 per cent saturation
index and the 25 per cent of officers unavailable of McCabe's ICMA
paper).
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md):
`nena15` and `nena20` (90 per cent of 9-1-1 calls answered within 15
seconds, 95 per cent within 20, of NENA-STA-020.2-2026, with `t` in
hours: rates per hour).
[`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md):
`amd5x8`, `jax10`, `pd7x8`, `pd4x12`, schedules described in Amendola et
al. (2011) (patterns and pages on the
[`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md)
page). Names such as "Pitman", "2-2-3", "DuPont" or "Panama" are used
for different patterns by different agencies and no source at hand
defines them: they are not shipped, and
[`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md)'s
help shows them as explicit patterns.

Errors: `generic` not one of the four; the refusals of loading above.

## References

Wilson, J. M. and Weiss, A. (2014). *A Performance-Based Approach to
Police Staffing and Allocation*. Office of Community Oriented Policing
Services, U.S. Department of Justice. ISBN 978-1-932582-60-4.

Stenzel, W. W. (1993). *Police Personnel Allocation Manual: User's
Guide*, version M3.0. National Highway Traffic Safety Administration.
NCJ 154019.

McCabe, J. (undated; the ICMA file is dated November 2013). *An Analysis
of Police Department Staffing: How Many Officers Do You Really Need?*
ICMA Center for Public Safety Management white paper.

Amendola, K. L., Weisburd, D., Hamilton, E. E., Jones, G. and Slipka, M.
(2011). *The Impact of Shift Length in Policing on Performance, Health,
Quality of Life, Sleep, Fatigue, and Extra-Duty Employment*. Final
report, NIJ award 2005-FS-BX-0057. Police Foundation. NCJ 237330.

National Emergency Number Association (2026). *NENA Standard for 9-1-1
Call Processing*, NENA-STA-020.2-2026.

## See also

[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md),
[`ptstaf()`](https://rootcoder007.github.io/crimlab/reference/ptstaf.md),
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md),
[`rotcov()`](https://rootcoder007.github.io/crimlab/reference/rotcov.md).

## Examples

``` r
opspre("srfac")
#>   preset generic arg  value
#> 1    ww8   srfac len      8
#> 2    ww8   srfac off 1222.5
#> 3   ww10   srfac len     10
#> 4   ww10   srfac off 1950.5
#> 5   ww12   srfac len     12
#> 6   ww12   srfac off   2704
#> 7  pam93   srfac len      8
#> 8  pam93   srfac aww     40
#> 9  pam93   srfac off  413.9
#>                                                            note
#> 1                                     five 8-hour shifts weekly
#> 2       hours off per officer a year, regular days off included
#> 3                                    four 10-hour shifts weekly
#> 4       hours off per officer a year, regular days off included
#> 5                         12-hour shifts, 7 days off in each 14
#> 6       hours off per officer a year, regular days off included
#> 7                                                  shift length
#> 8                                paid hours of the average week
#> 9 275.2 benefit hours plus 138.7 hours of temporary assignments
#>                                                                   source
#> 1    Wilson and Weiss (2014), table 3.5 (notional data for illustration)
#> 2    Wilson and Weiss (2014), table 3.5 (notional data for illustration)
#> 3    Wilson and Weiss (2014), table 3.6 (notional data for illustration)
#> 4    Wilson and Weiss (2014), table 3.6 (notional data for illustration)
#> 5    Wilson and Weiss (2014), table 3.7 (notional data for illustration)
#> 6    Wilson and Weiss (2014), table 3.7 (notional data for illustration)
#> 7 Stenzel (1993), Police Allocation Manual M3.0, worksheet 8.2 (example)
#> 8 Stenzel (1993), Police Allocation Manual M3.0, worksheet 8.2 (example)
#> 9 Stenzel (1993), Police Allocation Manual M3.0, worksheet 8.2 (example)
#>      from
#> 1 shipped
#> 2 shipped
#> 3 shipped
#> 4 shipped
#> 5 shipped
#> 6 shipped
#> 7 shipped
#> 8 shipped
#> 9 shipped
# a user's own rotation and relief settings
f <- tempfile(fileext = ".tsv")
writeLines(c("preset\tgeneric\targ\tvalue\tnote\tsource",
             "our223\trotcov\truns\t2,2,3,2,2,3\t14 days\tour roster",
             "our223\trotcov\tlen\t12\t12-hour shifts\tour roster"), f)
opspre("rotcov", pfile = f)
#>    preset generic  arg       value
#> 1  amd5x8  rotcov runs         5,2
#> 2  amd5x8  rotcov  len           8
#> 3   jax10  rotcov runs 5,4,5,4,6,4
#> 4   jax10  rotcov  len          10
#> 5   pd7x8  rotcov runs 7,2,7,2,7,3
#> 6   pd7x8  rotcov  len           8
#> 7  pd4x12  rotcov runs         4,4
#> 8  pd4x12  rotcov  len          12
#> 9  our223  rotcov runs 2,2,3,2,2,3
#> 10 our223  rotcov  len          12
#>                                                                                                              note
#> 1                                                         five consecutive 8-hour shifts followed by two days off
#> 2                                                                                                   8-hour shifts
#> 3                                      5 on, 4 off; 5 on, 4 off; 6 on, 4 off (Jacksonville, Florida, as reported)
#> 4                                                                                                  10-hour shifts
#> 5  7 consecutive 8-hour days, 2 off after two cycles, 3 off after the third (Pierce and Dunham 1992, as reported)
#> 6                                                                                                   8-hour shifts
#> 7                                 4 consecutive 12-hour days on, then 4 off (Pierce and Dunham 1992, as reported)
#> 8                                                                                                  12-hour shifts
#> 9                                                                                                         14 days
#> 10                                                                                                 12-hour shifts
#>                                                                                       source
#> 1  Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. iv
#> 2  Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. iv
#> 3   Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 2
#> 4   Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 2
#> 5  Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 29
#> 6  Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 29
#> 7  Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 29
#> 8  Amendola, Weisburd, Hamilton, Jones and Slipka (2011), NIJ final report NCJ 237330, p. 29
#> 9                                                                                 our roster
#> 10                                                                                our roster
#>       from
#> 1  shipped
#> 2  shipped
#> 3  shipped
#> 4  shipped
#> 5  shipped
#> 6  shipped
#> 7  shipped
#> 8  shipped
#> 9     user
#> 10    user
rotcov(pre = "our223", pfile = f, start = c(7, 7, 19, 19),
       off = c(0, 7, 0, 7))$wkh
#> [1] 42
```
