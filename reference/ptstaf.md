# Patrol officers from workload: the performance-based staffing model

Officers each period (shift, hour of the week) needs for its calls for
service, once a share of their time is kept for patrol, self-initiated
and administrative work, and once absences are allowed for: the workload
model of Wilson and Weiss (2014). The same arithmetic gives the ICMA
saturation index and its "Rule of 60" staffing (McCabe), and the Police
Allocation Manual's officers for obligated time (Stenzel 1993).

## Usage

``` r
ptstaf(
  cfs,
  tpc = NULL,
  bkup = 0,
  plen = 8,
  days = 365,
  share = 1/3,
  srf = 1,
  on = NULL,
  pre = NULL,
  pfile = NULL,
  presets = NULL
)
```

## Arguments

- cfs:

  The calls for service of each period over the span of the data:
  numbers from 0 (or the obligated hours, with `tpc = 1`).

- tpc:

  The mean time per call, in hours: numbers from 0.

- bkup:

  The share of calls with a back-up unit: numbers from 0 (0.25 in Wilson
  and Weiss's examples). Default 0.

- plen:

  The hours of the period in a day: numbers in (0, 24\] (8 for a shift,
  1 for an hour). Default 8.

- days:

  The days the counts cover: positive numbers (365 for a year, 1 for a
  day's or an hour's average). Default 365.

- share:

  The share of on-duty time to be spent on calls: numbers in (0, 1\].
  Default `1/3`.

- srf:

  The shift-relief factor: positive numbers (1, the default, for
  officers on duty only).

- on:

  `NULL`, or the officers on duty now in each period: positive numbers
  (for the saturation index).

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

A list of class `ptstaf`: `tab`, a data frame with a row per period:
`per` (the names of `cfs`, or the period numbers), `work` (\\W\\),
`busy` (\\B\\), `duty` (\\N\\), `asgn` (\\N \cdot \mathrm{SRF}\\),
`nint` (it rounded up) and with `on` also `on` and `si`; `tot`, the sum
of `nint`.

## Setting and formulas

For period \\p\\ with \\n_p\\ calls for service over the span of the
data (a year of calls by shift, say), mean time per call \\s_p\\ in
hours (dispatch to the last unit clearing), and a share \\b\\ of calls
handled by an extra back-up unit, the obligated workload is \$\$W_p =
n_p (1 + b) s_p\$\$ officer-hours. An officer working the period every
day of the span gives \\h d\\ hours (`plen` times `days`: 8 x 365 =
2,920 for a year of an 8-hour shift), so the officers busy on calls on
average are \\B_p = W_p / (h d)\\. With the share \\q\\ of time to be
spent on calls (`share`: 1/3 in the early IACP model, 0.25 in Wilson and
Weiss's Delaware, Ohio, example, 0.6 the ceiling of the ICMA Rule of
60), the officers on duty needed are \\N_p = B_p / q\\, and those to
assign are \\N_p\\\mathrm{SRF}\\ with the shift-relief factor of
[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md)
(`srf`), rounded up to whole officers in `nint`. With the officers now
on duty \\O_p\\ (`on`) the saturation index is \\SI_p = B_p / O_p\\, the
share of available officer time taken by the workload.

Worked cases: Delaware, Ohio (Wilson and Weiss 2014, tables 3.10 to
3.12): 3,673 hours on shift one over a year, \\3673/2920 = 1.26\\
officers, times 4 for a 25 per cent share, 5.03, times an SRF of 1.8,
9.06, so 10 officers; the ICMA example (McCabe): 7.52 officer-hours of
workload in an hour, \\7.52/0.60 = 12.5\\ officers on duty, and with a
quarter of those assigned away on a typical shift \\12.5/0.75\\, 17
assigned (`srf = 1/0.75`); the Manual's \\N_r = \mathrm{ADOT} / S\\ is
\\B_p\\ with `days = 1` and the daily obligated hours. The tests
reproduce each.

## Assumptions

Workload is the time recorded by dispatch; back-up officers' time and
reports written later are often missing from it (the back-up share \\b\\
stands in for the first). The model staffs average workload: it does not
ask whether a unit is free when a call comes (use
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
for that), and the share \\q\\ is a policy choice, not an estimate
(Wilson and Weiss 2014 discuss how agencies set it; officers per 1,000
residents, which they criticise, measures no workload). Arithmetic only:
no variance is computed.

## Defaults and presets

The default share, 1/3, is the IACP model's as Wilson and Weiss (2014,
p. 35) report it (`pre = "iacp"`); `delaware` (0.25 with a relief factor
of 1.8, their worked case) and `icma60` (0.6 with 1/0.75, McCabe's) are
the other shipped presets
([`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md));
the share is a policy choice and an agency's own value, given as `share`
or in a user's file, is what the model is meant for. The other defaults
(8-hour periods, 365 days, no back-up share, no relief factor) are plain
choices.

Errors: an argument not numeric or not finite; `cfs` or `tpc` below 0;
`bkup` below 0; `plen` not in (0, 24\]; `days` not positive; `share` not
in (0, 1\]; `srf` not positive; `on` not positive; lengths that do not
recycle.

## References

Wilson, J. M. and Weiss, A. (2014). *A Performance-Based Approach to
Police Staffing and Allocation*. Office of Community Oriented Policing
Services, U.S. Department of Justice, Washington, DC. ISBN
978-1-932582-60-4.

McCabe, J. (undated; the ICMA file is dated November 2013). *An Analysis
of Police Department Staffing: How Many Officers Do You Really Need?*
ICMA Center for Public Safety Management white paper, International
City/County Management Association, Washington, DC.

Stenzel, W. W. (1993). *Police Personnel Allocation Manual: User's
Guide*, version M3.0. National Highway Traffic Safety Administration,
U.S. Department of Transportation. NCJ 154019.

## See also

[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md)
for the relief factor,
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
for staffing to a response target,
[`ptintv()`](https://rootcoder007.github.io/crimlab/reference/ptintv.md)
for patrol coverage.

## Examples

``` r
# Delaware, Ohio: hours on calls by shift over a year (tables 3.10-3.12)
ptstaf(c(one = 3673, two = 5280, three = 2124), tpc = 1, days = 365,
       share = 0.25, srf = 1.8)
#> ptstaf: patrol officers from workload; 30 to assign over 3 periods
#>    per work   busy  duty   asgn nint
#>    one 3673 1.2579 5.032  9.057   10
#>    two 5280 1.8082 7.233 13.019   14
#>  three 2124 0.7274 2.910  5.237    6
# an hour with 7.52 officer-hours of workload, the Rule of 60
ptstaf(7.52, 1, plen = 1, days = 1, share = 0.6, srf = 1 / 0.75,
       on = 10)$tab
#>   per work busy     duty     asgn nint on    si
#> 1   1 7.52 7.52 12.53333 16.71111   17 10 0.752
```
