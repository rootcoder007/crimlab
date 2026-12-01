# Staffing rules for cyclic demand compared on the time-varying queue

Staffs a cycle of periods by each of the period-by-period rules of
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
(plain SIPP and its lagged variants) to a target probability of delay,
evaluates each staffing on the queue whose arrival rate moves from
period to period, and tabulates what Green, Kolesar and Soares (2001)
tabulate: the staff-hours each rule uses, the periods in which the
probability of delay exceeds 110 per cent of the target at some time,
and the largest and mean probability of delay over the cycle.

## Usage

``` r
erlcmp(
  lam,
  mu,
  tgt = 0.2,
  rules = c("none", "mean", "max", "mix", "inf"),
  plen = 1,
  nstep = 60
)
```

## Arguments

- lam:

  The arrival rate of each period of the cycle: numbers from 0.

- mu:

  The service rate: one positive number.

- tgt:

  The target probability of delay: one number in (0, 1). Default `0.2`.

- rules:

  The rules compared: any of `"none"`, `"mean"`, `"max"`, `"mix"`,
  `"inf"` (see
  [`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)).
  Default all five.

- plen:

  The length of a period in the unit of time of the rates. Default `1`.

- nstep:

  The Runge-Kutta steps per period. Default `60`.

## Value

A list of class `erlcmp`: `tab`, a data frame with a row per rule
(`rule`, `shrs`, `nover`, `pdmax`, `pdavg`); `stf`, the staffing of each
rule (`rule`, `per`, `c`); `curve`, \\p_D(t)\\ of each rule (`rule`,
`t`, `pd`); `lam`, `tgt`, `plen`.

## Method

For each rule \\R\\ in `rules`, \\c_i^R\\ is the staffing of
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
with `by = "pw"`, `tgt` and `lag = R`, and \\p_D^R(t)\\ the probability
of delay of the \\M_t/M/c_t\\ queue under it over one cycle in its
periodic regime (the Kolmogorov forward equations solved as the section
"Time-varying evaluation" of
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
states). Reported: `shrs` \\= L \sum_i c_i^R\\, the staff-hours of the
cycle; `nover`, the number of periods with \\\max\_{t \in i} p_D^R(t) \>
1.1\\\mathrm{tgt}\\ (the paper's count of planning periods whose delay
probability exceeds 110 per cent of the target); `pdmax` and `pdavg`,
the largest and mean \\p_D^R(t)\\ over the cycle.

## Algorithm

For each rule, in the order `"none"`, `"mean"`, `"max"`, `"mix"`,
`"inf"` whatever the order of `rules`:
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
with `tv = TRUE` (staffing and the Runge-Kutta evaluation, `nstep` steps
a period), then the four measures from its tables.

## Assumptions

Those of
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)'s
time-varying evaluation: Poisson arrivals at a rate constant within each
period and repeating every cycle, exponential service of one rate,
servers that change at the period boundaries, no abandonment. The
paper's arrival rates are sinusoidal within the period; here they are
the steps given.

Errors: those of
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md);
`rules` not among its `lag` values.

## References

Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP
approach for staffing service systems that have cyclic demands.
*Operations Research*, 49(4), 549-564.
[doi:10.1287/opre.49.4.549.11228](https://doi.org/10.1287/opre.49.4.549.11228)

## See also

[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md),
[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md).

## Examples

``` r
lam <- 6 + 4 * sin(2 * pi * (0:23) / 24)
r <- erlcmp(lam, mu = 1, tgt = 0.2, rules = c("none", "mean", "inf"),
            nstep = 10)
r$tab
#>   rule shrs nover     pdmax     pdavg
#> 1 none  226     9 0.3936983 0.1700858
#> 2 mean  226     3 0.2395086 0.1458137
#> 3  inf  225     3 0.2417821 0.1470770
op <- par(no.readonly = TRUE)
plot(r)

par(op)
```
