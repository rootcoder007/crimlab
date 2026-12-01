# Staff each period needs: period-by-period Erlang staffing

The fewest call-takers (or units) in each period for the queue to meet a
target: a share of calls answered within `t` (`by = "sl"`, the form of
the 9-1-1 answering standard), a probability of waiting, a mean wait, or
with `pat` a share of callers who hang up. Each period is staffed as if
its load lasted (the stationary independent period-by-period method,
SIPP), beside the square-root staffing rule.

## Usage

``` r
erlstf(
  lam,
  mu = 1,
  tgt = 0.8,
  t = 0,
  by = c("sl", "pw", "wq", "pab"),
  pat = NULL,
  cmax = NULL,
  lag = c("none", "mean", "max", "mix", "inf"),
  plen = 1,
  tv = FALSE,
  nstep = 60,
  pre = NULL,
  pfile = NULL,
  presets = NULL
)
```

## Arguments

- lam:

  The arrival rate of each period: numbers from 0.

- mu:

  The service rate: positive numbers. Default `1`.

- tgt:

  The target: one number (a share for `"sl"`, `"pw"`, `"pab"`, a time
  for `"wq"`). Default `0.8`.

- t:

  The answer-time target of `"sl"`: one number from 0. Default `0`.

- by:

  `"sl"` (share answered within `t`, the default), `"pw"` (probability
  of waiting), `"wq"` (mean wait) or `"pab"` (share abandoning, with
  `pat`).

- pat:

  `NULL` (Erlang C) or the mean patience (Erlang A).

- cmax:

  `NULL` (\\\lceil a \rceil + 10\lceil\sqrt{a}\rceil + 50\\ in the
  busiest period) or the most servers to try: one whole number from 1.

- lag:

  `"none"` (plain SIPP), `"mean"`, `"max"` or `"mix"` (the rate lagged
  by a mean service time: average, largest, or the mixed rule) or
  `"inf"` (infinite-server offered load): see the section. Default
  `"none"`.

- plen:

  The length of each period in the unit of time of `lam` (with `lag`):
  one positive number. Default `1`.

- tv:

  `TRUE` to evaluate the staffing on the time-varying queue (see the
  section; needs one `mu`). Default `FALSE`.

- nstep:

  The Runge-Kutta steps per period of that evaluation: one whole number
  from 4 to 1e4. Default `60`.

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

A list of class `erlstf`: `tab`, the
[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md)
table at the chosen numbers (`c` is \\c^\*\\) with `leff` (the arrival
rate staffed for, `lam` itself without `lag`), `beta` and `csr` (and
with `tv`, `pdmax` and `pdavg`); with `tv` also `tv`, the curve (`t`,
`pd`) and `plen`; `tgt`, `by`, `lag`, `t`, `pat`, `model` and `need`,
the sum of \\c^\*\\ over the periods (staff-periods).

## Setting and notation

As [`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md):
in period \\i\\ Poisson arrivals at rate \\\lambda_i\\, exponential
service at rate \\\mu_i\\, load \\a_i = \lambda_i/\mu_i\\, and with
`pat` exponential patience. The measure \\m(c)\\ named by `by` is the
one [`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md)
computes with \\c\\ servers.

## Staffing

For each period the result is \$\$c_i^\* = \min\\c \ge c_0 : m(c) \text{
meets the target}\\,\$\$ with "meets" \\SL(t) \ge\\ `tgt` for `"sl"` and
\\m(c) \le\\ `tgt` for `"pw"`, `"wq"` and `"pab"`; \\c_0 = \lfloor a
\rfloor + 1\\ for Erlang C (the least stable number) and 1 for Erlang A.
Every measure is monotone in \\c\\, so the search goes up from \\c_0\\
one server at a time and stops at the first \\c\\ that meets the target,
or refuses the call when none up to `cmax` does. The Halfin-Whitt
square-root rule \\c = \lceil a + \beta\sqrt{a}\rceil\\ for a
probability of waiting \\\alpha\\ takes \\\beta\\ solving \$\$\alpha =
\Big\[1 + \frac{\beta\\\Phi(\beta)}{\phi(\beta)}\Big\]^{-1}\$\$ the
limit of Erlang C as \\a \to \infty\\ with \\(c - a)/\sqrt{a} \to
\beta\\ (Halfin and Whitt 1981; Shortle et al. 2018, section 3.4,
theorem 3.1 and equation 3.46); it is solved by bisection on \\\[0,
40\]\\ to \\10^{-12}\\ and given as `csr` when `by = "pw"` (else `NA`).
For every period `beta` is \\(c^\* - a)/\sqrt{a}\\, the safety staffing
of the chosen number in units of \\\sqrt{a}\\ (`NA` in a period without
load).

## Assumptions and limits

Those of
[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md),
period by period. SIPP treats each period as if it were in steady state
at its own load; when the load changes within a period, or periods are
short compared with the handling time, the queue lags the arrivals and
SIPP understaffs the periods after a rise (Green, Kolesar and Soares
2001; Green, Kolesar and Whitt 2007). Choose periods long against the
handling time (hours for calls of minutes), and check the busiest
periods by simulation when the load moves fast. The result counts staff
on position: absences are added with
[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md).

## Defaults and presets

The default target, 80 per cent answered (with `t = 0`, answered at
once), is a plain default, not a standard. `pre = "nena15"` and
`"nena20"` set the targets of NENA-STA-020.2-2026 (90 per cent of 9-1-1
calls within 15 seconds, 95 per cent within 20) with `t` in hours, so
`lam` and `mu` must be per hour; see
[`opspre()`](https://rootcoder007.github.io/crimlab/reference/opspre.md)
for a user's own.

## Lagged SIPP

With `lag`, the periods are taken as one cycle of equal periods of
length \\L\\ (`plen`, in the unit of time of the rates) with the rate
constant within each and repeating, and one service rate \\\mu\\.
`"mean"` staffs period \\i\\ at the arrival rate shifted later by one
mean service time, averaged over the period, \$\$\tilde\lambda_i =
\frac{1}{L}\int\_{s_i}^{s_i + L} \lambda(u - 1/\mu)\\ du,\$\$ the lagged
SIPP of Green, Kolesar and Soares (2001) as Green, Kolesar and Whitt
(2007, section 4.1) describe it ("shift the arrival rate to the right by
the mean service time before applying those simple stationary-model
methods"), the "Lag Avg" of Green, Kolesar and Soares (2001, section
3.3), whose lag is \\L \approx 1/\mu\\ (their approximation to the
infinite-server lag). `"max"` (their "Lag Max") takes the largest rate
in the lagged interval and `"mix"` ("Lag Mix") its average where the
rate rises strictly through the lagged interval and its largest value
otherwise (their SIPP Mix rule, section 3.2, on the lagged interval).
`"inf"` staffs at the mean of the infinite-server offered load of the
cycle, \\m(t) = \int\_{-\infty}^t e^{-\mu(t - u)} \lambda(u)\\ du\\
(their equation 4.1 for exponential service), averaged over the period,
\\\tilde\lambda_i = \mu \bar m_i\\: with \\m\\ entering period \\i\\ at
\\m_0\\ and rate \\\lambda_i\\, \\m(\tau) = \lambda_i/\mu + (m_0 -
\lambda_i/\mu)e^{-\mu\tau}\\, so \\\bar m_i = \lambda_i/\mu + (m_0 -
\lambda_i/\mu)(1 - e^{-\mu L})/(\mu L)\\, and the periodic \\m_0\\ of
the first period is \\A/(1 - e^{-\mu n L})\\ with \\A\\ the value after
one cycle started from 0. The search of each period then runs at
\\\tilde\lambda_i\\ (column `leff`). With rates constant within periods,
"SIPP Max" (the largest rate in the period) is plain SIPP and is not a
separate option. The tests solve the time-varying \\M_t/M/c_t\\ queue's
Kolmogorov equations on a cyclic example and show the lagged staffing
meets the target in periods where plain SIPP does not.

## Time-varying evaluation

With `tv = TRUE` the staffing found is evaluated on the queue whose
arrival rate changes from period to period (\\M_t/M/c_t\\), as Green,
Kolesar and Soares (2001) evaluate SIPP: the probabilities \\p_k(t)\\ of
\\k\\ in the system follow the Kolmogorov forward equations \\p_k' =
\lambda p\_{k-1} + \mu\_{k+1} p\_{k+1} - (\lambda + \mu_k) p_k\\,
\\\mu_k = \min(k, c(t))\mu\\, on states 0 to \\N = \lceil \max c +
\max\lambda/\mu + 10\sqrt{\max\lambda/\mu + 1} + 20\rceil\\ (no arrival
at \\N\\), solved by the classical fourth-order Runge-Kutta method
(`nstep` recorded steps a period, each split into \\\lceil
2(\max\lambda + \max c\\\mu) L / \mathrm{nstep}\rceil\\ equal sub-steps
so that the step times twice the largest rate is at most 1), cycle after
cycle from an empty system until the state at the start of a cycle moves
by less than \\10^{-10}\\ (at most 200 cycles); one more cycle is
recorded. The probability of delay is \\p_D(t) = \sum\_{k \ge c(t)}
p_k(t)\\ (arrivals see time averages); `pdmax` and `pdavg` are its
largest and mean value at the starts of the `nstep` steps of each period
(the first at the period's start, just after the staffing changes), the
paper's measures.
[`erlcmp()`](https://rootcoder007.github.io/crimlab/reference/erlcmp.md)
compares the rules so.

Errors: those of
[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md);
`by` not one of the four; `tgt` outside (0,

1.  for `"sl"`, `"pw"`, `"pab"` or not positive for `"wq"`; `by = "pab"`
    without `pat`; `cmax` below 1; no number of servers up to `cmax`
    meeting the target in a period (named); `lag` other than `"none"`,
    or `tv`, with more than one service rate; `plen` not positive;
    `nstep` not a whole number from 4 to 1e4.

## References

Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
*Fundamentals of Queueing Theory*, 5th edition. Wiley, Hoboken, NJ.
[doi:10.1002/9781119453765](https://doi.org/10.1002/9781119453765)

Halfin, S. and Whitt, W. (1981). Heavy-traffic limits for queues with
many exponential servers. *Operations Research*, 29(3), 567-588.
[doi:10.1287/opre.29.3.567](https://doi.org/10.1287/opre.29.3.567)

Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP
approach for staffing service systems that have cyclic demands.
*Operations Research*, 49(4), 549-564.
[doi:10.1287/opre.49.4.549.11228](https://doi.org/10.1287/opre.49.4.549.11228)
(sections 3.1 to 3.3: SIPP Max, SIPP Mix and the lagged variants).

Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with
time-varying demand when setting staffing requirements for a service
system. *Production and Operations Management*, 16(1), 13-39.
[doi:10.1111/j.1937-5956.2007.tb00164.x](https://doi.org/10.1111/j.1937-5956.2007.tb00164.x)

## See also

[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md) for
the measures at given numbers,
[`shmin()`](https://rootcoder007.github.io/crimlab/reference/shmin.md)
for the shifts that cover the numbers,
[`srfac()`](https://rootcoder007.github.io/crimlab/reference/srfac.md)
for absences.

## Examples

``` r
lam <- c(20, 15, 12, 10, 12, 20, 40, 60, 70, 75, 80, 80,
         85, 80, 80, 85, 90, 95, 90, 80, 70, 55, 40, 30)
# 90 per cent of calls answered within 15 seconds, 4-minute calls
s <- erlstf(lam, mu = 15, tgt = 0.9, t = 15 / 3600)
s$tab$c
#>  [1]  4  3  3  3  3  4  6  8  8  9  9  9 10  9  9 10 10 11 10  9  8  7  6  5
erlstf(80, mu = 15, tgt = 0.2, by = "pw")$tab[, c("c", "pw", "csr")]
#>   c        pw csr
#> 1 9 0.1115625   8
```
