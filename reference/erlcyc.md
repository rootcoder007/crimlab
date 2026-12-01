# Staffing for cyclic demand: SIPP and its variants, evaluated exactly

Staffs each planning period of a daily (or any) cycle by the stationary
independent period-by-period rules of Green, Kolesar and Soares (2001),
SIPP Avg, SIPP Max and SIPP Mix and their lagged forms, and by the
simple peak hour (SPHA) and modified offered load (MOL) rules of Green,
Kolesar and Whitt (2007), for an arrival rate that changes within the
periods (a sinusoid, or steps on a grid finer than the periods), and
computes what each staffing achieves on the time-varying queue: the
probability of delay over the cycle, the paper's reliability measures
and the staff-hours.

## Usage

``` r
erlcyc(
  lam = NULL,
  interp = "step",
  lbar = NULL,
  ra = NULL,
  mu,
  tgt = 0.2,
  plen = 1,
  rules = NULL,
  lag = "emw",
  mx = "grid",
  pat = NULL,
  cyc = 24,
  ph = 0,
  nrec = 288,
  nint = 48,
  eval = "exact",
  svc = NULL,
  patd = NULL,
  rel = "exh",
  room = NULL,
  tau = 0,
  nrep = 20,
  ncyc = 3,
  nwarm = 1,
  level = 0.95,
  seed = 42
)
```

## Arguments

- lam:

  `NULL` or the arrival rate on equal cells of the cycle: rates from 0
  (a step function, or with `interp = "linear"` the rates at the cell
  starts). `NULL`, the default, takes the sinusoid of `lbar` and `ra`.

- interp:

  `"step"` (the default: `lam` constant on each cell) or `"linear"`
  (`lam` joined by straight lines, periodic).

- lbar, ra:

  With `lam` `NULL`: the mean rate (above 0) and the relative amplitude
  (from 0 to 1) of the sinusoid.

- mu:

  The service rate: one number above 0 (per unit of `cyc`).

- tgt:

  The target probability that a call waits: one number in (0, 1).
  Default `0.2`.

- plen:

  The planning period: one number dividing `cyc`. Default `1`.

- rules:

  `NULL` (the paper's six: `"savg"`, `"smax"`, `"smix"`, `"lavg"`,
  `"lmax"`, `"lmix"`) or names among those and `"spha"`, `"lspha"`,
  `"mavg"`, `"mmax"`.

- lag:

  `"emw"` (the default), `"mu"` or the lag: one number from 0 to `cyc`.

- mx:

  `"grid"` (the default) or `"exact"`: the largest rate of a window over
  the record points or exactly.

- pat:

  `NULL` or the mean patience (Erlang A): one number above 0. `NULL`,
  the default, means no abandonment (Erlang C).

- cyc:

  The cycle length: one number above 0. Default `24`.

- ph:

  The shift of the sinusoid: one number. Default `0`.

- nrec:

  The record points of the cycle: one whole number from 2 to \\10^5\\.
  Default `288`.

- nint:

  The intervals of the error count: one whole number. Default `48`.

- eval:

  `"exact"` (the default: the Markov evaluation above) or `"sim"`: also
  simulate the staffing of each rule with
  [`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md).

- svc, patd, rel, room, tau, nrep, ncyc, nwarm, level, seed:

  With `eval = "sim"`: the simulation settings of
  [`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md)
  (service law of mean \\1/\mu\\, patience law of mean `pat`, removal
  rule, waiting room, service-level threshold, replications, cycles,
  cycles discarded, interval level, seed); ignored with
  `eval = "exact"`. Defaults `rel = "exh"`, `tau = 0`, `nrep = 20`,
  `ncyc = 3`, `nwarm = 1`, `level = 0.95`, `seed = 42`; `svc` and `patd`
  `NULL` (exponential), `room` `NULL` (unlimited).

## Value

A list of class `erlcyc`: `tab` (a row per rule: `rule`, `lab`, `avg`,
`wavg`, `pmax`, `pimax`, `nab`, `n110`, `rel`, `shrs`, `pab`, `cycles`,
`ptop`); `stf` (a row per rule and period: `rule`, `per`, `t0`, `leff`
the effective rate, `s`); `curve` (a row per rule and record point:
`rule`, `t`, `pd`, `lq` the mean queue \\E\[(N - s)^+\]\\, `en` the mean
number in system); `rate` (`t`, `lam`, `fit` the sinusoid nearest it);
`win`; `kind` (`"sin"` or `"grid"`); `interp` (`"step"` or `"linear"`);
`ncell` (the cells of `lam`, 0 for the sinusoid); `lbar`, `ra`, `ph`,
`cyc`, `mu`, `th`, `tgt`, `plen`, `lag` (the lag used), `lagby`, `mx`,
`nrec`, `nint`.

## Setting and notation

Cycle of length \\T\\ (`cyc`, 24 hours by default), Poisson arrivals at
the periodic rate \\\lambda(t)\\, exponential service at rate \\\mu\\,
and with `pat` exponential patience of mean `pat` (abandonment rate
\\\theta = 1/\\`pat`, the \\M_t/M/s_t+M\\ model). The rate is either the
sinusoid of Green, Kolesar and Soares (2001, equation 1), written with
the relative amplitude \\R_A = A/\bar\lambda\\ and a shift \\\phi\\,
\$\$\lambda(t) = \bar\lambda\\\big(1 + R_A \sin(\omega(t - \phi))\big),
\qquad \omega = 2\pi/T,\$\$ (`lbar`, `ra`, `ph`; their \\A\\ is
`ra * lbar`, their phase is \\\phi = 0\\), or a step function `lam` with
\\n_g\\ equal cells over the cycle, \\\lambda(t) = \lambda_j\\ on
\\\[jT/n_g, (j+1)T/n_g)\\, so that rates given per planning period are
the special case \\n_g = T/\ell\\; with `interp = "linear"` the values
are taken at the cell starts and joined by straight lines,
\\\lambda(t_j + u) = \lambda_j + (\lambda\_{j+1} - \lambda_j)u/\Delta\\
(\\\lambda\_{n_g} = \lambda_0\\), a smooth reading of counts by
half-hour. The cycle is cut into \\J = T/\ell\\ planning periods \\I_i =
\[(i-1)\ell, i\ell)\\ (`plen` must divide `cyc`), each staffed with
\\s_i\\ servers. The paper's \\\tau\\, the target probability of delay,
is `tgt`; their \\PP\\ is `plen`; their \\\rho = \bar\lambda/\mu\\.

## Rules

Each rule turns the rate over a window into an effective rate
\\\tilde\lambda_i\\, and \\s_i\\ is the least number with \\C(s,
\tilde\lambda_i/\mu) \le \tau\\, \\C\\ the Erlang C probability of delay
(with `pat`, the Erlang A probability that all servers are busy),
searched upwards from \\\lfloor\tilde\lambda_i/\mu\rfloor + 1\\ (from 1
with `pat`) as the paper's "iterative version of the Erlang delay
equation" (with `pat`, a number \\s\\ with \\s\mu \< \lambda\\ whose
queue would need more than \\10^6\\ states to settle is taken as always
busy). With \\W_i = I_i\\ (no lag) or \\W_i = I_i - L\\ (lagged):

- `"savg"`, `"lavg"`:

  SIPP Avg and Lag Avg: \\\tilde\lambda_i =
  \ell^{-1}\int\_{W_i}\lambda(u)\\du\\ (exact: closed form for the
  sinusoid).

- `"smax"`, `"lmax"`:

  SIPP Max and Lag Max: the largest rate in \\W_i\\. With `mx = "grid"`
  (the default) the largest of the rates at the record points \\a, a +
  T/n, \dots\\ before the window's end (\\n\\ = `nrec`, the paper's
  5-minute points); `mx = "exact"` the supremum.

- `"smix"`, `"lmix"`:

  SIPP Mix and Lag Mix: the average when the rate is strictly increasing
  over \\W_i\\, the maximum otherwise (paper, section 3.2; for steps:
  more than one cell met and their values strictly increasing).

- `"spha"`, `"lspha"`:

  The simple peak hour approximation and its lagged form for long
  staffing intervals (Green, Kolesar and Whitt 2007, sections 3.2 and
  4.1): staff to the peak rate in the interval, the same computation as
  `"smax"` and `"lmax"`.

- `"mavg"`, `"mmax"`:

  The modified offered load (2007, section 4.3, equation 4.14): the
  average and the largest over \\I_i\\ of \\\lambda\_{MOL}(t) = \mu\\
  m\_\infty(t)\\, \\m\_\infty\\ the infinite-server mean of
  [`erlinf()`](https://rootcoder007.github.io/crimlab/reference/erlinf.md).

The lag (paper, equation 4, from Eick, Massey and Whitt 1993) is \$\$L =
\frac{\cot^{-1}(\mu/\omega)}{\omega} = \frac{\arctan(\omega/
\mu)}{\omega}\$\$ (`lag = "emw"`), or their approximation \\L = 1/\mu\\
(`lag = "mu"`, Green and Kolesar 1998), or a number.

## Evaluation

With \\p_n(t)\\ the probability of \\n\\ in the system and \\s(t) =
s_i\\ on \\I_i\\, the Kolmogorov forward equations (paper, equation 2,
here with abandonment) \$\$p_n' = \lambda(t)\\p\_{n-1} +
d\_{n+1}\\p\_{n+1} - (\lambda(t) + d_n)\\p_n, \qquad d_n = \min(n,
s(t))\\\mu + (n - s(t))^+\\\theta,\$\$ on the states \\0, \dots, N\\,
\\N = \lceil \max_i s_i + a^\* + 10\sqrt{a^\* + 1} + 20\rceil\\, \\a^\*
= \max_t\lambda(t)/\mu\\, no arrival admitted at \\N\\ (the largest
\\p_N(t)\\ seen is `ptop` in `tab`), are integrated by the classical
fourth-order Runge-Kutta method with \\\lambda(t)\\ evaluated at the
stage times, between breakpoints (period starts, record points and the
cells of a step rate), each gap cut into equal steps \\h\\ with
\\2h(\max\lambda + \max_i s_i\mu + N\theta) \le 1\\ (inside the method's
region of stability). From an empty system the cycle is repeated until
the state at the start of a cycle changes by less than \\10^{-10}\\ in
every probability (at most 200 cycles), the periodic steady state the
paper studies; one more cycle is then run and recorded. This is the one
engine of the package's time-varying queues:
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
with `tv = TRUE`,
[`erlcmp()`](https://rootcoder007.github.io/crimlab/reference/erlcmp.md)
and
[`erltr()`](https://rootcoder007.github.io/crimlab/reference/erltr.md)
run it with the rate constant in each period, so where the rates are
steps their numbers are the same. The probability of delay is (paper,
equation 3) \$\$p_D(t) = 1 - \sum\_{n=0}^{s(t)-1} p_n(t),\$\$ recorded
at \\t_j = jT/n\\, \\j = 0, \dots, n-1\\, \\n\\ = `nrec` (288: every 5
minutes of a day), at a period start with the new staffing.

## Measures

As the paper's section 1, step (iv), for each rule (`tab`): `avg` the
mean of the \\n\\ values \\p_D(t_j)\\; `wavg` their mean weighted by
\\\lambda(t_j)\\, the share of arrivals delayed (the paper's "24-hour
average" is not defined more closely: both are given); `pmax` the
largest \\p_D(t_j)\\; with the cycle cut into `nint` intervals (48
half-hours) and \\\bar p_k\\ the mean of the \\n/\\`nint` values in
interval \\k\\: `pimax` \\\max_k \bar p_k\\, `nab` the number of \\k\\
with \\\bar p_k \> \tau\\, `n110` the number with \\\bar p_k \>
1.1\tau\\; `rel` is `n110 == 0`, the paper's reliability; `shrs` the
staff-hours \\\ell\sum_i s_i\\; `pab` (with `pat`) the share of arrivals
abandoning, \\\sum_j \theta E\[(N(t_j) - s(t_j))^+\] / \sum_j
\lambda(t_j)\\. `win` is the code of the paper's Table 9 when the six
rules `savg` to `lmix` are all asked for: among the rules with
`n110 == 0` the one with the fewest staff-hours, ties broken in the
order SIPP Avg, SIPP Max, Lag Avg, Lag Max, SIPP Mix, Lag Mix; 4 SIPP
Avg, 5 SIPP Max, 6 SIPP Mix, 7 Lag Avg, 8 Lag Max, 9 Lag Mix, 0 when
none is reliable, -1 when the six are not all asked for.

## Assumptions and limits

Poisson arrivals, exponential service (and patience), first come first
served, staffing changed only at period starts, servers that finish
service when the staffing drops (the death rate is \\\min(n, s(t))\mu\\,
as in the paper's equation 2), the periodic regime of a system that runs
without end (not a day that starts empty). For a step `lam` the nearest
sinusoid (`rate$fit`, and `ra`, `ph`: mean \\\bar\lambda\\, amplitude
and shift from the first Fourier coefficients, \\R_A\\ capped at 1) is
returned for the comparison of the paper's figure 4. Not done: general
service or patience distributions, the paper's quarter-hour and hourly
variants of the error count (use `nint`), schedules of shifts
([`shmin()`](https://rootcoder007.github.io/crimlab/reference/shmin.md)).
The paper's numerical solver is not described beyond its reference
(Green, Kolesar and Svoronos 1991): its printed values are reproduced to
the rounding in some cases and differ by a few hundredths in others (see
the vignette `queues-and-staffing`).

Errors: no rate, or both `lam` and `lbar`; `ra` outside \[0, 1\]; a
negative rate; `plen` that does not divide `cyc`; `nrec` not a multiple
of the periods and of `nint`, or above \\10^5\\; a rule not among those
above; no number of servers up to \\10^6\\ meeting the target; more than
\\2\times 10^5\\ states.

## Evaluation by simulation

The rules choose staffing by Erlang C or A, that is for exponential
service and patience. With `eval = "sim"` the staffing of each rule is
also run through the simulation of
[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md)
with the service law `svc` and the patience law `patd`, so a rule can be
judged when calls are not exponential. Added components: `sim` (a row
per rule: the measures of
[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md)
over the cycle, each with its `lo` and `hi` limits), `simper` (a row per
rule and period), `simcurve` (a row per rule and record point: `pd`,
`pdlo`, `pdhi` estimating \\P(N(t_j) \ge s(t_j))\\, `en`, `enlo`,
`enhi`, and `px`, `ex` when the model is Markov) and `simcfg` (the
settings). `tab` and `curve` stay the Markov evaluation; with
exponential laws and `rel = "pre"` the two agree up to the simulation
error, which the tests check.

## References

Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP
approach for staffing service systems that have cyclic demands.
*Operations Research*, 49(4), 549-564.
[doi:10.1287/opre.49.4.549.11228](https://doi.org/10.1287/opre.49.4.549.11228)
(equations 1 to 4, sections 1 to 4, figures 1 to 6, tables 1 to 9).

Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with
time-varying demand when setting staffing requirements for a service
system. *Production and Operations Management*, 16(1), 13-39.
[doi:10.1111/j.1937-5956.2007.tb00164.x](https://doi.org/10.1111/j.1937-5956.2007.tb00164.x)
(sections 3.2, 4.1, 4.3, 4.4).

Eick, S. G., Massey, W. A. and Whitt, W. (1993). \\M_t/G/\infty\\ queues
with sinusoidal arrival rates. *Management Science*, 39(2), 241-252.
[doi:10.1287/mnsc.39.2.241](https://doi.org/10.1287/mnsc.39.2.241)

Green, L. V. and Kolesar, P. J. (1998). A note on approximating peak
congestion in \\M_t/G/\infty\\ queues with sinusoidal arrivals.
*Management Science*, 44(11, part 2), S137-S144.
[doi:10.1287/mnsc.44.11.s137](https://doi.org/10.1287/mnsc.44.11.s137)
(the lag \\1/\mu\\).

Green, L., Kolesar, P. and Svoronos, A. (1991). Some effects of
nonstationarity on multiserver Markovian queueing systems. *Operations
Research*, 39(3), 502-511.
[doi:10.1287/opre.39.3.502](https://doi.org/10.1287/opre.39.3.502)

## See also

[`erlinf()`](https://rootcoder007.github.io/crimlab/reference/erlinf.md)
for the infinite-server load,
[`erlrel()`](https://rootcoder007.github.io/crimlab/reference/erlrel.md)
for the paper's grids of scenarios,
[`erlisa()`](https://rootcoder007.github.io/crimlab/reference/erlisa.md)
for iterative staffing,
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
for rates constant within periods.

## Examples

``` r
# the paper's example: 4-minute calls, 256 an hour on average
e <- erlcyc(lbar = 256, ra = 1, mu = 16, tgt = 0.2,
            rules = c("savg", "smax"))
e
#> erlcyc: sinusoidal rate, mean 256, RA = 1, Mu = 16, Target = 0.2, PP = 1
#>                                SIPP Avg SIPP Max
#> Avg pD (time)                     0.176    0.080
#> Avg pD (arrivals)                 0.176    0.110
#> Max pD (record points)            0.464    0.180
#> Max pD (0.5 intervals)            0.382    0.174
#> Intervals above target               16        0
#> Intervals above 110% of target       12        0
#> Staff-hours                         496      532
op <- par(no.readonly = TRUE)
plot(e, type = "rate")

plot(e, rule = "savg")

par(op)
```
