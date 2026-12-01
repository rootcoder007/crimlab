# Simulation of a time-varying many-server queue

A discrete-event simulation of the \\G_t/GI/s_t + GI\\ queue in its
periodic regime: calls arriving as a non-homogeneous Poisson process
with a rate repeating every cycle, service and patience times of general
laws, a staffing that changes on equal cells of the cycle, first come
first served, a finite or unlimited waiting room. Independent
replications give each measure per planning period and over the cycle
with a confidence interval, and the delay probability over the cycle as
a curve with its band. With exponential service and patience the exact
curve of the Markov model
([`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md))
is given beside the simulated one.

## Usage

``` r
qdes(
  lam = NULL,
  interp = "step",
  lbar = NULL,
  ra = NULL,
  mu,
  s,
  svc = NULL,
  pat = NULL,
  patd = NULL,
  rel = "exh",
  room = NULL,
  tau = 0,
  cyc = 24,
  ph = 0,
  plen = 1,
  nrec = 288,
  nrep = 20,
  ncyc = 3,
  nwarm = 1,
  level = 0.95,
  seed = 42,
  trace = FALSE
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

  The service rate: one number above 0; the service mean is \\1/\mu\\
  unless `svc` gives another.

- s:

  The staffing: whole numbers from 0 on `length(s)` equal cells of the
  cycle (one number: constant); `length(s)` divides `nrec`.

- svc:

  `NULL` (exponential) or the service law: a name, a list
  `list(d = , cv2 = , m = )` or observed durations (see Laws).

- pat:

  `NULL` (no abandonment) or the mean patience: one number above 0.

- patd:

  `NULL` (exponential patience of mean `pat`) or the patience law, as
  `svc`.

- rel:

  `"exh"` (exhaustive, the default) or `"pre"` (pre-emptive): a server
  removed while busy finishes or releases its call.

- room:

  `NULL` (unlimited) or the waiting places: one whole number from 0.

- tau:

  The service-level threshold: one number from 0 (0).

- cyc:

  The cycle length: one number above 0. Default `24`.

- ph:

  The shift of the sinusoid: one number. Default `0`.

- plen:

  The planning period of the summaries: one number dividing `cyc`.
  Default 1.

- nrec:

  The record points of the cycle: one whole number, a multiple of the
  periods (288).

- nrep:

  The replications: one whole number from 2 (20).

- ncyc:

  The cycles of each replication: one whole number from 1 (3).

- nwarm:

  The first cycles discarded: one whole number below `ncyc` (1).

- level:

  The level of the intervals: one number in (0, 1) (0.95).

- seed:

  The seed: one whole number (42).

- trace:

  `TRUE` to return the calls of the first replication.

## Value

A list of class `qdes`: `per` (a row per period: `per`, `t0`, and for
each measure `pd`, `wq`, `sl`, `pab`, `pbl`, `occ`, `en` its mean and
the limits `<name>lo`, `<name>hi`); `tot` (the same over the cycle, one
row); `curve` (a row per record point: `t`, `lam`, `s`, `pd`, `pdlo`,
`pdhi` for \\P(N(t_j) \ge s(t_j))\\, `en`, `enlo`, `enhi` for \\E
N(t_j)\\, and `px`, `ex` when exact values exist); `pdavg` (the mean of
`curve$pd` over the record points, then the limits of its t interval
over the replications, each replication giving its own mean: three
numbers); `trace` with `trace = TRUE` (a row per call: `a` arrival,
`svc`, `pat` the durations drawn, `st` first service start, `end`
departure or abandonment, `out` 2 served, 3 abandoned, 4 blocked, 0 or 1
still waiting or in service at the end); `svc`, `pat` (the laws: `d`,
`m`, `cv2`), `rel`, `room`, `tau`, `nrep`, `ncyc`, `nwarm`, `level`,
`seed`, `narr` (measured arrivals), `markov` (exact values given),
`cyc`, `plen`, `nrec`.

## Setting and notation

Time \\t \ge 0\\; the cycle \\\[0, T)\\ (`cyc`) cut into \\I\\ planning
periods of length `plen` and into \\J\\ record points \\t_j = jT/J\\
(`nrec`). Arrivals: a Poisson process of rate \\\lambda(t) = \lambda(t +
T)\\ given as in
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md):
the sinusoid \\\bar\lambda(1 + R_A \sin(2\pi(t - \phi)/T))\\ or the
values `lam` on equal cells, constant on each (`interp = "step"`) or
joined linearly. Service times \\S\\, independent with law \\F_S\\, mean
\\E S = 1/\mu\\ and squared coefficient of variation \\c_S^2 =
\mathrm{Var}(S) / (E S)^2\\; patience times \\G\\ (how long a caller
waits before hanging up) independent with law \\F_G\\ of mean `pat`, or
none (no one abandons). The staffing \\s(t)\\ is `s[k]` on the k-th of
`length(s)` equal cells of the cycle. The waiting room holds \\K\\ calls
(`room`; unlimited by default); a call finding every server busy and the
room full is blocked (lost). \\N(t)\\ is the number of calls in system,
\\B(t)\\ the busy servers. The wait of a call is the time from its
arrival to the start of its service or to its abandonment.

## Laws

`svc` and `patd` take `NULL` (exponential), a name (`"exp"`, `"det"`), a
list `list(d = <name>, cv2 = <c^2>, m = <mean>)` or a numeric vector of
observed durations (the empirical law: a draw is one of them chosen
uniformly, as `sample(x, 1)`). The mean is \\1/\mu\\ for service and
`pat` for patience unless `m` is given; for the empirical law it is the
mean of the data. With mean \\m\\ and \\c^2\\:

- `"exp"`: rate \\1/m\\, \\c^2 = 1\\.

- `"erlang"`: \\k = 1/c^2\\ phases (a whole number), gamma with shape
  \\k\\ and scale \\m/k\\.

- `"h2"`: with probability \\p\\ exponential of mean \\m/(2p)\\, else of
  mean \\m/(2(1-p))\\, \\p = (1 + \sqrt{(c^2-1)/(c^2+1)})/2\\ (balanced
  means: each phase carries half of the mean), \\c^2 \ge 1\\.

- `"lnorm"`: \\\log S \sim N(\log m - \sigma^2/2, \sigma^2)\\,
  \\\sigma^2 = \log(1 + c^2)\\.

- `"gamma"`: shape \\1/c^2\\, scale \\m c^2\\.

- `"weibull"`: shape \\k\\ solving \\\Gamma(1 + 2/k) / \Gamma(1 + 1/k)^2
  = 1 + c^2\\ (bisection on \\\log k\\ over \\\[\log 0.05, \log
  10^4\]\\, 200 halvings), scale \\m / \Gamma(1 + 1/k)\\.

- `"det"`: every duration equals \\m\\, \\c^2 = 0\\.

Random numbers come from the core generator, the Mersenne twister of R
seeded as `set.seed(seed)` seeds it, with the transformations of `rexp`,
`rgamma`, `rlnorm`, `rweibull`, `runif` and `sample`; R's own stream is
not used or changed. The one generator serves every binding, so R, the
command line and Python give the same result for a seed.

## Algorithm

Each replication starts empty at time 0 and runs `ncyc` cycles; the
first `nwarm` are discarded (the start-up), the rest are measured, so
the estimates are of the periodic regime when `nwarm` cycles suffice to
forget the empty start. Arrivals are made by thinning (Lewis and Shedler
1979): candidates of a Poisson process of rate \\\lambda^\* = \max_t
\lambda(t)\\, a candidate at \\t\\ kept when \\U \lambda^\* \le
\lambda(t)\\ with \\U\\ uniform; this is exact for every rate kind. A
call draws its service time, then its patience. Pending departures and
abandonments are kept in a binary heap ordered by time (ties by call
number), so each event costs \\O(\log n)\\ in the number pending; the
next arrival and the next record point are compared with its top. At a
record point \\t_j\\ the staffing of the cell starting there takes
effect, then \\N(t_j)\\ is recorded; simultaneous events run in the
order record point, departure or abandonment, arrival.

When the staffing falls below the busy servers, `rel = "exh"`
(exhaustive, the usual call-centre rule) lets each removed server finish
the call in hand: no new call starts until \\B(t) \< s(t)\\.
`rel = "pre"` (pre-emptive) releases at once the calls begun last; each
returns to the head of the queue with its remaining service time and a
newly drawn patience. With exponential service and patience the
pre-emptive rule is the Markov chain of
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
(departure rate \\\mu\min(N, s)\\, abandonment rate \\\theta(N -
s)^+\\), so the exact curve is that of the pre-emptive rule; the two
rules differ only in the minutes after a drop in staffing (in the
example of the tests by less than the simulation error).

The `nrep` replications use consecutive stretches of one stream seeded
by `seed`, so they are independent. The work is about \\\bar\lambda T
\cdot\\ `ncyc` `nrep` events times \\\log\\ of the calls pending.

## Estimators and their variance

In replication \\r = 1, \dots, R\\ and period \\i\\ (or the whole
cycle), over the measured cycles: \\A\\ arrivals, \\D\\ of them finding
\\B \ge s\\ (delayed; blocked calls included), \\L\\ blocked, \\Q\\
abandoned, \\V\\ ended waits (served or abandoned) of total \\\Sigma
W\\, \\H\\ served within \\\tau\\ (`tau`). A call belongs to the period
of its arrival. The measures of the replication: \$\$\hat p_D =
D/A,\quad \hat W = \Sigma W / V,\quad \widehat{SL} = H/A,\quad \hat
p\_{ab} = Q/A,\quad \hat p\_{bl} = L/A,\$\$ \$\$\widehat{occ} =
\frac{\int B(t)\\dt}{\int s(t)\\dt},\quad \hat E N =
\frac{1}{\|P\|}\int_P N(t)\\dt,\$\$ integrals over the measured part
\\P\\ of the period; and at each record point \\\hat p(t_j) =
\frac{1}{C}\sum_c 1\\N(t_j + cT) \ge s(t_j)\\\\ and the mean of
\\N(t_j + cT)\\. Under unlimited room, Poisson arrivals see time
averages, so \\\hat p_D\\ estimates the time average of \\P(N \ge s)\\
over the period weighted by \\\lambda(t)\\; \\\hat p(t_j)\\ estimates
\\P(N(t_j) \ge s(t_j))\\, the quantity of
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
and
[`erlisa()`](https://rootcoder007.github.io/crimlab/reference/erlisa.md).
`sl` counts a blocked or abandoning call as not served in time; with
`tau = 0` it is the share answered at once.

Each measure \\x_r\\ is one number per replication; the result is \\\bar
x = R^{-1}\sum_r x_r\\ with the interval \\\bar x \pm t\_{R-1,
(1+\gamma)/2}\\ s_x/\sqrt{R}\\, \\s_x\\ the sample standard deviation
over the replications and \\\gamma\\ `level`. The replications are
independent and identically distributed, so the interval has its level
asymptotically in \\R\\ (exactly when the \\x_r\\ are normal). A ratio
is formed within each replication and so carries an \\O(1/A)\\ bias the
interval does not cover; it is negligible when each replication has many
arrivals in the period. A replication with no arrival (or no ended wait)
in a period gives no value there and is left out of that mean; an
interval needs two values or more (else `NaN`).

## Exact values for checking

With exponential service and patience (or none) and unlimited room the
result's `curve` also holds `px` and `ex`, \\P(N(t_j) \ge s(t_j))\\ and
\\E N(t_j)\\ in the periodic regime of the \\M_t/M/s_t(+M)\\ chain, from
the Kolmogorov forward equations of
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
(exact for `rel = "pre"`; left out when the evaluation would pass
\\10^7\\ Runge-Kutta steps of one cycle times states, as for a large
staff). Stationary checks used in the tests (Shortle et al. 2018):
Erlang C for \\M/M/s\\, \\P(W \> 0) = C(s, a)\\, \\E W = C(s, a)/(s\mu -
\lambda)\\ (section 3.3); the birth-death law of \\M/M/s+M\\ (section
3.10); Pollaczek-Khinchine for one server, \$\$E W = \frac{\lambda
E\[S^2\]}{2(1 - \rho)} = \frac{1 + c_S^2}{2}\\\frac{\rho}{\mu -
\lambda},\quad \rho = \lambda/\mu \< 1\$\$ (section 6.1); and for
infinitely many servers \\N\\ Poisson of mean \\\lambda E S\\ whatever
the service law (eq. 3.59 and the remark after it).

## Assumptions and limits

Poisson arrivals given by their rate (no renewal arrivals other than
Poisson: no cited source in the package library defines the time-varying
renewal input, so none is offered); independent service and patience
times, independent of the arrivals; one class of calls; first come first
served; no retrials (a blocked or abandoning call is gone); servers
identical. The periodic regime is reached only if `nwarm` cycles forget
the empty start: check by raising `nwarm`. A period whose arrival rate
exceeds the departure rate of its staff with no abandonment builds a
queue the next periods inherit. Not done: priorities, skills routing,
call-backs, breaks inside a cell.

Errors: no rate or both kinds; `s` not whole numbers from 0 to \\10^7\\
or of a length not dividing `nrec`; an unknown law, a family needing
`cv2` without it, `"erlang"` with \\1/c^2\\ not whole, `"h2"` with \\c^2
\< 1\\; `nrep` below 2; `nwarm` not below `ncyc`; more than \\5\times
10^8\\ expected arrivals; with `trace`, more than \\10^6\\ calls in a
replication.

## References

Lewis, P. A. W. and Shedler, G. S. (1979). Simulation of nonhomogeneous
Poisson processes by thinning. *Naval Research Logistics Quarterly*,
26(3), 403-413.
[doi:10.1002/nav.3800260304](https://doi.org/10.1002/nav.3800260304)

Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
*Fundamentals of Queueing Theory*, 5th ed. Wiley. ISBN 9781118943526.
Sections 3.3, 3.7 (eq. 3.59), 3.10 and 6.1.

Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with
time-varying demand when setting staffing requirements for a service
system. *Production and Operations Management*, 16(1), 13-39.
[doi:10.1111/j.1937-5956.2007.tb00164.x](https://doi.org/10.1111/j.1937-5956.2007.tb00164.x)
(section 4.4).

## See also

[`qdesv()`](https://rootcoder007.github.io/crimlab/reference/qdesv.md)
for the effect of service variability,
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
and
[`erlisa()`](https://rootcoder007.github.io/crimlab/reference/erlisa.md)
with `eval = "sim"`,
[qdesp](https://rootcoder007.github.io/crimlab/reference/qdesp.md) for
the plots,
[`qsamp()`](https://rootcoder007.github.io/crimlab/reference/qsamp.md)
for the bookkeeping of an observed log.

## Examples

``` r
# 20 calls an hour on average, 30-minute calls, lognormal with cv2 2
q <- qdes(lbar = 20, ra = 0.6, mu = 2, s = c(rep(17, 12), rep(10, 12)),
          svc = list(d = "lnorm", cv2 = 2), nrep = 5, nrec = 96)
q
#> qdes: service lnorm (mean 0.5, cv2 2), patience none; 5 replications of 3 cycles (1 discarded), rule exh
#>   P(delay)        0.3882 [0.1828, 0.5936]
#>   mean wait       0.1240 [-0.0283, 0.2763]
#>   service level   0.6118 [0.4064, 0.8172]
#>   abandoned       0.0000 [0.0000, 0.0000]
#>   blocked         0.0000 [0.0000, 0.0000]
#>   occupancy       0.7680 [0.6725, 0.8635]
#>   mean in system  12.9186 [8.8426, 16.9946]
#>   (95% t intervals over replications)
head(q$per[, c("per", "pd", "pdlo", "pdhi", "wq")])
#>   per         pd        pdlo       pdhi          wq
#> 1   1 0.03389356 -0.01376969 0.08155681 0.001561679
#> 2   2 0.13849817 -0.06167998 0.33867632 0.008054433
#> 3   3 0.20434193 -0.14658396 0.55526782 0.025980760
#> 4   4 0.35568701 -0.06992407 0.78129809 0.051352691
#> 5   5 0.49156648  0.23528338 0.74784957 0.120894197
#> 6   6 0.57952850  0.28522929 0.87382771 0.211129099
```
