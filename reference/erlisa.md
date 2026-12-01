# Iterative staffing for a time-varying queue, evaluated exactly

The iterative staffing algorithm (ISA) of Feldman, Mandelbaum, Massey
and Whitt (2008) as Green, Kolesar and Whitt (2007, section 4.4) state
it, for the \\M_t/M/s_t+M\\ queue (without `pat`, \\M_t/M/s_t\\), with
the exact distribution of the number in system from the Kolmogorov
equations of
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
in place of the simulation the algorithm was proposed with (the papers
allow any evaluation of the distribution; for this Markov model the
exact one removes the estimation error).

## Usage

``` r
erlisa(
  lam = NULL,
  interp = "step",
  lbar = NULL,
  ra = NULL,
  mu,
  tgt = 0.2,
  plen = 1,
  pat = NULL,
  cyc = 24,
  ph = 0,
  nrec = 288,
  nint = 48,
  maxit = 50,
  tol = NULL,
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

  The target \\\alpha\\: one number in (0, 1). Default `0.2`.

- plen:

  The planning period of `per`: one number dividing `cyc`. Default `1`.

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

- maxit:

  The most iterations: one whole number from 1. Default `50`.

- tol:

  The largest change that stops: one whole number from 0 (`NULL`: 0 with
  `eval = "exact"`, 1 with `eval = "sim"`).

- eval:

  `"exact"` (the default) or `"sim"`: the law of \\Q_n(t_j)\\ from the
  Kolmogorov equations or estimated by the simulation of
  [`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md)
  (see Simulation).

- svc, patd, rel, room, tau, nrep, ncyc, nwarm, level, seed:

  With `eval = "sim"`: the simulation settings of
  [`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md);
  ignored with `eval = "exact"`. Defaults `rel = "exh"`, `tau = 0`,
  `nrep = 20`, `ncyc = 3`, `nwarm = 1`, `level = 0.95`, `seed = 42`;
  `svc` and `patd` `NULL` (exponential), `room` `NULL` (unlimited).

## Value

A list of class `erlisa`: `curve` (`t`, `lam`, `s`, `pd`, `lq`), `per`
(`t0`, `cp`), `it`, `conv`, `shrs`, `avg`, `pmax`, `pimax`, `n110`,
`tgt`, `mu`, `th`, `cyc`, `plen`, `ptop`.

## Algorithm

The cycle is cut into the `nrec` cells of the record points \\t_j\\; the
staffing is constant on each. Start: \\s_0 = N\\, the truncation level
(\\N = \lceil a^\* + 10\sqrt{a^\* + 1} + 20\rceil\\, \\a^\* =
\max\lambda/\mu\\): no one waits, the infinite-server system of
iteration 0. Given \\s_n\\, the periodic regime of the queue gives the
law of \\Q_n(t_j)\\, and (2007, equation 4.15) \$\$s\_{n+1}(t_j) =
\min\\s \ge 1 : P(Q_n(t_j) \ge s) \le \alpha\\.\$\$ Stop when \\\max_j
\|s\_{n+1}(t_j) - s_n(t_j)\| \le\\ `tol` (0: no change, the default; the
2007 text suggests "at most a single agent") or after `maxit` iterations
(`conv` `FALSE`). The result's `pd` is \\P(Q(t_j) \ge s(t_j))\\ under
the final staffing: the check the papers call self-validating. `per$cp`
gives the largest \\s(t_j)\\ in each planning period `plen` (a
convenience: ISA ignores staffing intervals). Measures `avg`, `pmax`,
`pimax`, `n110` and `shrs` as
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md).

## Assumptions and limits

Those of
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md).
Feldman et al. prove convergence for the \\M_t/M/s_t+M\\ model; without
abandonment the iteration may stop at `maxit`. Feldman et al. simulate a
day from a given start; here the periodic regime of an endless cycle is
used, as Green, Kolesar and Soares (2001) do. Non-exponential service or
patience: `eval = "sim"` (section Simulation).

## Simulation

With `eval = "sim"` the algorithm runs as Feldman et al. propose it:
given \\s_n\\ (on the `nrec` cells), `nrep` replications of `ncyc`
cycles (the first `nwarm` discarded) of the \\M_t/GI/s_t+GI\\ queue of
[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md)
with the service law `svc` and the patience law `patd` give the
empirical law of \\Q_n(t_j)\\ over the replications and measured cycles,
and \\s\_{n+1}(t_j)\\ is the least \\s \ge 1\\ with estimated
\\P(Q_n(t_j) \ge s) \le \alpha\\. Each iteration replays the same `seed`
(common random numbers, so a change of staffing and not new noise moves
the estimate). The stopping rule is the one of Green, Kolesar and Whitt
(2007, section 4.4): a change of at most one server (`tol = 1`, the
default with `eval = "sim"`). The final staffing is simulated once more:
`curve$pd` (with `pdlo`, `pdhi`) estimates \\P(Q(t_j) \ge s(t_j))\\,
`avg` its mean over the record points with the t interval `avglo`,
`avghi` over the replications; with exponential laws `avgx` and
`curve$px` are the exact values of the Markov chain under that staffing
(`NaN` otherwise). `simper`, `simtot` and `simcfg` are the tables and
settings of
[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md);
`lq` is not given (`en`, the mean number in system, is). In the
exponential case the exact and the simulated algorithm agree within the
simulation interval: the tests check it.

## References

Feldman, Z., Mandelbaum, A., Massey, W. A. and Whitt, W. (2008).
Staffing of time-varying queues to achieve time-stable performance.
*Management Science*, 54(2), 324-338.
[doi:10.1287/mnsc.1070.0821](https://doi.org/10.1287/mnsc.1070.0821)

Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with
time-varying demand when setting staffing requirements for a service
system. *Production and Operations Management*, 16(1), 13-39.
[doi:10.1111/j.1937-5956.2007.tb00164.x](https://doi.org/10.1111/j.1937-5956.2007.tb00164.x)
(section 4.4).

## See also

[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md).

## Examples

``` r
s <- erlisa(lbar = 20, ra = 0.8, mu = 2, tgt = 0.2, pat = 0.5,
            nrec = 96, nint = 48)
c(it = s$it, staffhours = s$shrs, worst = s$pmax)
#>          it  staffhours       worst 
#>   2.0000000 323.5000000   0.1984766 
plot(s)
```
