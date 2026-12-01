# Why service-time variability matters: one queue, several cv2

The queue of
[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md)
simulated once for each squared coefficient of variation \\c_S^2\\ in
`cv2`, the service mean held at \\1/\mu\\: the measures over the cycle
with their intervals, and for one server with a constant rate and no
abandonment the exact Pollaczek-Khinchine mean wait beside them.

## Usage

``` r
qdesv(
  lam = NULL,
  interp = "step",
  lbar = NULL,
  ra = NULL,
  mu,
  s,
  cv2 = c(0, 0.5, 1, 2, 4),
  law = "gamma",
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

  The service rate: one number above 0; the service mean is \\1/\mu\\
  unless `svc` gives another.

- s:

  The staffing: whole numbers from 0 on `length(s)` equal cells of the
  cycle (one number: constant); `length(s)` divides `nrec`.

- cv2:

  The squared coefficients of variation: 1 to 50 numbers from 0
  (`c(0, 0.5, 1, 2, 4)`).

- law:

  The family: `"gamma"` (the default), `"lnorm"`, `"weibull"`, `"h2"`
  (cv2 from 1) or `"erlang"` (1 / cv2 whole).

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

## Value

A list of class `qdesv`: `tab` (a row per `cv2`: `cv2`, the measures
over the cycle with their limits as `qdes()$tot`, and `pk`), `law`,
`mu`, `lbar`, `s`, and the settings as in
[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md).

## Model and estimators

Those of
[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md),
with the service law of the family `law` of mean \\1/\mu\\ and squared
coefficient of variation each value of `cv2` in turn (`0`: deterministic
whatever `law`). Every value is run with the same `seed`. With \\s =
1\\, a constant rate \\\lambda\\, \\\rho = \lambda/\mu \< 1\\, no
patience and unlimited room, `pk` is (Shortle et al. 2018, section 6.1)
\$\$E W_q = \frac{\lambda (1 + c_S^2)}{2\mu^2(1 - \rho)},\$\$ linear in
\\c_S^2\\: at equal mean, the deterministic service halves the wait of
the exponential one and \\c_S^2 = 4\\ multiplies it by 2.5. With several
servers there is no exact formula and the table is the evidence; Erlang
C fixes \\c_S^2 = 1\\, and the simulated rows show how far other values
move the measures. `pk` is `NaN` outside the one-server case.

## Assumptions and limits

Those of
[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md);
only the second moment of the service law is varied (the family fixes
the higher ones).

## References

Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
*Fundamentals of Queueing Theory*, 5th ed. Wiley. ISBN 9781118943526.
Section 6.1.

## See also

[`qdes()`](https://rootcoder007.github.io/crimlab/reference/qdes.md),
[`mgq()`](https://rootcoder007.github.io/crimlab/reference/mgq.md) for
the moment formulas,
[qdesp](https://rootcoder007.github.io/crimlab/reference/qdesp.md).

## Examples

``` r
v <- qdesv(lbar = 0.8, ra = 0, mu = 1, s = 1, cyc = 500, nrec = 50,
           plen = 500, nrep = 5, cv2 = c(0, 1, 4))
v$tab[, c("cv2", "wq", "wqlo", "wqhi", "pk")]
#>   cv2        wq      wqlo      wqhi pk
#> 1   0  1.873513 1.4500283  2.296997  2
#> 2   1  3.643136 0.3498343  6.936438  4
#> 3   4 11.158849 2.6186699 19.699028 10
```
