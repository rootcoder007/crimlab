# Markovian queues with a waiting-room limit, a finite source or state-dependent service

The stationary law of the birth-death queue M/M/c/K (a station that
holds at most `k` people), of the finite-source (machine-repair) queue
M/M/c//M (`src` units that each call for service at rate `lam` while
working) and of a queue whose servers work at a lower rate `mu0` while
fewer than `ks` people are present: blocking, numbers present and
waiting, waits and the share of the time each server is idle.

## Usage

``` r
bdq(lam, mu, c = 1, k = Inf, src = Inf, mu0 = mu, ks = 0)
```

## Arguments

- lam:

  The arrival rate (for a finite source: the rate at which one working
  unit calls for service): one number above 0.

- mu:

  The service rate of one server: one number above 0.

- c:

  The servers: one whole number from 1. Default `1`.

- k:

  The most people the station holds (in service and waiting): one whole
  number from `c`, or `Inf` (no limit). Default `Inf`.

- src:

  The size of the calling population: one whole number from 1, or `Inf`
  (Poisson arrivals). Default `Inf`.

- mu0:

  The service rate of one server while fewer than `ks` people are
  present: one number above 0 (default `mu`).

- ks:

  The number present from which servers work at `mu`: one whole number
  from 0 (default 0: always `mu`).

## Value

A list of class `bdq`: `p` the state probabilities from 0 (to the top
state, or to \\\max(c, k_s)\\ with no limit); `ptail` the probability of
the states beyond `p`; `l`, `lq`, `w`, `wq`; `leff` the effective
arrival rate; `pk` the probability the station is full (0 with no
limit); `lost` the arrivals lost per unit time; `idle` the idle share of
each server; `rho` \\\lambda/(c\mu)\\; and the arguments.

## Setting and notation

State \\n\\ = people present (in service and waiting), \\c\\ servers,
capacity \\K\\ (`k`), source size \\M\\ (`src`); the top state is \\N =
\min(K, M)\\ (possibly infinite). Birth rates \\\lambda_n = \lambda\\
for an infinite source and \\\lambda_n = (M - n)\lambda\\ for a finite
one, \\n \< N\\; death rates \\\mu_n = \min(n, c)\\\mu^{(n)}\\ with
\\\mu^{(n)} = \mu_0\\ for \\n \< k_s\\ and \\\mu\\ otherwise.

## Estimator

\$\$p_n = p_0 \prod\_{i=1}^{n} \frac{\lambda\_{i-1}}{\mu_i},\qquad
\sum_n p_n = 1;\$\$ \\L = \sum n p_n\\, \\L_q = \sum (n - c)^+ p_n\\,
the effective arrival rate \\\lambda_e = \sum \lambda_n p_n\\, \\W =
L/\lambda_e\\, \\W_q = L_q/\lambda_e\\ (Little's law), the idle share of
a server \\1 - \sum \min(n, c) p_n / c\\, and for an infinite source the
blocking probability \\p_K\\ (an arrival finding the station full is
lost: \\\lambda p_K\\ per unit time). Shortle et al. (2018) equations
3.47-3.50 (M/M/c/K), 3.59-3.63 (finite source) and 3.70-3.71
(state-dependent service) are the special cases.

## Algorithm

Logarithms of the products summed term by term and normalised by the
largest (no overflow for large `c`, `k` or `src`). With no limit (\\N =
\infty\\), above \\N_0 = \max(c, k_s)\\ the law is geometric with ratio
\\\rho = \lambda/(c\mu)\\, so the sums are finished in closed form:
\\\sum\_{j \ge 1}\rho^j = \rho/(1-\rho)\\, \\\sum\_{j \ge 1} j\rho^j =
\rho/(1-\rho)^2\\; `p` then holds states 0 to \\N_0\\ and `ptail` the
rest. \\O(N)\\ or \\O(N_0)\\.

## Assumptions

Poisson arrivals (each working unit fails at rate `lam` for a finite
source), exponential service, first-come first-served, blocked arrivals
lost. With no limit the queue is stable only when \\\rho \< 1\\ (refused
otherwise); with a limit every rate is allowed.

## Relation to other software

With `k`, `src` infinite and `mu0 = mu` the results equal the Erlang C
model of
[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md);
with `k = c` the blocking is Erlang B. Reproduces Shortle et al. (2018)
Examples 3.6, 3.9 and 3.10.

## References

Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
*Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN
9781118943526. Sections 3.5 (M/M/c/K, Example 3.6), 3.7 (finite source,
Example 3.9) and 3.8 (state-dependent service, Example 3.10).

## See also

[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md),
[`mgq()`](https://rootcoder007.github.io/crimlab/reference/mgq.md).

## Examples

``` r
# Example 3.6: three stalls, room for seven cars, one car a minute,
# six-minute inspections
bdq(lam = 1, mu = 1 / 6, c = 3, k = 7)
#> bdq: M/M/3/7/Inf; rho = 2
#>      l    lq     w    wq   leff     pk   lost     idle
#>  6.063 3.092 12.24 6.244 0.4952 0.5048 0.5048 0.009641
# Example 3.9: five robots, two repairers
bdq(lam = 1 / 30, mu = 1 / 3, c = 2, src = 5)
#> bdq: M/M/2/Inf/5; rho = 0.05
#>       l      lq     w      wq   leff        pk lost   idle
#>  0.4648 0.01127 3.075 0.07458 0.1512 4.639e-05    0 0.7732
# Example 3.10: high speed from two cars present
bdq(lam = 1 / 30, mu = 1 / 20, mu0 = 1 / 40, ks = 2)
#> bdq: M/M/1/Inf/Inf, rate 0.025 below 2 present; rho = 0.6667
#>    l  lq  w wq    leff pk lost idle
#>  2.4 1.6 72 48 0.03333  0    0  0.2
```
