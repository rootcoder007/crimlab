# Waits with general service: M/G/1 exactly, G/G/c approximately

The mean wait in queue, time in system and numbers waiting and present
for a queue whose service (and, optionally, arrival) times are not
exponential, from the first two moments only: the Pollaczek-Khinchine
formula for one server with Poisson arrivals, and the Allen-Cunneen
approximation (Kingman's heavy-traffic form for one server) otherwise.

## Usage

``` r
mgq(lam, mu, cs2 = 1, c = 1, ca2 = 1)
```

## Arguments

- lam:

  The arrival rate: one number above 0.

- mu:

  The service rate (1 over the mean service time): one number above 0,
  in the time unit of `lam`.

- cs2:

  The squared coefficient of variation of the service time (variance
  times `mu^2`): one number from 0; 1 (the default) is exponential
  service.

- c:

  The servers: one whole number from 1. Default `1`.

- ca2:

  The squared coefficient of variation of the interarrival time: one
  number from 0; 1 (the default) is Poisson arrivals.

## Value

A list of class `mgq`: `lam`, `mu`, `c`, `cs2`, `ca2`; `rho` the
utilisation; `pw` the Erlang C probability of waiting of the M/M/c queue
of the same means; `wq`, `w`, `lq`, `l` the mean wait in queue, time in
system, number waiting and number present; `method` `"PK"` (exact) or
`"AC"` (approximation).

## Setting and notation

Arrivals at rate \\\lambda\\ with squared coefficient of variation of
the interarrival time \\C_A^2\\ (1 for Poisson); \\c\\ identical
servers, service time \\S\\ with mean \\1/\mu\\ and squared coefficient
of variation \\C_B^2 = \mu^2 \mathrm{Var}(S)\\ (1 exponential, 0
constant). Offered load \\r = \lambda/\mu\\, utilisation \\\rho = r/c\\,
which must be below 1.

## Estimator

One server, Poisson arrivals (\\c = 1\\, \\C_A^2 = 1\\): the
Pollaczek-Khinchine formula, exact, \$\$W_q =
\frac{\rho}{1-\rho}\\\frac{1 + C_B^2}{2}\\\frac{1}{\mu} = \frac{\lambda
E\[S^2\]}{2(1-\rho)}.\$\$ Otherwise the Allen-Cunneen approximation
(Shortle et al. 2018, equation 8.21) \$\$\hat W_q = \frac{C_A^2 +
C_B^2}{2}\\ \frac{C(c, r)}{c(1-\rho)}\\\frac{1}{\mu},\$\$ with \\C(c,
r)\\ the Erlang C probability that an arrival waits in the M/M/c queue
of the same means; for \\c = 1\\, \\C(1, r) = \rho\\ and this is
Kingman's (Marchal's) G/G/1 form. Then \\W = W_q + 1/\mu\\, \\L_q =
\lambda W_q\\ and \\L = \lambda W\\ (Little's law). No variance is
returned: the formulas give means only.

## Algorithm

\\C(c, r)\\ from the Erlang B recursion \\B_0 = 1\\, \\B_k = r
B\_{k-1}/(k + r B\_{k-1})\\, then \\C = B_c/(1 - \rho(1 - B_c))\\: no
factorials, no overflow; \\O(c)\\.

## Assumptions

Stationarity (\\\rho \< 1\\, refused otherwise), first-come
first-served, independent interarrival and service times. The M/G/1
result is exact; the G/G/c result is an approximation, good in heavy
traffic and exact for M/M/c (\\C_A^2 = C_B^2 = 1\\); with \\C_A^2 \ne
1\\ it can be poor in light traffic.

## Relation to other software

For \\C_A^2 = C_B^2 = 1\\ the waits equal those of the Erlang C model of
[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md).
Reproduces Shortle et al. (2018) Example 6.2 (Table 6.2).

## References

Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
*Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN
9781118943526. Section 6.1.1 (the Pollaczek-Khinchine formula, Example
6.2) and Section 8.2.1 (equation 8.21, the Allen-Cunneen approximation).

Allen, A. O. (1990). *Probability, Statistics, and Queueing Theory with
Computer Science Applications*, 2nd ed. Academic Press, New York.

Kingman, J. F. C. (1962). On queues in heavy traffic. *Journal of the
Royal Statistical Society B* 24(2), 383-392.
[doi:10.1111/j.2517-6161.1962.tb00465.x](https://doi.org/10.1111/j.2517-6161.1962.tb00465.x)

## See also

[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md) for
exponential service with abandonment.

## Examples

``` r
# Example 6.2: 10 calls an hour, mean 5.5 min, sd 4 min (one server)
mgq(lam = 10 / 60, mu = 1 / 5.5, cs2 = (4 / 5.5)^2)
#> mgq: M/G/1, Pollaczek-Khinchine (exact); c = 1, rho = 0.9167
#>     wq     w    lq     l     pw
#>  46.25 51.75 7.708 8.625 0.9167
# three call takers, less variable arrivals
mgq(lam = 0.5, mu = 0.2, cs2 = 0.6, c = 3, ca2 = 0.8)
#> mgq: G/G/c, Allen-Cunneen (approximate); c = 3, rho = 0.8333
#>     wq     w    lq     l     pw
#>  4.916 9.916 2.458 4.958 0.7022
```
