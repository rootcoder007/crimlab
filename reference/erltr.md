# Transient M(t)/M/s(t) queue: the delay a staffing plan achieves

The probability of delay and the queue length over a cyclic day when the
arrival rate and the number of servers change from period to period,
from the exact time-dependent law of the Markovian queue rather than the
stationary formula of each period (which
[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md) and
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
use): the reliability of a staffing plan, as tested by Green, Kolesar
and Soares (2001).

## Usage

``` r
erltr(lam, mu, c, plen = 1, tgt = NULL, days = 2, nmax = NULL)

# S3 method for class 'erltr'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- lam:

  The arrival rate of each period: numbers from 0.

- mu:

  The service rate: one number above 0.

- c:

  The servers of each period: whole numbers from 1 (recycled).

- plen:

  The length of a period in the time unit of `lam`: one number above 0.
  Default `1`.

- tgt:

  `NULL` (no target: `rel` and `ok` are `NA`), or the target probability
  of delay: one number in (0, 1).

- days:

  The repeats of the day computed: one whole number from 1. Default `2`.

- nmax:

  `NULL` (the default above) or the truncation of the state.

- x:

  An `erltr` result.

- ...:

  Graphical parameters passed to
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), for
  `plot.erltr()`.

- main:

  The title (default a description), for `plot.erltr()`.

- col:

  Two colours: transient and stationary probability. `NULL` (the
  default) takes them from `pal`.

- pal:

  A palette name for the colours, for `plot.erltr()`. `NULL` (the
  default) is the session palette.

## Value

A list of class `erltr`: `tab`, a data frame with a row per period
(`per`, `lam`, `c`, `pd` the probability of delay, `lq`, `pst` the
stationary Erlang C probability of the period, 1 when its load is not
below its servers, `ok`); `rel` the reliability (`NA` without `tgt`);
`pdmax`, `pdavg`; `path`, a data frame (`t`, `pd`, `lq`) on the step
grid of the last day; `tgt`.

## Details

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
probability of delay through the day, the stationary value of each
period as steps beside it and the target as a dashed line (the
comparison of Green, Kolesar and Soares 2001); it returns the path.

## Setting and notation

Periods \\j = 1, \dots, J\\ of length \\\ell\\, arrival rate
\\\lambda_j\\, servers \\s_j\\, service rate \\\mu\\; \\p_n(t) = P(N(t)
= n)\\.

## Estimator

The forward equations of the birth-death chain, in period \\j\\,
\$\$p_n' = \lambda_j p\_{n-1} - (\lambda_j + \min(n, s_j)\mu) p_n +
\min(n + 1, s_j)\mu\\ p\_{n+1},\$\$ run over `days` repeats of the day
from the stationary law of period 1 (truncated at \\N\\); the last day
(close to the periodic steady state) is reported. In period \\j\\ the
probability an arrival waits is, by PASTA, the time average \\\bar P_j =
\ell^{-1}\int_j P(N(t) \ge s_j)\\dt\\; likewise the mean queue \\\bar
L\_{q,j}\\. With a target \\\alpha\\, period \\j\\ meets it when \\\bar
P_j \le \alpha\\; the reliability is the share of periods that meet it;
`pdmax` is \\\max_j \bar P_j\\ and `pdavg` the arrival-weighted mean
\\\sum \lambda_j \bar P_j / \sum \lambda_j\\.

## Algorithm

Classical fourth-order Runge-Kutta with a fixed step \\h \le
1/(4(\max_j\lambda_j + \max_j s_j \mu))\\ that divides every period
(well inside the stability region), the state space truncated at \\N\\
(the most present: default \\\max_j s_j + \lceil 10\sqrt{\max_j
\lambda_j/\mu}\rceil + 60\\) with no arrivals at \\N\\; time averages by
the trapezoid rule on the step grid. A warning is given if \\P(N =
N\_{max}) \> 10^{-8}\\ at any step. \\O(J \ell N / h)\\.

## Assumptions

Poisson arrivals at a rate constant within each period, exponential
service, no abandonment, and when \\s\\ drops the service rate falls at
once to \\\min(n, s_j)\mu\\ (calls beyond the new servers wait again:
the convention of the Markovian tests), a day that repeats.

## Relation to other software

With constant \\\lambda\\ and \\s\\ the result converges to the Erlang C
probability of
[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md).
See
[`erlmap()`](https://rootcoder007.github.io/crimlab/reference/erlmap.md)
for reliability over a grid of sinusoidal arrival patterns.

## References

Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP
approach for staffing service systems that have cyclic demands.
*Operations Research* 49, 549-564. Sections 3-5.
[doi:10.1287/opre.49.4.549.11228](https://doi.org/10.1287/opre.49.4.549.11228)

Green, L. V., Kolesar, P. J. and Whitt, W. (2007). Coping with
time-varying demand when setting staffing requirements for a service
system. *Production and Operations Management* 16(1), 13-39. Section 4.
[doi:10.1111/j.1937-5956.2007.tb00164.x](https://doi.org/10.1111/j.1937-5956.2007.tb00164.x)

## See also

[`erlmap()`](https://rootcoder007.github.io/crimlab/reference/erlmap.md),
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md),
[`bdq()`](https://rootcoder007.github.io/crimlab/reference/bdq.md).

## Examples

``` r
lam <- 10 * (1 + 0.5 * sin(2 * pi * (1:24 - 0.5) / 24))
e <- erltr(lam, mu = 2, c = ceiling(lam / 2) + 2, tgt = 0.2)
e
#> erltr: 24 periods; P(delay) max 0.3907, arrival-weighted 0.2545; reliability 0.375 at target 0.2
#>  per    lam  c      pd      lq    pst    ok
#>    1 10.653  8 0.16618 0.26472 0.2196  TRUE
#>    2 11.913  8 0.25010 0.48286 0.3469 FALSE
#>    3 13.044  9 0.23163 0.49696 0.2849 FALSE
#>    4 13.967  9 0.29912 0.73172 0.3812 FALSE
#>    5 14.619 10 0.25251 0.64645 0.2723 FALSE
#>    6 14.957 10 0.27636 0.72859 0.3026 FALSE
#>    7 14.957 10 0.29168 0.80668 0.3026 FALSE
#>    8 14.619 10 0.28585 0.80466 0.2723 FALSE
#>    9 13.967  9 0.37318 1.12815 0.3812 FALSE
#>   10 13.044  9 0.33866 1.05463 0.2849 FALSE
#>   11 11.913  8 0.39069 1.22531 0.3469 FALSE
#>   12 10.653  8 0.31486 0.94859 0.2196 FALSE
#>   13  9.347  7 0.33251 0.91129 0.2515 FALSE
#>   14  8.087  7 0.23491 0.57668 0.1413 FALSE
#>   15  6.956  6 0.24524 0.49871 0.1734 FALSE
#>   16  6.033  6 0.16271 0.28435 0.1013  TRUE
#>   17  5.381  5 0.20434 0.29309 0.1664 FALSE
#>   18  5.043  5 0.16307 0.21290 0.1342  TRUE
#>   19  5.043  5 0.14283 0.16438 0.1342  TRUE
#>   20  5.381  5 0.15156 0.16699 0.1664  TRUE
#>   21  6.033  6 0.09027 0.09276 0.1013  TRUE
#>   22  6.956  6 0.13030 0.14199 0.1734  TRUE
#>   23  8.087  7 0.10722 0.12497 0.1413  TRUE
#>   24  9.347  7 0.17705 0.24991 0.2515  TRUE
plot(e)
```
