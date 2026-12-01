# Cost-optimal number of servers of an M/M/c queue

The number of servers (call takers, officers on a desk) that minimises
the expected cost rate: a cost per server per unit time plus a cost per
customer present (or waiting) per unit time.

## Usage

``` r
erlcost(lam, mu, cs, cw, on = c("l", "lq"), cmax = NULL)
```

## Arguments

- lam:

  The arrival rate: one number above 0.

- mu:

  The service rate of one server: one number above 0.

- cs:

  The cost of one server per unit time: one number from 0.

- cw:

  The cost of one customer per unit time: one number from 0.

- on:

  `"l"` (default: customers present) or `"lq"` (waiting).

- cmax:

  The largest number of servers tried: `NULL` (the default: 20 above the
  smallest stable number) or one whole number from the smallest stable
  number.

## Value

A list of class `erlcost`: `tab` (`c`, `l`, `lq`, `cost`), `cstar` the
optimal servers, `cost` its expected cost rate, and the arguments.

## Setting and notation

Poisson arrivals at rate \\\lambda\\, exponential service at rate
\\\mu\\ per server, \\r = \lambda/\mu\\; \\C_S\\ the cost of a server
per unit time, \\C_W\\ the cost of a customer present per unit time.

## Estimator

\$\$E\[C\](c) = c\\C_S + C_W L(c),\qquad c^\* = \arg\min\_{c \> r}
E\[C\](c),\$\$ with \\L(c) = r + C(c, r)\\\rho/(1-\rho)\\, \\\rho =
r/c\\, \\C(c, r)\\ Erlang C (Shortle et al. 2018, section 7.6.1, the
cost \\cC_S + C_W L\\ of Hillier and Lieberman). With `on = "lq"` the
waiting cost is charged on \\L_q\\ only (customers in service not
charged).

## Algorithm

\\E\[C\]\\ is evaluated at every \\c\\ from the smallest stable
\\\lfloor r \rfloor + 1\\ to `cmax`; \\L(c)\\ is convex and decreasing
in \\c\\, so \\E\[C\]\\ is convex and the first minimum on the grid is
the global one when the grid reaches past it (a warning is given when
the minimum is at `cmax`).

## Assumptions

Those of M/M/c in steady state; linear costs; one facility (the book
notes travel time to the facility is not modelled).

## References

Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
*Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN
9781118943526. Section 7.6.1 (queueing design problems).

Hillier, F. S. and Lieberman, G. J. (1967). *Introduction to Operations
Research*. Holden-Day, San Francisco.

## See also

[`bdq()`](https://rootcoder007.github.io/crimlab/reference/bdq.md),
[`erlq()`](https://rootcoder007.github.io/crimlab/reference/erlq.md).

## Examples

``` r
# 12 calls an hour, 15 min each; a call taker costs 30 an hour and a
# caller kept in the system is valued at 40 an hour
erlcost(lam = 12, mu = 4, cs = 30, cw = 40)
#> erlcost: c* = 5 servers, expected cost 284.169 per unit time (waiting charged on l)
#>   c     l        lq  cost
#>   4 4.528 1.5283019 301.1
#>   5 3.354 0.3542274 284.2
#>   6 3.099 0.0991432 304.0
#>   7 3.028 0.0282339 331.1
#>   8 3.008 0.0077692 360.3
#>   9 3.002 0.0020249 390.1
#>  10 3.000 0.0004960 420.0
#>  11 3.000 0.0001139 450.0
```
