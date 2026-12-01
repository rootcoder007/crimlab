# Queue bookkeeping from observed arrival and service times

The waits, departures and server of every call of a log (for example a
dispatch log: time a call arrives, time it takes), served first come
first served by `c` servers, by Lindley's recursion for one server and
its many-server form; the sample path \\N(t)\\ of the number present and
the sample measures of a queue: mean waits, time-average numbers present
and waiting, arrival rate, utilisation.

## Usage

``` r
qsamp(at, st, c = 1)

# S3 method for class 'qsamp'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- at:

  The arrival times, in order: finite numbers, not decreasing.

- st:

  The service times: finite numbers from 0, one per arrival.

- c:

  The servers: one whole number from 1. Default `1`.

- x:

  A `qsamp` result.

- ...:

  Graphical parameters passed to
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- main:

  The title (default a description).

- col:

  One colour for the path.

- pal:

  A palette name for the colour.

## Value

A list of class `qsamp`: `tab`, a data frame with a row per customer
(`n`, `a`, `s`, `t` (NA for the last), `u`, `d`, `wq`, `w`, `srv` the
server); `path`, a data frame (`t`, `n`) of the sample path \\N(t)\\;
`wq`, `w` the mean waits; `lq`, `l` the time averages; `lam`, `util`,
`pwait` (share who waited), `wqmax`, `h` the horizon and `c`.

## Details

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
sample path \\N(t)\\ as a step function with its time average \\\bar L\\
as a dashed line, as in Shortle et al. (2018) Figure 1.13; it returns
the path.

## Setting and notation

Customers \\n = 1, \dots, m\\ in arrival order, arrival times
\\A^{(n)}\\, service times \\S^{(n)}\\, interarrival times \\T^{(n)} =
A^{(n+1)} - A^{(n)}\\; start of service \\U^{(n)}\\, departure \\D^{(n)}
= U^{(n)} + S^{(n)}\\, wait in queue \\W_q^{(n)} = U^{(n)} - A^{(n)}\\,
time in system \\W^{(n)} = W_q^{(n)} + S^{(n)}\\.

## Estimator

One server: \\U^{(n+1)} = \max\\D^{(n)}, A^{(n+1)}\\\\, equivalently
Lindley's equation \$\$W_q^{(n+1)} = \max\\W_q^{(n)} + S^{(n)} -
T^{(n)}, 0\\.\$\$ \\c\\ servers: \\U^{(n)} = \max\\A^{(n)}, \min_k
F_k\\\\ with \\F_k\\ the time server \\k\\ next falls free; the customer
takes the server that frees first (lowest number on ties). Over the
horizon \\\[A^{(1)}, \max_n D^{(n)}\]\\ of length \\H\\, \\N(t)\\ =
arrivals minus departures in \\\[A^{(1)}, t\]\\, and \$\$\bar L =
\frac{1}{H}\int N(t)\\dt = \frac{\sum_n W^{(n)}}{H}, \qquad \bar L_q =
\frac{\sum_n W_q^{(n)}}{H},\$\$ \\\hat\lambda = m/H\\, utilisation
\\\sum S^{(n)}/(c H)\\: Little's law holds exactly on this horizon
because the system starts and ends empty. Sample measures of one path:
no variance is returned (the waits of successive customers are
dependent, so a naive standard error would be too small).

## Algorithm

One pass in arrival order; \\O(mc)\\. The path lists every arrival and
departure time with \\N\\ just after it (departures before arrivals at
equal times).

## Assumptions

First-come first-served, no abandonment, servers identical; arrival
times in the order given must not decrease (refused otherwise: sort the
log first). No probability law is assumed: the results describe the log.

## Relation to other software

Reproduces Shortle et al. (2018) Table 1.6 and the sample measures that
follow it (\\W_q = 29/12\\, \\W = 56/12\\, \\L_q = 1\\, \\L = 56/29\\).

## References

Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
*Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN
9781118943526. Section 1.6 (Tables 1.4-1.6, equation 1.7, Figures
1.12-1.13).

Lindley, D. V. (1952). The theory of queues with a single server.
*Mathematical Proceedings of the Cambridge Philosophical Society* 48(2),
277-289.
[doi:10.1017/S0305004100027638](https://doi.org/10.1017/S0305004100027638)

Kiefer, J. and Wolfowitz, J. (1955). On the theory of queues with many
servers. *Transactions of the American Mathematical Society* 78(1),
1-18.
[doi:10.1090/s0002-9947-1955-0066587-3](https://doi.org/10.1090/s0002-9947-1955-0066587-3)

## See also

[`bdq()`](https://rootcoder007.github.io/crimlab/reference/bdq.md),
[`mgq()`](https://rootcoder007.github.io/crimlab/reference/mgq.md) for
the models a log can be compared with.

## Examples

``` r
# Table 1.4 of Shortle et al. (2018)
q <- qsamp(at = c(0, 2, 3, 6, 7, 8, 12, 14, 19, 20, 24, 26),
           st = c(1, 3, 6, 2, 1, 1, 1, 2, 5, 1, 1, 3))
q
#> qsamp: 12 customers, 1 server, horizon 29
#>     wq     w lq     l    lam  util  pwait wqmax
#>  2.417 4.667  1 1.931 0.4138 0.931 0.6667     6
plot(q)
```
