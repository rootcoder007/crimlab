# Queue measures of call-taking and dispatch: Erlang B, C and A

How long callers wait, and how many are answered within a target time,
when calls arrive at random at a rate `lam` and `c` call-takers (or
patrol units) each serve them at a rate `mu`: the measures of the M/M/c
queue (Erlang C), of the loss system with no queue (Erlang B), and with
`pat` of the queue whose callers hang up after an exponential patience
(Erlang A, M/M/c+M). Every argument may be a vector, one value per
period (the 168 hours of a week, say), recycled to a common length; each
period is computed as a queue in steady state.

## Usage

``` r
erlq(lam, mu = 1, c, t = 0, pat = NULL)
```

## Arguments

- lam:

  The arrival rate of each period: numbers from 0 (calls per unit of
  time).

- mu:

  The service rate: positive numbers (1 over the mean handling time, in
  the unit of `lam`). Default `1`.

- c:

  The servers of each period: whole numbers from 1.

- t:

  The answer-time target of the service level: one number from 0, in the
  unit of time of `lam`. Default `0`.

- pat:

  `NULL` (no abandonment: Erlang C), or the mean patience of a waiting
  caller: positive numbers (Erlang A).

## Value

A list of class `erlq`: `tab`, a data frame with a row per period: `per`
(the names of `lam`, or the period numbers), `lam`, `mu`, `c`, `load`
(\\a\\), `occ` (\\\rho\\), `pb` (Erlang B), `pw` (probability of
waiting), `wq` (mean wait in queue), `lq` (mean queue length), `sl`
(share answered within `t`) and `pab` (share abandoning, 0 without
`pat`); `t`, `pat` and `model` (`"C"` or `"A"`).

## Setting and notation

In period \\i\\ calls arrive as a Poisson process of rate \\\lambda_i\\
(calls per unit of time), service times are exponential with mean
\\1/\mu_i\\ in the same unit, \\c_i\\ servers work in parallel, callers
wait in one queue served first come, first served. The offered load is
\\a = \lambda/\mu\\ (Erlangs, the mean number of busy servers without a
limit) and the occupancy \\\rho = a/c\\. With `pat` a waiting caller
abandons after an exponential time of mean \\1/\theta\\, independent of
everything else; served callers do not abandon. Units: with `lam` in
calls per hour and a mean handling time of 4 minutes, `mu = 15`; `t` and
`pat` are then in hours (20 seconds = 20/3600).

## Erlang B and C

The blocking probability of a loss system with \\c\\ servers, \$\$B(c,
a) = \frac{a^c / c!}{\sum\_{k=0}^{c} a^k / k!},\$\$ is computed by the
recursion \\B(0, a) = 1\\, \\B(k, a) = a B(k-1, a) / (k + a B(k-1,
a))\\, whose terms stay in \\\[0, 1\]\\ so no factorial or power
overflows for any \\c\\. For \\a \< c\\ the probability that an arrival
waits (Erlang C) is \$\$C(c, a) = \frac{c B(c, a)}{c - a (1 - B(c,
a))},\$\$ the mean wait in queue \\W_q = C / (c\mu - \lambda)\\, the
mean queue length \\L_q = \lambda W_q\\, the tail of the wait \\P(W \>
t) = C e^{-(c\mu - \lambda) t}\\ and the service level \\SL(t) = 1 - P(W
\> t)\\, the share of calls answered within \\t\\.

## Erlang A

The number in system is a birth-death process with birth rate
\\\lambda\\ and death rate \\\mu_k = \min(k, c)\mu + \max(k - c,
0)\theta\\; its stationary law is \\\pi_k \propto \prod\_{j=1}^{k}
\lambda / \mu_j\\, which exists for every load (\\\theta \> 0\\). The
terms are summed in logarithms from \\k = 0\\ up to the first \\k \> c\\
with \\\mu_k \> \lambda\\ whose log term lies 40 below the largest (a
relative tail below \\10^{-17}\\). Then \\P(\mathrm{wait}) = \sum\_{k
\ge c} \pi_k\\, \\L_q = \sum\_{k \> c} (k - c)\pi_k\\, \\W_q = L_q /
\lambda\\ (all arrivals, by Little's law) and \\P(\mathrm{ab}) = \theta
L_q / \lambda\\ (the abandonment rate over the arrival rate). An arrival
that finds \\k = c + j\\ in the system (PASTA) moves to the head of the
queue and into service after \\j + 1\\ steps whose rates are \\r_i =
c\mu + i\theta\\, \\i = j, \dots, 0\\, while its own patience \\\tau
\sim \mathrm{Exp}(\theta)\\ runs; with \\T\\ the sum of those steps,
\\P(T \le t, T \< \tau) = E\[e^{-\theta T} 1\\T \le t\\\]\\, and from
the Laplace transform of \\T\\, \$\$P(T \le t, T \< \tau) =
\prod\_{i=0}^{j} \frac{r_i}{r_i + \theta} \\ P\Big(\sum\_{i=0}^{j} E_i
\le t\Big), \quad E_i \sim \mathrm{Exp}(r_i + \theta),\$\$ independent.
The service level \\SL(t) = \sum\_{k \< c} \pi_k + \sum\_{j \ge 0}
\pi\_{c+j} P(T_j \le t, T_j \< \tau)\\ is the share of all arrivals
answered within \\t\\; callers who abandon count as not answered. The
distribution functions of the sums, for every \\j\\ at once, come from
one uniformisation of the pure-birth chain with rates \\r_i + \theta\\:
with \\\Lambda\\ the largest rate, \\P(\cdot) = \sum_n \mathrm{Pois}(n;
\Lambda t) P_n(\cdot)\\, the Poisson weights in logarithms, summed until
their total exceeds \\1 - 10^{-15}\\. The work is of order \\(\Lambda
t + 40\sqrt{\Lambda t}) J\\ per period.

## Assumptions

Poisson arrivals, exponential service (and patience) times, one queue
served in order of arrival, servers that are all alike, and a steady
state within each period. Real dispatch breaks the last two: calls that
need two units, travel times that depend on distance, and loads that
change faster than calls are served;
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
states what the period-by-period method then misses. Erlang C overstates
waiting when callers do hang up (it lets no one leave), and B is the
loss share only of a system that turns calls away. A period with \\a \ge
c\\ has no steady state for Erlang C and is refused (give `pat`).

## Relation to other software

The Erlang C measures are those of the M/M/c model of the `queueing`
package (`QueueingModel(NewInput.MMC(lambda, mu, c))`: `Wq`, `Lq` and
its waiting-time distribution); with \\\theta = \mu\\ the Erlang A chain
is that of the infinite-server queue, \\\pi_k\\ the Poisson law of mean
\\a\\, which the tests use. The Police Allocation Manual's "probability
of saturation" (Stenzel 1991, appendix D.3, equations D.3.2 and D.3.3)
is this Erlang C probability of waiting with the busy officers \\N_b =
\lambda/\mu\\ as the load and the officers on duty as \\c\\; its
immediate-response objective \\P\_{avail} = 1 - P\_{sat}\\ is
[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
with `by = "pw"` and `tgt` = 1 minus the objective. The targets of call
answering in North America are of this form: NENA-STA-020.2-2026 takes
over NFPA 1225's 90 per cent of 9-1-1 calls answered within 15 seconds
and 95 per cent within 20 seconds, measured monthly.

Errors: an argument not numeric or not finite, `lam` below 0, `mu` or
`pat` not positive, `c` not a whole number from 1, `t` not one number
from 0, lengths that do not recycle to a common length, and (without
`pat`) a period whose load is not below its servers, named by its
number.

## References

Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
*Fundamentals of Queueing Theory*, 5th edition. Wiley, Hoboken, NJ.
[doi:10.1002/9781119453765](https://doi.org/10.1002/9781119453765)
(section 3.3, equation 3.40, Erlang C, p. 93; section 3.6, equations
3.55 and 3.56, Erlang B and its recursion, pp. 105-106; section 3.10,
queues with impatience, pp. 119-121).

Garnett, O., Mandelbaum, A. and Reiman, M. (2002). Designing a call
center with impatient customers. *Manufacturing & Service Operations
Management*, 4(3), 208-227.
[doi:10.1287/msom.4.3.208.7753](https://doi.org/10.1287/msom.4.3.208.7753)

Stenzel, W. W. (1991). *Police Personnel Allocation Manual: User's
Guide*, version 4.0 (state agencies). National Highway Traffic Safety
Administration, U.S. Department of Transportation; the Traffic
Institute, Northwestern University.

National Emergency Number Association (2026). *NENA Standard for 9-1-1
Call Processing*, NENA-STA-020.2-2026.

## See also

[`erlstf()`](https://rootcoder007.github.io/crimlab/reference/erlstf.md)
for the servers each period needs to meet a target.

## Examples

``` r
# calls per hour over a day, 4-minute calls (15 per hour per call-taker)
lam <- c(20, 15, 12, 10, 12, 20, 40, 60, 70, 75, 80, 80,
         85, 80, 80, 85, 90, 95, 90, 80, 70, 55, 40, 30)
q <- erlq(lam, mu = 15, c = ceiling(lam / 15) + 2, t = 15 / 3600)
q
#> erlq: Erlang C, 24 periods; service level within t = 0.004166667
#>  per lam mu c   load    occ      pb      pw        wq       lq     sl pab
#>    1  20 15 4 1.3333 0.3333 0.03513 0.05178 0.0012945 0.025890 0.9562   0
#>    2  15 15 3 1.0000 0.3333 0.06250 0.09091 0.0030303 0.045455 0.9198   0
#>    3  12 15 3 0.8000 0.2667 0.03869 0.05203 0.0015767 0.018921 0.9547   0
#>    4  10 15 3 0.6667 0.2222 0.02548 0.03252 0.0009292 0.009292 0.9719   0
#>    5  12 15 3 0.8000 0.2667 0.03869 0.05203 0.0015767 0.018921 0.9547   0
#>    6  20 15 4 1.3333 0.3333 0.03513 0.05178 0.0012945 0.025890 0.9562   0
#>    7  40 15 5 2.6667 0.5333 0.08255 0.16164 0.0046182 0.184726 0.8603   0
#>    8  60 15 6 4.0000 0.6667 0.11716 0.28476 0.0094920 0.569522 0.7487   0
#>    9  70 15 7 4.6667 0.6667 0.10003 0.25006 0.0071446 0.500119 0.7839   0
#>   10  75 15 7 5.0000 0.7143 0.12052 0.32415 0.0108050 0.810375 0.7139   0
#>   11  80 15 8 5.3333 0.6667 0.08633 0.22086 0.0055214 0.441716 0.8130   0
#>   12  80 15 8 5.3333 0.6667 0.08633 0.22086 0.0055214 0.441716 0.8130   0
#>   13  85 15 8 5.6667 0.7083 0.10370 0.28401 0.0081147 0.689746 0.7545   0
#>   14  80 15 8 5.3333 0.6667 0.08633 0.22086 0.0055214 0.441716 0.8130   0
#>   15  80 15 8 5.3333 0.6667 0.08633 0.22086 0.0055214 0.441716 0.8130   0
#>   16  85 15 8 5.6667 0.7083 0.10370 0.28401 0.0081147 0.689746 0.7545   0
#>   17  90 15 8 6.0000 0.7500 0.12188 0.35698 0.0118994 1.070943 0.6850   0
#>   18  95 15 9 6.3333 0.7037 0.09003 0.25034 0.0062584 0.594550 0.7881   0
#>   19  90 15 8 6.0000 0.7500 0.12188 0.35698 0.0118994 1.070943 0.6850   0
#>   20  80 15 8 5.3333 0.6667 0.08633 0.22086 0.0055214 0.441716 0.8130   0
#>   21  70 15 7 4.6667 0.6667 0.10003 0.25006 0.0071446 0.500119 0.7839   0
#>   22  55 15 6 3.6667 0.6111 0.09367 0.20995 0.0059986 0.329923 0.8185   0
#>   23  40 15 5 2.6667 0.5333 0.08255 0.16164 0.0046182 0.184726 0.8603   0
#>   24  30 15 4 2.0000 0.5000 0.09524 0.17391 0.0057971 0.173913 0.8465   0
# with callers who hang up after 2 minutes on average
erlq(80, mu = 15, c = 6, t = 15 / 3600, pat = 2 / 60)$tab
#>   per lam mu c     load       occ        pb        pw          wq        lq
#> 1   1  80 15 6 5.333333 0.8888889 0.2167416 0.3856529 0.004768143 0.3814514
#>          sl       pab
#> 1 0.6726913 0.1430443
```
