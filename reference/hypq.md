# Hypercube queue of patrol units

Larson's hypercube model of patrol cars: calls arrive from each atom
(beat, reporting area) at rate `lam` and go to the first free unit in
the atom's order of preference; each unit serves at rate `mu`. The state
is the set of busy units, \\2^n\\ states for `n` units, and the
stationary distribution is found exactly. From it come each unit's
workload (the share of time busy), the share of calls each unit answers
from each atom, the probability that every unit is busy (a lost call, or
with `queue = "wait"` a call that waits; Larson's infinite-line model,
the queue lumped into the all-busy state), the mean queue and wait, and
with travel times the mean response travel time. Whatever the orders,
the number of busy units follows Erlang's loss or delay system. The
noisy-OR chance that patrols detect an event is
[`nordet()`](https://rootcoder007.github.io/crimlab/reference/nordet.md).

## Usage

``` r
hypq(lam, pref, mu = 1, queue = "loss", tt = NULL)
```

## Arguments

- lam:

  The call rate of each atom: positive numbers.

- pref:

  The dispatch orders: a matrix with one row per atom, each a
  permutation of the unit numbers 1 to `n` (at most 10 units), or a list
  of such vectors.

- mu:

  The service rate of a unit (1 / mean service time): one positive
  number. Default `1`.

- queue:

  `"loss"` (a call finding every unit busy is lost) or `"wait"` (it
  waits; the calls must be fewer than the units serve). Default
  `"loss"`.

- tt:

  `NULL` or the travel times: a matrix with one row per unit and one
  column per atom.

## Value

An object of class `hypq`, a list: `state`, each set of busy units
(`busy`, one character per unit, `"1"` busy) with its probability `p`;
`wl`, the workloads; `disp`, the share of all calls answered at once by
each unit (rows) from each atom (columns); `queue`; `pfull`, the
probability that every unit is busy; `lq` and `wq`, the mean queue and
wait (0 for `"loss"`); `rho`, the calls over what the units can serve;
`travel`, `NULL` or the mean travel time overall (`mean`) and by atom
(`atom`). Printing shows the workloads and the summary figures.

Errors: a call rate not positive; an order that does not list each unit
once; more than 10 units; `mu` not positive; with `"wait"`, \\\rho \ge
1\\; travel times not a matrix of one row per unit and one column per
atom.

## Details

In symbols, with \\B\\ a set of busy units, \\\lambda_j\\ the call rate
of atom \\j\\, \\\Lambda = \sum_j \lambda_j\\ and \\u_j(B)\\ the first
unit of atom \\j\\'s order not in \\B\\, the chain moves from \\B\\ to
\\B \cup \\u_j(B)\\\\ at rate \\\lambda_j\\ and from \\B\\ to \\B
\setminus \\u\\\\ at rate \\\mu\\ for each busy \\u\\. The probabilities
\\\pi_B\\ solve the balance equations \\\pi Q = 0\\, \\\sum_B \pi_B =
1\\ (\\Q\\ the generator), by elimination. Then the workload of unit
\\u\\ is \\\sum\_{B \ni u} \pi_B\\, the share of calls from \\j\\
answered by \\u\\ is \\\sum\_{B: u_j(B) = u} \lambda_j \pi_B /
\Lambda\\, and with \\\rho = \Lambda / (n\mu)\\, \$\$L_q =
\pi\_{\mathrm{full}} \frac{\rho}{1 - \rho}, \quad W_q =
\frac{L_q}{\Lambda}\$\$ for `"wait"`, where the full state leaves at
rate \\n\mu(1 - \rho)\\ in all. For `"loss"`, \\\pi\_{\mathrm{full}}\\
is Erlang's loss formula \\B(n, \Lambda/\mu)\\. The mean travel time is
\\\sum\_{u,j} f\_{uj} \tau\_{uj} / \sum\_{u,j} f\_{uj}\\ over the calls
answered at once (\\f\_{uj}\\ the shares `disp`, \\\tau\_{uj}\\ the
travel times), and by atom the same within each column.

The model assumes Poisson calls, exponential service times of one mean
for every unit and call, and dispatch by fixed orders; it is a planning
tool for comparing beat designs, not a forecast of a given shift.

## Setting and notation

Units \\u = 1, \dots, n\\, atoms \\j\\, states \\B \subseteq \\1, \dots,
n\\\\ (the busy units), \\\lambda_j\\, \\\Lambda\\, \\\mu\\, \\u_j(B)\\,
\\\pi_B\\, \\\rho\\, \\f\_{uj}\\ and \\\tau\_{uj}\\ as above.

## Algorithm

The \\2^n\\ by \\2^n\\ generator, one balance equation replaced by the
normalisation, solved by Gaussian elimination (\\O(8^n)\\, hence at most
10 units); then the sums above.

## References

Larson, R. C. (1974). A hypercube queuing model for facility location
and redistricting in urban emergency services. *Computers and Operations
Research*, 1(1), 67-95.
[doi:10.1016/0305-0548(74)90076-8](https://doi.org/10.1016/0305-0548%2874%2990076-8)

## See also

[`sqrtlw()`](https://rootcoder007.github.io/crimlab/reference/sqrtlw.md)
for response distance,
[`nordet()`](https://rootcoder007.github.io/crimlab/reference/nordet.md).

## Examples

``` r
pref <- rbind(c(1, 2, 3), c(2, 1, 3), c(3, 2, 1), c(3, 1, 2))
tt <- matrix(c(2, 5, 8, 6, 3, 7, 9, 6, 2, 7, 8, 3), 3)
hypq(c(0.4, 0.7, 0.3, 0.6), pref, mu = 1.5, tt = tt)
#> hypq: 3 units, rho 0.4444444; P(all busy) 0.109215
#> workloads: 0.3722186 0.4025169 0.4129779
#> mean travel time 3.944009
```
