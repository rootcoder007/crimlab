# Phase diagram of the inspection game

A well-mixed version of the inspection game of criminals, inspectors and
ordinary people (Perc, Donnay and Helbing 2013), here with cooperators
(C, the ordinary people), criminals (P) and inspectors (O): against C,
P, O, C earns (1, 0, 1), P earns (T, 0, T - 1) for the temptation `T`, O
earns `1 - g` whatever it meets for the inspection cost `g`. The
criminals' payoffs are the source's with the fine as the unit (its
relative temptation); the others are simplified: an ordinary person
loses 1, not `T`, to a criminal, and an inspector gets no reward for
meeting one. The source plays the game on a lattice, each player
imitating a neighbour by the Fermi rule, and its phases (cycles of
dominance, abrupt transitions) come from that spatial structure; the
steps here have no space, so the phases they map are not the source's.
Discrete replicator steps \\x_k \leftarrow x_k + \eta\\ x_k (f_k - \bar
f)\\, \\f_k\\ the payoff of strategy \\k\\ against the current shares,
\\\bar f = \sum_k x_k f_k\\ and \\\eta\\ = `rate` (negative shares set
to 0, the shares normalised) run from `x0` at each point of a grid of
temptations and costs; the final shares map the phases of the game, the
criminals' share standing for the crime rate.

## Usage

``` r
insphs(
  temp = seq(0.05, 1.8, length.out = 20),
  cost = seq(0.05, 1.2, length.out = 20),
  steps = 600,
  rate = 0.05,
  x0 = c(0.34, 0.33, 0.33),
  model = c("mixed", "perc"),
  rew = 0.5,
  noise = 0.5,
  size = 200,
  seed = NULL,
  pay = c("each", "once")
)
```

## Arguments

- temp, cost:

  The temptations and inspection costs of the grid: finite numbers.
  Defaults 20 equally spaced values from 0.05 to 1.8 (`temp`) and from
  0.05 to 1.2 (`cost`).

- steps:

  The replicator steps (for `"perc"`, the lattice steps) at each point:
  one whole number from 0. Default `600`.

- rate:

  For `"mixed"`: the step size, one positive number. Default `0.05`.

- x0:

  The starting shares of C, P and O: three numbers from 0 with a
  positive sum. Default `c(0.34, 0.33, 0.33)`.

- model:

  `"mixed"` (the default: the replicator steps) or `"perc"` (the lattice
  of Perc, Donnay and Helbing 2013).

- rew:

  For `"perc"`: the inspection incentive, the reward for a criminal met
  relative to the fine: one number from 0. Default `0.5`.

- noise:

  For `"perc"`: the noise \\K\\ of the Fermi rule: one positive number.
  Default `0.5`.

- size:

  For `"perc"`: the side of the lattice: one whole number from 2 (the
  lattices and the shares over time of the grid at most 1e8 values
  each). Default `200`.

- seed:

  For `"perc"`: `NULL` (drawn from R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it) or a
  whole number from 0 to 2147483647.

- pay:

  For `"perc"`: `"each"` (the default), the inspection cost paid at each
  of the four encounters (\\\gamma N_C - 4 \alpha\\), or `"once"`, the
  paper's equation 3 as printed (\\\gamma N_C - \alpha\\).

## Value

A list: `crime`, `coop` and `insp`, the final shares of P, C and O
(matrices, one row per temptation and one column per cost); `temp` and
`cost`. For `"perc"` also `traj`, the shares after each step from the
start (an array: step, `crime`/`coop`/`insp`, cell in the order of the
matrices), `lattice`, the final lattices (an integer array: row, column,
cell; 1 ordinary, 2 criminal, 3 inspector), and `seed`.

## Details

`model = "perc"` plays instead the spatial game of Perc, Donnay and
Helbing (2013) on a `size` by `size` square lattice with periodic
boundaries, each player meeting its four nearest neighbours. With
\\N_O\\, \\N_C\\, \\N_I\\ the ordinary people, criminals and inspectors
among them, \\\beta\\ the temptation `temp`, \\\alpha\\ the inspection
cost `cost` and \\\gamma\\ the inspection incentive `rew` (all relative
to the fine), the payoffs are \$\$\pi_O = -\beta N_C, \quad \pi_I =
\gamma N_C - 4 \alpha, \quad \pi_C = \beta N_O + (\beta - 1) N_I:\$\$ an
ordinary person loses \\\beta\\ to each criminal met, a criminal gains
\\\beta\\ from each ordinary person and \\\beta - 1\\ (the temptation
less the fine, 1) from each inspector, and an inspector pays the cost at
each encounter and is rewarded for each criminal met. The paper's
equation 3 prints \\\pi_I = \gamma N_C - \alpha\\, the cost charged
once; its text charges it at every encounter (\\r - c\\ with a criminal,
\\-c\\ otherwise), which sums to the form above, as equations 2 and 4
are sums of its encounters. `pay = "each"` (the default) charges the
cost at each of the four encounters, the form that reproduces the
paper's Fig. 3; `pay = "once"` uses the equation as printed, which does
not: with temptation 0.4 and incentive 1 on a lattice of 100 the three
strategies keep cycling at costs 0.70, 0.85 and 0.95 (about 0.5
ordinary, 0.2 criminals, 0.3 inspectors), where the figure has ordinary
people extinct from 0.765 and criminals alone from 0.925. Each site
starts as ordinary, criminal or inspector with the probabilities `x0`
(C, P, O). A step is `size^2` updates in random sequence: a random
player \\x\\ and a random neighbour \\y\\; when their strategies differ,
\\y\\ takes \\x\\'s with the Fermi probability \$\$q = 1 / (1 +
\exp((\pi_y - \pi_x) / K)),\$\$ \\K\\ the `noise` (the paper's 0.5).
Every uniform draw is the next of
[`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)
at `seed`, one stream for the whole grid, so a run is the same in every
language. The result adds the shares after each step and the final
lattices.

Use `"mixed"` for the phases of the well-mixed game (fast, a grid of
many cells), and `"perc"` for the paper's spatial game, whose cycles of
dominance and abrupt transitions exist only on the lattice. The lattice
is slow: `size^2` times `steps` updates per cell, and the paper relaxes
lattices of 200 to 1600 for up to 10^6 steps. Checked against its Fig. 3
(temptation 0.4, incentive 1, size 100, 2000 steps, the last 500
averaged): at cost 0.70 all three strategies coexist (ordinary about
0.1); at 0.85 ordinary people are extinct and criminals hold about 0.57
(the figure about 0.6); at 0.95 only criminals are left (the figure's
transition at 0.925). With temptation 0.2 and incentive 0.5 cost 0.585
leaves only inspectors and 0.63 only criminals, as in the figure; its
first-order transition at 0.5625 falls lower on a lattice of 100 (0.55
already ends with inspectors).

## Setting and notation

Strategies C, P, O (ordinary, criminal, inspector) with shares \\x_k\\;
grid points \\(T, g)\\; the symbols above.

## Algorithm

Mean field: `steps` discrete replicator steps at each grid point.
Lattice: the random sequential updates above, every uniform from the
package's generator at `seed`, then the shares after the last step.
\\O(\mathrm{steps}\\ n_T n_g)\\ or \\O(\mathrm{steps}\\ L^2 n_T n_g)\\.

## Assumptions

The payoffs above, relative to a fine of 1; the phases depend on the
update rule and the lattice, and the mean-field map has no spatial
structure. A simulation, not an estimate.

## References

Perc, M., Donnay, K. and Helbing, D. (2013). Understanding recurrent
crime as system-immanent collective behavior. *PLoS ONE*, 8(10), e76063.
[doi:10.1371/journal.pone.0076063](https://doi.org/10.1371/journal.pone.0076063)

## Examples

``` r
ph <- insphs(seq(0.1, 1.8, by = 0.3), seq(0.1, 1.1, by = 0.25),
             steps = 200)
round(ph$crime, 2)
#>      0.1 0.35  0.6 0.85  1.1
#> 0.1 0.00 0.00 0.00 0.00 0.00
#> 0.4 0.00 0.00 0.00 0.00 0.00
#> 0.7 0.00 0.01 0.02 0.03 0.04
#> 1   0.00 0.06 0.19 0.29 0.35
#> 1.3 0.03 0.25 0.52 0.64 0.69
#> 1.6 0.11 0.40 0.67 0.79 0.82
# the spatial game: one cell, a small lattice
sp <- insphs(0.4, 0.85, steps = 100, model = "perc", rew = 1,
             size = 40, seed = 1)
tail(sp$traj[, , 1], 3)
#>           crime coop     insp
#>  [99,] 0.573125    0 0.426875
#> [100,] 0.578125    0 0.421875
#> [101,] 0.581250    0 0.418750
try(insphs(0.4, 0.85, model = "perc", noise = 0))
#> Error : insphs: `noise` must be one number strictly between 0 and Inf.
```
