# The criminal, citizen and inspector game

Replicator dynamics of a rock-paper-scissors game of three strategies
(criminals, citizens, inspectors), each beating the next with stake
\\a\\: \$\$\dot x_i = a\\ x_i (x\_{i+1} - x\_{i+2}),\$\$ indices taken
modulo 3. The centroid is the only interior rest point and `x1 x2 x3` is
conserved (Hofbauer and Sigmund 1998), so the shares circle the centroid
for ever and inspectors do not settle crime at a lower level. The cycle
(criminals beat citizens, citizens beat inspectors, inspectors beat
criminals) is the one that emerges on a lattice in the spatial
inspection game of Perc, Donnay and Helbing (2013), reviewed by
D'Orsogna and Perc (2015); there it arises from the payoffs and the
spatial structure, while here it is imposed on a population without
space. Integrated by fourth-order Runge-Kutta; the drift of the
invariant measures the integration error.

## Usage

``` r
inspg(a, x, steps = 1000, dt = 0.01)
```

## Arguments

- a:

  The stake: one finite number, not 0.

- x:

  The starting shares: three numbers from 0 summing to 1.

- steps:

  The Runge-Kutta steps: one whole number from 0, at most 1e7. Default
  `1000`.

- dt:

  The step size: one positive number. Default `0.01`.

## Value

A list: `traj`, the shares after each step (`steps + 1` rows); `inv`,
the invariant `x1 x2 x3` along the path; `drift`, its largest departure
from the start; `dvdt`, its exact derivative at the start (0); `field`,
the vector field at the start; `fixed`, the centroid.

## Setting and notation

Shares \\x = (x_1, x_2, x_3)\\ on the simplex, stake \\a\\, step
\\\Delta t\\ = `dt`, `steps` steps; the invariant \\V(x) = x_1 x_2
x_3\\.

## Algorithm

Classical fourth-order Runge-Kutta with fixed step \\\Delta t\\; `drift`
reports how far \\V\\ moved, the measure of the integration error.
\\O(\mathrm{steps})\\.

## Assumptions

An infinite well-mixed population with deterministic replicator
dynamics; it illustrates the cycle and does not model any population.

## References

D'Orsogna, M. R. and Perc, M. (2015). Statistical physics of crime: a
review. *Physics of Life Reviews*, 12, 1-21.
[doi:10.1016/j.plrev.2014.11.001](https://doi.org/10.1016/j.plrev.2014.11.001)

Hofbauer, J. and Sigmund, K. (1998). *Evolutionary Games and Population
Dynamics*. Cambridge University Press.
[doi:10.1017/CBO9781139173179](https://doi.org/10.1017/CBO9781139173179)

Perc, M., Donnay, K. and Helbing, D. (2013). Understanding recurrent
crime as system-immanent collective behavior. *PLoS ONE*, 8(10), e76063.
[doi:10.1371/journal.pone.0076063](https://doi.org/10.1371/journal.pone.0076063)

## Examples

``` r
g <- inspg(1, c(0.5, 0.3, 0.2), steps = 200)
g$drift
#> [1] 3.334832e-14
```
