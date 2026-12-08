# Recourse for a linear or points score

For each person a linear (or points) risk score flags, the least costly
change of the features they can act on that brings the score down to the
cut, within bounds and, for points scales, in whole steps (actionable
recourse, Ustun, Spangher and Liu 2019); and, by group, the share of
flagged people for whom no such change exists.

## Usage

``` r
rcours(
  x,
  w,
  b = 0,
  t = 0,
  act = NULL,
  lo = NULL,
  hi = NULL,
  step = NULL,
  cost = NULL,
  grp = NULL,
  maxcomb = 1e+06
)
```

## Arguments

- x:

  The features: a numeric vector (one person), matrix or data frame (one
  row per person).

- w:

  The score's weights: one per column of `x` (matched by name when both
  are named).

- b:

  The score's constant. Default 0.

- t:

  The cut: a person is flagged when the score is above it. Default 0.

- act:

  `NULL` (all features actionable), or the actionable features: names,
  positions or one logical per feature.

- lo, hi:

  `NULL` (no bound), or one bound per feature (`-Inf`, `Inf` for none).

- step:

  `NULL` (all continuous), or one step per feature (0 for continuous).

- cost:

  `NULL` (1 each), or one cost per unit per feature, from 0.

- grp:

  `NULL`, or group labels for the summary.

- maxcomb:

  The most step combinations enumerated for one person. Default `1e6`.

## Value

An object of class `rcours`, a list: `tab`, one row per person: `group`,
`score`, `flag`, `feasible`, `cost`, `new` (the score after the change);
`delta`, the changes (people by features); `sum`, by group (`"all"`
first): `n`, `nflag`, `ninf` (flagged without recourse), `shinf` (their
share of the flagged), `cost` (mean over flagged people with recourse).

## Setting and notation

People \\i = 1, \dots, n\\ with features \\x_i \in \mathbb{R}^p\\ (rows
of `x`); the score \\s(x) = b + w'x\\ flags \\i\\ when \\s(x_i) \> t\\.
\\A\\ is the set of actionable features (`act`), \\\[l_j, u_j\]\\ their
bounds (`lo`, `hi`), \\h_j \ge 0\\ their steps (`step`; 0 for a
continuous feature) and \\c_j \ge 0\\ the cost of one unit of change
(`cost`).

## Estimand

For a flagged person, the recourse problem \$\$\begin{aligned}
&\min\_{\Delta} \sum\_{j \in A} c_j \|\Delta_j\| \quad \text{s.t.} \quad
b + w'(x_i + \Delta) \le t,\\ l_j \le x\_{ij} + \Delta_j \le u_j, \\
&\Delta_j \in h_j \mathbb{Z} \\ (h_j \> 0),\\ \Delta_j = 0\\ (j \notin
A). \end{aligned}\$\$ Reaching the cut exactly counts as not flagged.
Its optimal cost is `cost`; `feasible` is `FALSE` when no \\\Delta\\
satisfies the constraints (`cost` `Inf`).

## Algorithm

A change against the direction of \\-\mathrm{sign}(w_j)\\ raises both
score and cost, so each feature moves one way only, by at most its room
to the bound \\r_j\\ (\\x\_{ij} - l_j\\ when \\w_j \> 0\\, \\u_j -
x\_{ij}\\ when \\w_j \< 0\\). With continuous features only, the problem
is a fractional knapsack: with the needed reduction \\g = s(x_i) - t\\,
features are used in order of \\c_j / \|w_j\|\\, each up to its room,
until \\g\\ is covered: exact (the linear programme has one constraint
besides the boxes). With stepped features, every count of steps \\k_j
\in \\0, \dots, \min(\lfloor r_j / h_j \rfloor, \lceil g / (\|w_j\| h_j)
\rceil)\\\\ is enumerated and the rest covered by the continuous
features as above: exact, at a cost of the product of the counts per
person (refused above `maxcomb`).

## What is not done

Features are treated as independent: a change in one does not move
another (no causal model), and every actionable change is assumed
feasible for the person. Costs are linear in units; percentile-shift
costs are not implemented. A recourse is a property of the score, not a
claim that the person's risk changes.

## Edge cases

People not flagged have cost 0. A feature with \\w_j = 0\\, a cost of 0,
or a person outside a bound (no room that way) are handled as the
formulas say. Missing values in `x` are refused.

## References

Ustun, B., Spangher, A. and Liu, Y. (2019). Actionable recourse in
linear classification. *Proceedings of the Conference on Fairness,
Accountability, and Transparency*, 10-19.
[doi:10.1145/3287560.3287566](https://doi.org/10.1145/3287560.3287566)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
for a fitted linear score.

## Examples

``` r
x <- rbind(c(prior = 4, prog = 0), c(prior = 1, prog = 0),
           c(prior = 6, prog = 0))
rcours(x, c(prior = 0.3, prog = -0.8), b = -1, act = "prog",
       hi = c(Inf, 2), grp = c("a", "a", "b"))
#> rcours: 3 people, 2 flagged, 0 without recourse
#>  group n nflag ninf shinf  cost
#>    all 3     2    0     0 0.625
#>      a 2     1    0     0 0.250
#>      b 1     1    0     0 1.000
```
