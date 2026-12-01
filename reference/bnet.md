# Exact inference in a small discrete Bayesian network

Gives the marginal distribution of every node of a discrete Bayesian
network, before or after evidence on some nodes, and the probability of
that evidence, by exact enumeration of the joint distribution: the
computation that software such as HUGIN or gRain performs, for networks
small enough to tabulate (Dawid and Mortera 2020, sec. 8.3).

## Usage

``` r
bnet(cpt, ev = NULL)
```

## Arguments

- cpt:

  A named list, one element per node, named by the node. A node without
  parents: a numeric vector of its state probabilities named by its
  states. A node with parents: a numeric array (or matrix) whose first
  dimension is the node's states and whose further dimensions are its
  parents', with named `dimnames`: the names of the dimensions are the
  node then its parents, the names within each dimension the states. A
  parent's states must be those of its own table (any order).

- ev:

  `NULL` (no evidence), or evidence: a named list or named character
  vector from node to observed state.

## Value

A list of class `bnet` (plot method: the marginals as bars,
[`plot.bnet()`](https://rootcoder007.github.io/crimlab/reference/frplot.md)):

- marg:

  A named list, one named numeric vector per node: its distribution
  given the evidence (the prior marginal without evidence).

- pev:

  \\P(E)\\, the probability of the evidence (1 without evidence).

## Details

Errors: tables that are not probabilities or do not sum to 1 over the
node's states (to within 1e-9) for each parent configuration; a parent
that is not a node; parent states that differ from the parent's own; a
directed cycle; evidence naming an unknown node or state; evidence of
probability 0; a joint table above 1e6 cells.

## Setting and notation

Discrete variables \\X_1, \dots, X_V\\ (the nodes) on a directed acyclic
graph; \\\mathrm{pa}(v)\\ are the parents of \\v\\. Each node carries a
conditional probability table \\P(X_v = x \mid X\_{\mathrm{pa}(v)} =
z)\\, a table of prior probabilities for a node without parents. The
joint distribution is the product (the factorisation that defines the
network) \$\$P(x_1, \dots, x_V) = \prod\_{v=1}^{V} P(x_v \mid
x\_{\mathrm{pa}(v)}).\$\$ Evidence \\E\\ fixes some nodes at observed
states ("hard" evidence).

## Computation

\$\$P(E) = \sum\_{x \in E} P(x), \quad P(X_v = s \mid E) =
\frac{\sum\_{x \in E, x_v = s} P(x)}{P(E)},\$\$ summing over every
configuration of the joint table: exact, with cost proportional to the
product of the numbers of states, so networks whose joint table exceeds
\\10^6\\ cells are refused (junction-tree propagation, which handles
large sparse networks, is not implemented). A likelihood ratio for
evidence \\E\\ between two states \\a, b\\ of a node \\h\\ is \\P(E \mid
h = a) / P(E \mid h = b)\\: run `bnet()` with \\h\\ fixed at each state
and divide the two `pev`, or, as Dawid and Mortera do, put a uniform
prior on \\h\\ and take the posterior odds.

## Algorithm

The tables are checked (probabilities from 0 summing to 1 within
\\10^{-9}\\ over the node's states for each parent configuration;
parents' states matched by name; no directed cycle). Every configuration
of the \\\prod_v K_v\\ cells (\\K_v\\ the states of node \\v\\) is
listed, its probability formed as the product of one entry of each
table, the configurations inconsistent with the evidence set aside, and
the sums above taken. Cost \\O(V \prod_v K_v)\\ in time and memory; no
approximation.

## Assumptions

The graph and its tables are the model: each node independent of its
non-descendants given its parents. The answers are exact for that model;
whether the tables (the witness's accuracy, the frequency of a trait)
are right for the case is outside the computation. Evidence of
probability 0 under the model is refused rather than conditioned on.

## Worked example

Hit-and-run cab (Tables 8.1-8.6): prior P(cab blue) 0.38, witness right
80 percent for white and 70 percent for blue cabs: P(witness says blue)
= 0.39 and P(blue \| says blue) = 0.6821; with the paint flake (right 90
percent) also blue, 0.9508; with the fleet node, P(WHITE fleet \| both)
= 0.645; with a uniform prior on the cab colour, P(says blue) = 0.45 and
P(blue \| says blue) = 0.78 (the likelihood ratio 0.7 / 0.2 = 3.5).

## What is not done

Soft (likelihood) evidence, continuous nodes, object-oriented networks,
learning tables from data, and decision or utility nodes are not
provided.

## References

Dawid, A. P. and Mortera, J. (2020). Bayesian networks in forensic
science. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.),
*Handbook of Forensic Statistics*, 165-197. Chapman and Hall/CRC, Boca
Raton. Section 8.3.
[doi:10.1201/9780367527709-8](https://doi.org/10.1201/9780367527709-8)

Lauritzen, S. L. and Spiegelhalter, D. J. (1988). Local computations
with probabilities on graphical structures and their application to
expert systems. *Journal of the Royal Statistical Society, Series B*,
50(2), 157-194.
[doi:10.1111/j.2517-6161.1988.tb01721.x](https://doi.org/10.1111/j.2517-6161.1988.tb01721.x)

## See also

[`lrpost()`](https://rootcoder007.github.io/crimlab/reference/lrpost.md),
[`pedlr()`](https://rootcoder007.github.io/crimlab/reference/pedlr.md)

## Examples

``` r
st <- c("white", "blue")
cab <- c(white = 0.62, blue = 0.38)
wit <- array(c(0.8, 0.2, 0.3, 0.7), c(2, 2),
             list(witness = st, cab = st))
bnet(list(cab = cab, witness = wit), ev = c(witness = "blue"))
#> $marg
#> $marg$cab
#>     white      blue 
#> 0.3179487 0.6820513 
#> 
#> $marg$witness
#> white  blue 
#>     0     1 
#> 
#> 
#> $pev
#> [1] 0.39
#> 
```
