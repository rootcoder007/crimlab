# Communities by the Louvain method

Groups nodes to raise the modularity (see
[`ntmod()`](https://rootcoder007.github.io/crimlab/reference/ntmod.md))
of the undirected, weighted graph (Blondel et al. 2008). Each level
visits the nodes in node order when `seed` is `NULL`, or in a random
order drawn from `seed` (one stream for the whole run), and moves each
to the neighbouring community with the largest gain in modularity, the
first met among equal gains, when that gain beats staying by more than
1e-12 of the node's strength; passes repeat until none moves a node. The
communities then become the nodes of the next level, and a level that
moves nothing ends the run. The result is the same on every platform for
the same input and seed.

## Usage

``` r
ntlvn(from, to, w = NULL, nodes = NULL, res = 1, seed = NULL)
```

## Arguments

- from, to:

  Labels of the two ends of each edge: vectors of the same length (zero
  when `nodes` gives every node) with no missing values.

- w:

  `NULL`, or one positive weight per edge (a tie's strength, such as the
  number of co-offences).

- nodes:

  `NULL`, or every node's label once: the node order of the results and
  the way to include isolated nodes.

- res:

  The resolution: one positive number; above 1 favours smaller
  communities. Default 1.

- seed:

  `NULL` for node order, or one whole number from 0.

## Value

A list: `memb`, a data frame with `node` and `comm` (communities
numbered 1, 2, ... in the order of their first node); `q`, its
modularity; `levels`, the levels that moved a node.

## Details

The method is a heuristic: different orders reach different local optima
(on Zachary's karate club, modularity from about 0.39 to the optimum
0.4198), so run several seeds and keep the best. Graph rules as in
[`ntdeg()`](https://rootcoder007.github.io/crimlab/reference/ntdeg.md);
isolated nodes stay alone.

**Objective.** On the undirected weighted graph with merged weights
\\w\_{uv}\\, strengths \\k_u = \sum_v w\_{uv}\\ and \\2m = \sum_u k_u\\,
the modularity of a partition at resolution \\\gamma\\ is that of
[`ntmod()`](https://rootcoder007.github.io/crimlab/reference/ntmod.md).

**Local moving.** At a level whose nodes (the original nodes, or the
communities of the level before, with the weight inside a community kept
as a loop) start in communities of their own, node \\i\\ is taken out of
its community \\C_i\\, and the score of joining community \\c\\ is
\$\$g_c = k\_{i,c} - \gamma\\\frac{\Sigma_c\\ k_i}{2m},\$\$ \\k\_{i,c}\\
the weight from \\i\\ to the nodes of \\c\\ (its loop excluded) and
\\\Sigma_c\\ the summed strength of \\c\\ without \\i\\; \\g_c\\ is
\\m\\ times the change in modularity of moving \\i\\ from alone into
\\c\\. The node goes to the neighbouring community of largest \\g_c\\
provided it exceeds \\g\_{C_i}\\ by more than \\10^{-12} k_i\\; among
equal scores the first met along the node's ties wins. Passes over the
nodes, in node order or in a random permutation drawn anew at each level
from `seed`, repeat until a pass moves nothing (at most 1000 passes). A
level that moves nothing ends the run; otherwise its communities,
renumbered by first node, become the nodes of the next. `q` is the
modularity of the final partition by
[`ntmod()`](https://rootcoder007.github.io/crimlab/reference/ntmod.md).

**Properties.** Each accepted move raises the modularity, so the run
ends; the partition is a local optimum for moves of the last level's
nodes, not a global one (maximising modularity is NP-hard), and single
original nodes may still gain by moving. No refinement step (as in the
Leiden method) is made, so a community may be internally disconnected. A
level costs \\O(\|E\|)\\ per pass. `igraph::cluster_louvain()` makes the
same kind of moves with its own order and tie rules, so its partitions
can differ from these. Notation as above. Assumption: modularity
measures community structure only against its null of a random graph
with the same strengths; communities are descriptions, not groups that
exist.

## References

Blondel, V. D., Guillaume, J.-L., Lambiotte, R. and Lefebvre, E. (2008).
Fast unfolding of communities in large networks. *Journal of Statistical
Mechanics: Theory and Experiment*, 2008(10), P10008.
[doi:10.1088/1742-5468/2008/10/P10008](https://doi.org/10.1088/1742-5468/2008/10/P10008)

## Examples

``` r
e <- c(1, 1, 2, 4, 4, 5, 3)
f <- c(2, 3, 3, 5, 6, 6, 4)
ntlvn(e, f)
#> $memb
#>   node comm
#> 1    1    1
#> 2    2    1
#> 3    3    1
#> 4    4    2
#> 5    5    2
#> 6    6    2
#> 
#> $q
#> [1] 0.3571429
#> 
#> $levels
#> [1] 1
#> 
```
