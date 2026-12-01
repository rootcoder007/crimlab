# Colliders of a directed acyclic graph

`dagcol()` lists the colliders of a causal graph: every pair of causes
`a -> c <- b` of a common effect `c`. Conditioning on a collider (or on
a consequence of it), as a study of arrestees or of convicted people
does, opens a path between its causes and makes them associated when
they are not (Hernan and Robins 2020, ch. 8; see
[`colarr()`](https://rootcoder007.github.io/crimlab/reference/colarr.md)).
A collider whose causes are not adjacent is unshielded, a v-structure:
the v-structures and the skeleton of a graph are what the data can tell
apart (Verma and Pearl 1990).

## Usage

``` r
dagcol(
  from,
  to,
  triple = NULL,
  x = NULL,
  y = NULL,
  adj = NULL,
  find = FALSE,
  maxk = 4
)

# S3 method for class 'dagcol'
print(x, ...)
```

## Arguments

- from, to:

  The labels of the cause and the effect of each edge: vectors of the
  same length (at least one edge) with no missing values.

- triple:

  `NULL` or three labels of nodes, `a`, `c` and `b`: whether
  `a -> c <- b` is a collider of the graph, and whether it is shielded.

- x:

  `NULL`, or the exposure: a label of a node (for
  [`print()`](https://rdrr.io/r/base/print.html), a `dagcol` result).
  With `x`, `y` and `adj` all `NULL` and `find = FALSE`, the defaults,
  no back-door check is made.

- y:

  `NULL`, or the outcome: a label of a node.

- adj:

  `NULL`, or the adjustment set to check: labels of nodes other than `x`
  and `y` (`character(0)` for the empty set). With `NULL` no set is
  checked (`find = TRUE` is then needed).

- find:

  `TRUE` to list the minimal valid adjustment sets. Default `FALSE`.

- maxk:

  The largest set tried by `find`: a whole number from 0 to 10. Default
  `4`.

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html).

## Value

An object of class `dagcol`, a list: `col`, a data frame with one row
per collider (`a`, `c`, `b` and `shielded`, whether `a` and `b` are
adjacent); `nodes`, the labels in order; `nedge`, the edges once repeats
are merged; and `query`, `NULL` or for `triple` the logical values
`collider` and `shielded`. With `x`, `y` and `adj` also `valid`, `open`
and `desc`; with `find`, `sets`, a list of label vectors.

## Details

The graph is given by its edges, as the network functions take them
([`ntdeg()`](https://rootcoder007.github.io/crimlab/reference/ntdeg.md)):
`from[k] -> to[k]`. Repeated edges count once. The nodes are numbered in
order of first appearance, each edge's `from` and then its `to`, and the
colliders listed by `c` in that order and, within it, by the pair of
causes in that order. The compiled kernel refuses a graph with a cycle
(Kahn's algorithm), a self-loop included.

## Setting and notation

A directed graph \\G = (V, E)\\ on the nodes \\V\\ of the edges, assumed
acyclic; \\\mathrm{pa}(v)\\ and \\\mathrm{de}(v)\\ the parents and
descendants of \\v\\. In symbols, \\(a, c, b)\\ with \\a \ne b\\ is a
collider when \\a \to c\\ and \\b \to c\\ are edges; it is shielded when
\\a \to b\\ or \\b \to a\\ is an edge too. Each unordered pair of causes
is listed once.

The list is a property of the graph given, which is an assumption about
causes; the data do not check it.

Errors: `from` and `to` not labels of one length with at least one edge,
or with missing values; a cycle or a self-loop; `triple` not three
labels of nodes of the graph; `x` and `y` not two different nodes; `adj`
not nodes other than `x` and `y`; neither `adj` nor `find = TRUE` with
`x` and `y`; `find` not `TRUE` or `FALSE`; `maxk` not a whole number
from 0 to 10; more than 10000 back-door paths, or more than 100000
candidate sets.

## Algorithm

The edges are de-duplicated, the nodes numbered, acyclicity checked by
Kahn's algorithm (\\O(\|V\| + \|E\|)\\), and for every node its parents'
pairs listed, \\O(\sum_c \|\mathrm{pa}(c)\|^2)\\, each checked for an
edge between the two. The back-door part is set out below.

## The back-door criterion

With `x` and `y`, the function asks whether adjusting for the set \\Z\\
= `adj` identifies the effect of `x` on `y`. By the back-door criterion
(Pearl 2009), \\Z\\ is valid when no member of \\Z\\ is a descendant of
\\x\\ and \\Z\\ blocks every back-door path, every path between \\x\\
and \\y\\ whose first edge points into \\x\\; then \$\$P(y \mid do(x)) =
\sum_z P(y \mid x, z) P(z).\$\$ A path is blocked by \\Z\\ when one of
its inner nodes is a non-collider on the path (not \\a \to v \leftarrow
b\\) that is in \\Z\\, or a collider on the path that is not in \\Z\\
and has no descendant in \\Z\\ (d-separation; Pearl 2009). The paths are
enumerated: every simple path from \\x\\ that starts along an edge into
\\x\\ and ends at \\y\\, by depth-first search over the neighbours of
each node in the order of `nodes`; the work grows with the number of
paths, so graphs with more than 10000 back-door paths are refused.
`valid` is the verdict, `open` the paths left open, written with arrows
(`"Z <- R -> Y"`), and `desc` the members of \\Z\\ that descend from
\\x\\.

With `find = TRUE`, the sets of at most `maxk` nodes that are neither
\\x\\, \\y\\ nor descendants of \\x\\ are tried by size and, within a
size, in the order of
[`utils::combn()`](https://rdrr.io/r/utils/combn.html) on `nodes`;
`sets` lists the valid ones that contain no smaller valid set (the
minimal valid sets up to that size; the empty set when there is no
back-door path). A set of more than `maxk` nodes is never tried, so an
empty `sets` says only that no valid set of that size exists.

The criterion is one sufficient condition: an effect may be identified
by other means (the front-door criterion, instruments, the general
adjustment criterion) when no back-door set exists, and nothing here
asks about those. The verdict concerns the graph as given.

Barocas, Hardt and Narayanan (2023, ch. 5, Figure 5.8) give the graph of
gender A, department Z, state of residence R and admission Y: Z is a
collider of A and R, and conditioning on it opens the path
`A -> Z <- R -> Y`.

## References

Pearl, J. (2009). *Causality: Models, Reasoning, and Inference* (2nd
ed.). Cambridge: Cambridge University Press.
[doi:10.1017/CBO9780511803161](https://doi.org/10.1017/CBO9780511803161)

Verma, T. and Pearl, J. (1990). Equivalence and synthesis of causal
models. *Proceedings of the Sixth Conference on Uncertainty in
Artificial Intelligence*, 255-270. Reprinted in *Probabilistic and
Causal Inference: The Works of Judea Pearl* (2022), 221-236.
[doi:10.1145/3501714.3501732](https://doi.org/10.1145/3501714.3501732)

Hernan, M. A. and Robins, J. M. (2020). *Causal Inference: What If*.
Boca Raton: Chapman and Hall/CRC. <https://miguelhernan.org/whatifbook>

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`colarr()`](https://rootcoder007.github.io/crimlab/reference/colarr.md)
for the bias of conditioning on a collider.

## Examples

``` r
# offending and mental illness both raise the chance of arrest; a study
# of arrestees conditions on the collider "arrest"
g <- dagcol(c("offend", "mental", "policing", "arrest"),
            c("arrest", "arrest", "arrest", "record"))
g
#> dagcol: 3 colliders among 5 nodes, 3 unshielded (v-structures)
#>       a      c        b shielded
#>  offend arrest   mental    FALSE
#>  offend arrest policing    FALSE
#>  mental arrest policing    FALSE
dagcol(c("a", "b", "a"), c("c", "c", "b"), triple = c("a", "c", "b"))$query
#> collider shielded 
#>     TRUE     TRUE 
# the effect of Z on Y with A -> Z, A -> Y, R -> Z, R -> Y
g <- dagcol(c("A", "A", "Z", "R", "R"), c("Z", "Y", "Y", "Z", "Y"),
            x = "Z", y = "Y", adj = "A", find = TRUE)
g$open
#> [1] "Z <- R -> Y"
g$sets
#> [[1]]
#> [1] "A" "R"
#> 
```
