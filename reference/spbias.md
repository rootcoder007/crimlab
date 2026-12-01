# The spatial encoding of graph attention

Turns a matrix of hop distances between the nodes of a network (areas,
places, people) into the bias that Graphormer (Ying et al. 2021) adds to
the attention logits: a learnable value per distance, `b[d + 1]` (the
last for every larger distance), and `ub` for pairs that cannot reach
each other (distance `-1`). A bias inside the softmax keeps distant
nodes reachable but discouraged.

## Usage

``` r
spbias(d, b, ub = -10)
```

## Arguments

- d:

  The hop distances: a matrix of whole numbers from 0, `-1` for an
  unreachable pair.

- b:

  The bias table, indexed by distance from 0.

- ub:

  The bias of an unreachable pair: one number (default -10).

## Value

A list: `bias` (a matrix the shape of `d`) and `ub`.

## Details

With \\b = (b_0, \dots, b\_{K-1})\\ (`b[1]` is \\b_0\\), the result is
\$\$B\_{ij} = \begin{cases} u_b & d\_{ij} = -1 \\ b\_{\min(d\_{ij}, K -
1)} & d\_{ij} \ge 0, \end{cases}\$\$ a lookup: no parameter is learned
here (in a model the \\b_k\\ are trained with the network). In
Graphormer the attention of node \\i\\ to \\j\\ is
\\\mathrm{softmax}\_j(q_i^\top k_j / \sqrt{d_k} + B\_{ij})\\. Notation:
nodes \\i, j\\, \\d\_{ij}\\ the hop distance, \\K\\ the length of `b`,
\\u_b\\ = `ub`. Algorithm: one lookup per entry, \\O(n^2)\\.
Assumptions: none; the distances are taken as given (the table is a
learned quantity in a model, not estimated here).

## References

Ying, C., Cai, T., Luo, S., Zheng, S., Ke, G., He, D., Shen, Y. and Liu,
T.-Y. (2021). Do transformers really perform badly for graph
representation? *Advances in Neural Information Processing Systems*, 34,
28877-28888.
[doi:10.48550/arXiv.2106.05234](https://doi.org/10.48550/arXiv.2106.05234)

## See also

Other spatial epidemiology:
[`bayout()`](https://rootcoder007.github.io/crimlab/reference/bayout.md),
[`bufexp()`](https://rootcoder007.github.io/crimlab/reference/bufexp.md),
[`bym2sc()`](https://rootcoder007.github.io/crimlab/reference/bym2sc.md),
[`ecolrg()`](https://rootcoder007.github.io/crimlab/reference/ecolrg.md),
[`evfilt()`](https://rootcoder007.github.io/crimlab/reference/evfilt.md),
[`kerexp()`](https://rootcoder007.github.io/crimlab/reference/kerexp.md),
[`lerprc()`](https://rootcoder007.github.io/crimlab/reference/lerprc.md),
[`sfrail()`](https://rootcoder007.github.io/crimlab/reference/sfrail.md),
[`spsir()`](https://rootcoder007.github.io/crimlab/reference/spsir.md)

## Examples

``` r
d <- rbind(c(0, 1, 2), c(1, 0, -1), c(2, -1, 0))
spbias(d, b = c(1, 0.5, 0.25))
#> $bias
#>      [,1]  [,2]   [,3]
#> [1,] 1.00   0.5   0.25
#> [2,] 0.50   1.0 -10.00
#> [3,] 0.25 -10.0   1.00
#> 
#> $ub
#> [1] -10
#> 
```
