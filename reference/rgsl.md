# Single-linkage clusters of image regions ("cluster elements")

Groups the regions of a binary shoeprint image by single-linkage
clustering and cuts the tree at its largest distance gap, as Wiesner,
Kaplan-Damary, Eltzner and Huckemann (2020, sec. 17.7.2) propose for
patterned elements that break into many small regions (a dotted square,
a checkerboard: figure 17.5); the convex hull of each cluster is then
the candidate element. The plot shows the sorted merge heights with the
cut, and the image coloured by cluster.

## Usage

``` r
rgsl(x, h = NULL)

# S3 method for class 'rgsl'
print(x, ...)

# S3 method for class 'rgsl'
plot(x, ...)
```

## Arguments

- x:

  A
  [`cclab()`](https://rootcoder007.github.io/crimlab/reference/cclab.md)
  result, or a binary image (then labelled with 8-adjacency).

- h:

  `NULL` for the largest-gap cut, or a cut height in pixels.

- ...:

  Ignored (print) or passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html)
  (plot).

## Value

An object of class `"rgsl"`: `memb` (cluster of each region), `mst`
(data frame `from`, `to`, `dist`), `h` (the cut used), `clus` (data
frame per cluster: `id`, `nreg`, and the
[`cclab()`](https://rootcoder007.github.io/crimlab/reference/cclab.md)
statistics of the union of its regions, `hull` its convex hull area),
`lab`.

## Setting and notation

Regions \\R_1, \dots, R_K\\
([`cclab()`](https://rootcoder007.github.io/crimlab/reference/cclab.md));
their distance \\d(R_a, R_b) = \min\_{p \in R_a, q \in R_b} \lVert p -
q\rVert\\ over pixel centres. Single linkage merges at the lengths
\\e\_{(1)} \le \dots \le e\_{(K-1)}\\ of the edges of a minimum spanning
tree. With the cut \\h^\*\\, two regions share a cluster when a chain of
tree edges shorter than \\h^\*\\ joins them. By default \$\$h^\* =
\frac{e\_{(j)} + e\_{(j+1)}}{2}, \quad j = \arg\max_j (e\_{(j+1)} -
e\_{(j)}),\$\$ the middle of the largest gap (the first on ties); with
fewer than three regions there is no gap and every region stays alone
unless `h` is given.

## Algorithm

Boundary pixels of each region (those with a 4-neighbour outside it),
all pairwise distances between boundaries, Prim's algorithm on the \\K
\times K\\ distances, union-find for the clusters: \\O(B^2 + K^2)\\ for
\\B\\ boundary pixels in all. The cost is quadratic in the boundary
pixels; for large images with many regions crop to the area of interest
first.

## Assumptions and limits

"Largest gap" is a heuristic: the chapter proposes truncating where the
tree has a gap "with none or very few nodes"; a sole with several
spacings of elements has several gaps, and the largest may separate sole
areas rather than patterns. Set `h` from the known spacing when there is
one. Clusters are candidates for an examiner to accept.

## References

Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020).
Shoeprints: the path from practice to science. In Banks, D., Kafadar,
K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, 391-410. Chapman and Hall/CRC, Boca Raton. Section 17.7.2.
[doi:10.1201/9780367527709-17](https://doi.org/10.1201/9780367527709-17)

Gower, J. C. and Ross, G. J. S. (1969). Minimum spanning trees and
single linkage cluster analysis. *Journal of the Royal Statistical
Society, Series C*, 18(1), 54-64.
[doi:10.2307/2346439](https://doi.org/10.2307/2346439)

## See also

[`cclab()`](https://rootcoder007.github.io/crimlab/reference/cclab.md),
[`shacc()`](https://rootcoder007.github.io/crimlab/reference/shacc.md)

## Examples

``` r
b <- matrix(FALSE, 30, 40)
for (i in seq(3, 11, 4)) for (j in seq(3, 11, 4)) b[i, j] <- TRUE
b[20:26, 25:35] <- TRUE
g <- rgsl(b)
g
#> 10 regions in 2 single-linkage clusters, cut at 10.3217 px
#>   id nreg area hull  solid
#> 1  1    9    9   81 0.1111
plot(g)
```
