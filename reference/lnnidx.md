# Linear nearest-neighbour index along a street network

Whether incidents along streets (thefts along a highway, robberies on a
corridor) lie closer together than points spread at random along the
same streets: the linear nearest-neighbour index of CrimeStat IV, with
distances along the network (shortest paths between the incidents
snapped to the lines) or Manhattan distances (the indirect distances
CrimeStat uses).

## Usage

``` r
lnnidx(x, y = NULL, seg = NULL, len = NULL, dist = "network")

# S3 method for class 'lnnidx'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- x, y:

  The incidents: `x` and `y` vectors, or a two-column matrix in `x` with
  `y = NULL`; at least 3.

- seg:

  `NULL` (the default) or the lines, in the forms of
  [`snapln()`](https://rootcoder007.github.io/crimlab/reference/snapln.md):
  a data frame with columns `x`, `y`, `id` (one row per vertex in order
  along each line), or a list of two-column vertex matrices. Needed for
  network distances.

- len:

  `NULL` (the default) for the length of `seg`, or the network length
  \\L\\ (it overrides the length of `seg`).

- dist:

  `"network"` or `"manhattan"`. Default `"network"`.

- ...:

  Passed on to
  [`ptmap()`](https://rootcoder007.github.io/crimlab/reference/ptmap.md).

- main, col, pal:

  The title, colours and palette, as for
  [plotm](https://rootcoder007.github.io/crimlab/reference/plotm.md).
  `NULL`, the defaults, give the default title, colours from `pal` and
  the session palette.

## Value

A list of class `lnnidx`: `stat`, a named vector (`n`, `mean`, `min`,
`max`, `exp`, `index`, `sd`, `se`, `t`, `df`, `pclu`, `ptwo`, `len`);
`nnd` and `nn` (each incident's nearest-neighbour distance and
neighbour, 1-based); `snap` (0 for Manhattan); `dist`; and `x`, `y` and
`seg` (the lines as a data frame of vertices `x`, `y` and line `id`;
absent without lines), for the plot.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html): what
[`ptmap()`](https://rootcoder007.github.io/crimlab/reference/ptmap.md)
returns, invisibly.

## Setting and notation

Incidents \\i = 1, \dots, N\\; \\L\\ the total length of the street
network (the sum of the segment lengths of `seg`, or `len`); \\d_i =
\min\_{j \ne i} d(i, j)\\ the distance from incident \\i\\ to its
nearest neighbour, along the network (`dist = "network"`) or as
\\\|x_i - x_j\| + \|y_i - y_j\|\\ (`dist = "manhattan"`). Then \$\$\bar
d = \frac{1}{N}\sum_i d_i, \qquad E\_{ran} = 0.5 \frac{L}{N - 1}, \qquad
LNNI = \frac{\bar d}{E\_{ran}}\$\$ (Levine 2013, eq. 6.11-6.12, after
Hammond and McCullagh 1978). An index below 1 means incidents closer
together than at random along the network; above 1, more spread out.

## Inference

CrimeStat's approximate test: with the sample standard deviation \\s =
\sqrt{\sum_i (d_i - \bar d)^2 / (N - 1)}\\ and \\SE = s / \sqrt N\\,
\$\$t = \frac{\bar d - E\_{ran}}{SE},\$\$ referred to Student's t with
\\N - 1\\ degrees of freedom: `pclu` is the lower tail \\P(T \le t)\\
(clustering) and `ptwo` twice the smaller tail. It is approximate: the
nearest-neighbour distances are not independent, and \\E\_{ran}\\ is the
expectation for points uniform along one line of length \\L\\, not along
a branching network; a Monte Carlo test (points placed uniformly along
the lines) is not done here.

## Algorithm

Each incident is snapped to the nearest point of the nearest segment
(perpendicular projection, clamped to the segment; of equally near
segments, the first); `snap` is that distance. Lines join where vertices
have equal coordinates. The network is the graph of vertices and snapped
incidents with the segment pieces as edges, and \\d_i\\ is found by
Dijkstra's algorithm from each incident, stopping at the first other
incident reached: \\O(N (V + E) \log V)\\. Manhattan distances are
\\O(N^2)\\.

## Assumptions and failure cases

Planar coordinates (project longitude and latitude first). Incidents far
from every line are still snapped: check `snap`. An incident that
reaches no other incident along the lines is refused. Incidents at the
same place have distance 0. Lines crossing without a shared vertex do
not join (as at a bridge).

## References

Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the
Analysis of Crime Incident Locations*, NCJ 242960 (program version
4.02), ch. 6, pp. 6.13-6.21. Ned Levine & Associates, Houston, and the
National Institute of Justice, Washington, DC.

Hammond, R. and McCullagh, P. S. (1978). *Quantitative Techniques in
Geography: An Introduction*, 2nd ed., p. 279. Clarendon Press, Oxford.

Dijkstra, E. W. (1(1)959). A note on two problems in connexion with
graphs. *Numerische Mathematik*, 1, 269-271.
[doi:10.1007/BF01386390](https://doi.org/10.1007/BF01386390)

## See also

[`nnidx()`](https://rootcoder007.github.io/crimlab/reference/nnidx.md)
(areal index),
[`snapln()`](https://rootcoder007.github.io/crimlab/reference/snapln.md)

## Examples

``` r
rd <- list(a = cbind(c(0, 10), c(0, 0)), b = cbind(c(10, 10), c(0, 6)))
set.seed(1)
p <- cbind(c(runif(12, 2, 3), 10.1 + rnorm(4, 0, 0.1)),
           c(rnorm(12, 0, 0.1), runif(4, 1, 5)))
r <- lnnidx(p, seg = rd)
r$stat[c("mean", "exp", "index", "t", "pclu")]
#>        mean         exp       index           t        pclu 
#>  0.23527627  0.53333333  0.44114301 -2.42927749  0.01408186 
plot(r)
```
