# Head-bang smoothing

Smooths values at points or areal units (rates by area centroid, say) by
Hansen's (1991) head-bang rule, which removes isolated peaks and troughs
while keeping edges between regions of different level. For each unit
`i` the rule takes its `nn` nearest neighbours and every pair `(j, k)`
of them whose angle at `i` is at least `ang` degrees, so that `i` lies
roughly between `j` and `k` (a triple); with `ntrip > 0` only the
`ntrip` triples whose ends are nearest (smallest
`|p_j - p_i| + |p_k - p_i|`) are kept. Each triple gives a low value
`min(v_j, v_k)` and a high value `max(v_j, v_k)`; the low screen is the
median of the lows, the high screen the median of the highs, and the new
value is the median of the low screen, `v_i` and the high screen, so
`v_i` moves only if it lies outside both. With weights `w` (populations
at risk, say) the screens are weighted medians, each end weighted by its
own unit's weight, after Mungiole, Pickle and Simonson (1999): the
smallest value whose cumulative weight reaches half the total. A unit
with no triple (on the outer edge of the points) keeps its value;
Hansen's extrapolated end triples are not formed. Each of `iter` passes
starts from the previous pass's values.

## Usage

``` r
hdbang(
  x,
  y = NULL,
  v,
  w = NULL,
  nn = 8,
  ang = 135,
  ntrip = 0,
  iter = 1,
  lonlat = FALSE,
  grid = NULL
)
```

## Arguments

- x, y:

  The points: `x` and `y` numeric vectors of equal length; or `x` a
  matrix or data frame with columns named `x` and `y` (or `X` and `Y`,
  as `sf::st_coordinates()` names them, or `lon` and `lat` with
  `lonlat = TRUE`) and `y` `NULL`; or `x` an sf or sfc object of POINT
  geometries, whose coordinate reference system must agree with
  `lonlat`. An unnamed two-column matrix is read as `x` then `y`; other
  columns are never taken by position. Vectors given separately (`x`,
  `y`, and `w` or `t` where a function takes them) are matched by name
  when every one is named and no name repeats, as elsewhere in the
  package; otherwise by position. No missing or infinite values.

- v:

  The values to smooth: finite numbers, one per point.

- w:

  `NULL` (the default: unweighted medians), or positive weights, one per
  point.

- nn:

  The number of nearest neighbours searched: from 2 to the number of
  points less 1 (default 8).

- ang:

  The smallest angle at `i` of a triple, in degrees, from 90 to 180 (135
  by convention). Default 135.

- ntrip:

  The most triples used per unit, nearest first; 0 for all (default 0).

- iter:

  The number of passes: a whole number from 0 (default 1).

- lonlat:

  `FALSE` (the default) when `x` and `y` are planar coordinates in one
  length unit; `TRUE` when they are longitude and latitude in degrees,
  which are then projected to metres by
  [`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
  about their own centre, and centres are returned in degrees. It is
  never guessed.

- grid:

  `NULL` (the default: no surface), or the interpolated head-bang of
  CrimeStat IV (Levine 2013, ch. 11, pp. 11.23-11.28): a list of
  arguments of
  [`kdsurf()`](https://rootcoder007.github.io/crimlab/reference/kdsurf.md)
  (`h`, `win`, `nx`, `ny`, `edge`) for a kernel surface of the smoothed
  values. The surface is \\\hat\lambda(u) = \sum_i \tilde v_i
  \phi\_{h_x}(u_x - x_i) \phi\_{h_y}(u_y - y_i)\\,
  [`kdsurf()`](https://rootcoder007.github.io/crimlab/reference/kdsurf.md)
  with the smoothed values \\\tilde v_i\\ as weights (which must then be
  from 0), as CrimeStat does with its normal kernel; its other kernels
  and adaptive bandwidths are not offered, and longitude and latitude
  are refused.

## Value

A numeric vector of smoothed values, one per point, in input order; with
`grid`, a list: `v` (that vector) and `surf` (the
[`kdsurf()`](https://rootcoder007.github.io/crimlab/reference/kdsurf.md)
result).

## Details

**Notation.** Points \\p_i \in \mathbb{R}^2\\, \\i = 1, \dots, n\\
(planar coordinates; with `lonlat = TRUE` the degrees projected to
metres as in
[`cgstat()`](https://rootcoder007.github.io/crimlab/reference/cgstat.md)),
values \\v_i\\ and optional weights \\w_i \> 0\\.

**Algorithm.** With \\N(i)\\ the `nn` nearest neighbours of unit \\i\\
(Euclidean, ties to the lower row number, as in
[`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md);
points that coincide with \\i\\ are left out of the triples) and
\\\theta\\ = `ang`, the triples are \$\$T_i = \Big\\(j, k) : j, k \in
N(i),\\ \frac{(p_j - p_i)^\top (p_k - p_i)}{\lVert p_j - p_i \rVert\\
\lVert p_k - p_i \rVert} \le \cos\theta + 10^{-12}\Big\\,\$\$ cut to the
`ntrip` of smallest \\\lVert p_j - p_i \rVert + \lVert p_k - p_i
\rVert\\ (ties in the order of the neighbours) when `ntrip > 0`. With
\\v^{(t)}\\ the values of pass \\t\\ (\\v^{(0)} = v\\), one pass sets,
for every \\i\\ with \\T_i \ne \emptyset\\, \$\$L_i =
\mathrm{med}\_{(j,k) \in T_i} \min(v_j, v_k), \quad H_i =
\mathrm{med}\_{(j,k) \in T_i} \max(v_j, v_k), \quad v^{(t+1)}\_i =
\mathrm{med}(L_i, v^{(t)}\_i, H_i),\$\$ all from \\v^{(t)}\\ (a
simultaneous, Jacobi-type update). The unweighted median of an even
number of values is the mean of the two middle ones; the weighted one is
the smallest value \\u\_{(q)}\\ with \\\sum\_{l \le q} w\_{(l)} \ge
\tfrac12 \sum_l w_l\\, each low or high value carrying the weight of the
unit it comes from, so equal weights need not give the unweighted
result. Since \\L_i \le H_i\\, a value inside \\\[L_i, H_i\]\\ is
unchanged. `iter = 0` returns `v`. The smoother is nonlinear and has no
variance or bias formula; it does not adjust for the differing precision
of rates from small areas except through `w`. Time \\O(n\\
\mathrm{nn}^2)\\ per pass.

**Assumptions and limits.** The rule assumes that a unit's neighbours on
either side of it estimate its level, so it keeps steps between regions
but flattens any feature narrower than a neighbour spacing, real or not.
The neighbours and triples are fixed by the locations alone and are
formed once, before the passes. Repeated passes need not converge to a
fixed point in a stated number of steps; `iter` is applied as given.
Missing or infinite `v`, non-positive `w`, fewer than 3 points and `nn`
outside 2 to \\n - 1\\ are refused.

## References

Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the
Analysis of Crime Incident Locations*, NCJ 242960 (program version
4.02), ch. 11. Ned Levine & Associates, Houston, and the National
Institute of Justice, Washington, DC.

Hansen, K. M. (1991). Head-banging: robust smoothing in the plane. *IEEE
Transactions on Geoscience and Remote Sensing*, 29(3), 369-378.
[doi:10.1109/36.79427](https://doi.org/10.1109/36.79427)

Mungiole, M., Pickle, L. W. and Simonson, K. H. (1999). Application of a
weighted head-banging algorithm to mortality data maps. *Statistics in
Medicine*, 18(23), 3201-3209.
[doi:10.1002/(SICI)1097-0258(19991215)18:23\<3201::AID-SIM310\>3.0.CO;2-U](https://doi.org/10.1002/%28SICI%291097-0258%2819991215%2918%3A23%3C3201%3A%3AAID-SIM310%3E3.0.CO%3B2-U)

## Examples

``` r
g <- expand.grid(x = 1:6, y = 1:6)
v <- rep(1, 36)
v[15] <- 50
hdbang(g, v = v)[15]
#> [1] 1
# interpolated to a grid
r <- hdbang(g, v = v, grid = list(h = 1, nx = 20))
plot(r$surf)
```
