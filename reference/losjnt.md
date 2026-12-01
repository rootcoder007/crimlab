# Joint space of individuals and objects from line-of-sight ratings

The empirical analysis of Rabinowitz (1976, pp. 364-371) for any
ratings: the objects' configuration from the line-of-sight order and
nonmetric scaling (his Figure 7), the individuals placed in it by
external unfolding (Figure 8), the regions of a vote with boundaries
parallel to the bisectors placed for the most correct predictions
(Figures 9-12), and the mean positions of groups with the correlation of
their mean ratings and distances (Table 4, Figure 13). Computed in the
C++ core.

## Usage

``` r
losjnt(
  R,
  C = NULL,
  X = NULL,
  vote = NULL,
  grp = NULL,
  ndim = 2,
  expo = 3,
  rev = TRUE
)
```

## Arguments

- R:

  An \\n \times q\\ matrix of ratings, individuals in rows, `NA` for a
  missing rating.

- C:

  `NULL` (the default) to find it as in Details, or the object
  configuration (\\q\\ by `ndim`).

- X:

  `NULL` (the default) to find them as in Details, or the ideal points
  (\\n\\ by `ndim`).

- vote:

  `NULL` (the default) for no regions of a vote, or each individual's
  vote: a column of `R`, `NA` for none.

- grp:

  `NULL` (the default) for no groups, or a group per individual (factor,
  or integers from 1), `NA` for none.

- ndim:

  The dimensionality. Default `2`.

- expo, rev:

  Passed to
  [`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)
  (`rev = TRUE`: high ratings are favourable, as a feeling thermometer).
  Defaults `expo = 3`, `rev = TRUE`.

## Value

A list of class `losjnt`: `C`, `X`, `rho`
([`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)'s,
`NA` when `C` was given), `box` (the range of all points); with `vote`:
`cand` (the objects voted for), `off` (\\k_j\\), `pred`, `pcor`, `seg`
(the boundaries within `box`: x0, y0, x1, y1 and the two objects); with
`grp`: `groups` (`grp`, `n`, `pct`, `x`, `r`, `r2`).

## Details

**Objects** (unless `C` is given): \\\hat b\\ of
[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)
scaled by
[`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md)
(Kruskal's nonmetric scaling) in `ndim` dimensions.

**Ideal points** (unless `X` is given): with dissimilarities
\\\delta\_{ij} = \max r - r\_{ij}\\ (`rev`) or \\r\_{ij} - \min r\\,
each individual is placed in the fixed configuration by
[`smunf()`](https://rootcoder007.github.io/crimlab/reference/smunf.md)
with `xs = C`, `type = "ordinal"`, `cond = "row"`: the row-conditional
ordinal SMACOF unfolding (an external unfolding in the sense of Carroll
1972). Rabinowitz minimised Kruskal's stress formula two per individual
by a negative gradient; the model (a monotone function of each
individual's distances) is the same, the loss is not.

**Regions of the vote.** For the objects \\K\\ voted for, an individual
at \\x\\ is predicted to vote for \$\$\arg\min\_{j \in K} \lVert x -
c_j\rVert^2 - k_j\$\$ so the boundary of \\j\\ and \\l\\ is a line
perpendicular to \\c_l - c_j\\, parallel to their bisector and shifted
by \\(k_l - k_j)/(2\lVert c_l - c_j\rVert)\\ towards \\c_j\\
(Rabinowitz: "restricted to run parallel to the actual bisector, but
placed to allow for optimal prediction"). With \\k\\ of the first object
0, the offsets are chosen by coordinate ascent on the number of correct
predictions: for one \\k_j\\ the count is a step function whose maximum
is found exactly over the midpoints between its jumps (the current value
kept on ties); sweeps stop when no offset gains. This is a local
optimum. His three lines had three free shifts and need not meet in a
point; here they meet (the regions are those of a power diagram), so
every point has one predicted vote. `pcor` is the share of correct
predictions among the individuals with a vote (his 84.2 percent).

**Groups** (Table 4). For a group \\G\\ (and the population, `grp` 0):
the mean ideal point \\\bar x_G\\, the mean rating \\\bar r\_{Gj}\\ of
each object over the members who rated it, and the Pearson correlation
of \\\bar r\_{G\cdot}\\ with \\-\lVert \bar x_G - c_j\rVert\\ (with
`rev`; plus the distance otherwise), so a good fit is a positive value
as in his table; `r2` its square, `pct` the group's share of the
individuals.

The 1968 election study the paper analyses is not printed in it; the
example uses synthetic ratings.

## References

Rabinowitz, G. (1976). A procedure for ordering object pairs consistent
with the multidimensional unfolding model. Psychometrika, 41(3),
349-373. [doi:10.1007/BF02293560](https://doi.org/10.1007/BF02293560)

Carroll, J. D. (1972). Individual differences and multidimensional
scaling. In R. N. Shepard, A. K. Romney and S. B. Nerlove (Eds.),
Multidimensional Scaling, Volume 1, Theory. Seminar Press, New York.

## See also

[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md),
[`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md),
[`smunf()`](https://rootcoder007.github.io/crimlab/reference/smunf.md),
[`lossim()`](https://rootcoder007.github.io/crimlab/reference/lossim.md)

## Examples

``` r
set.seed(7)
C <- cbind(cos(1:6), sin(1:6)) * 2
V <- matrix(rnorm(200), 100)
D <- sqrt(outer(V[, 1], C[, 1], "-")^2 + outer(V[, 2], C[, 2], "-")^2)
R <- round(100 - 25 * D + matrix(rnorm(600, 0, 5), 100))
vote <- apply(D[, 1:3], 1, which.min)
j <- losjnt(R, vote = vote, grp = 1 + (V[, 1] > 0))
j$pcor
#> [1] 0.57
plot(j, which = "joint")
```
