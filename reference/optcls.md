# Ideal points from binary votes by a classification-error heuristic

Places legislators and votes in `ndim` dimensions so that each vote is
split by one cutting plane, and reports the number of votes the planes
misclassify. The criterion is the total classification error defined
below (the criterion of Poole's (2000) nonparametric unfolding); the
search is a heuristic of averaging steps, not Poole's algorithm, and it
has no optimality guarantee: on small tables it often stops above the
fewest errors possible (see Details for measured gaps). Each vote's
cutting direction is the unit-length difference of the mean positions of
its yea and nay voters, each legislator moves to the mean of the
directions of the sides taken, for `maxit` sweeps from each of `nstart`
random starts; the start with the fewest classification errors is kept.
A vote is split at the point of its direction that misclassifies fewest
of its voters, either side voting yea, so no vote has more errors than
voting with the majority.

## Usage

``` r
optcls(votes, ndim = 1, maxit = 500, nstart = 10, seed = 42)
```

## Arguments

- votes:

  A legislator-by-vote matrix: 1 yea, 0 nay, `NA` absent.

- ndim:

  The number of dimensions; `ndim` times the points scaled must be at
  most 67108864 (2^26). Default 1.

- maxit:

  The sweeps per start (default 500).

- nstart:

  The random starts (default 10).

- seed:

  The seed of the starts, as
  [`set.seed()`](https://rdrr.io/r/base/Random.html) takes it (default
  42).

## Value

A list of class `optcls`: `ideal`, `normals` (votes by dimensions),
`pre` (the proportional reduction in error), `errors`, `null` (the
errors of voting with the majority on every vote) and `ndim`.

## Details

**Notation.** Votes \\y\_{ij} \in \\1, 0, \mathrm{NA}\\\\ of legislators
\\i = 1, \dots, n\\ on votes \\j = 1, \dots, m\\; \\J_i\\ the votes
\\i\\ cast, \\Y_j\\ and \\N_j\\ the yea and nay voters of vote \\j\\;
\\s\_{ij} = +1\\ for a yea and \\-1\\ for a nay. Ideal points \\x_i \in
\mathbb{R}^d\\ and unit normals \\n_j\\, \\d\\ = `ndim`.

**Sweeps.** Each start draws \\X^{(0)}\\ as `ndim` columns of \\n\\
standard normals (R's [`rnorm()`](https://rdrr.io/r/stats/Normal.html)
after `set.seed(seed)`, the starts in turn from one stream) and sets
every \\n_j = 0\\. A sweep is \$\$n_j \leftarrow \frac{\bar x\_{Y_j} -
\bar x\_{N_j}}{\lVert \bar x\_{Y_j} - \bar x\_{N_j} \rVert}, \qquad x_i
\leftarrow \frac{1}{\|J_i\|} \sum\_{j \in J_i} s\_{ij}\\ n_j,\$\$ \\\bar
x\_{Y_j}\\ the mean ideal point of the yea voters. A vote with no yea or
no nay, or with a zero difference of means, keeps its normal (0 from the
start); a vote whose normal is 0 is left out of \\J_i\\ in the mean, and
a legislator with no such vote is put at the origin. Exactly `maxit`
sweeps are made: there is no convergence test. Each \\x_i\\ is a mean of
unit vectors, so \\\lVert x_i \rVert \le 1\\.

**Classification errors.** For vote \\j\\, with projections \\p_i =
x_i^\top n_j\\ of its voters sorted, every split between two distinct
consecutive projections is tried with yea on either side, and also no
split (everyone on the majority side); \\e_j\\ is the fewest errors
found and \\e^0_j = \min(\|Y_j\|, \|N_j\|)\\ those of the majority. Then
\$\$\mathrm{errors} = \sum_j e_j, \quad \mathrm{null} = \sum_j e^0_j,
\quad \mathrm{pre} = \frac{\mathrm{null} -
\mathrm{errors}}{\mathrm{null}}\$\$ (`pre` = 0 when `null` = 0). Of the
`nstart` starts the first with the fewest errors is returned. The split
points are not returned.

**The criterion and the gap.** The quantity the result is judged by is
\$\$E(X) = \sum_j \min\_{n_j, c_j, \pm} \operatorname{card}\\i \in Y_j
\cup N_j : i \text{ on the wrong side of } x^\top n_j = c_j\\,\$\$
minimised over the planes for fixed ideal points; `errors` is \\E(X)\\
at the returned points with the directions \\n_j\\ of the last sweep
(only the split point \\c_j\\ and the side are optimised for them). The
sweeps do not minimise \\E\\ directly (they neither search over \\n_j\\
for fewest errors nor move a legislator to the region of fewest errors
given the planes), so the result is a heuristic with no guarantee of the
minimum of \\E\\. Measured on 100 random 6 by 8 tables of yea/nay with
\\d = 1\\ and the default `maxit` and `nstart` (the minimum found
exhaustively over all 720 orderings of the legislators, which in one
dimension fix \\E\\), the result reached the minimum in 23 of 100 tables
and was 1, 2 and 3 errors above it in 41, 32 and 4; on 50 tables
generated without error by one-dimensional cut points it found 0 errors
every time. Treat `errors` and `pre` as those of this configuration, not
of the best one. The sign and rotation of the space are not fixed. Cost
\\O(\mathrm{nstart} \cdot \mathrm{maxit} \cdot n m d)\\.

**Assumptions.** Votes are perfect spatial choices up to classification
errors (no error model, no probabilities); the heuristic finds a good,
not necessarily the best, classification, and the space is identified
only up to rotation and reflection.

## References

Poole, K. T. (2000). Nonparametric unfolding of binary choice data.
*Political Analysis*, 8(3), 211-237.
[doi:10.1093/oxfordjournals.pan.a029814](https://doi.org/10.1093/oxfordjournals.pan.a029814)

## See also

Other scaling:
[`addcst()`](https://rootcoder007.github.io/crimlab/reference/addcst.md),
[`amscal()`](https://rootcoder007.github.io/crimlab/reference/amscal.md),
[`anchv()`](https://rootcoder007.github.io/crimlab/reference/anchv.md),
[`anomin()`](https://rootcoder007.github.io/crimlab/reference/anomin.md),
[`asymds()`](https://rootcoder007.github.io/crimlab/reference/asymds.md),
[`bamscl()`](https://rootcoder007.github.io/crimlab/reference/bamscl.md),
[`bbscal()`](https://rootcoder007.github.io/crimlab/reference/bbscal.md),
[`bmdsf()`](https://rootcoder007.github.io/crimlab/reference/bmdsf.md),
[`bunfld()`](https://rootcoder007.github.io/crimlab/reference/bunfld.md),
[`cjrirt()`](https://rootcoder007.github.io/crimlab/reference/cjrirt.md),
[`cmdsf()`](https://rootcoder007.github.io/crimlab/reference/cmdsf.md),
[`corran()`](https://rootcoder007.github.io/crimlab/reference/corran.md),
[`cutlns()`](https://rootcoder007.github.io/crimlab/reference/cutlns.md),
[`dblctr()`](https://rootcoder007.github.io/crimlab/reference/dblctr.md),
[`dwnom()`](https://rootcoder007.github.io/crimlab/reference/dwnom.md),
[`dynirt()`](https://rootcoder007.github.io/crimlab/reference/dynirt.md),
[`gproc()`](https://rootcoder007.github.io/crimlab/reference/gproc.md),
[`indscl()`](https://rootcoder007.github.io/crimlab/reference/indscl.md),
[`ipsrec()`](https://rootcoder007.github.io/crimlab/reference/ipsrec.md),
[`irtem()`](https://rootcoder007.github.io/crimlab/reference/irtem.md),
[`irtlik()`](https://rootcoder007.github.io/crimlab/reference/irtlik.md),
[`irtpst()`](https://rootcoder007.github.io/crimlab/reference/irtpst.md),
[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md),
[`mdsbt()`](https://rootcoder007.github.io/crimlab/reference/mdsbt.md),
[`mdsfit()`](https://rootcoder007.github.io/crimlab/reference/mdsfit.md),
[`mlsmu()`](https://rootcoder007.github.io/crimlab/reference/mlsmu.md),
[`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md),
[`nombt()`](https://rootcoder007.github.io/crimlab/reference/nombt.md),
[`nomll()`](https://rootcoder007.github.io/crimlab/reference/nomll.md),
[`nompr()`](https://rootcoder007.github.io/crimlab/reference/nompr.md),
[`nomutl()`](https://rootcoder007.github.io/crimlab/reference/nomutl.md),
[`nrmvec()`](https://rootcoder007.github.io/crimlab/reference/nrmvec.md),
[`ordirt()`](https://rootcoder007.github.io/crimlab/reference/ordirt.md),
[`ordocl()`](https://rootcoder007.github.io/crimlab/reference/ordocl.md),
[`procrs()`](https://rootcoder007.github.io/crimlab/reference/procrs.md),
[`scboot()`](https://rootcoder007.github.io/crimlab/reference/scboot.md),
[`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md),
[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md),
[`smunf()`](https://rootcoder007.github.io/crimlab/reference/smunf.md),
[`udscl()`](https://rootcoder007.github.io/crimlab/reference/udscl.md),
[`unfstr()`](https://rootcoder007.github.io/crimlab/reference/unfstr.md),
[`vecunf()`](https://rootcoder007.github.io/crimlab/reference/vecunf.md),
[`votagr()`](https://rootcoder007.github.io/crimlab/reference/votagr.md),
[`webip()`](https://rootcoder007.github.io/crimlab/reference/webip.md),
[`wrdfsh()`](https://rootcoder007.github.io/crimlab/reference/wrdfsh.md)

## Examples

``` r
# 20 simulated legislators, 30 votes cut along one dimension
set.seed(1)
x <- sort(rnorm(20))
v <- outer(x, rnorm(30), ">") * 1
optcls(v, maxit = 20, nstart = 2)$pre
#> [1] 1
```
