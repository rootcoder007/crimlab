# Least-squares metric unfolding

Metric unfolding of a respondent-by-stimulus matrix by alternating least
squares in the manner of Poole (1984): the stimuli are held fixed while
every respondent point moves, then the respondents are held fixed while
every stimulus point moves. Each move is one majorisation step towards
the point's conditional least-squares position, so the stress
([`unfstr()`](https://rootcoder007.github.io/crimlab/reference/unfstr.md))
never increases. Missing cells are left out of the stress. Of `nstart`
normal starts (seed 42, as
[`set.seed()`](https://rdrr.io/r/base/Random.html) takes it) the lowest
stress is kept.

## Usage

``` r
mlsmu(D, ndim = 2, maxit = 200, tol = 1e-06, nstart = 5)
```

## Arguments

- D:

  A respondent-by-stimulus matrix of dissimilarities, `NA` for missing.

- ndim:

  The number of dimensions (default 2).

- maxit:

  The most sweeps per start (default 200).

- tol:

  The convergence tolerance on the relative decrease in stress (default
  1e-6).

- nstart:

  The random starts (default 5).

## Value

A list of class `mlsmu`: `xr` (respondents by dimensions), `xs` (stimuli
by dimensions), `stress` (\\S\\), `iter` (the sweeps made) and `conv`.

## Details

**Notation.** Dissimilarities \\\delta\_{ij} \ge 0\\ of respondents \\i
= 1, \dots, r\\ to stimuli \\j = 1, \dots, c\\, observed on the set
\\O\\ of non-missing cells; \\O_i = \\j : (i, j) \in O\\\\ and \\O^j =
\\i : (i, j) \in O\\\\; respondent points \\x_i\\ and stimulus points
\\z_j\\ in \\\mathbb{R}^d\\, \\d\\ = `ndim`, and \\d\_{ij} = \lVert
x_i - z_j \rVert\\.

**Objective.** The raw stress \$\$S(X, Z) = \sum\_{(i,j) \in O}
(d\_{ij} - \delta\_{ij})^2,\$\$ the same quantity that
[`unfstr()`](https://rootcoder007.github.io/crimlab/reference/unfstr.md)
computes and that is returned.

**Steps.** Each start draws \\X\\ (\\r \times d\\) then \\Z\\ (\\c
\times d\\) as standard normals from one stream seeded 42 (R's
[`rnorm()`](https://rdrr.io/r/stats/Normal.html) after `set.seed(42)`,
the starts in turn). A sweep updates every respondent with \\Z\\ fixed,
then every stimulus with the new \\X\\ fixed: \$\$x_i \leftarrow
\frac{1}{\|O_i\|} \sum\_{j \in O_i} \Big(z_j + \delta\_{ij} \frac{x_i -
z_j}{d\_{ij}}\Big), \qquad z_j \leftarrow \frac{1}{\|O^j\|} \sum\_{i \in
O^j} \Big(x_i + \delta\_{ij} \frac{z_j - x_i}{d\_{ij}}\Big),\$\$ a
fraction with \\d\_{ij} = 0\\ taken as 0. With the other set fixed, the
stress of one point is \\f(x) = \sum_j (\lVert x - z_j \rVert -
\delta\_{ij})^2\\; by the Cauchy-Schwarz inequality \\\lVert x - z_j
\rVert \ge (x - z_j)^\top (y - z_j) / \lVert y - z_j \rVert\\, so with
\\\delta \ge 0\\ the quadratic \\g(x, y)\\ obtained by that substitution
majorises \\f\\ and touches it at \\x = y\\; the update is the minimiser
of \\g(\cdot, x_i)\\, hence \\f\\ does not increase (de Leeuw 1977; Borg
and Groenen 2005, chapter 8). The points of one set do not interact, so
the whole sweep does not increase \\S\\. In one dimension the update
reads \\x_i \leftarrow \|O_i\|^{-1} \sum_j (z_j + \delta\_{ij}
\operatorname{sign}(x_i - z_j))\\.

**Stopping.** After sweep \\t\\ the iteration stops when \\S\_{t-1} -
S_t \le \mathrm{tol} \cdot S\_{t-1}\\ (\\S_0\\ the stress of the start),
or after `maxit` sweeps; `conv` is `TRUE` exactly when the criterion
stopped it. The returned configuration is translated so that the mean of
all \\r + c\\ points is 0 (distances unchanged). The start of lowest
final \\S\\ is returned (the first one on ties).

**What is not done.** Poole (1984) finds, in one dimension, the
conditional global minimum of each point; here each point takes one
majorisation step per sweep, which applies in any dimension but may stop
at a local minimum. No starting values from a double-centred matrix, no
weights, no transformation of the data (such as feeling thermometers to
distances) and no standard errors. The solution is defined up to
rotation and reflection. A respondent or stimulus with no observed cell,
and a negative or infinite \\\delta\\, are refused. Each sweep is
\\O(\|O\| d)\\.

**Assumptions.** Each respondent's dissimilarities are distances to the
stimuli in one common space, observed with error of equal variance; the
result is a local minimum, defined up to rotation, reflection and
translation.

## References

Poole, K. T. (1984). Least squares metric, unidimensional unfolding.
*Psychometrika*, 49(3), 311-323.
[doi:10.1007/BF02306022](https://doi.org/10.1007/BF02306022)

de Leeuw, J. (1977). Applications of convex analysis to multidimensional
scaling. In J. R. Barra, F. Brodeau, G. Romier and B. Van Cutsem (eds.),
*Recent Developments in Statistics*, 133-146. North-Holland, Amsterdam.
Reprinted (2005), UCLA Department of Statistics Papers,
<https://escholarship.org/uc/item/7wg0k7xq>.

Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional
Scaling*, 2nd ed. Springer.
[doi:10.1007/0-387-28981-X](https://doi.org/10.1007/0-387-28981-X)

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
[`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md),
[`nombt()`](https://rootcoder007.github.io/crimlab/reference/nombt.md),
[`nomll()`](https://rootcoder007.github.io/crimlab/reference/nomll.md),
[`nompr()`](https://rootcoder007.github.io/crimlab/reference/nompr.md),
[`nomutl()`](https://rootcoder007.github.io/crimlab/reference/nomutl.md),
[`nrmvec()`](https://rootcoder007.github.io/crimlab/reference/nrmvec.md),
[`optcls()`](https://rootcoder007.github.io/crimlab/reference/optcls.md),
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
set.seed(1)
D <- matrix(runif(120), 20, 6)
D[3, 2] <- NA
mlsmu(D, nstart = 1, maxit = 50)$stress
#> [1] 4.238048
```
