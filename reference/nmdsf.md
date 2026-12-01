# Nonmetric multidimensional scaling

Kruskal's nonmetric scaling: at each step the distances of the current
configuration are fitted by a monotone (isotonic, pool-adjacent-
violators) regression on the order of the dissimilarities, and one
SMACOF step
([`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md))
is taken towards the fitted disparities, until no coordinate moves by
`tol`. The stress is Kruskal's stress-1 of the last step. The start is
normal from seed 42, as
[`set.seed()`](https://rdrr.io/r/base/Random.html) takes it.

## Usage

``` r
nmdsf(D, ndim = 2, maxit = 300, tol = 1e-06)
```

## Arguments

- D:

  A symmetric matrix of dissimilarities.

- ndim:

  The number of dimensions (default 2).

- maxit:

  The most steps (default 300).

- tol:

  The convergence tolerance on the largest change of a coordinate
  (default 1e-6).

## Value

A list of class `nmdsf`: `coords`, `stress`, `iter` and `conv`.

## Details

**Notation.** Dissimilarities \\\delta\_{ij}\\, \\i \< j\\, of \\n\\
objects (only the upper triangle of `D` is read); the \\P = n(n - 1)/2\\
pairs ordered by increasing \\\delta\\, ties kept in the order of the
pairs (column by column of the upper triangle); \\X\\ the \\n \times d\\
configuration and \\d\_{ij}(X)\\ its Euclidean distances.

**Step.** With \\X^{(0)}\\ = `matrix(rnorm(n * ndim), n)` after
`set.seed(42)`, step \\t\\ computes the disparities \\\hat d =
\mathrm{PAVA}(d(X^{(t)}))\\, the least squares nondecreasing fit to the
distances in the order of \\\delta\\ (pool-adjacent-violators, equal
weights), and one Guttman transform towards them with unit weights,
\$\$X^{(t+1)} = \frac{1}{n} B(X^{(t)}) X^{(t)}, \quad B\_{ij} =
-\frac{\hat d\_{ij}}{d\_{ij}(X^{(t)})}\\ (i \ne j,\\ d\_{ij} \>
10^{-12}), \quad B\_{ii} = -\sum\_{j \ne i} B\_{ij}\$\$ (\\\frac1n\\
times the identity on centred configurations is the pseudo-inverse of
\\V = nI - \mathbf{1}\mathbf{1}^\top\\, so this is the step of
[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)).
The stress reported is Kruskal's stress-1 of the distances before the
step, \$\$S = \sqrt{\frac{\sum\_{i\<j} (d\_{ij}(X^{(t)}) - \hat
d\_{ij})^2}{\sum\_{i\<j} d\_{ij}(X^{(t)})^2}}.\$\$ The iteration stops
when \\\max \|X^{(t+1)} - X^{(t)}\| \<\\ `tol` or after `maxit` steps;
the configuration returned is \\X^{(t+1)}\\, one step after the one
whose stress is reported. `conv` is `TRUE` exactly when the criterion
stopped the iteration, also at step `maxit`.

**Ties.** Tied dissimilarities are neither free (Kruskal's primary
approach) nor forced equal (the secondary approach): the monotone fit
runs along the fixed order of the tied pairs above. The solution is a
local minimum from one start and is defined up to rotation, reflection
and translation; it is not centred or scaled. Each step is \\O(n^2 d)\\
plus a sort of the \\P\\ pairs once.

**Assumptions.** Only the order of the dissimilarities is used (an
ordinal model); the result is a local minimum from one start.

## References

Kruskal, J. B. (1964). Nonmetric multidimensional scaling: a numerical
method. *Psychometrika*, 29(2), 115-129.
[doi:10.1007/BF02289694](https://doi.org/10.1007/BF02289694)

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
D <- as.matrix(dist(matrix(rnorm(40), 10)))
nmdsf(D, maxit = 50)$stress
#> [1] 0.1259758
```
