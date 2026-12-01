# Classical (metric) multidimensional scaling

Torgerson scaling: the leading eigenvectors of the double-centred
squared distances
([`dblctr()`](https://rootcoder007.github.io/crimlab/reference/dblctr.md)),
each scaled by the square root of its eigenvalue (negative ones set to
0), as Borg and Groenen (2005, chapter 12, section 12.1, pp. 261-263)
construct it: with \\\Delta^{(2)}\\ the squared dissimilarities and \\J
= I - n^{-1} 1 1^\top\\, \\B = -\tfrac12 J \Delta^{(2)} J = Q \Lambda
Q^\top\\ and \\X = Q\_+ \Lambda\_+^{1/2}\\ on the first `ndim`
eigenvalues. Classical scaling minimises strain, \\\lVert B - X X^\top
\rVert^2\\ (Groenen and Borg, "Past, present, and future of
multidimensional scaling", section 7.3.1), not stress; the two summaries
below describe the result.

## Usage

``` r
cmdsf(D, ndim = 2)
```

## Arguments

- D:

  A symmetric matrix of distances.

- ndim:

  The number of dimensions (default 2).

## Value

A list of class `cmdsf`: `coords`, `eigen` (the first `ndim`
eigenvalues), `stress`, `fit`, `B` and `ev` (every eigenvalue of `B`,
decreasing: negative ones show that `D` is not Euclidean, Borg and
Groenen 2005, section 12.2;
[`addcst()`](https://rootcoder007.github.io/crimlab/reference/addcst.md)
gives the constant that removes them).

## Details

`fit` is Mardia's criterion, the kept positive eigenvalues over the sum
of all absolute ones, \$\$\mathrm{fit} = \frac{\sum\_{k \le d}
\max(\lambda_k, 0)}{\sum_k \|\lambda_k\|},\$\$ the first `GOF` of
[`stats::cmdscale()`](https://rdrr.io/r/stats/cmdscale.html) when the
kept eigenvalues are positive.

`stress` is the square root of the normalised stress of Borg and Groenen
(2005, section 11.1, eq. 11.1, p. 248), \$\$\sigma_n(X) =
\frac{\sum\_{i\<j} w\_{ij} (\delta\_{ij} - d\_{ij}(X))^2}{\sum\_{i\<j}
w\_{ij} \delta\_{ij}^2}, \qquad \mathrm{stress} =
\sqrt{\sigma_n(X)},\$\$ with weights \\w\_{ij} = 1\\ for \\\delta\_{ij}
\> 0\\ and 0 otherwise (a pair of dissimilarity 0 is left out of both
sums), \\d\_{ij}(X)\\ the Euclidean distances of the coordinates. The
book defines three measures: raw stress \\\sigma_r(X) = \sum
(\delta\_{ij} - d\_{ij}(X))^2\\ (section 3.2, eq. 3.9, p. 42, there with
transformed proximities \\f(p\_{ij})\\), normalised stress \\\sigma_n\\
above (no square root is taken in the book), and Kruskal's Stress-1,
\\\sigma_1 = \sqrt{\sigma_r / \sum d\_{ij}^2(X)}\\ (eq. 3.11, p. 42),
normalised by the fitted distances. The value returned is
\\\sqrt{\sigma_n}\\ at the classical solution, which is not a minimum of
stress, so the identity \\\sigma_1^2 = \sigma_n\\ that holds at a
minimum after rescaling (section 11.1, pp. 249-250) does not apply and
`stress` is not Stress-1. The sign of each \\u_k\\ is fixed so that its
entry of largest absolute value (the first such) is positive. If
\\\delta\\ is a Euclidean distance matrix of a configuration in \\d\\
dimensions, \\X\\ reproduces it up to a rotation and translation and the
stress is 0. The coordinates equal `stats::cmdscale(D, k = ndim)` up to
the sign of each column. The eigen-decomposition is \\O(n^3)\\.

**Notation and assumptions.** The symbols are those of the display
above. Classical scaling assumes the dissimilarities are (or are close
to) Euclidean distances; it is exact for Euclidean input and otherwise a
least-squares fit to \\B\\, not to the dissimilarities.

**Algorithm.** Closed form: one symmetric eigen-decomposition of \\B\\,
no iteration.

## References

Torgerson, W. S. (1952). Multidimensional scaling: I. Theory and method.
*Psychometrika*, 17(4), 401-419.
[doi:10.1007/BF02288916](https://doi.org/10.1007/BF02288916)

Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional Scaling:
Theory and Applications*, 2nd ed. Springer.
[doi:10.1007/0-387-28981-X](https://doi.org/10.1007/0-387-28981-X)

Mardia, K. V. (1978). Some properties of classical multi-dimensional
scaling. *Communications in Statistics - Theory and Methods*, 7(13),
1233-1241.
[doi:10.1080/03610927808827707](https://doi.org/10.1080/03610927808827707)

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
cmdsf(D)$fit
#> [1] 0.7816266
```
