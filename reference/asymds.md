# Models of asymmetric proximities

Two models of Borg and Groenen (2005, chapter 23) for a square table of
proximities that is not symmetric (calls from one district to another,
offenders moving between areas, transfers between units). `"gower"`
splits the table into its symmetric and skew-symmetric parts and
decomposes the skew-symmetric part into bimensions (Gower 1977);
`"slide"` fits the slide-vector model (De Leeuw and Heiser 1982, Zielman
and Heiser 1993): distances in one configuration plus a common shift.

## Usage

``` r
asymds(P, model = "gower", ndim = 2, maxit = 300, tol = 1e-06)
```

## Arguments

- P:

  A square matrix of asymmetric proximities, `NA` allowed on the
  diagonal.

- model:

  `"gower"` (the default) or `"slide"`.

- ndim:

  The dimensions of the slide-vector model. Default 2.

- maxit:

  The most steps (default 300).

- tol:

  The convergence tolerance on the change in stress (default 1e-6).

## Value

A list of class `asymds`. `"gower"`: `M`, `N`, `sstot`, `sssym`,
`ssskew`, `sv` (one \\\phi_k\\ per bimension), `share` and `coords`
(objects by two columns per bimension). `"slide"`: `coords` (\\x\\),
`cols` (\\y = x - z\\), `slide` (\\z\\), `stress`, `iter` and `conv`.

## Details

**Notation.** \\P = (p\_{ij})\\ the \\n \times n\\ table, rows the first
(from) and columns the second (to) object.

**Gower model.** \\P = M + N\\ with \\M = (P + P^\top)/2\\ symmetric and
\\N = (P - P^\top)/2\\ skew-symmetric (eqs. 23.1-23.3); off the diagonal
\\\sum p\_{ij}^2 = \sum m\_{ij}^2 + \sum n\_{ij}^2\\ (`sstot`, `sssym`,
`ssskew`). The singular values of \\N\\ come in equal pairs \\\phi_k\\
(eq. 23.6). For bimension \\k\\, \\u\\ the left singular vector \\2k -
1\\ and \\v = -N u / \phi_k\\, the coordinates are \\\sqrt{\phi_k}(u_i,
v_i)\\ (columns \\2k - 1\\, \\2k\\ of `coords`), so that the bimension
alone gives \$\$n\_{ij} \approx x\_{i1} x\_{j2} - x\_{i2} x\_{j1},\$\$
twice the signed area of the triangle of the origin, \\i\\ and \\j\\:
positive when \\j\\ lies anticlockwise from \\i\\. `share` is each
bimension's part \\2\phi_k^2 / \sum n\_{ij}^2\\ of the skew-symmetric
sum of squares. A bimension can be rotated freely; its axes have no
meaning. With \\n\\ odd one singular value is 0.

**Slide-vector model.** \$\$d\_{ij} = \lVert x_i + z - x_j \rVert\$\$
(eq. 23.9), fitted by SMACOF unfolding of the \\2n\\ points \\x_i\\
(rows) and \\y_j = x_j - z\\ (columns) under the external constraint
\\\[X; Y\] = E \[X; z^\top\]\\, \\E = \[I, 0; I, -1\]\\ (Borg and
Groenen 2005, section 23.7), with the constrained majorisation of
[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
(weights 1 between the sets on cells observed, the diagonal \\p\_{ii}\\,
when given, fitted by \\\lVert z \rVert\\). The start is classical
scaling of \\M\\ with \\z = 0\\; `stress` is the raw stress. Here \\P\\
must be dissimilarities (non-negative); a similarity table (counts) is
turned into dissimilarities first, for example by the gravity model the
book uses (not done here).

## References

Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional Scaling:
Theory and Applications*, 2nd ed. Springer, chapter 23, pp. 495-518.
[doi:10.1007/0-387-28981-X](https://doi.org/10.1007/0-387-28981-X)

Gower, J. C. (1977). The analysis of asymmetry and orthogonality. In J.
R. Barra et al. (eds.), *Recent Developments in Statistics*, 109-123.
North-Holland.

Zielman, B. and Heiser, W. J. (1993). Analysis of asymmetry by a
slide-vector. *Psychometrika*, 58(1), 101-114.
[doi:10.1007/BF02294474](https://doi.org/10.1007/BF02294474)

## See also

[`smunf()`](https://rootcoder007.github.io/crimlab/reference/smunf.md)
for unfolding of the full table.

Other scaling:
[`addcst()`](https://rootcoder007.github.io/crimlab/reference/addcst.md),
[`amscal()`](https://rootcoder007.github.io/crimlab/reference/amscal.md),
[`anchv()`](https://rootcoder007.github.io/crimlab/reference/anchv.md),
[`anomin()`](https://rootcoder007.github.io/crimlab/reference/anomin.md),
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
# Borg and Groenen (2005), eq. 23.4: four Morse codes
P <- matrix(c(92, 5, 4, 8, 4, 84, 38, 62, 6, 37, 87, 17, 13, 31, 17, 88),
            4)
asymds(P)$sv
#> [1] 15.7219108  0.9063784
set.seed(1)
x <- matrix(rnorm(12), 6)
P2 <- as.matrix(dist(rbind(x + rep(c(0.5, 0), each = 6), x)))[1:6, 7:12]
asymds(P2, model = "slide")$slide
#> [1] 0.4770512 0.1493577
```
