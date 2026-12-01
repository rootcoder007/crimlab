# Weighted Euclidean biplot

Approximates any dissimilarity between the rows (cases) of a data matrix
by a weighted Euclidean distance, estimating one weight per variable,
and then draws the biplot of the weighted data with the decomposition of
its inertia into axes, cases and variables (Greenacre and Groenen 2016).
The weights show how much each variable counts in the dissimilarity
chosen.

## Usage

``` r
webip(X, D, mass = NULL, maxit = 1000, tol = 1e-10)
```

## Arguments

- X:

  A numeric matrix, cases by variables.

- D:

  The dissimilarities between the rows of `X` (a square matrix).

- mass:

  `NULL` for equal masses, or one non-negative mass per row.

- maxit:

  The most majorisation steps. Default `1000`.

- tol:

  The convergence tolerance on the relative change of \\\sigma^2\\.
  Default `1e-10`.

## Value

A list of class `webip`: `w`, `stress` (\\\sigma^2\\), `tucker`, `iter`,
`conv`, `dw` (the weighted distances), `mass`, `sv`, `inertia`, `share`,
`rowp`, `axes`, `cols`, `colc`, `rctr`, `rcor`, `cctr` and `ccor`.

## Details

**Notation.** \\X\\ the \\n \times m\\ data, \\\delta\_{ij}\\ the given
dissimilarities, masses \\r_i \ge 0\\ scaled to sum to 1 (equal by
default), \\d\_{ij}(w) = (\sum_k w_k^2 (x\_{ik} - x\_{jk})^2)^{1/2}\\.

**Weights.** Minimise \$\$\sigma^2(w) = \frac{\sum\_{i\<j} r_i r_j
(\delta\_{ij} - d\_{ij}(w))^2}{\sum\_{i\<j} r_i r_j \delta\_{ij}^2}\$\$
(eq. 10) by majorisation (Appendix 1): from \\w = 1\\, \\w_k \leftarrow
b_k(w) / a_k\\ with \\a_k = \sum\_{i\<j} r_i r_j (x\_{ik} - x\_{jk})^2\\
and \\b_k(w) = w_k \sum\_{i\<j} r_i r_j \delta\_{ij} (x\_{ik} -
x\_{jk})^2 / d\_{ij}(w)\\ (terms with \\d\_{ij} = 0\\ dropped), until
\\\sigma^2\\ changes by a relative `tol`; it never increases. `tucker`
is the squared congruence \\(\sum r_i r_j \delta\_{ij} d\_{ij})^2 /
(\sum r_i r_j \delta\_{ij}^2 \sum r_i r_j d\_{ij}^2)\\ (eq. 11). The
weights are in the units of \\\delta / x\\.

**Biplot.** \\Y = (I - 1 r^\top) X\\, \\D_w = \mathrm{diag}(w^2)\\, the
SVD \\D_r^{1/2} Y D_w^{1/2} = U D\_\alpha V^\top\\ (eqs. 4-5); row
principal coordinates \\F = D_r^{-1/2} U D\_\alpha\\ (`rowp`), principal
axes \\D_w^{-1/2} V\\ (`axes`), column standard coordinates \\D_w^{1/2}
V\\ (`cols`) and contribution coordinates \\V\\ (`colc`) (eqs. 6-9).
Inertias \\\alpha_k^2\\; `rctr` \\= r_i f\_{ik}^2 / \alpha_k^2\\, `rcor`
\\= r_i f\_{ik}^2 / \sum_l r_i f\_{il}^2\\, `cctr` \\= v\_{jk}^2\\,
`ccor` \\= \alpha_k^2 v\_{jk}^2 / \sum_l \alpha_l^2 v\_{jl}^2\\. At the
optimum the weighted sum of squared dissimilarities splits into the
inertia and the error (Greenacre and Groenen 2016, section 4).

**The paper's printed shares.** For the 41 Catalan counties of their
section 5 (arc cos distances of the proportions, equal masses) `webip()`
gives the printed weights (1.61, 2.10, 2.23, 1.52, 1.47, 1.31, 0.90,
5.37) and the printed congruence 0.989, but the inertia shares 58.6% and
29.6%, not the printed 54.2% and 37.1%. The printed shares are those of
the SVD with \\D_w = \mathrm{diag}(w)\\ (54.23% and 37.06% with the
estimated weights): the paper's biplot puts the weights themselves, not
their squares, on the diagonal of \\D_w\\, which does not reproduce the
fitted distances of its eq. 2. Masses (equal) and centring (columns, by
the masses) are not the cause: double centring gives the same split.
This function keeps \\D_w = \mathrm{diag}(w^2)\\, so that distances
between rows of `rowp` (all dimensions) are the fitted \\d\_{ij}(w)\\.

**Assumptions.** A constant column is refused (it gets no weight). For
Euclidean distances of standardised data the weights are the inverse
standard deviations and the biplot is that of principal components; for
chi-square distances it is correspondence analysis. Calibrated biplot
axes are not drawn.

## References

Greenacre, M. J. and Groenen, P. J. F. (2016). Weighted Euclidean
biplots. *Journal of Classification*, 33(3), 442-459.
[doi:10.1007/s00357-016-9213-7](https://doi.org/10.1007/s00357-016-9213-7)

Gabriel, K. R. (1971). The biplot graphic display of matrices with
application to principal component analysis. *Biometrika*, 58(3),
453-467.
[doi:10.1093/biomet/58.3.453](https://doi.org/10.1093/biomet/58.3.453)

## See also

[`corran()`](https://rootcoder007.github.io/crimlab/reference/corran.md);
[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
with `cons` for constrained MDS.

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
[`wrdfsh()`](https://rootcoder007.github.io/crimlab/reference/wrdfsh.md)

## Examples

``` r
set.seed(1)
P <- prop.table(matrix(rpois(60, 20), 12), 1)
D <- acos(pmin(sqrt(P) %*% t(sqrt(P)), 1))  # Bhattacharyya distance
b <- webip(P, D)
b$w
#> [1] 1.104009 1.129687 1.193149 1.172844 1.089624
plot(b)
```
