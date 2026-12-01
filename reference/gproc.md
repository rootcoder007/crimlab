# Generalised Procrustes analysis

Fits \\K\\ configurations of the same \\n\\ points (one MDS per
respondent, per year, per city) to each other by rotations and
reflections, dilations and translations, so that each is as close as
possible to the others; the centroid is their common configuration (Borg
and Groenen 2005, section 21.3).

## Usage

``` r
gproc(X, maxit = 100, tol = 1e-10, scale = TRUE)
```

## Arguments

- X:

  A list of \\K \ge 2\\ numeric matrices of one size (points by
  dimensions, the rows the same points), or an \\n \times m \times K\\
  array.

- maxit:

  The most sweeps, for `gproc()`. Default 100.

- tol:

  The convergence tolerance on the relative fall of the loss. Default
  `1e-10`.

- scale:

  `TRUE` (the default) to fit the dilations, `FALSE` for rigid motions
  only.

## Value

A list of class `gproc`: `fitted` (\\n \times m \times K\\), `centroid`
(\\Z\\), `scale` (\\s_k\\), `rotation` (\\m \times m \times K\\), `gpa`
(eq. 21.1), `rss` (\\\sum_k \lVert \hat X_k - Z \rVert^2\\), `rssk` (per
configuration), `iter` and `conv`.

## Details

**Estimator.** With \\\hat X_k = s_k X_k T_k + 1 t_k^\top\\, \\T_k^\top
T_k = I\\, minimise \$\$\mathrm{GPA} = \sum\_{k\<l} \lVert \hat X_k -
\hat X_l \rVert^2 = K \sum_k \lVert \hat X_k - Z \rVert^2, \quad Z =
K^{-1} \sum_k \hat X_k,\$\$ (eqs. 21.1, 21.6) subject to \\\sum_k s_k^2
\lVert X_k \rVert^2 = \sum_k \lVert X_k \rVert^2\\ (Commandeur 1991),
the norms of the centred configurations.

**Algorithm.** Each configuration is centred (the translations, Gower
1975). A sweep rotates each \\X_k\\ in turn onto the mean \\Y\\ of the
others: \\X_k^\top Y = U \Phi W^\top\\, \\T_k = U W^\top\\; then, with
`scale`, \\s_k = (\sum_l a_l / a_k)^{1/2} q_k\\, \\a_k = \lVert X_k
\rVert^2\\ and \\q\\ the leading eigenvector of \\r\_{kl} =
\mathrm{tr}(X_k T_k)^\top (X_l T_l) / \sqrt{a_k a_l}\\ (Ten Berge 1977;
this normalised matrix is what makes the formula exact, the book's text
states it with \\\mathrm{tr}\\X_k^\top X_l\\). Neither step increases
the loss; sweeps stop when it falls by less than a relative `tol`. The
solution is unique only up to one common rotation of all \\\hat X_k\\.

Individual-differences (dimension-weighting) and PINDIS models (Borg and
Groenen 2005, sections 21.4-21.7) are not done; see
[`indscl()`](https://rootcoder007.github.io/crimlab/reference/indscl.md).

## References

Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional Scaling:
Theory and Applications*, 2nd ed. Springer, section 21.3, pp. 454-457.
[doi:10.1007/0-387-28981-X](https://doi.org/10.1007/0-387-28981-X)

Gower, J. C. (1975). Generalized Procrustes analysis. *Psychometrika*,
40(1), 33-51.
[doi:10.1007/BF02291478](https://doi.org/10.1007/BF02291478)

Ten Berge, J. M. F. (1977). Orthogonal Procrustes rotation for two or
more matrices. *Psychometrika*, 42(2), 267-276.
[doi:10.1007/BF02294053](https://doi.org/10.1007/BF02294053)

## See also

[`procrs()`](https://rootcoder007.github.io/crimlab/reference/procrs.md)
for one configuration onto a target.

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
Z <- matrix(rnorm(20), 10)
r <- function(a) matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2)
X <- lapply(1:3, function(k) {
  2 * k * Z %*% r(k) + k + matrix(rnorm(20, sd = 0.05), 10)
})
g <- gproc(X)
g$scale
#> [1] 2.149806 1.081520 0.720082
plot(g)
```
