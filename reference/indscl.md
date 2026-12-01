# INDSCAL: scaling with individual differences

The weighted Euclidean model of Carroll and Chang (1970), fitted as they
fit it: the double-centred scalar products of each individual are
decomposed by CANDECOMP (three-way alternating least squares) into a
common stimulus space and one weight per individual and dimension. The
loss of the alternating steps never increases.

## Usage

``` r
indscl(D, ndim = 2, maxit = 300, tol = 1e-06)
```

## Arguments

- D:

  A list (or a K by n by n array) of symmetric dissimilarity matrices of
  one size, one per individual (judge, panel, survey wave).

- ndim:

  The number of dimensions (default 2).

- maxit:

  The most sweeps (default 300).

- tol:

  The convergence tolerance on the relative decrease of the loss
  (default 1e-6).

## Value

A list of class `indscl`: `config` (stimuli by dimensions), `weights`
(individuals by dimensions), `strain`, `stress`, `hist` (the loss after
each sweep), `iter`, `conv`, `nind` and `nstim`.

## Details

**Model.** Individual \\k = 1, \dots, K\\ sees the distances
\\d^{(k)}\_{ij} = \[\sum_s w\_{ks} (x\_{is} - x\_{js})^2\]^{1/2}\\
between stimuli \\i, j = 1, \dots, n\\, with one configuration \\X\\
(\\n \times d\\, \\d\\ = `ndim`) and weights \\w\_{ks}\\. Then the
scalar products \\B_k = -\tfrac12 H \Delta_k^{(2)} H\\ (as
[`dblctr()`](https://rootcoder007.github.io/crimlab/reference/dblctr.md),
\\H = I - n^{-1}\mathbf{1}\mathbf{1}^\top\\, \\\Delta_k^{(2)}\\ the
squared dissimilarities) equal \\X W_k X^\top\\ with \\W_k =
\mathrm{diag}(w\_{k1}, \dots, w\_{kd})\\ for a centred \\X\\.

**Fit.** Carroll and Chang (1970) minimise \$\$L(X, Y, W) = \sum_k
\lVert B_k - X W_k Y^\top \rVert_F^2\$\$ over \\X\\, \\Y\\ and \\W\\ in
turn, each step a linear least squares problem: with \\\circ\\ the
elementwise product, \$\$X \leftarrow \Big\[\sum_k B_k Y W_k\Big\]
\big\[(Y^\top Y) \circ (W^\top W)\big\]^{-1},\quad Y \leftarrow
\Big\[\sum_k B_k X W_k\Big\] \big\[(X^\top X) \circ (W^\top
W)\big\]^{-1},\$\$ \$\$w_k \leftarrow \big\[(X^\top X) \circ (Y^\top
Y)\big\]^{-1} \big(x_s^\top B_k y_s\big)\_{s=1}^d,\$\$ \\x_s\\, \\y_s\\
the columns. Each step minimises \\L\\ over its block exactly, so \\L\\
does not increase; `hist` holds \\L\\ after each sweep. Start: \\X = Y\\
the classical scaling of the mean scalar products \\\bar B = K^{-1}
\sum_k B_k\\ (the leading eigenvectors times the square roots of their
eigenvalues), \\W = 1\\. Stop when \\L\_{t-1} - L_t \le \mathrm{tol}
\cdot L\_{t-1}\\ (\\L_0\\ at the start) or after `maxit` sweeps; `conv`
is `TRUE` exactly when the criterion stopped it.

**Result.** With symmetric \\B_k\\, \\X\\ and \\Y\\ usually converge to
the same columns up to scale, but this is not enforced during the
sweeps. The configuration returned is \\X\\, each column scaled to sum
of squares \\n\\ and signed so that its entry of largest absolute value
(the first such) is positive (a convention of this function), and the
weights are then refitted by least squares with \\Y = X\\, \\w_k =
\[(X^\top X) \circ (X^\top X)\]^{-1} (x_s^\top B_k x_s)\_s\\. `strain`
is \\\sum_k \lVert B_k - X W_k X^\top \rVert_F^2 / \sum_k \lVert B_k
\rVert_F^2\\ for that final pair, and `stress` is \\\sum_k \sum\_{i,j}
(\delta^{(k)}\_{ij} - d^{(k)}\_{ij})^2\\ over all ordered pairs with
\\d^{(k)}\\ from \\\max(w\_{ks}, 0)\\. Weights are not constrained to be
non-negative: a negative weight says the model does not fit that
individual.

**Assumptions and limits.** The dimensions are identified (up to order
and scale) when the individuals' weight patterns differ; there is no
rotation freedom then. The loss is that of scalar products (strain), not
of distances (stress) as in `smacof::smacofIndDiff()`, so the two give
different solutions. A local minimum may be found. The matrices must be
symmetric, finite and of one size; mean scalar products with fewer than
`ndim` positive eigenvalues, or a step that meets a singular system, are
refused. Each sweep is \\O(K n^2 d)\\.

**Notation.** Subjects \\k\\, stimuli \\i\\, the double-centred matrices
\\B_k\\, the group space \\X\\ and the subject weights \\w_k\\, as in
the steps above.

**Assumptions.** Every subject's distances are those of one group space
with its dimensions stretched by subject weights; the dimensions are
identified (no rotation) when the weights differ across subjects, up to
order and sign.

## References

Carroll, J. D. and Chang, J.-J. (1970). Analysis of individual
differences in multidimensional scaling via an N-way generalization of
"Eckart-Young" decomposition. *Psychometrika*, 35(3), 283-319.
[doi:10.1007/BF02310791](https://doi.org/10.1007/BF02310791)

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
X <- matrix(rnorm(20), 10)
D1 <- as.matrix(dist(X %*% diag(c(1, 0.5))))
D2 <- as.matrix(dist(X %*% diag(c(0.4, 1.2))))
indscl(list(D1, D2))$weights
#>           [,1]       [,2]
#> [1,] 0.2573689 0.54838299
#> [2,] 1.4824451 0.08774128
```
