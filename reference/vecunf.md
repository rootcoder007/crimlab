# Vector model of unfolding

Tucker's vector model for preferences or ratings of objects by
individuals: the objects are points and each individual a direction, so
that the projections of the points on an individual's direction
reproduce that individual's preferences (Borg and Groenen 2005, section
16.2). With `xs` the object configuration is given and only the
directions are fitted (external analysis).

## Usage

``` r
vecunf(
  P,
  ndim = 2,
  ctr = FALSE,
  xs = NULL,
  unit = FALSE,
  maxit = 500,
  tol = 1e-10
)
```

## Arguments

- P:

  A numeric matrix of preferences, objects by individuals.

- ndim:

  The dimensions. Default `2`.

- ctr:

  `TRUE` to centre each individual's preferences. Default `FALSE`.

- xs:

  `NULL` (internal analysis: the configuration is fitted), or a given
  object configuration (objects by dimensions).

- unit:

  `TRUE` for unit-length individual vectors (eq. 16.2). Default `FALSE`.

- maxit, tol:

  With `unit = TRUE`, the step limit and the relative tolerance on the
  loss. Defaults `maxit = 500`, `tol = 1e-10`.

## Value

A list of class `vecunf`: `coords`, `vectors`, `sv` (the singular
values, internal analysis), `rss` and `fit`; with `unit = TRUE` also
`rss0`, `iter` and `conv`.

## Details

**Estimator.** With \\P\\ the \\n \times N\\ preferences (objects by
individuals; larger = more preferred) minimise \$\$L(X; Y) = \lVert X
Y^\top - P \rVert^2\$\$ (eq. 16.1). Internal: \\P = K \Lambda L^\top\\,
\\X\\ the first `ndim` columns of \\K \Lambda\\ (`coords`), \\Y\\ those
of \\L\\ (`vectors`, orthonormal columns), the Eckart-Young solution;
any \\X M\\, \\Y M^{-\top}\\ fits as well (Borg and Groenen 2005, p.
340), so the scaling chosen here is a convention, not an estimate.
External: \\Y = P^\top X (X^\top X)^{-1}\\. `fit` \\= 1 - L / \lVert P
\rVert^2\\. With `ctr = TRUE` each individual's column is centred first
(the usual MDPREF practice; the book's loss is on \\P\\ as given).

**Unit-length vectors** (`unit = TRUE`, eq. 16.2): minimise \\L(X; Y)\\
subject to \\\operatorname{diag}(Y Y^\top) = \operatorname{diag}(I)\\,
every individual a unit vector \\y_j\\; the indeterminacy is then a
rotation only. Internal: the start is the sequential Mdpref solution
(Chang and Carroll 1969) as the book describes it, the SVD fit above
with each row of \\Y\\ divided by its length; its loss is `rss0`. From
there alternating least squares, each step lowering \\L\\: \\X = P Y
(Y^\top Y)^{-1}\\, then for every \\j\\ \$\$y_j = \arg\min\_{\lVert y
\rVert = 1} \lVert X y - p_j \rVert^2 = (X^\top X - \mu_j I)^{-1} X^\top
p_j,\$\$ \\\mu_j\\ below or at the smallest eigenvalue
\\\lambda\_{\min}\\ of \\X^\top X\\, the root of \\\sum_k g_k^2 /
(\lambda_k - \mu)^2 = 1\\, \\g = V^\top X^\top p_j\\ in the eigenvectors
\\V\\ (bisection; when \\g\\ has no weight on the eigenvectors of
\\\lambda\_{\min}\\ and the sum is at most 1 at \\\mu =
\lambda\_{\min}\\, those take the rest of the unit length), the global
minimum on the sphere. Stop when \\L\\ falls by at most `tol` times its
value, or after `maxit` steps (`conv`, `iter`). The result is a local
minimum; Schonemann and Borg (1983, cited by the book) show that the
model is testable and that the sequential Mdpref solution can mislead:
compare `rss0` and `rss`. External (`xs` given): only the \\y_j\\ step,
`rss0` being the unrestricted external loss. A column of \\P\\ with no
part in the first `ndim` dimensions has no direction and is refused.
Ordinal preferences are not done.

**Notation.** \\n\\ objects and \\N\\ individuals; \\P\\ the \\n \times
N\\ preferences and \\p_j\\ its column for individual \\j\\; \\X\\ the
\\n \times\\ `ndim` object coordinates (`coords`); \\Y\\ the \\N
\times\\ `ndim` directions (`vectors`) with rows \\y_j\\.

**Assumptions.** The preferences are numbers on an interval scale for
each individual (the fit is to their values, not their ranks), and each
individual's preference rises linearly along one direction of the object
space, with no ideal point at which it peaks (for that, see the
ideal-point models of unfolding).

## References

Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional Scaling:
Theory and Applications*, 2nd ed. Springer, section 16.2, pp. 336-342.
[doi:10.1007/0-387-28981-X](https://doi.org/10.1007/0-387-28981-X)

Tucker, L. R. (1960). Intra-individual and inter-individual
multidimensionality. In H. Gulliksen and S. Messick (eds.),
*Psychological Scaling: Theory and Applications*, 155-167. Wiley.

Chang, J. J. and Carroll, J. D. (1969). *How to use MDPREF, a computer
program for multidimensional analysis of preference data*. Computer
manual. Bell Labs, Murray Hill, NJ.

## See also

[`smunf()`](https://rootcoder007.github.io/crimlab/reference/smunf.md)
for the ideal-point model.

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
[`votagr()`](https://rootcoder007.github.io/crimlab/reference/votagr.md),
[`webip()`](https://rootcoder007.github.io/crimlab/reference/webip.md),
[`wrdfsh()`](https://rootcoder007.github.io/crimlab/reference/wrdfsh.md)

## Examples

``` r
set.seed(1)
P <- matrix(rnorm(40), 8)
v <- vecunf(P, ctr = TRUE)
v$fit
#> [1] 0.6595001
plot(v)

u <- vecunf(P, ctr = TRUE, unit = TRUE)
c(u$rss0, u$rss)
#> [1] 21.32937 10.84277
```
