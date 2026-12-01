# Additive constant for Euclidean dissimilarities

The smallest constant \\c\\ that, added to every dissimilarity off the
diagonal, makes the matrix Euclidean: the distances of points in at most
\\n - 2\\ dimensions (Cailliez 1983; Borg and Groenen 2005, section
19.3); or, with `type = "ma"`, the statistical constant of Messick and
Abelson (1956) for fallible data in `ndim` dimensions (Borg and Groenen
2005, section 19.4).

## Usage

``` r
addcst(D, type = "cailliez", ndim = 2, c0 = NULL, maxit = 100, tol = 1e-10)
```

## Arguments

- D:

  A symmetric matrix of dissimilarities, for `addcst()`.

- type:

  `"cailliez"` (the smallest Euclidean constant, the default) or `"ma"`
  (Messick-Abelson).

- ndim:

  With `type = "ma"`, the dimensionality \\r\\, from 1 to \\n - 2\\.
  Default 2.

- c0:

  With `type = "ma"`, the start \\c^{\[0\]}\\; `NULL` for the
  triangle-inequality constant.

- maxit, tol:

  With `type = "ma"`, the step limit and relative tolerance of the
  iteration: 100 and `1e-10` by default.

## Value

A list of class `addcst`: `c`, `D` (the dissimilarities plus \\c\\ off
the diagonal), `ev` (the eigenvalues of \\B^\*(c)\\, decreasing), `ev0`
(those of \\B^\*(0)\\) and `floor`; with `type = "ma"` also `type`,
`ndim`, `c0`, `cs` (the path \\c^{\[0\]}, c^{\[1\]}, \dots\\), `roots`
(both roots of the last quadratic), `iter` and `conv` (`floor` is
`FALSE`).

## Details

**Notation.** \\\Delta\\ the dissimilarities, \\\delta^\*\_{ij} =
\delta\_{ij} + c\\ off the diagonal and 0 on it, \\J = I - 11^\top/n\\
and \$\$B^\*(c) = -\tfrac{1}{2} J (\Delta^\*)^{(2)} J = B + 2 c B_r +
\tfrac{c^2}{2} J,\$\$ \\B\\ and \\B_r\\ the doubly centred
\\-\frac{1}{2}\delta^2\\ and \\-\frac{1}{2}\delta\\ (eq. 19.2).
\\\Delta^\*\\ is Euclidean exactly when \\B^\*(c)\\ is positive
semidefinite, and Cailliez (1983) shows that this holds for every \\c
\ge c^\*\\, \\c^\*\\ the largest real eigenvalue of \\\begin{pmatrix} 0
& 2B \\ -I & -4B_r \end{pmatrix}\\ (eq. 19.4).

**Algorithm.** \\c^\*\\ is found as the boundary of positive
semidefiniteness: bisection on \\c\\ between \\-\min\_{i \ne j}
\delta\_{ij}\\ (below it a dissimilarity turns negative) and an upper
value doubled from \\\max(1, \max \delta)\\ until \\B^\*\\ is positive
semidefinite, the test being the smallest eigenvalue (cyclic Jacobi) at
least \\-10^{-12}\\ times the largest absolute one; bisection stops at a
relative width \\10^{-13}\\. When the matrix is already Euclidean at the
lower end, that \\c\\ is returned with `floor = TRUE` (no smaller
constant keeps the dissimilarities non-negative). The \\2n \times 2n\\
non-symmetric eigenproblem is not solved; the two agree at the tolerance
of the test.

**Assumptions.** \\\Delta\\ symmetric (to \\10^{-10}\\), its diagonal
ignored. The constant is algebraic (error-free data): with fallible data
it is too large for the true dimensionality: see `type = "ma"`.

**Messick-Abelson constant** (`type = "ma"`). With error the \\n - r\\
small eigenvalues of \\B^\*(c)\\, \\r\\ = `ndim`, are assumed to scatter
around zero, so their sum is zero and the trace equals the sum of the
\\r\\ largest (eq. 19.5-19.6): \$\$\operatorname{tr} B^\*(c) =
\sum\_{k=1}^{r} q_k^\top B^\*(c)\\ q_k,\$\$ \\q_k\\ the unit
eigenvectors of the \\r\\ largest eigenvalues (eq. 19.7). With the
\\q_k\\ held fixed this is the quadratic \\a c^2 + b c + d = 0\\, \$\$a
= \tfrac{1}{2}\bigl(n - 1 - \textstyle\sum_k q_k^\top J q_k \bigr),\\ b
= 2\bigl(\operatorname{tr} B_r - \textstyle\sum_k q_k^\top B_r
q_k\bigr),\\ d = \operatorname{tr} B - \textstyle\sum_k q_k^\top B
q_k.\$\$ **Algorithm** (as the book describes it): start at
\\c^{\[0\]}\\ = `c0`, by default the constant that removes every
violation of the triangle inequality, \\\max(0, \max\_{i,j,k}
\delta\_{ij} - \delta\_{ik} - \delta\_{kj})\\ (p. 424; the book advises
a start too large rather than too small); take the eigenvectors of
\\B^\*(c^{\[k\]})\\ (cyclic Jacobi), solve the quadratic and keep its
larger real root as \\c^{\[k+1\]}\\ (the book discards the smaller root
because it leaves triangle inequalities violated); stop when
\\\|c^{\[k+1\]} - c^{\[k\]}\| \le\\ `tol` \\\max(1, \|c^{\[k\]}\|)\\ or
after `maxit` steps (`conv`); `maxit = 1` is the single step of the
book's example. No real root is refused with a request for a larger
`c0`. The result is an estimate: \\B^\*(c)\\ need not be positive
semidefinite (see `ev`), and a start that is too small can pick the
wrong eigenvectors. When the \\r\\-th and \\(r+1)\\-th eigenvalues tie,
the \\q_k\\ are not unique and the step depends on the Jacobi order.

Reproduces Borg and Groenen (2005) section 19.3: for the distances on a
circle of Table 19.1, \\c = 1.291\\; and section 19.4: for the grid of
Figure 19.3 with \\\delta = d - 1\\, \\c^{\[0\]} = 4\\ and \\r = 2\\ one
step gives the roots \\-0.55\\ and \\0.997\\, and the iteration reaches
the true \\c = 1\\.

## References

Cailliez, F. (1983). The analytical solution of the additive constant
problem. *Psychometrika*, 48(2), 305-308.
[doi:10.1007/BF02294026](https://doi.org/10.1007/BF02294026)

Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional Scaling:
Theory and Applications*, 2nd ed. Springer, section 19.3, pp. 418-419,
and section 19.4, pp. 420-424.
[doi:10.1007/0-387-28981-X](https://doi.org/10.1007/0-387-28981-X)

Messick, S. J. and Abelson, R. P. (1956). The additive constant problem
in multidimensional scaling. *Psychometrika*, 21(1), 1-15.
[doi:10.1007/bf02289083](https://doi.org/10.1007/bf02289083)

## See also

[`cmdsf()`](https://rootcoder007.github.io/crimlab/reference/cmdsf.md)
(its `ev` shows negative eigenvalues).

Other scaling:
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
[`webip()`](https://rootcoder007.github.io/crimlab/reference/webip.md),
[`wrdfsh()`](https://rootcoder007.github.io/crimlab/reference/wrdfsh.md)

## Examples

``` r
# Borg and Groenen (2005), Table 19.1: arcs on a unit circle
D <- matrix(c(0, pi, pi / 4, pi / 2, pi, 0, 3 * pi / 4, pi / 2,
              pi / 4, 3 * pi / 4, 0, 3 * pi / 4,
              pi / 2, pi / 2, 3 * pi / 4, 0), 4)
addcst(D)$c
#> [1] 1.290844
# section 19.4: a grid of nine points, distances minus 1
X <- expand.grid(1:3, 1:3)
G <- as.matrix(dist(X)) - 1
diag(G) <- 0
addcst(G, type = "ma", c0 = 4, maxit = 1)$roots
#> [1] -0.5506340  0.9969431
```
