# Fit a circle, ellipse, square, rectangle or rhombus to points

Finds the centre (and, optionally, dimension weights and a rotation) of
the \\l_p\\ ball that passes closest to the given points, by the
iterative majorisation of Van Deun and Groenen (2005): the variance of
the \\l_p\\ distances from the centre to the points is minimised.
`p = 2` fits a circle, `p = 1` a diamond, `p = Inf` a square; with
`weight = TRUE` an ellipse, rhombus or rectangle; with `rotate = TRUE`
rotated shapes.

## Usage

``` r
shpfit(
  z,
  p = 2,
  weight = FALSE,
  rotate = FALSE,
  wmin = 0.01,
  init = NULL,
  maxit = 1000,
  tol = 1e-10
)
```

## Arguments

- z:

  An \\n \times m\\ matrix of points, \\n \ge 3\\ (two columns with
  `weight = TRUE`).

- p:

  The Minkowski exponent, \\p \ge 1\\ (`Inf` allowed). Default 2.

- weight:

  `TRUE` to estimate dimension weights \\w_s\\ (default `FALSE`).

- rotate:

  `TRUE` to estimate an orthonormal matrix \\T\\ (default `FALSE`).

- wmin:

  The smallest weight allowed (their \\w\_{\min}\\). Default 0.01.

- init:

  `NULL` (the centroid of `z`) or a starting centre.

- maxit:

  The most iterations (default 1000).

- tol:

  The convergence tolerance on the largest change of a parameter between
  iterations (default 1e-10).

## Value

A list of class `shpfit`: `center`, `x`, `radius` (\\R\\), `loss`
(\\L\\), `var`, `svar`, `d` (the distances), `w`, `T`, `angle`, `p`,
`iter` and `conv`.

## Details

**Notation.** Points \\z_i\\, \\i = 1, \dots, n\\, in \\m\\ dimensions;
\\T\\ orthonormal with columns \\t_s\\; weights \\w_s\\ with \\\sum_s
w_s^2 = m\\, \\w_s \ge w\_{\min}\\; \\u\_{is} = x_s - w_s z_i^\top t_s\\
(their eq. 19) and \\d_i = (\sum_s \|u\_{is}\|^p)^{1/p}\\ (eq. 2;
\\\max_s \|u\_{is}\|\\ for `p = Inf`). Without `weight` and `rotate`,
\\w = 1\\ and \\T = I\\.

**Criterion.** \$\$L(x, T, W) = \sum\_{i=1}^n d_i^2 - \frac{1}{n}
\Big(\sum\_{i=1}^n d_i\Big)^2 = \sum_i (d_i - R)^2, \quad R =
\frac{1}{n}\sum_i d_i\$\$ (eqs. 4 and 18; Drezner, Steiner and
Wesolowsky 2002): the least-squares fit of \\d_i = R\\ over \\R\\ and
the shape parameters. `var` is \\L/n\\ and `svar` the scaled variance
\\L/(n R^2)\\, the variance of \\d_i / R\\ (their Figure 8 measure).

**Majorisation.** At the current \\x_0\\, with \\d\_{i0}\\ and \\R_0\\
its distances and mean, \\-(\sum d_i)^2/n \le -2 R_0 \sum_i d_i + k\\
(eq. 6) and, per point, \\d_i^2 \le \sum_s a\_{is} u\_{is}^2 - 2 \sum_s
u\_{is} u\_{is0} b^{(2)}\_{is} + c\\ and \\-d_i \le -\sum_s u\_{is}
u\_{is0} b^{(1)}\_{is}\\ (eqs. 7-12) with \$\$a\_{is} = \begin{cases}
\|u\_{is0}\|^{p-2}/d\_{i0}^{p-2} & 1 \le p \le 2 \\ 2(p-1) & 2 \< p \<
\infty \\ \|u\_{i\phi_1 0}\|/(\|u\_{i\phi_1 0}\| - \|u\_{i\phi_2 0}\|) &
p = \infty \end{cases}\$\$ \\b^{(1)}\_{is} =
\|u\_{is0}\|^{p-2}/d\_{i0}^{p-1}\\ (for `p = Inf`, \\1/\|u\_{is0}\|\\ on
the dimension of the largest \\\|u\_{is0}\|\\, else 0), \\b^{(2)}\_{is}
= 0\\ for \\p \le 2\\, \\a\_{is} - \|u\_{is0}\|^{p-2}/d\_{i0}^{p-2}\\
for \\2 \< p \< \infty\\, and for `p = Inf` \\a\_{is}\\ except \\a\_{is}
\|u\_{i\phi_2 0}\|/\|u\_{i\phi_1 0}\|\\ on \\\phi_1\\, \\\phi_1,
\phi_2\\ the dimensions of the two largest \\\|u\_{is0}\|\\. With
\\b\_{is} = (R_0 b^{(1)}\_{is} + b^{(2)}\_{is}) u\_{is0}\\, \\L \le
\sum\_{is} a\_{is} u\_{is}^2 - 2 \sum\_{is} u\_{is} b\_{is} + k\\ (eqs.
13 and 20), minimised over the centre by \$\$x_s^+ = \frac{\sum_i
(a\_{is} w_s z_i^\top t_s + b\_{is})}{\sum_i a\_{is}}\$\$ (eq. 22; eq.
15 when \\w = 1, T = I\\). Without `weight` and `rotate` the relaxed
update \\2x^+ - x_0\\ is taken (their Step 4). With `weight`, \\c_s =
\sum_i a\_{is} (z_i^\top t_s)^2\\, \\r_s = \sum_i z_i^\top t_s (x_s
a\_{is} - b\_{is})\\, \\q = w_0 + (r - C w_0)/\max_s c_s\\ and \\w =
\sqrt{m}\\ q/\lVert q \rVert\\; a weight below `wmin` is set to `wmin`
and the other to \\\sqrt{m - w\_{\min}^2}\\ (eqs. 24-28). With `rotate`,
\\C_s = w_s^2 \sum_i a\_{is} z_i z_i^\top\\, \\r_s = w_s \sum_i z_i (x_s
a\_{is} - b\_{is})\\, \\p_s = \lambda_s t\_{s0} + r_s - C_s t\_{s0}\\
(\\\lambda_s\\ the largest eigenvalue of \\C_s\\) and \\T = K L^\top\\
from the singular value decomposition \\P = K \Phi L^\top\\ (eqs.
29-31). The order per iteration is centre, weights, rotation (the
Appendix algorithm, the coefficients taken at the start of the
iteration).

## Algorithm and conventions

Start: the centroid of `z` (or `init`), \\w = 1\\, \\T = I\\ (the paper
writes \\W^{(0)} = m^{1/2} I\\, which breaks its own constraint \\\sum_s
w_s^2 = m\\; \\I\\ is used). The iteration stops when no coordinate of
the centre, weight or element of \\T\\ changes by `tol` (the paper
checks the centre only) or after `maxit` steps. Repairs as in the paper,
with \\\epsilon = 10^{-10} \max \|z\|\\: for \\p \le 2\\, \\\|u\_{is0}\|
\< \epsilon\\ enters \\a\_{is}\\ as \\\epsilon\\; for `p = Inf` a gap of
the two largest \\\|u\|\\ at most \\\epsilon\\ gives \\a = (\|u\_{\phi_1
0}\| + \epsilon)/\epsilon\\; a point at the centre has its \\\|u\|\\ set
to \\\epsilon\\. Each iteration is \\O(n m^2)\\. For `p = 1` a point on
a corner of the diamond has \\u\_{is} = 0\\ on one axis, the repair
makes \\a\_{is}\\ large and the steps short: tens of thousands of
iterations may be needed (raise `maxit`). The criterion does not
increase from step to step (Groenen, Mathar and Heiser 1995 for the
relaxed update), but the result is a stationary point from one start:
\\L\\ is not convex and with `weight` or `rotate` several starts
(`init`) are advised; the paper used 200. \\T\\ is orthonormal, so it
may be a reflection: `angle` (degrees, anticlockwise, \\\[0, 360)\\) is
`NA` then and for \\m \ne 2\\. The centre is reported both in the
transformed space (`x`) and in the coordinates of `z` (`center`, \\T
W^{-1} x\\). Reproduces Van Deun and Groenen (2005), Table 2 (the nine
points of their Table 1: minimum variance 0.19883320109211).

## References

Van Deun, K. and Groenen, P. J. F. (2005). Majorization algorithms for
inspecting circles, ellipses, squares, rectangles, and rhombi.
*Operations Research*, 53(6), 957-967.
[doi:10.1287/opre.1050.0253](https://doi.org/10.1287/opre.1050.0253)

Drezner, Z., Steiner, S. and Wesolowsky, G. O. (2002). On the circle
closest to a set of points. *Computers and Operations Research*, 29(6),
637-650.
[doi:10.1016/s0305-0548(99)00105-7](https://doi.org/10.1016/s0305-0548%2899%2900105-7)

Groenen, P. J. F., Heiser, W. J. and Meulman, J. J. (1999). Global
optimization in least-squares multidimensional scaling by distance
smoothing. *Journal of Classification*, 16(2), 225-254.
[doi:10.1007/s003579900055](https://doi.org/10.1007/s003579900055)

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
[`optcls()`](https://rootcoder007.github.io/crimlab/reference/optcls.md),
[`ordirt()`](https://rootcoder007.github.io/crimlab/reference/ordirt.md),
[`ordocl()`](https://rootcoder007.github.io/crimlab/reference/ordocl.md),
[`procrs()`](https://rootcoder007.github.io/crimlab/reference/procrs.md),
[`scboot()`](https://rootcoder007.github.io/crimlab/reference/scboot.md),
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
z <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
           c(2, -1, 10, -10, 9, -5, 7, -7, 1))
f <- shpfit(z)
f$center
#> [1] -0.05219741 -0.10643384
f$var
#> [1] 0.1988332
shpfit(z, p = Inf, rotate = TRUE)$angle
#> [1] 359.6144
```
