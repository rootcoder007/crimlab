# SMACOF stress minimisation

Metric scaling by majorisation (de Leeuw 1977): each step is the Guttman
transform \\X \leftarrow V^{+} B(X) X\\ with \\V = \mathrm{diag}(W 1) -
W\\, until the raw stress \\\frac{1}{2} \sum w\_{ij} (d\_{ij} -
\delta\_{ij})^2\\ changes by less than `tol`.

## Usage

``` r
smacf(
  D,
  ndim = 2,
  maxit = 300,
  tol = 1e-06,
  w = NULL,
  init = NULL,
  cons = NULL,
  nstart = 1,
  p = 2,
  seed = 42,
  smooth = 0,
  eps0 = NULL,
  upd = "exact",
  relax = FALSE
)
```

## Arguments

- D:

  A symmetric matrix of dissimilarities.

- ndim:

  The number of dimensions (default 2).

- maxit:

  The most steps (default 300).

- tol:

  The convergence tolerance on the change in stress (default 1e-6).

- w:

  `NULL` for equal weights, or a matrix of weights.

- init:

  `NULL` for a random start (normal, from `seed` as
  [`set.seed()`](https://rdrr.io/r/base/Random.html) takes it), or a
  starting configuration.

- cons:

  `NULL`, or an n by q matrix \\E\\ of external variables: the
  configuration is restricted to \\X = E C\\ (confirmatory MDS).

- nstart:

  The number of starts; the lowest stress is kept (default 1).

- p:

  The Minkowski exponent, \\p \ge 1\\ (2 is Euclidean, 1 city block,
  `Inf` the dominance metric). Default 2.

- seed:

  The seed of the random starts, as
  [`set.seed()`](https://rdrr.io/r/base/Random.html) takes it (default
  42).

- smooth:

  The number \\R\\ of distance-smoothing stages run before the fit
  (Groenen, Heiser and Meulman 1999); 0 (the default) for none, 20 as in
  their experiments.

- eps0:

  `NULL` (the default: the rule above) or the first smoothing value
  \\\varepsilon_0\\ (with `smooth`).

- upd:

  `"exact"`, `"bound"` (their eq. 22) or `"auto"` (eq. 22 when \\n \>
  50\\). Default `"exact"`.

- relax:

  `TRUE` to try the relaxed update \\2X^+ - Y\\ (default `FALSE`).

## Value

A list of class `smacf`: `coords`, `stress` (raw stress), `iter` and
`conv`; with the options also `p` (and `smooth` and the
\\\varepsilon_0\\ used, `eps0`, when above 0), with `cons` `C` (and at
\\p = 2\\ `lackfit` and `lackcon`), with `nstart > 1` `starts`, `nlocal`
and `nexp`.

## Details

**Notation.** Dissimilarities \\\delta\_{ij}\\ of \\n\\ objects, weights
\\w\_{ij}\\ (1 without `w`), \\X\\ the \\n \times d\\ configuration and
\\d\_{ij}(X)\\ its distances; \\B(X)\_{ij} = -w\_{ij} \delta\_{ij} /
d\_{ij}(X)\\ for \\i \ne j\\ and \\d\_{ij} \> 0\\, \\B\_{ii} = -\sum\_{j
\ne i} B\_{ij}\\.

**Algorithm.** From the start, Guttman transforms with \\V^{+}\\ the
pseudo-inverse of \\V\\ (eigenvalues at the tolerance of Armadillo's
`pinv()`: \\n \max \sigma \epsilon\\); the stress never increases
(majorisation); the loop stops when the stress decreases by less than
`tol` or after `maxit` steps.

**Assumptions.** A local minimum from one start; the solution is defined
up to rotation, reflection and translation.

**Options.** With `cons`, `p` other than 2 or `nstart` above 1 the fit
is the majorisation of De Leeuw and Heiser (1980) and Groenen, Mathar
and Heiser (1995), as Borg and Groenen (2005, sections 10.3, 13.4 and
17.2) present it. With \\d\_{ij}(X) = (\sum_s \|x\_{is} -
x\_{js}\|^p)^{1/p}\\, the raw stress \\\sigma_r(X) = \sum\_{i\<j}
w\_{ij} (\delta\_{ij} - d\_{ij}(X))^2\\ is majorised at the current
\\Z\\ by \$\$\tau(X, Z) = \eta\_\delta^2 + \sum_s x_s^\top A_s x_s - 2
\sum_s x_s^\top g_s,\$\$ \\A_s\\ the weighted Laplacian of \\a\_{ijs} =
\|z\_{is} - z\_{js}\|^{p-2} d\_{ij}(Z)^{2-p}\\ (by Hoelder,
\\d\_{ij}(X)^2 \le \sum_s a\_{ijs} (x\_{is} - x\_{js})^2\\) and
\\g\_{is} = \sum_j w\_{ij} \delta\_{ij} \mathrm{sign}(z\_{is} - z\_{js})
\|z\_{is} - z\_{js}\|^{p-1} / d\_{ij}(Z)^{p-1}\\ (the supporting
hyperplane of the norm at Z). Each step takes \\x_s = (A_s +
11^\top/n)^{-1} g_s\\; at \\p = 2\\, \\A_s = V\\ and this is the Guttman
transform. Coordinate differences below \\10^{-10}\\ times the largest
dissimilarity enter \\a\_{ijs}\\ as that bound (the bound stays valid).
With `cons`, \\E\\ is column-centred (a constant column is refused: it
moves no point) and each step takes \\c_s = (E^\top A_s E)^{+} E^\top
g_s\\, \\x_s = E c_s\\: the minimum of \\\tau\\ over \\X = E C\\ (Borg
and Groenen 2005, eq. 10.3), the start projected onto \\X = E C\\.
Stress never increases. At \\p = 2\\ the result splits the raw stress
(eq. 10.2) into `lackfit` \\= \eta\_\delta^2 - \mathrm{tr}\\\bar X^\top
V \bar X\\ and `lackcon` \\= \mathrm{tr}(X - \bar X)^\top V (X - \bar
X)\\, \\\bar X\\ the Guttman transform of the solution. Each start is a
normal configuration drawn from `seed` (the first is `init` when given);
`starts` holds the stress of each, `nlocal` the number of distinct
values (relative \\10^{-6}\\) and `nexp` the estimate \\n_m (n_s - 1) /
(n_s - n_m - 2)\\ of the number of local minima (Boender 1984; Borg and
Groenen 2005, eq. 13.1), `NA` unless \\n_s \> n_m + 2\\. Ordinal
transformations in this form are not done (see
[`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md)).

## Exponents above 2 and the dominance metric

For \\2 \< p \< \infty\\ the Hessian of \\d^2(t) = (\sum_s
\|t_s\|^p)^{2/p}\\ has largest eigenvalue at most \\2(p - 1)\\ (Groenen,
Heiser and Meulman 1999, sec. 3.2; the bound used follows from the
two-point inequality of Bonami 1970, Théorème 3, p. 376, and Gross 1975,
Theorem 3, p. 1068, and the 2-uniform smoothness of Ball, Carlen and
Lieb 1994, Theorem 1, p. 465), so with \\u = z_i - z_j\\
\$\$d\_{ij}^2(X) \le (p - 1) \sum_s t_s^2 - 2 \sum_s t_s u_s \Big(p -
1 - \frac{\|u_s\|^{p-2}}{d\_{ij}^{p-2}(Z)}\Big) + c\_{ij}\$\$ (their eq.
11 with \\a = \lambda/2\\), \\t_s = x\_{is} - x\_{js}\\. For \\p =
\infty\\, with \\v_1 \ge v_2\\ the two largest \\\|u_s\|\\ (the first on
dimension \\\phi_1\\), \\a = v_1/(v_1 - v_2)\\ and \$\$d\_{ij}^2(X) \le
a \sum_s t_s^2 - 2 a \Big(\sum\_{s \ne \phi_1} t_s u_s + t\_{\phi_1} v_2
\operatorname{sign}(u\_{\phi_1})\Big) + c\_{ij}\$\$ (eq. 12), which
touches \\d^2\\ at \\u\\ and at \\u\\ with its two largest entries
swapped; it is a valid bound for every \\t\\. When \\v_1 - v_2\\ is
below \\g = 10^{-3} \max_s \|u_s\|\\ (plus the tiny bound above),
\\v_1\\ is replaced by \\v_2 + g\\: the bound is then tight at that
point instead of \\u\\ (the paper adds a small constant the same way),
so a step may raise stress slightly; the lowest stress met is returned.
The term \\-d\_{ij}(X)\\ is bounded by its supporting hyperplane (eq. 9:
\\-\sum_s t_s \operatorname{sign}(u_s) \|u_s\|^{p-1}/d\_{ij}^{p-1}(Z)\\;
for \\p = \infty\\ the term
\\-t\_{\phi_1}\operatorname{sign}(u\_{\phi_1})\\). The update is as
above, \\x_s = (A_s + 11^\top/n)^{-1} g_s\\ (their eq. 18).

## Distance smoothing

With `smooth` \\= R \> 0\\ each absolute coordinate difference is
replaced by the smoother (Groenen, Heiser and Meulman 1999, eq. 5)
\$\$h\_\varepsilon(t) = \begin{cases} t^2/(2\varepsilon) +
\varepsilon/2, & \|t\| \< \varepsilon \\ \|t\|, & \|t\| \ge \varepsilon
\end{cases}\$\$ so that \\d\_{ij}(X \mid \varepsilon) = (\sum_s
h\_\varepsilon^p(x\_{is} - x\_{js}))^{1/p}\\ (eq. 7) and the smoothed
stress \\\sum\_{i\<j} w\_{ij} (\delta\_{ij} - d\_{ij}(X \mid
\varepsilon))^2\\ (eq. 8) has fewer local minima for large
\\\varepsilon\\. Stage \\r = 1, \dots, R\\ minimises it with
\\\varepsilon_r = \varepsilon_0 (R - r + 1)/R\\ from the previous
stage's solution, and the ordinary fit follows from the last.
\\\varepsilon_0 = 0.6922 \sqrt{p} \max_i \sum_j w\_{ij} \delta\_{ij} /
\sum_j w\_{ij}\\, at most \\\varepsilon\_{\max} = 2 m^{-1/p} \max
\delta\_{ij}\\ (\\m\\ = `ndim`; for \\p = \infty\\,
\\\varepsilon\_{\max}\\), the paper's choice. Each stage is a
majorisation (Appendix C): the bounds above are applied to \\v_s =
h\_\varepsilon(u_s)\\ in place of \\\|u_s\|\\ (Hoelder for \\p \le 2\\),
then \\h\_\varepsilon^2(t) \le 2t^2 - 2t(2u - h\_\varepsilon(u)
h\_\varepsilon'(u)) + c\\ (the second derivative of \\h\_\varepsilon^2\\
is at most 4) and \\-h\_\varepsilon(t) \le -t h\_\varepsilon'(u) + c\\
(convexity); for \\p = \infty\\ the gap repair uses \\g = \varepsilon\\
(Appendix C). The constants are the tight ones (\\p - 1\\ and 2; the
paper writes \\\lambda\\ and \\\kappa\\, twice as large, in Appendix C),
which give the same fixed points with larger steps. `stress` and `iter`
are those of the final, unsmoothed fit. Smoothing raises the chance of
the global minimum; it does not guarantee it: for the dominance metric
on a five-object example in the tests, 100 smoothed starts end at stress
0.304 (100 plain starts: 0.379) while the global minimum, 0.098, which
the iteration keeps once near it, has a narrow basin. The paper reports
the same for this metric (section 5.2: with the dominance distance
smoothing did worse than KYST, which approximates it by \\p = 21\\);
here no \\\varepsilon_0\\ from 0.08 to 1 times \\\varepsilon\_{\max}\\
(`eps0`) changes it, while smoothing with `p = 21` and refining with
`p = Inf` from that solution (`init`) reaches 0.098: a remedy in the
spirit of their remark, not a method of the paper.

## Faster updates

`upd = "bound"` replaces the solve of \\x_s = (A_s + 11^\top/n)^{-1}
g_s\\ by one more majorisation (their Appendix B, eqs. 19-22): with
\\\lambda = 2 \max_i a\_{ii}\\, an upper bound of the largest eigenvalue
of \\A_s\\ by Gerschgorin's theorem, \$\$x_s = \lambda^{-1}\big(g_s +
(\lambda I - A_s) y_s\big),\$\$ \\y_s\\ the current coordinates: no
linear system, more iterations, stress still non-increasing. `"auto"`
takes it when \\n \> 50\\, as their algorithm does. `relax = TRUE` tries
the relaxed update \\2X^+ - Y\\ (De Leeuw and Heiser 1980) at each step
and keeps it when its stress is the lower (so the descent property is
kept). Neither applies with `cons`. `eps0` sets \\\varepsilon_0\\ of the
smoothing schedule in place of the rule above.

## References

de Leeuw, J. (1977). Applications of convex analysis to multidimensional
scaling. In J. R. Barra, F. Brodeau, G. Romier and B. Van Cutsem (eds.),
*Recent Developments in Statistics*, 133-146. North-Holland, Amsterdam.
Reprinted (2005), UCLA Department of Statistics Papers,
<https://escholarship.org/uc/item/7wg0k7xq>.

Ball, K., Carlen, E. A. and Lieb, E. H. (1994). Sharp uniform convexity
and smoothness inequalities for trace norms. *Inventiones Mathematicae*,
115(1), 463-482.
[doi:10.1007/BF01231769](https://doi.org/10.1007/BF01231769)

Bonami, A. (1970). Étude des coefficients de Fourier des fonctions de
\\L^p(G)\\. *Annales de l'Institut Fourier*, 20(2), 335-402.
[doi:10.5802/aif.357](https://doi.org/10.5802/aif.357)

Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional
Scaling*, 2nd ed. Springer.
[doi:10.1007/0-387-28981-X](https://doi.org/10.1007/0-387-28981-X)

De Leeuw, J. and Heiser, W. J. (1980). Multidimensional scaling with
restrictions on the configuration. In P. R. Krishnaiah (ed.),
*Multivariate Analysis*, Vol. V, 501-522. North-Holland.

Groenen, P. J. F., Mathar, R. and Heiser, W. J. (1995). The majorization
approach to multidimensional scaling for Minkowski distances. *Journal
of Classification*, 12(1), 3-19.
[doi:10.1007/bf01202265](https://doi.org/10.1007/bf01202265)

Groenen, P. J. F., Heiser, W. J. and Meulman, J. J. (1999). Global
optimization in least-squares multidimensional scaling by distance
smoothing. *Journal of Classification*, 16(2), 225-254.
[doi:10.1007/s003579900055](https://doi.org/10.1007/s003579900055)

Gross, L. (1975). Logarithmic Sobolev inequalities. *American Journal of
Mathematics*, 97(4), 1061-1083.
[doi:10.2307/2373688](https://doi.org/10.2307/2373688)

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
[`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md),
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
smacf(D)$stress
#> [1] 6.626513
# confirmatory: coordinates linear in two external scales
E <- matrix(rnorm(20), 10)
smacf(D, cons = E)$C
#>          [,1]        [,2]
#> [1,] 1.227638 -1.67331968
#> [2,] 1.607935 -0.02895852
smacf(D, p = 1, nstart = 3)$starts
#> [1] 21.26900 31.62982 32.65848
smacf(D, p = Inf, smooth = 5)$stress
#> [1] 13.71952
```
