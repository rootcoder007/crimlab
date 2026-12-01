# SMACOF unfolding

Unfolding by SMACOF (Borg and Groenen 2005, chapter 14): respondents and
stimuli are embedded in one space by Guttman transforms of the joint
configuration, with weight 1 between a respondent and a stimulus whose
dissimilarity is observed and 0 otherwise (within each set and for
missing cells). The stress never increases. The start is normal from
seed 42, as [`set.seed()`](https://rdrr.io/r/base/Random.html) takes it.

## Usage

``` r
smunf(
  D,
  ndim = 2,
  maxit = 300,
  tol = 1e-06,
  type = "ratio",
  pen = NULL,
  xs = NULL,
  cond = "matrix"
)
```

## Arguments

- D:

  A respondent-by-stimulus matrix of dissimilarities, `NA` for missing.

- ndim:

  The number of dimensions (default 2).

- maxit:

  The most steps (default 300).

- tol:

  The convergence tolerance on the change in stress (default 1e-6).

- type:

  `"ratio"` (the dissimilarities are fitted as they are), `"interval"`
  (d-hats \\\hat d\_{ij} = b(\delta\_{ij} + t)\\, \\t\\ and \\b \> 0\\
  estimated) or `"ordinal"` (d-hats non-negative and non-decreasing in
  \\\delta\\). Default `"ratio"`.

- pen:

  `NULL` (the default: no penalty), or `c(lambda, omega)` for the
  PREFSCAL penalty of Busing, Groenen and Heiser (2005) with
  `type = "interval"` or `"ordinal"`; `c(0.5, 0.5)` is their
  recommendation.

- xs:

  `NULL` (the default: respondents and stimuli are both placed), or the
  stimulus coordinates (stimuli by `ndim`) held fixed: external
  unfolding, only the respondents are placed.

- cond:

  `"matrix"` (one transformation for all cells) or `"row"` (one per
  respondent, with `type = "ordinal"`; the penalty is then eq. 15.6).
  Default `"matrix"`.

## Value

A list of class `smunf`: `xr` (respondents by dimensions), `xs` (stimuli
by dimensions), `stress` (\\\sigma\\), `iter` and `conv`. With the
options also `nstress` (\\\sigma_n\\), `pstress` (\\\sigma_p\\, `NA`
without `pen`), `dhat`, `int` (\\b t\\), `slope` (\\b\\) and `nu`;
`stress` is then the raw stress of the d-hats.

## Details

**Notation.** \\\delta\_{ij} \ge 0\\ the dissimilarity of respondent \\i
= 1, \dots, r\\ to stimulus \\j = 1, \dots, c\\, observed on the cells
\\O\\; the joint configuration \\X\\ stacks the \\r\\ respondent rows
\\x_i\\ over the \\c\\ stimulus rows \\z_j\\ (\\N = r + c\\ points in
\\d\\ = `ndim` dimensions); \\W\\ is the symmetric \\N \times N\\ matrix
with \\w = 1\\ for a respondent-stimulus pair in \\O\\ and 0 otherwise,
\\\Delta\\ holds \\\delta\\ in those cells, and \\V = \mathrm{diag}(W
\mathbf{1}) - W\\.

**Objective and step.** The raw stress \$\$\sigma(X) = \sum\_{(i,j) \in
O} (\delta\_{ij} - \lVert x_i - z_j \rVert)^2 = \tfrac12 \sum\_{k,l}
w\_{kl} (\Delta\_{kl} - d\_{kl}(X))^2\$\$ is minimised by the Guttman
transform of
[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md),
\$\$X^{(t+1)} = V^{+} B(X^{(t)}) X^{(t)}, \quad B\_{kl} = -\frac{w\_{kl}
\Delta\_{kl}}{d\_{kl}(X)}\\ (k \ne l,\\ d\_{kl} \> 10^{-12}), \quad
B\_{kk} = -\sum\_{l \ne k} B\_{kl},\$\$ \\V^{+}\\ the Moore-Penrose
inverse (singular values below \\N \cdot s\_{\max} \cdot \epsilon\\
dropped). With \\\delta \ge 0\\ this is the majorisation step of de
Leeuw (1977), so \\\sigma(X^{(t+1)}) \le \sigma(X^{(t)})\\. The
iteration stops when \\\sigma\\ changes by less than `tol` in absolute
value, or after `maxit` steps; `conv` is `TRUE` exactly when the
criterion stopped it.

**Without the options.** No penalty against degenerate solutions
(PREFSCAL), no transformation of the data, no row-conditional stress and
no random restarts; the solution is a local minimum from one start and
is defined up to rotation, reflection and translation. A respondent or
stimulus with no observed cell, and a negative or infinite \\\delta\\,
are refused. Each step is \\O(N^2 d)\\ after one \\O(N^3)\\
pseudo-inverse.

**Assumptions.** Those of
[`mlsmu()`](https://rootcoder007.github.io/crimlab/reference/mlsmu.md):
distances in one common space with errors of equal variance; a local
minimum from one start.

## Options

With `type = "interval"` or `"ordinal"`, `pen`, `xs` or `cond` the fit
is a block relaxation over the observed cells \\(i, j)\\. The
configuration step is one Guttman transform of the joint configuration
for the current d-hats (weights 1 on observed respondent-stimulus cells
and 0 elsewhere); with `xs` fixed it is the majorisation update of each
respondent, \\x_i \leftarrow m_i^{-1} \sum_j (z_j + \hat d\_{ij} (x_i -
z_j) / d\_{ij})\\, \\m_i\\ its observed cells (Borg and Groenen 2005,
section 16.1). The transformation step (interval) chooses \\t \ge -\min
\delta\\ (d-hats non-negative) and \\b = \sum d^2 / \sum (\delta + t)
d\\, which minimises normalised stress \$\$\sigma_n = \frac{\sum (\hat
d\_{ij} - d\_{ij})^2}{\sum \hat d\_{ij}^2} = 1 - \frac{(\sum g\_{ij}
d\_{ij})^2}{\sum g\_{ij}^2 \sum d\_{ij}^2}, \quad g = \delta + t,\$\$
and with `pen` the penalised stress (Borg and Groenen 2005, eq. 15.5)
\$\$\sigma_p = \sigma_n^\lambda \left(1 + \frac{\omega}{\nu^2(\hat
d)}\right),\$\$ \\\nu\\ the variation coefficient of the d-hats
(standard deviation with divisor \\K\\, the number of observed cells,
over the mean, eq. 15.4), which grows without bound as the d-hats become
constant, the degenerate solution. \\t\\ is searched on 201 points of
\\\[-\min\delta, -\min\delta + 100\\\mathrm{range}(\delta)\]\\
(quadratic spacing) and refined by golden section; the current \\t\\ is
kept unless a lower value is found, so the criterion never increases.
Iteration stops when it changes by a relative `tol`. Without `pen`,
interval unfolding tends to the degenerate solution of constant d-hats
(Borg and Groenen 2005, section 14.4); the penalty is there to prevent
it. This is the unconditional penalty (one transformation for all
cells).

**Ordinal and row-conditional** (`type = "ordinal"`, `cond`). The d-hats
\\g\\ lie in the cone \\C\\ of non-negative vectors that are
non-decreasing in \\\delta\\ within each group (all cells, or each row
with `cond = "row"`), tied \\\delta\\ in a group sharing one d-hat (the
secondary approach to ties). The transformation step lowers \$\$F(g) =
\sigma_n(g)^\lambda \\ \frac{1}{G} \sum\_{h=1}^{G} \left(1 +
\frac{\omega}{\nu^2(g_h)}\right),\$\$ \\G = 1\\ (eq. 15.5) or \\G = r\\,
\\g_h\\ the d-hats of row \\h\\ (eq. 15.6, \\\sigma_n\\ over all cells);
without `pen`, \\F = \sigma_n\\ (\\\lambda = 1\\, no penalty factor).
\\F\\ is scale free in \\g\\; with \\\nu^2(g_h) = m_h \sum g^2 / (\sum
g)^2 - 1\\ over the \\m_h\\ cells of the group, its gradient is taken in
closed form and one projected-gradient step is made, \\g \leftarrow
\Pi_C(g - a \nabla F)\\, the step \\a\\ halved (at most 60 times) until
\\F\\ falls and doubled after each success; \\\Pi_C\\ is the
least-squares projection, pool-adjacent-violators on the tie blocks of
each group followed by \\\max(0, \cdot)\\. Then \\g\\ is scaled by
\\\sum d^2 / \sum g d\\, as for interval d-hats. The start is \\g =
\delta\\. This minimises the PREFSCAL criterion by block relaxation; the
iterations are not those of the PREFSCAL program (Busing, Groenen and
Heiser 2005), which uses another majorisation, and the solution is a
local minimum. With `pen`, a row (`cond = "row"`) with fewer than two
distinct observed \\\delta\\ is refused (its \\\nu\\ is 0). Without
`pen` ordinal unfolding tends to the degenerate solution. `int` and
`slope` are `NA`; with `cond = "row"` `nur` holds \\\nu(g_h)\\ per row.
Spline transformations and row-conditional ratio or interval d-hats are
not done.

## References

de Leeuw, J. (1977). Applications of convex analysis to multidimensional
scaling. In J. R. Barra, F. Brodeau, G. Romier and B. Van Cutsem (eds.),
*Recent Developments in Statistics*, 133-146. North-Holland, Amsterdam.
Reprinted (2005), UCLA Department of Statistics Papers,
<https://escholarship.org/uc/item/7wg0k7xq>.

Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional
Scaling*, 2nd ed. Springer.
[doi:10.1007/0-387-28981-X](https://doi.org/10.1007/0-387-28981-X)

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
[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md),
[`udscl()`](https://rootcoder007.github.io/crimlab/reference/udscl.md),
[`unfstr()`](https://rootcoder007.github.io/crimlab/reference/unfstr.md),
[`vecunf()`](https://rootcoder007.github.io/crimlab/reference/vecunf.md),
[`votagr()`](https://rootcoder007.github.io/crimlab/reference/votagr.md),
[`webip()`](https://rootcoder007.github.io/crimlab/reference/webip.md),
[`wrdfsh()`](https://rootcoder007.github.io/crimlab/reference/wrdfsh.md)

## Examples

``` r
set.seed(1)
smunf(matrix(runif(12), 3), maxit = 20)$stress
#> [1] 0.1938131
```
