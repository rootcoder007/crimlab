# Correspondence analysis

Correspondence analysis of a two-way table of counts (offences by area,
charges by court) or other non-negative numbers: the rows and columns as
points whose distances are chi-square distances between profiles, with
the inertia of each axis and the contributions of each point (Borg and
Groenen 2005, section 24.2; Greenacre 1984).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the map.

## Usage

``` r
corran(tbl)
```

## Arguments

- tbl:

  A non-negative numeric matrix (a two-way table).

## Value

A list of class `corran`: `sv`, `inertia`, `share`, `total`, `chisq`,
`df`, `rmass`, `cmass`, `rowp`, `rows`, `colp`, `cols`, `rin`, `cin`,
`rctr`, `rcor`, `cctr` and `ccor`.

## Details

**Notation.** \\F = (f\_{ij})\\ the \\I \times J\\ table, \\n = \sum
f\_{ij}\\, \\P = F/n\\, masses \\r = P1\\, \\c = P^\top 1\\, \\D_r\\,
\\D_c\\ their diagonal matrices.

**Estimator.** The SVD \$\$D_r^{-1/2} (P - r c^\top) D_c^{-1/2} = U \Phi
V^\top\$\$ (eq. 24.5), with the \\K \le \min(I, J) - 1\\ dimensions of
singular value \\\phi_k \> 10^{-12} \max(\phi_1, 1)\\ kept (\\\phi_1 \le
1\\, so a table independent up to rounding has none). Row standard
coordinates \\D_r^{-1/2} U\\ (`rows`), principal \\D_r^{-1/2} U \Phi\\
(`rowp`); columns likewise with \\D_c\\ and \\V\\ (`cols`, `colp`). Borg
and Groenen's row principal map (eq. 24.6) is `rowp` with `cols`.
Principal inertias \\\phi_k^2\\ sum to the total inertia \\\chi^2/n\\,
\\\chi^2\\ Pearson's statistic of independence on \\(I - 1)(J - 1)\\
degrees of freedom (`chisq`, `df`; the statistic is a test only for
counts).

**Contributions.** Row \\i\\: inertia `rin` \\= r_i d_i^2\\, \\d_i^2 =
\sum_k f\_{ik}^2\\ its squared chi-square distance to the centroid
(\\f\\ the principal coordinates); contribution to axis \\k\\ `rctr` \\=
r_i f\_{ik}^2 / \phi_k^2\\; share of its inertia on axis \\k\\ `rcor`
\\= f\_{ik}^2 / d_i^2\\. Columns likewise (`cin`, `cctr`, `ccor`).

**Conventions.** The sign of each axis is arbitrary. Rows and columns
with equal profiles get equal coordinates (distributional equivalence).
A row or column of zeros is refused, and so is a table of fewer than two
rows or columns or one whose rows and columns are exactly independent
(no dimension). Supplementary points, multiple and joint correspondence
analysis are not done.

**Algorithm.** One singular value decomposition of the matrix above.

**Assumptions.** The map is descriptive and assumes no model; the
chi-square statistic tests independence only for counts of independent
units.

Reproduces Borg and Groenen (2005) Tables 24.6 and 24.7 (crime rates of
10 U.S. states): singular values .195, .143, .123, .086, .014, .002.

## References

Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional Scaling:
Theory and Applications*, 2nd ed. Springer, section 24.2, pp. 526-537.
[doi:10.1007/0-387-28981-X](https://doi.org/10.1007/0-387-28981-X)

Greenacre, M. J. (1984). *Theory and Applications of Correspondence
Analysis*. Academic Press.

## See also

[`ctabx()`](https://rootcoder007.github.io/crimlab/reference/ctabx.md)
for the table and its residuals.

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
# Borg and Groenen (2005), Table 24.3: seats by country and faction
tbl <- matrix(c(8, 39, 25, 3, 13, 9, 30, 11, 2, 10, 7, 6, 39, 1, 2), 5,
              dimnames = list(c("BE", "DE", "IT", "LU", "NL"),
                              c("CD", "Soc", "Other")))
ca <- corran(tbl)
ca$share
#> [1] 0.97529295 0.02470705
plot(ca)
```
