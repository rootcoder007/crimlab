# Bootstrap confidence regions for an MDS solution

The procedure of Jacoby and Armstrong (2014): the respondents (rows of
`V`) are resampled with replacement, the dissimilarities between the
stimuli (columns) are computed again from each resample, the MDS is
refitted, each replicate is brought onto the full-data configuration by
a Procrustean similarity transformation, and each stimulus gets a
confidence ellipsoid from the covariance of its replicates.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
ellipses.

## Usage

``` r
mdsbt(
  V,
  diss = "rms",
  method = "cmds",
  ndim = 2,
  nboot = 200,
  level = 0.95,
  seed = 42,
  maxit = 300,
  tol = 1e-06
)
```

## Arguments

- V:

  A numeric matrix, respondents by stimuli, `NA` for missing.

- diss:

  `"rms"` (the default), `"abs"` or `"cor"`.

- method:

  `"cmds"`
  ([`cmdsf()`](https://rootcoder007.github.io/crimlab/reference/cmdsf.md),
  the default), `"smacof"`
  ([`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md))
  or `"nmds"`
  ([`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md)).

- ndim:

  The dimensions. Default `2`.

- nboot:

  The bootstrap replicates (2 at least). Default 200.

- level:

  The confidence level of the regions. Default 0.95.

- seed:

  The seed of the resampling, as
  [`set.seed()`](https://rdrr.io/r/base/Random.html) takes it, and of
  the random start of the SMACOF fit to all the data. Default 42.

- maxit, tol:

  Passed to
  [`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
  or
  [`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md):
  300 and `1e-6` by default.

## Value

A list of class `mdsbt`: `est` (\\X\\), `reps` (the aligned replicates,
`nboot` by stimuli by dimensions), `mean`, `se`, `cov` (dimensions by
dimensions by stimuli), `crit`, `inside`, `D` (the full-data
dissimilarities), `stress` (full data), `bstress` (per replicate),
`level` and `nboot`.

## Details

**Notation.** \\V\\ the \\n \times k\\ data (respondents by stimuli,
`NA` for missing), \\\Delta\\ the \\k \times k\\ dissimilarities
computed from it, \\X\\ the \\k \times m\\ full-data configuration,
\\q\\ = `nboot`.

**Dissimilarities.** Over the respondents rating both stimuli \\i, j\\
(\\M\_{ij}\\ of them): `"rms"` \\\delta\_{ij} = (M\_{ij}^{-1} \sum_r
(v\_{ri} - v\_{rj})^2)^{1/2}\\, `"abs"` the mean of \\\|v\_{ri} -
v\_{rj}\|\\, `"cor"` \\1 - r\_{ij}\\ (Pearson). The paper used the
line-of-sight dissimilarities of Rabinowitz (1976), which are not done
here; any of these is a pairwise aggregate of the respondents' ratings,
which is what the procedure needs.

**Procedure.** For \\p = 1, \dots, q\\: draw \\n\\ rows with replacement
(as `sample.int(n, n, TRUE)` after `set.seed(seed)`), make
\\\Delta^\*\_p\\ and fit \\Y_p\\ with
[`cmdsf()`](https://rootcoder007.github.io/crimlab/reference/cmdsf.md),
[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
(started from \\X\\) or
[`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md).
With \\\tilde X\\, \\\tilde Y_p\\ column-centred and \\\tilde X^\top
\tilde Y_p = A \Phi C^\top\\, the rotation \\T = C A^\top\\ (reflections
allowed), the dilation \\s = \mathrm{tr}(\tilde X^\top \tilde Y_p T) /
\mathrm{tr}(\tilde Y_p^\top \tilde Y_p)\\ and the translation onto the
centroid of \\X\\ give \\Y^\*\_p = s \tilde Y_p T + 1 \bar x^\top\\
(Schonemann and Carroll 1970; Jacoby and Armstrong 2014, p. 270). The
rotation is the least-squares orthogonal Procrustes solution of
Schonemann (1966): his problem (1.1)-(1.3), p. 1, with \\A = \tilde
Y_p\\ and \\B = \tilde X\\, has the solution \\T = W V^\top\\ (1.17), p.
3, here \\C A^\top\\; sufficiency in his section 2, pp. 3-4.

**Regions.** For stimulus \\i\\, \\S_i\\ the \\m \times m\\ covariance
of its \\q\\ aligned replicates (divisor \\q - 1\\); the region is
\$\$\\z : (z - x_i)^\top S_i^{-1} (z - x_i) \le
\chi^2\_{m}(\mathrm{level})\\\$\$ centred on the full-data point \\x_i\\
(`crit` the quantile). `inside` is the share of the replicates in the
region, a check of the normal shape the ellipsoid assumes (near `level`
when it holds). `se` are the square roots of the diagonal of \\S_i\\.

**Assumptions.** Respondents independent and identically distributed;
the MDS of each replicate finds the same solution as the full data up to
a similarity transformation (a replicate that falls in another local
minimum widens the regions); the ellipsoid treats the replicates as
normal. The regions describe the sampling variability of the relative
positions, not of the axes. A singular \\S_i\\ gives `inside` `NA`. The
number of replicates the paper used was 50.

Reproduces the procedure of Jacoby and Armstrong (2014), section "A
Bootstrap Procedure" (pp. 270-271); their data (the 2004 ANES
thermometers) are not reproduced.

## References

Jacoby, W. G. and Armstrong, D. A., II (2014). Bootstrap confidence
regions for multidimensional scaling solutions. *American Journal of
Political Science*, 58(1), 264-278.
[doi:10.1111/ajps.12056](https://doi.org/10.1111/ajps.12056)

Schönemann, P. H. (1966). A generalized solution of the orthogonal
Procrustes problem. *Psychometrika*, 31(1), 1-10.
[doi:10.1007/BF02289451](https://doi.org/10.1007/BF02289451)

Schönemann, P. H. and Carroll, R. M. (1970). Fitting one matrix to
another under choice of a central dilation and a rigid motion.
*Psychometrika*, 35(2), 245-255.
[doi:10.1007/BF02291266](https://doi.org/10.1007/BF02291266)

## See also

[`scboot()`](https://rootcoder007.github.io/crimlab/reference/scboot.md)
for one-dimensional positions;
[`procrs()`](https://rootcoder007.github.io/crimlab/reference/procrs.md).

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
V <- matrix(rnorm(300, rep(c(0, 1, 3, 4, 6), each = 60)), 60)
b <- mdsbt(V, nboot = 30)
b$se
#>            [,1]      [,2]
#> [1,] 0.08310959 0.2042893
#> [2,] 0.07889022 0.2777323
#> [3,] 0.10509602 0.3943397
#> [4,] 0.10989894 0.1801641
#> [5,] 0.08622679 0.1640870
plot(b)
```
