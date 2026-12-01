# Bootstrap of scaling positions

Standard errors and percentile intervals of Aldrich-McKelvey stimulus
positions
([`amscal()`](https://rootcoder007.github.io/crimlab/reference/amscal.md))
or Basic Space weights
([`bbscal()`](https://rootcoder007.github.io/crimlab/reference/bbscal.md),
first dimension, of the matrix or of its transpose) by resampling
respondents with replacement (Efron and Tibshirani 1993). Draws come
from `seed`, as [`set.seed()`](https://rdrr.io/r/base/Random.html) takes
it.

## Usage

``` r
scboot(Z, method = "am", nboot = 200, seed = 42, align = TRUE)
```

## Arguments

- Z:

  A respondent-by-stimulus (or issue) matrix, `NA` for missing.

- method:

  `"am"`, `"blackbox"` or `"blackbox_t"` (default `"am"`).

- nboot:

  The replicates; `nboot` times the positions (rows and columns of `Z`)
  must be at most 67108864 (2^26). Default 200.

- seed:

  The seed of the random draws (default 42).

- align:

  `TRUE` (the default) to align each replicate as above; `FALSE`
  summarises the replicates as they come, as rmorie's nonparametric
  bootstrap does (a dimension whose sign or scale changes between
  replicates then inflates `se`).

## Value

A list of class `scboot`: `se`, `mean`, `lo`, `hi` (2.5% and 97.5%),
`est` (the full-data positions), `elo`, `ehi` (the 95% region of Jacoby
and Armstrong), `reps` (the replicates, aligned unless `align = FALSE`,
one row each) and `nboot`.

## Details

**Alignment.** The positions of a scaling solution are fixed only up to
reflection, rotation, dilation and translation, so each replicate is
brought onto the full-data fit before it is summarised, by the
Procrustean similarity transformation of Schönemann and Carroll (1970),
as Jacoby and Armstrong (2014, p. 271) apply it to bootstrap replicates:
with \\\hat\theta\\ the \\p\\ positions on the full data, \\y\\ those of
replicate \\b\\, both centred (\\\tilde x = \hat\theta -
\bar{\hat\theta}\\, \\\tilde y = y - \bar y\\), the rotation (in one
dimension a sign) \\T = \mathrm{sign}(\tilde x^\top \tilde y)\\ (1 at
0), the dilation \\s = \|\tilde x^\top \tilde y\| / \tilde y^\top \tilde
y\\ (1 when \\\tilde y = 0\\) and the translation onto the full-data
centroid give the aligned replicate \$\$\theta^\*\_b = s\\ T\\ \tilde
y + \bar{\hat\theta},\$\$ the least-squares fit of \\\hat\theta\\ by a
similarity transformation of \\y\\. The replicates of all positions are
in `reps`.

**Summaries.** For each position \\j\\, `se` is the standard deviation
of \\\theta^\*\_{bj}\\ over the \\B\\ replicates (divisor \\B - 1\\),
`mean` their mean, `lo` and `hi` their 2.5% and 97.5% quantiles (type 7:
the percentile interval), and `elo`, `ehi` the 95% confidence region of
Jacoby and Armstrong (2014, p. 271), the set of \\z\\ with \\(z -
\hat\theta_j)^2 / S_j = \chi^2\_{1, 0.95}\\, \\S_j\\ the variance of the
aligned replicates: in one dimension the ellipse is the interval
\\\hat\theta_j \pm 1.959964\\ \mathrm{se}\_j\\, centred on the full-data
position `est`. The paper draws ellipses of two-dimensional
configurations; positions here are one-dimensional, so the region is
that interval. The bootstrap treats respondents as independent and
identically distributed. With `"blackbox_t"` the weights belong to the
resampled rows, so a replicate's positions are not the same units as the
full-data ones; the alignment cannot repair that. `nboot = 1` gives `se`
`NaN`.

**Resampling.** With \\n\\ respondents (rows of `Z`), replicate \\b = 1,
\dots, B\\ (\\B\\ = `nboot`) draws row numbers \\r_1, \dots, r_n\\
independently and uniformly with replacement, as
`sample.int(n, n, replace = TRUE)` does after `set.seed(seed)` (the
replicates in turn from one stream), and recomputes
\\\hat\theta^\*\_b\\: the stimulus positions `zhat` of
[`amscal()`](https://rootcoder007.github.io/crimlab/reference/amscal.md)
(`"am"`), or the first column of the weights of
[`bbscal()`](https://rootcoder007.github.io/crimlab/reference/bbscal.md)
with `ndim = 2` and `minscale = 8` on the resampled matrix
(`"blackbox"`) or on its transpose (`"blackbox_t"`).

**Summaries.** For each position \\j\\, over the replicates (aligned as
above unless `align = FALSE`), \$\$\mathrm{se}\_j = \Big\[\frac{1}{B -
1} \sum_b (\hat\theta^\*\_{bj} - \bar\theta^\*\_j)^2\Big\]^{1/2}, \quad
\mathrm{mean}\_j = \bar\theta^\*\_j,\$\$ and `lo`, `hi` the 0.025 and
0.975 quantiles of type 7 of the \\\hat\theta^\*\_{bj}\\ (the percentile
interval; no bias correction or acceleration). The bootstrap treats
respondents as independent and identically distributed and is valid to
the extent that the scaling is a smooth function of their empirical
distribution. The estimate on the full data is `est`; `mean - est`
estimates the bias. A replicate on which the scaling fails stops the
whole call. With `align = FALSE` the replicates are not aligned, and a
Basic Space dimension whose sign flips between replicates inflates `se`.

**Notation, algorithm and assumptions.** As in the paragraphs above; the
assumption is that respondents are independent and identically
distributed.

## References

Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the
Bootstrap*. Chapman & Hall.
[doi:10.1007/978-1-4899-4541-9](https://doi.org/10.1007/978-1-4899-4541-9)

Jacoby, W. G. and Armstrong, D. A., II (2014). Bootstrap confidence
regions for multidimensional scaling solutions. *American Journal of
Political Science*, 58(1), 264-278.
[doi:10.1111/ajps.12056](https://doi.org/10.1111/ajps.12056)

Schönemann, P. H. and Carroll, R. M. (1970). Fitting one matrix to
another under choice of a central dilation and a rigid motion.
*Psychometrika*, 35(2), 245-255.
[doi:10.1007/BF02291266](https://doi.org/10.1007/BF02291266)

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
Z <- matrix(rnorm(100), 20, 5) + rep(1:5, each = 20)
scboot(Z, nboot = 10)$se
#> [1] 0.09608788 0.13468426 0.07181819 0.09641240 0.07822528
```
