# One NOMINATE vote probability

The probability of a yea of
[`nomutl()`](https://rootcoder007.github.io/crimlab/reference/nomutl.md)
for one legislator and one vote.

## Usage

``` r
nompr(x, zy, zn, beta = 15, w = NULL)
```

## Arguments

- x:

  The ideal point (one value per dimension).

- zy:

  The yea outcome.

- zn:

  The nay outcome.

- beta:

  The signal-to-noise ratio (default 15).

- w:

  `NULL` for weights of 1, or one weight per dimension.

## Value

A list of class `nompr` with `prob`.

## Details

For one legislator with ideal point \\x \in \mathbb{R}^d\\, the yea and
nay outcomes \\z_y, z_n\\, the weights \\w_k\\ and the signal-to-noise
ratio \\\beta\\, \$\$P(\mathrm{yea}) = \frac{1}{1 + \exp\\-\beta
\[e^{-\frac12 \sum_k w_k^2 (x_k - z\_{yk})^2} - e^{-\frac12 \sum_k w_k^2
(x_k - z\_{nk})^2}\]\\},\$\$ the logistic function of the utility
difference of
[`nomutl()`](https://rootcoder007.github.io/crimlab/reference/nomutl.md)
(the errors of the two utilities are taken to differ by a standard
logistic variable). The weights enter squared, so their signs do not
matter; \\\beta = 0\\ or \\z_y = z_n\\ gives 0.5, and \\\beta \< 0\\ is
accepted and reverses the model. In the midpoint and spread form of the
outcomes, \\z_y = m - s\\ and \\z_n = m + s\\ or the reverse, depending
on the convention. `x`, `zy`, `zn` (and `w`) must have one value per
dimension.

**Notation, algorithm and assumptions.** As in
[`nomutl()`](https://rootcoder007.github.io/crimlab/reference/nomutl.md):
one closed-form evaluation, no estimation.

## References

Poole, K. T. and Rosenthal, H. (1985). A spatial model for legislative
roll call analysis. *American Journal of Political Science*, 29(2),
357-384. [doi:10.2307/2111172](https://doi.org/10.2307/2111172)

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
nompr(0.1, 0.3, -0.3)$prob
#> [1] 0.7018734
```
