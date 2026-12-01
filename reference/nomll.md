# NOMINATE log-likelihood and classification

The log-likelihood of the observed votes under the probabilities of
[`nomutl()`](https://rootcoder007.github.io/crimlab/reference/nomutl.md)
(clamped to \\\[10^{-10}, 1 - 10^{-10}\]\\) and `gmp`, the share of
votes the model classifies correctly: \$\$LL = \sum\_{(i,j)} \[y\_{ij}
\log q\_{ij} + (1 - y\_{ij}) \log(1 - q\_{ij})\],\$\$ over the votes
cast, \\q\_{ij}\\ the clamped probability; a yea is classified correctly
when \\q\_{ij} \> 0.5\\ and a nay when \\q\_{ij} \< 0.5\\ (a probability
of exactly 0.5 counts as an error).

## Usage

``` r
nomll(votes, x, zy, zn, beta = 15, w = NULL)
```

## Arguments

- votes:

  A legislator-by-vote matrix: 1 yea, 0 nay, `NA` absent.

- x:

  Legislators' ideal points (legislators by dimensions).

- zy:

  The yea outcomes (votes by dimensions).

- zn:

  The nay outcomes (votes by dimensions).

- beta:

  The signal-to-noise ratio (default 15).

- w:

  `NULL` for weights of 1, or one weight per dimension.

## Value

A list of class `nomll`: `loglik`, `gmp`, `correct` and `total`.

## Details

**Notation.** \\y\_{ij} \in \\0, 1\\\\ the votes cast (absences
skipped), \\q\_{ij}\\ the probability of
[`nomutl()`](https://rootcoder007.github.io/crimlab/reference/nomutl.md)
clamped to \\\[10^{-10}, 1 - 10^{-10}\]\\; `gmp` \\=\\ `correct` \\/\\
`total`.

**Algorithm.** One pass, closed form.

**Assumptions.** Votes independent given the parameters; the value is a
log-likelihood at given parameters, not maximised here.

## References

Poole, K. T. and Rosenthal, H. (1997). *Congress: A Political-Economic
History of Roll Call Voting*. Oxford University Press.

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
v <- matrix(rbinom(20, 1, 0.5), 4, 5)
nomll(v, matrix(rnorm(4)), matrix(rnorm(5)), matrix(rnorm(5)))
#> nomll:
#>   loglik  -48.178
#>   gmp     0.6
#>   correct 12
#>   total   20
```
