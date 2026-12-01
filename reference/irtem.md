# EM estimation of binary IRT ideal points

The EM algorithm of Imai, Lo and Olmsted (2016) for the probit model
\\y^\*\_{ij} = \alpha_j + \beta_j' x_i + e\_{ij}\\, yea when
\\y^\*\_{ij} \> 0\\, with priors \\x_i \sim N(\mu_x, s^2_x I)\\ and
\\(\alpha_j, \beta_j) \sim N(\mu_b, s^2_b I)\\. The E-step replaces
\\y^\*\\ by its truncated-normal mean (untruncated when absent); the
M-step is the pair of ridge regressions; the fixed point is the
posterior mode. The default start is \\\alpha = \beta = 0\\ and \\x\\
from 50 steps of orthogonal iteration on the cross-product of the
column-centred +1/-1 votes.

## Usage

``` r
irtem(
  votes,
  ndim = 1,
  maxit = 500,
  tol = 1e-06,
  xprior = c(0, 1),
  bprior = c(0, 25),
  start = NULL,
  conv = "cor"
)
```

## Arguments

- votes:

  A legislator-by-vote matrix: 1 yea, 0 nay, `NA` absent.

- ndim:

  The number of dimensions; `ndim` times the points scaled must be at
  most 67108864 (2^26). Default 1.

- maxit:

  The most iterations, for `irtem()` (default 500).

- tol:

  The convergence threshold (default 1e-6).

- xprior:

  The prior mean and variance of the ideal points (default `c(0, 1)`).

- bprior:

  The prior mean and variance of the intercepts and slopes (default
  `c(0, 25)`).

- start:

  `NULL` (the default: the start described above), or a list of the
  starting intercepts, slopes and ideal points.

- conv:

  `"cor"` (1 minus the smallest correlation of old and new values,
  column by column) or `"abs"` (the largest absolute change). Default
  `"cor"`.

## Value

A list of class `irtem`: `ideal`, `disc`, `diff` (the intercepts),
`loglik`, `iter` and `conv`.

## Details

**Assumptions.** The probit model with the stated normal priors; the
result is a posterior mode (no standard errors), identified up to
rotation and reflection by the priors.

**Notation.** Legislators \\i\\, votes \\j\\, ideal points \\x_i \in
\mathbb{R}^d\\, intercepts \\\alpha_j\\ and slopes \\\beta_j\\, latent
\\y^\*\_{ij}\\.

## References

Imai, K., Lo, J. and Olmsted, J. (2016). Fast estimation of ideal points
with massive data. *American Political Science Review*, 110(4), 631-656.
[doi:10.1017/S000305541600037X](https://doi.org/10.1017/S000305541600037X)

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
set.seed(1)
x <- rnorm(20)
v <- matrix(rbinom(600, 1, pnorm(outer(x, rnorm(30)))), 20)
cor(irtem(v)$ideal[, 1], x)
#> [1] 0.8854776
```
