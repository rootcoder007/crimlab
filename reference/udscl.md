# Unidimensional scaling

Metric scaling in one dimension (Borg and Groenen 2005, section 13.5):
with \\m = 1\\ stress depends on the order of the points, so the problem
is combinatorial, and SMACOF stops at one of many local minima. The
order is searched by local pairwise interchange from the order of the
first classical-scaling dimension and from `nstart` random orders;
`exact = TRUE` tries every order (at most 10 objects).

## Usage

``` r
udscl(D, w = NULL, nstart = 10, seed = 42, exact = FALSE)
```

## Arguments

- D:

  A square matrix of dissimilarities (zero diagonal).

- w:

  `NULL` for equal weights, or a matrix of weights like `D`.

- nstart:

  The number of random start orders (0 for the classical-scaling start
  only). Default 10.

- seed:

  The seed of the random orders, as
  [`set.seed()`](https://rdrr.io/r/base/Random.html) takes it. Default
  42.

- exact:

  `TRUE` to try every order (at most 10 objects).

## Value

A list of class `udscl`: `coords` (one per object), `stress`
(\\\sigma_r\\), `nstress` (\\\sigma_r / \sum w \delta^2\\), `order` (the
objects from left to right), `t`, and without `exact` `starts` and
`nlocal`.

## Details

**Notation.** \\\delta\_{ij}\\ the dissimilarities of \\n\\ objects,
\\w\_{ij} \ge 0\\ weights (both made symmetric by averaging \\(i, j)\\
and \\(j, i)\\), \\x\\ the coordinates, \\V\\ the weighted Laplacian
(\\v\_{ij} = -w\_{ij}\\, \\v\_{ii} = \sum\_{j \ne i} w\_{ij}\\) and
\\V^{+}\\ its Moore-Penrose inverse.

**Estimator.** Raw stress in one dimension is \$\$\sigma_r(x) =
\sum\_{i\<j} w\_{ij} (\delta\_{ij} - \|x_i - x_j\|)^2 = \eta\_\delta^2 +
x^\top V x - 2 x^\top s(\psi),\$\$ with \\s_i(\psi) = \sum_j w\_{ij}
\delta\_{ij} \mathrm{sign}(\psi_i - \psi_j)\\, \\\psi\\ the ranks of
\\x\\ (eq. 13.2-13.3). For a fixed order the minimum is \\x = V^{+}
s(\psi)\\, and \\\sigma_r = \eta\_\delta^2 - t(\psi)\\ when \\x\\ keeps
that order, \\t(\psi) = s^\top V^{+} s\\ (eq. 13.4, Defays 1978): the
order maximising \\t\\ gives the global minimum.

**Algorithm.** From each start order: local pairwise interchange (the
first interchange of two objects that raises \\t\\ by a relative
\\10^{-13}\\ is taken, until none does), then \\x = V^{+} s\\; when the
order of \\x\\ differs from the order searched, the search restarts from
it (at most 100 rounds). A pass costs \\O(n^4)\\. The start orders are
the first classical-scaling coordinate and `nstart` permutations drawn
as `sample.int(n)` draws them after `set.seed(seed)`. The order with the
largest \\t\\ is kept; `starts` holds the raw stress of each start,
`nlocal` the number of distinct values. `exact = TRUE` evaluates every
order (an order and its reverse once), the global minimum, and returns
neither. Dynamic programming (Hubert and Arabie 1986) and Pliner's
smoothing are not done.

**Assumptions and conventions.** Ties in the order give an interchange
no gain and are kept. The sign (left-right) of the scale is arbitrary;
the coordinates sum to 0 when the weights connect all objects.

## References

Borg, I. and Groenen, P. J. F. (2005). *Modern Multidimensional Scaling:
Theory and Applications*, 2nd ed. Springer, section 13.5, pp. 278-281.
[doi:10.1007/0-387-28981-X](https://doi.org/10.1007/0-387-28981-X)

Defays, D. (1978). A short note on a method of seriation. *British
Journal of Mathematical and Statistical Psychology*, 31(1), 49-53.
[doi:10.1111/j.2044-8317.1978.tb00571.x](https://doi.org/10.1111/j.2044-8317.1978.tb00571.x)

Hubert, L. J. and Arabie, P. (1986). Unidimensional scaling and
combinatorial optimization. In J. de Leeuw et al. (eds.),
*Multidimensional Data Analysis*, 181-196. DSWO Press.

## See also

[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
for two and more dimensions.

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
[`smunf()`](https://rootcoder007.github.io/crimlab/reference/smunf.md),
[`unfstr()`](https://rootcoder007.github.io/crimlab/reference/unfstr.md),
[`vecunf()`](https://rootcoder007.github.io/crimlab/reference/vecunf.md),
[`votagr()`](https://rootcoder007.github.io/crimlab/reference/votagr.md),
[`webip()`](https://rootcoder007.github.io/crimlab/reference/webip.md),
[`wrdfsh()`](https://rootcoder007.github.io/crimlab/reference/wrdfsh.md)

## Examples

``` r
x <- c(0, 1, 3, 6, 10)
D <- abs(outer(x, x, "-")) + 0.1 * (1 - diag(5))
udscl(D)$coords
#> [1] -4.08 -3.04 -1.00  2.04  6.08
udscl(D, exact = TRUE)$order
#> [1] 1 2 3 4 5
```
