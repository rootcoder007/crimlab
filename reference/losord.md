# Line-of-sight ordering of object pairs from preference ratings

Rabinowitz's (1976) procedure: from each individual's numerical rating
of each object it ranks the object pairs from most to least similar in a
way consistent with the multidimensional unfolding model. The result is
an ORDERING of the pairs (with ties), not a set of distances: it is the
input of a nonmetric scaling such as
[`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md)
(`nmdsf(f$diss)`), which uses only the order.

## Usage

``` r
losord(R, expo = 3, rev = FALSE)
```

## Arguments

- R:

  A \\p \times q\\ matrix of ratings, individuals in rows and objects in
  columns, low values favourable (as in the paper).

- expo:

  The exponent of DENSE in the adequacy measure (the paper's EXPO, 3).
  Default `3`.

- rev:

  `TRUE` when high values are favourable: each rating is then subtracted
  from the largest rating first.

## Value

A list of class `losord`: `rank` and `diss` (\\q \times q\\, zero
diagonal), `pairs`, `bhat`, `shat`, `dhat` (row `row` of the cumulative
matrices, per pair), `row`, `adequ` (ADEQU of each row examined), `rho`
and `expo`.

## Details

**Notation** (the paper's). \\r\_{ij}\\ the response of individual \\i =
1, \dots, p\\ to object \\j = 1, \dots, q\\; pairs \\m = (j, k)\\, \\j
\< k\\, \\m = 1, \dots, q(q-1)/2\\, in the order of the upper triangle
taken column by column (`pairs`).

**Procedure** (section "Procedure", items 1-9): \$\$\begin{aligned}
s^\*\_{im} &= r\_{ij} + r\_{ik}, \\ d^\*\_{im} &= \|r\_{ij} - r\_{ik}\|;
\end{aligned}\$\$ \\S\\ sorts each column of \\S^\*\\ increasingly and
\\D\\ each column of \\D^\*\\ decreasingly, so row \\h\\ is a level, not
an individual; \\B = S + D\\ and the cumulative matrices
\$\$\begin{aligned} \hat b\_{gm} &= \sum\_{h=1}^g b\_{hm}, \\ \hat
s\_{gm} &= \sum\_{h=1}^g s\_{hm}, \\ \hat d\_{gm} &= \sum\_{h=1}^g
d\_{hm}. \end{aligned}\$\$ For each row \\g\\ of \\\hat B\\,
\$\$\begin{aligned} \mathrm{DISCRIM}\_g &= \frac{\\\\\text{distinct }
\hat b\_{gm}\\ - 1}{q(q-1)/2 - 1}, \\ \mathrm{DENSE}\_g &= \frac{p -
g}{p - 1}, \\ \mathrm{ADEQU}\_g &= \mathrm{DISCRIM}\_g \\
\mathrm{DENSE}\_g^{\mathrm{EXPO}}. \end{aligned}\$\$ Rows are examined
in turn; when ADEQU has not increased for \\\max(4, p/150)\\ rows the
search stops and the row \\g\\ with the largest ADEQU (the first such
row on ties) orders the pairs: the smaller \\\hat b\_{gm}\\, the more
similar the pair. `rank` holds the ranks of the pairs (ties share their
average rank), `diss` the values \\\hat b\_{gm}\\ (any monotone
transform carries the same order). Distinct values are counted with
exact equality.

**Goodness of fit.** `rho` is the Spearman correlation of \\\hat
s\_{g\cdot}\\ and \\\hat d\_{g\cdot}\\ (average ranks for ties): under
the model both order the pairs alike, with random data they are about
uncorrelated.

**Assumptions and limits.** Ratings follow \\r\_{ij} = f(d(V_i, C_j))\\
for one increasing \\f\\ (or a few shared ones) and any norm, and the
individuals' ideal points fill the space around the lines through object
pairs (the paper's line-of-sight theorem); then the first rows of \\\hat
S\\ and \\\hat D\\ order the pairs correctly. Rankings (one monotone
function per individual) are not suitable data; the paper advises at
least six response categories, many individuals (it targets \\p \>
500\\), and repeating with a larger `expo` when the selected row lies
beyond \\p/25\\ (the result reports `row` for that check). Rows with
missing ratings are refused: drop them first. The procedure is heuristic
beyond its first row, as the paper says; it yields an ordering, not
distances or a configuration.

## References

Rabinowitz, G. (1976). A procedure for ordering object pairs consistent
with the multidimensional unfolding model. *Psychometrika*, 41(3),
349-373. [doi:10.1007/BF02293560](https://doi.org/10.1007/BF02293560)

Reproduces Rabinowitz (1976), Table 1 (the cumulative matrix \\\hat B\\
of five individuals and three objects).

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
R <- cbind(c(20, 70, 70, 10, 30), c(40, 50, 30, 60, 20),
           c(20, 60, 60, 60, 20))
f <- losord(R)
f$rank
#>      [,1] [,2] [,3]
#> [1,]    0    3    2
#> [2,]    3    0    1
#> [3,]    2    1    0
```
