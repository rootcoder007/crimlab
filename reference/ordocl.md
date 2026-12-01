# Ordered Optimal Classification

Ordinal responses (a survey's agree-disagree items, a court's graded
outcomes) classified by item directions and cutpoints in the spirit of
Hare, Liu and Lupton (2018): respondents and item directions start
normal (seed 42, as [`set.seed()`](https://rdrr.io/r/base/Random.html)
takes it), the cutpoints of each item at equal steps on \\\[-1, 1\]\\;
each sweep moves every cutpoint to the median of the midpoints between
neighbouring respondents (in projection order) on either side of it,
until the share classified correctly stops changing.

## Usage

``` r
ordocl(Y, ndim = 2, maxit = 500)
```

## Arguments

- Y:

  A respondent-by-item matrix of ordinal responses, `NA` for missing.

- ndim:

  The number of dimensions (default 2).

- maxit:

  The most sweeps (default 500).

## Value

A list of class `ordocl`: `ideal`, `cuts` (one vector per item),
`normals`, `correct` (the share classified correctly) and `iter`.

## Details

**Notation.** Respondents \\i\\, items \\j\\, ordinal responses
\\y\_{ij}\\ with categories in their order, respondent points \\x_i\\,
item directions \\n_j\\, cutpoints \\c\_{jk}\\.

**Algorithm.** The sweeps above, from the normal start; they stop when
the share classified correctly does not change between two sweeps, or
after `maxit`.

**Assumptions.** Responses are perfect ordered spatial choices up to
classification errors; a heuristic in the spirit of the cited method,
not its exact algorithm; the space is identified up to rotation and
reflection.

## References

Hare, C., Liu, T.-P. and Lupton, R. N. (2018). What Ordered Optimal
Classification reveals about ideological structure, cleavages, and
polarization in the American mass public. *Public Choice*, 176(1-2),
57-78.
[doi:10.1007/s11127-018-0540-6](https://doi.org/10.1007/s11127-018-0540-6)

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
Y <- matrix(sample(1:4, 60, replace = TRUE), 15, 4)
ordocl(Y, ndim = 1, maxit = 20)$correct
#> [1] 0.2
```
