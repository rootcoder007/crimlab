# Posterior summaries of ideal-point draws

Means, standard deviations and central 95% intervals (R's default
quantile, type 7) of a chain of ideal points, each draw first
standardised dimension by dimension when `std` is `TRUE` (location and
scale are not identified in IRT models; Jackman 2009).

## Usage

``` r
irtpst(chain, std = TRUE)
```

## Arguments

- chain:

  An array of draws by legislators by dimensions (a matrix for one
  dimension).

- std:

  Whether to standardise each draw (default `TRUE`).

## Value

A list of class `irtpst`: `mean`, `sd`, `lo` and `hi` (legislators by
dimensions), `nsamp` and `std`.

## Details

With draws \\x^{(s)}\_{ik}\\, \\s = 1, \dots, S\\ draws, \\i = 1, \dots,
n\\ legislators and \\k = 1, \dots, d\\ dimensions, `std = TRUE` first
replaces each draw by \$\$\tilde x^{(s)}\_{ik} = \frac{x^{(s)}\_{ik} -
\bar x^{(s)}\_{\cdot k}}{s^{(s)}\_k}, \quad s^{(s)}\_k =
\Big\[\frac{1}{n - 1} \sum_i (x^{(s)}\_{ik} - \bar x^{(s)}\_{\cdot
k})^2\Big\]^{1/2},\$\$ the mean and standard deviation (divisor \\n -
1\\) taken over legislators within the draw and dimension; a standard
deviation that is 0 or undefined (\\n = 1\\) is replaced by 1. Then, for
each \\(i, k)\\ over the \\S\\ draws, `mean` is the sample mean, `sd`
the standard deviation with divisor \\S - 1\\ (`NaN` when \\S = 1\\),
and `lo`, `hi` the 0.025 and 0.975 quantiles of type 7, \\Q(p) = (1 - h)
x\_{(\lfloor u \rfloor)} + h\\ x\_{(\lceil u \rceil)}\\, \\u = 1 + (S -
1)p\\, \\h = u - \lfloor u \rfloor\\, as `quantile(type = 7)`. The
interval is an equal-tailed posterior interval only if the draws come
from the posterior. Standardising fixes location and scale but not the
sign (reflection) or, for \\d \> 1\\, the rotation: a chain that flips
between reflections gives means near 0 and wide intervals. No
convergence diagnostic is computed.

**Notation and algorithm.** As above: a pass over the draws.

**Assumptions.** The draws are from a converged chain of the posterior,
aligned in sign and rotation.

## References

Jackman, S. (2009). *Bayesian Analysis for the Social Sciences*. Wiley.
[doi:10.1002/9780470686621](https://doi.org/10.1002/9780470686621)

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
irtpst(array(rnorm(100 * 5 * 2), c(100, 5, 2)))$mean
#>             [,1]         [,2]
#> [1,]  0.06747061 -0.008652293
#> [2,] -0.06792212 -0.144214340
#> [3,]  0.01295946  0.064296854
#> [4,]  0.07157441  0.079645425
#> [5,] -0.08408237  0.008924354
```
