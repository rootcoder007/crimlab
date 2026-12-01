# Cluster and two-stage sample, with its design effect

Draws a sample of clusters (blocks, schools, police divisions) from a
frame of units, then units within each drawn cluster, from a seed, so
that the same seed gives the same rows in R and on the command line; and
gives the design effect of the clustering for an intracluster
correlation. The result carries the columns that
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
takes for its `w`, `psu` and `fpc` arguments.

## Usage

``` r
clssmp(
  cluster,
  nclus,
  m = NULL,
  frac = NULL,
  size = c("equal", "pps"),
  msize = NULL,
  rho = NULL,
  seed = NULL
)
```

## Arguments

- cluster:

  The cluster of each unit of the frame: labels, one per unit.

- nclus:

  The number of clusters to draw: one whole number from 1.

- m:

  `NULL`, or the units to draw in each drawn cluster: one whole number
  from 1.

- frac:

  `NULL`, or the fraction of each drawn cluster to draw: one number
  above 0 up to 1. With neither `m` nor `frac`, every unit.

- size:

  `"equal"` (the default) or `"pps"`.

- msize:

  `NULL` (the units of each cluster), or for `"pps"` the measure of size
  of each cluster: positive numbers, in the order of the sorted cluster
  labels or named by them.

- rho:

  `NULL`, or the intracluster correlation for the design effect: one
  number from 0 to 1.

- seed:

  `NULL` (drawn from R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it) or a
  whole number from 0 to 2147483647.

## Value

A list: `clus`, a data frame with a row per drawn cluster (`psu`, `M`
its size, `pi1`, `m` its units drawn, `pi2`); `draw`, a data frame with
a row per drawn unit in frame order (`row`, `psu`, `pi1`, `pi2`, `w` and
`fpc`); `des`, one row: `clusters`, `n` the units drawn, `mbar`, `rho`,
`deff`, `neff` and `df` (`rho`, `deff` and `neff` `NA` without `rho`);
and `seed`, the seed used.

## Details

First stage, with \\G\\ clusters in the frame of which \\g\\ are drawn
and \\M_i\\ the size of cluster \\i\\ (its units in the frame, or the
measure `msize`): `"equal"`, a simple random sample of clusters without
replacement, \\\pi\_{1i} = g / G\\; `"pps"`, systematic sampling with
probability proportional to size: the clusters in the order of their
sorted labels, the cumulated sizes \\C_i\\ up to the total \\M\\, the
interval \\k = M / g\\, a start \\r = u k\\ from one uniform \\u\\, and
the cluster drawn at each point \\r + (j - 1) k\\, \\j = 1, \dots, g\\,
the one with \\C\_{i-1} \le r + (j - 1) k \< C_i\\; \\\pi\_{1i} = g M_i
/ M\\ (Hansen and Hurwitz 1943; Lohr 2021, section 6.2). Second stage,
in each drawn cluster: all its units (a one-stage cluster sample), `m`
of them (all when it has fewer) or a fraction `frac`, \\m_i = \lceil
frac\\ M_i \rceil\\, drawn without replacement; \\\pi\_{2i} = m_i /
M_i\\. The weight of a unit is \\1 / (\pi\_{1i} \pi\_{2i})\\. The
uniforms come from the package's generator
([`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md),
splitmix64, from `seed`): the first \\G\\ for the clusters (in label
order), the next for the units (in frame order).

For
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md),
`psu` is the cluster and, for `"equal"`, `fpc` is \\G\\, the finite
population correction of the first stage; its variance from the first
stage alone is the usual approximation of a two-stage design (Lohr 2021,
section 6.3). For `"pps"` `fpc` is `NA`: leave it out, and the clusters
are treated as drawn with replacement (Hansen and Hurwitz 1943), a
slight overstatement of the variance.

Given an intracluster correlation \\\rho\\ (Killip, Mahfoud and Pearce
2004 explain it and give typical values), the design effect of clusters
of mean take \\\bar m\\ is \$\$deff = 1 + (\bar m - 1) \rho\$\$ (Kish
1965, section 5.4), the factor by which clustering raises the variance
of a mean over a simple random sample of the same size, and the
effective sample size is \\n / deff\\. Kish's formula is for clusters of
equal take; with unequal takes it is an approximation. The variance of a
cluster sample has \\g - 1\\ degrees of freedom (first stage units less
strata, one stratum here), whatever the number of units: with few
clusters, say fewer than 30, intervals need Student's t on those degrees
of freedom, as
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
and
[`svypci()`](https://rootcoder007.github.io/crimlab/reference/svypci.md)
use, and the design is weak whatever its \\n\\.

Errors: `cluster` not labels or with a missing value; `nclus` not a
whole number from 1 or above the clusters of the frame; `m` and `frac`
both given, `m` not a whole number from 1, `frac` not a number above 0
up to 1; `size` not one of the two; `msize` given for `"equal"`, or not
one positive number per cluster (or named by cluster); a cluster too
large for `"pps"` (its size times `nclus` above the total: it must be
taken with certainty, as a stratum of its own); `rho` not a number from
0 to 1; `seed` not a whole number from 0 to 2147483647.

## Setting and notation

A frame of units in \\G\\ clusters \\i = 1, \dots, G\\ (the sorted
labels of `cluster`) of sizes \\M_i\\; \\g\\ the clusters drawn
(`nclus`), \\m_i\\ the units drawn in cluster \\i\\, \\\pi\_{1i}\\ and
\\\pi\_{2i}\\ the chances of the two stages, \\\bar m = \sum_i m_i / g\\
over the drawn clusters and \\\rho\\ the intracluster correlation given.

## Algorithm

\\G + N\\ uniforms from `seed`. First stage: `"equal"`, the \\g\\
clusters with the smallest of the first \\G\\ uniforms; `"pps"`, the
systematic points from the first uniform alone (a point rounded up to
the total goes to the last cluster). Second stage: in each drawn cluster
the \\m_i\\ units with the smallest of the remaining uniforms. Under
`"pps"` a cluster may be hit by two points only when its size passes the
interval, which is refused.

## Assumptions

The design effect assumes clusters of equal take and a common \\\rho\\;
the systematic `"pps"` draw has no unbiased variance estimator of its
own, and the with-replacement approximation used by
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
assumes the order of the labels carries no periodicity.

## References

Hansen, M. H. and Hurwitz, W. N. (1943). On the theory of sampling from
finite populations. *The Annals of Mathematical Statistics*, 14(4),
333-362.
[doi:10.1214/aoms/1177731356](https://doi.org/10.1214/aoms/1177731356)

Kish, L. (1965). *Survey Sampling*. Wiley, New York. ISBN
978-0-471-48900-9.

Killip, S., Mahfoud, Z. and Pearce, K. (2004). What is an intracluster
correlation coefficient? Crucial concepts for primary care researchers.
*Annals of Family Medicine*, 2(3), 204-208.
[doi:10.1370/afm.141](https://doi.org/10.1370/afm.141)

Lohr, S. L. (2021). *Sampling: Design and Analysis*, 3rd ed. Chapman and
Hall/CRC.
[doi:10.1201/9780429298899](https://doi.org/10.1201/9780429298899)

## See also

[`strsmp()`](https://rootcoder007.github.io/crimlab/reference/strsmp.md)
for a stratified sample;
[`svymx()`](https://rootcoder007.github.io/crimlab/reference/svymx.md)
for the estimates;
[`svypci()`](https://rootcoder007.github.io/crimlab/reference/svypci.md)
for the interval of a proportion with few degrees of freedom.

## Examples

``` r
# 40 blocks of 10 to 60 households
set.seed(5)
fr <- data.frame(block = rep(sprintf("b%02d", 1:40),
                             sample(10:60, 40, TRUE)))
fr$victim <- rbinom(nrow(fr), 1, 0.15)
s <- clssmp(fr$block, 8, m = 5, size = "pps", rho = 0.05, seed = 2)
s$clus
#>   psu  M       pi1 m        pi2
#> 1 b04 20 0.1206637 5 0.25000000
#> 2 b09 28 0.1689291 5 0.17857143
#> 3 b14 25 0.1508296 5 0.20000000
#> 4 b19 31 0.1870287 5 0.16129032
#> 5 b24 60 0.3619910 5 0.08333333
#> 6 b29 32 0.1930618 5 0.15625000
#> 7 b33 25 0.1508296 5 0.20000000
#> 8 b38 29 0.1749623 5 0.17241379
s$des
#>   clusters  n mbar  rho deff     neff df
#> 1        8 40    5 0.05  1.2 33.33333  7
e <- clssmp(fr$block, 10, frac = 0.2, seed = 2)
d <- e$draw
svymx(fr$victim[d$row], d$w, psu = d$psu, fpc = d$fpc, stat = "prop")
#> svymx: prop, 64 respondents, 1 strata, 10 first-stage units
#>  dom       est         se         lo        hi       cv  n df
#>  all 0.2011106 0.04780045 0.09297844 0.3092427 23.76824 64  9
try(clssmp(fr$block, 8, m = 5, frac = 0.5))
#> Error : clssmp: give `m` or `frac`, not both.
```
