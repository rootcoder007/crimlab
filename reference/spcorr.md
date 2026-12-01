# Moran, Geary and Getis-Ord correlograms by distance band

Spatial autocorrelation of values at points computed separately for each
band of inter-point distance (a correlogram), with a permutation
envelope, as in the Moran, Geary and Getis-Ord correlograms of CrimeStat
IV.

## Usage

``` r
spcorr(
  x,
  y = NULL,
  v,
  breaks = NULL,
  nb = 10,
  stat = "moran",
  wt = "binary",
  dmin = 0,
  cum = FALSE,
  nsim = 99,
  seed = 42,
  level = 0.95
)

# S3 method for class 'spcorr'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- x, y:

  Coordinates: `x` and `y` vectors, or a two-column matrix or data frame
  in `x` with `y = NULL`; planar, finite.

- v:

  The values: finite numbers, one per point.

- breaks:

  `NULL` (the default: `nb` equal bands) or increasing band limits from
  0 (at least two).

- nb:

  The number of equal bands up to the largest distance when `breaks` is
  `NULL` (default 10).

- stat:

  `"moran"`, `"geary"` or `"getis"` (default `"moran"`).

- wt:

  `"binary"` or `"inverse"` (distance) weights within a band (default
  `"binary"`).

- dmin:

  Distances below `dmin` count as `dmin` in inverse weights (default 0).

- cum:

  `TRUE` for cumulative bands (all pairs up to each limit). Default
  `FALSE`.

- nsim:

  The number of permutations for the envelope (0 for none). Default 99.

- seed:

  The seed of the permutations (default 42).

- level:

  The coverage of the pointwise envelope (default 0.95).

- ...:

  Passed to the plotting layer (`xlim`, `ylim`, ...).

- main, col, pal:

  The title, colours and palette, as for
  [plotm](https://rootcoder007.github.io/crimlab/reference/plotm.md).
  `NULL`, the defaults, give the default title, colours from `pal` and
  the session palette.

## Value

A list of class `spcorr`: `tab`, a data frame with one row per band:
`lo`, `hi` (its limits), `npair` (unordered pairs in it), `stat`, `e`
(its expectation), `z`, `envlo`, `envhi`, `min`, `max`, `pperm` (`NA`
without permutations); and `stat`, `n`, `nsim`, `level`.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html): the drawn
data, invisibly.

## Setting and notation

Points \\i = 1, \dots, n\\ at coordinates \\(x_i, y_i)\\ carry values
\\v_i\\ (a count or rate per zone centroid, an intensity); \\d\_{ij}\\
is the Euclidean distance. The bands are given by breaks \\0 \le b_0 \<
b_1 \< \dots \< b_K\\; band \\k\\ holds the pairs with \\b\_{k-1} \<
d\_{ij} \le b_k\\ (the first band closed at \\b_0\\), or with \\b_0 \le
d\_{ij} \le b_k\\ when `cum = TRUE` (the concentric circles of
CrimeStat). Without `breaks`, \\b_k = k\\ d\_{\max} / K\\ with \\K\\ =
`nb` (the CrimeStat default is 10 intervals of the largest distance).
The band weights are \\w^{(k)}\_{ij} = 1\\ (`wt = "binary"`) or \\1 /
\max(d\_{ij}, d\_{\min})\\ (`wt = "inverse"`; `dmin = 1` in the map unit
is the CrimeStat small-distance adjustment, which caps each weight at 1)
for pairs in the band and 0 otherwise, \\S_0^{(k)} = \sum\_{i \ne j}
w^{(k)}\_{ij}\\. With \\\bar v\\ the mean and \\z_i = v_i - \bar v\\:
\$\$I_k = \frac{n}{S_0^{(k)}} \frac{\sum\_{i \ne j} w^{(k)}\_{ij} z_i
z_j}{\sum_i z_i^2}, \qquad C_k = \frac{(n - 1) \sum\_{i \ne j}
w^{(k)}\_{ij} (v_i - v_j)^2}{2 S_0^{(k)} \sum_i z_i^2}, \qquad G_k =
\frac{\sum\_{i \ne j} w^{(k)}\_{ij} v_i v_j}{\sum\_{i \ne j} v_i
v_j}.\$\$ Under random assignment of the values to the points, \\E(I_k)
= -1/(n-1)\\, \\E(C_k) = 1\\ and \\E(G_k) = S_0^{(k)} / (n(n-1))\\.

## Inference

`z` is the statistic standardised by its mean and variance under
randomisation (Cliff and Ord 1981), taken from
[`gmoran()`](https://rootcoder007.github.io/crimlab/reference/gmoran.md)
(`zr`),
[`gearc()`](https://rootcoder007.github.io/crimlab/reference/gearc.md)
(`zr`, which is \\(1 - C_k)/\mathrm{sd}\\, positive for positive
autocorrelation) and
[`gorg()`](https://rootcoder007.github.io/crimlab/reference/gorg.md)
(`z`) run on the band weights; it is asymptotically standard normal, and
a poor guide for bands with few pairs. The envelope comes from `nsim`
random permutations of the values over the points (the same permutation
for every band, drawn from `seed` as R draws `sample.int(n)` after
`set.seed(seed)`): `envlo` and `envhi` are the \\(1 - \ell)/2\\ and
\\(1 + \ell)/2\\ quantiles of the permuted statistics
([`stats::quantile()`](https://rdrr.io/r/stats/quantile.html) type 7;
`level = 0.95` gives the 2.5th and 97.5th percentiles that CrimeStat
prints), `min` and `max` their range, and \$\$p_k = \frac{1 +
\min(\\\\S^\*\_k \ge S_k\\, \\\\S^\*\_k \le S_k\\)}{n\_{sim} + 1}\$\$
the permutation p-value of the more extreme tail (double it for a
two-sided test). The bands are tested one by one: nothing corrects for
the number of bands, and the envelope is pointwise, not simultaneous.

## Algorithm

All \\n(n-1)/2\\ distances are computed once and each pair is given its
band; each statistic is a band sum over pairs, so a permutation costs
\\O(n^2)\\ for all bands together, and the whole call \\O(n^2
(n\_{sim} + K))\\. The number of pairs is capped at 2^26.

## Assumptions and failure cases

The permutation envelope assumes the values are exchangeable over the
points under the null; it is not valid for regression residuals. A band
with no pair has `NA` statistics. Constant `v` is refused for Moran and
Geary; Getis-Ord needs `v` from 0 with two positive values. Coincident
points with inverse weights need `dmin > 0`. Missing values are refused
(drop them first). Distances are planar: project longitude and latitude
first.

## Relation to other software

With binary weights and `cum = FALSE`, the band Moran's I equals
`spdep::moran()` with style `"B"` weights of the `spdep::dnearneigh()`
band (`spdep::sp.correlogram()` uses lag orders of a neighbour graph,
not distance bands; `pgirmess::correlog()` uses distance classes like
these). The adjusted Geary of CrimeStat is \\1 - C\\.

## References

Levine, N. (2013). *CrimeStat IV: A Spatial Statistics Program for the
Analysis of Crime Incident Locations*, NCJ 242960 (program version
4.02), ch. 5, pp. 5.26-5.39. Ned Levine & Associates, Houston, and the
National Institute of Justice, Washington, DC.

Cliff, A. D. and Ord, J. K. (1981). *Spatial Processes: Models and
Applications*. Pion, London.

Getis, A. and Ord, J. K. (1992). The analysis of spatial association by
use of distance statistics. *Geographical Analysis*, 24(3), 189-206.
[doi:10.1111/j.1538-4632.1992.tb00261.x](https://doi.org/10.1111/j.1538-4632.1992.tb00261.x)

Bivand, R. S., Pebesma, E. and Gomez-Rubio, V. (2013). *Applied Spatial
Data Analysis with R*, 2nd ed., sec. 9.3. Springer.
[doi:10.1007/978-1-4614-7618-4](https://doi.org/10.1007/978-1-4614-7618-4)

## See also

[`gmoran()`](https://rootcoder007.github.io/crimlab/reference/gmoran.md),
[`gearc()`](https://rootcoder007.github.io/crimlab/reference/gearc.md),
[`gorg()`](https://rootcoder007.github.io/crimlab/reference/gorg.md),
[`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md)

## Examples

``` r
set.seed(1)
p <- cbind(runif(80), runif(80))
v <- p[, 1] + p[, 2] + rnorm(80, sd = 0.3)
r <- spcorr(p, v = v, nb = 6, nsim = 99, seed = 1)
r$tab[, c("hi", "stat", "envlo", "envhi")]
#>          hi        stat       envlo      envhi
#> 1 0.1969204  0.40861782 -0.09602310 0.09847665
#> 2 0.3938407  0.29244160 -0.08311760 0.03506224
#> 3 0.5907611  0.02983752 -0.06261204 0.03226784
#> 4 0.7876815 -0.27637367 -0.08486672 0.07247208
#> 5 0.9846018 -0.75678809 -0.11765307 0.08529920
#> 6 1.1815222 -1.30647963 -0.29447814 0.17711726
plot(r)
```
