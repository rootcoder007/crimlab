# Monte Carlo design of the line-of-sight method

The simulation of Rabinowitz (1976, pp. 361-364): ratings of `nobj`
objects by `nind` individuals generated from distances in the plane
under three distributions, scored by three ways of ordering object pairs
(line of sight, sums of squared differences, Pearson correlations), each
followed by nonmetric scaling: his Tables 2 and 3, and the densities of
his Figure 5. Computed in the C++ core.

## Usage

``` r
lossim(
  nind = 1000,
  nobj = 12,
  ndim = 2,
  expo = 3,
  shift = 1.5,
  stretch = 2,
  seed = 42
)
```

## Arguments

- nind, nobj:

  Individuals and objects (his 1000 and 12). Defaults `nind = 1000`,
  `nobj = 12`.

- ndim:

  The dimensionality of the nonmetric scaling
  ([`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md)).
  Default `2`.

- expo:

  Passed to
  [`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md).
  Default `3`.

- shift, stretch:

  The shift of the individuals' first coordinate (1.5) and the stretch
  factor (2) of his shifted and stretched distributions. Defaults
  `shift = 1.5`, `stretch = 2`.

- seed:

  The seed. Default `42`.

## Value

A list of class `lossim`: `R1` (the coded ratings of the first
condition), `O` (the objects as drawn), `cond` (the 12 conditions),
`tab` (12 by 7: `los_rho`, `los_det`, `ssd_rho`, `ssd_det`, `cor_rho`,
`cor_det`, `dsrho`) and `ell` (`x`, `y`, `panel` 1-3, `who` 0 objects, 1
individuals).

## Details

**Data.** Objects \\o_j\\ and individuals \\v_i\\ with independent
\\N(0, 1)\\ coordinates in two dimensions. Overlapping: as drawn;
shifted: \\v\_{i1}\\ plus `shift` (his 1.5); stretched: \\o\_{j1}\\ and
\\v\_{i2}\\ times `stretch` (his 2). The values \\y\_{ij} = \lVert v_i -
o_j\rVert\\ or \\\ln y\_{ij}\\ ("LN"); "+ E" adds independent \\N(0,
s^2)\\ errors, \\s\\ the standard deviation of the set (half the
variance unexplained, as in his design). Each set is put in standard
scores \\z\\ and coded 1 to 9 at the cut points \\-1.75, -1.25, \dots,
1.75\\ (a value on a cut point goes to the higher code). Twelve
conditions in his row order.

**Methods.** Line of sight:
[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)
(`rev = FALSE`: small is near), its \\\hat b\\ matrix; sums of squared
differences \\\sum_i (r\_{ia} - r\_{ib})^2\\; Pearson: \\1 -
\mathrm{cor}(r\_{\cdot a}, r\_{\cdot b})\\. For each, `rho` is
Spearman's correlation of its order of the pairs with the true distances
\\\lVert o_a - o_b\rVert\\ (average ranks for ties), and `det` the
coefficient of metric determinacy (Young 1970), the squared Pearson
correlation of the true distances and those of the
[`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md)
solution in `ndim` dimensions. `dsrho` (Table 3) is
[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)'s
`rho`, Spearman's correlation of the orders by the largest differences
and by the smallest sums.

**Figure 5.** `ell` holds the ellipses with probability 1/2 of each
distribution: semi-axes \\\sqrt{2\ln 2}\\ times the standard deviations
(\\P(\chi^2_2 \le 2\ln 2) = 1/2\\), as his caption states.

Random numbers come from the package's generator and his nonmetric
scaling program is not specified, so his numbers are not reproduced; the
design is his. The paper does not say how values on a cut point are
coded.

## References

Rabinowitz, G. (1976). A procedure for ordering object pairs consistent
with the multidimensional unfolding model. Psychometrika, 41(3),
349-373. [doi:10.1007/BF02293560](https://doi.org/10.1007/BF02293560)

Young, F. W. (1970). Nonmetric multidimensional scaling: recovery of
metric information. Psychometrika, 35(4), 455-473.
[doi:10.1007/BF02291820](https://doi.org/10.1007/BF02291820)

## See also

[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md),
[`losjnt()`](https://rootcoder007.github.io/crimlab/reference/losjnt.md),
[`nmdsf()`](https://rootcoder007.github.io/crimlab/reference/nmdsf.md)

## Examples

``` r
s <- lossim(nind = 150, nobj = 8)
s
#>                    los_rho los_det ssd_rho ssd_det cor_rho cor_det dsrho
#> Overlapping          0.984   0.986   0.927   0.841   0.878   0.860 0.893
#> Shifted              0.982   0.983   0.900   0.790   0.947   0.919 0.945
#> Stretched            0.962   0.963   0.923   0.873   0.839   0.719 0.840
#> LN Overlapping       0.978   0.981   0.873   0.711   0.852   0.793 0.887
#> LN Shifted           0.984   0.975   0.779   0.578   0.916   0.896 0.902
#> LN Stretched         0.986   0.977   0.858   0.674   0.809   0.664 0.728
#> Overlapping + E      0.904   0.833   0.898   0.782   0.826   0.680 0.625
#> Shifted + E          0.942   0.730   0.907   0.793   0.863   0.764 0.634
#> Stretched + E        0.804   0.732   0.941   0.946   0.761   0.644 0.607
#> LN Overlapping + E   0.806   0.777   0.802   0.550   0.791   0.612 0.342
#> LN Shifted + E       0.846   0.880   0.776   0.536   0.846   0.794 0.332
#> LN Stretched + E     0.838   0.704   0.776   0.644   0.788   0.586 0.400
plot(s)
```
