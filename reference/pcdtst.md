# Pesaran's CD test of cross-sectional dependence in a panel

Whether the residuals (or any variable) of a unit-by-period panel move
together across units, the test Andreatta et al. (2023, p. 1376) run on
the residuals of their waste-crime models before deciding a spatial
model is not needed. For each pair of units the correlation `rho_ab` of
their values over the `T_ab` periods they share, about the means over
those periods; \$\$CD = \frac{1}{\sqrt{m}} \sum\_{a \< b} \sqrt{T\_{ab}}
\\ \hat\rho\_{ab}\$\$ over the \\m\\ pairs, which for a balanced panel
of \\N\\ units and \\T\\ periods is \\\sqrt{2T / (N (N - 1))} \sum
\hat\rho\_{ab}\\, standard normal under no dependence (Pesaran 2021). A
large \\\|CD\|\\ says the units move together (a common shock, a spatial
spill-over); positive and negative correlations can cancel in \\CD\\,
which `absrho` shows. Pairs that share fewer than two periods, or along
which a unit does not vary, are left out. This is the statistic of
`plm::pcdtest(test = "cd")`. For dependence between neighbours rather
than across all pairs, use
[`gmoran()`](https://rootcoder007.github.io/crimlab/reference/gmoran.md)
on each period's residuals, as Andreatta et al. also do.

## Usage

``` r
pcdtst(x, unit, time)
```

## Arguments

- x:

  The values of each row: finite numbers (residuals of a panel model,
  typically).

- unit:

  The unit of each row: labels.

- time:

  The period of each row: numbers; each unit at most once per period.

## Value

A named numeric vector: `cd`, `p` (two-sided normal), `rho` and `absrho`
(the mean correlation and the mean absolute correlation of the pairs),
`pairs` (`m`), `units` and `periods`.

## Setting and notation

Units \\a, b\\, \\T\_{ab}\\ the periods both have, \\\hat\rho\_{ab}\\
the correlation over them (about the means over those periods), \\m\\
the pairs used; \\H_0\\: no cross-sectional dependence.

## Algorithm

All pairs: the shared periods, the correlation, the sum above; \\p = 2
\Phi(-\|CD\|)\\ and `absrho` the mean of \\\|\hat\rho\_{ab}\|\\. \\O(N^2
T)\\.

## Assumptions

The normal reference is asymptotic in \\N\\ and \\T\\ and assumes the
values have mean zero within units (residuals of a model with unit
effects); it has low power against dependence whose correlations average
to zero.

## References

Andreatta, D., Favarin, S., Lisciandra, M. and Millemaci, E. (2023).
Digging into waste: an analysis of waste crime in the Italian provinces.
*Regional Studies*, 57(7), 1367-1379.
[doi:10.1080/00343404.2022.2135697](https://doi.org/10.1080/00343404.2022.2135697)

Pesaran, M. H. (2021). General diagnostic tests for cross-sectional
dependence in panels. *Empirical Economics*, 60(1), 13-50.
[doi:10.1007/s00181-020-01875-7](https://doi.org/10.1007/s00181-020-01875-7)

## See also

[`fepnl()`](https://rootcoder007.github.io/crimlab/reference/fepnl.md),
[`gmoran()`](https://rootcoder007.github.io/crimlab/reference/gmoran.md),
[`gmmpnl()`](https://rootcoder007.github.io/crimlab/reference/gmmpnl.md)

## Examples

``` r
set.seed(3)
d <- expand.grid(year = 2009:2017, prov = paste0("p", 1:20))
common <- rnorm(9)
d$e <- rnorm(180) + 0.8 * common[d$year - 2008]
pcdtst(d$e, d$prov, d$year)
#>           cd            p          rho       absrho        pairs        units 
#> 9.390043e+00 5.997592e-21 2.270751e-01 3.385986e-01 1.900000e+02 2.000000e+01 
#>      periods 
#> 9.000000e+00 
# the residuals of a two-way fit
d$x <- rnorm(180)
d$y <- d$x + d$e
pcdtst(fepnl(d$y, d$x, d$prov, d$year)$resid, d$prov, d$year)
#>           cd            p          rho       absrho        pairs        units 
#>  -2.14401630   0.03203158  -0.05184776   0.29758687 190.00000000  20.00000000 
#>      periods 
#>   9.00000000 
```
