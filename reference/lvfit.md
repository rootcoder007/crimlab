# Lotka-Volterra rates of a yearly count series

Treats yearly counts as the prey \\x(t)\\ and their three-year trailing
mean as a stand-in predator \\y(t)\\ (an enforcement series can take its
place) in \$\$\dot x = \alpha x - \beta x y, \qquad \dot y = \delta x
y - \gamma y:\$\$ with \\x_t = \max(c_t, 1)\\, \\c_t\\ the count of year
\\t\\, \\y_t\\ the mean of \\x\_{t-2}, x\_{t-1}, x_t\\ (\\x_t\\ itself
for the first two years), and \\\mathrm{med}\\ the median, \$\$\alpha =
\mathrm{med}\_t \log\frac{x\_{t+1}}{x_t} + 0.05, \quad \gamma =
-\mathrm{med}\_t \log\frac{y\_{t+1}}{y_t} + 0.05, \quad \beta =
\frac{\alpha}{\mathrm{med}(y)}, \quad \delta =
\frac{\gamma}{\mathrm{med}(x)},\$\$ and the linearised cycle has period
\\2\pi / \sqrt{\alpha\gamma}\\ (D'Orsogna and Perc 2015, section 3.4),
with \\\alpha\gamma\\ floored at \\10^{-6}\\. The 0.05 offsets keep the
rates positive; they are a convention, not estimated. The rates describe
the series; they are not a fitted dynamical model, and the period is not
a forecast of a turning point.

## Usage

``` r
lvfit(y, year = NULL)
```

## Arguments

- y:

  The yearly counts (counts below 1 count as 1), five at least.

- year:

  `NULL` (default; the years are numbered 1, 2, ...) or the year of each
  count.

## Value

A list of class `lvfit`: `alpha`, `beta`, `gamma`, `delta`, `period`,
`year`, `prey` and `pred`.

## Details

Errors: `y` with fewer than five values or below 0; `year` of another
length.

**Notation.** Years \\t\\, \\x_t\\, \\y_t\\ as above.

**Algorithm.** Closed form (medians of log ratios); no fit of the
differential equations is made.

**Assumptions.** None that would make the rates estimates of a dynamical
system: they are descriptive conventions, as said above.

## References

D'Orsogna, M. R. and Perc, M. (2015). Statistical physics of crime: a
review. *Physics of Life Reviews*, 12, 1-21.
[doi:10.1016/j.plrev.2014.11.001](https://doi.org/10.1016/j.plrev.2014.11.001)

## See also

Other counts over time:
[`arimfc()`](https://rootcoder007.github.io/crimlab/reference/arimfc.md),
[`catcor()`](https://rootcoder007.github.io/crimlab/reference/catcor.md),
[`fpdens()`](https://rootcoder007.github.io/crimlab/reference/fpdens.md),
[`ousim()`](https://rootcoder007.github.io/crimlab/reference/ousim.md),
[`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)

## Examples

``` r
lvfit(c(410, 455, 430, 470, 520, 498, 515), year = 2017:2023)$period
#> [1] 299.0938
```
