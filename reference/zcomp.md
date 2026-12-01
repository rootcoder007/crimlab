# Composite index of standardised counts

Ranks units (neighbourhoods, divisions) on several kinds of crime at
once: each category's counts are standardised across the units (minus
the mean, over the standard deviation) and the standardised values are
summed with weights. A category whose counts do not vary contributes 0
to every unit. A unit with no row for a category counts 0 there, and its
standardised value is computed with that 0.

## Usage

``` r
zcomp(x, unit, cat, w = NULL)
```

## Arguments

- x:

  The counts: numbers from 0, one per row.

- unit:

  The unit of each row: labels, at least two units.

- cat:

  The category of each row: labels.

- w:

  `NULL` for equal weights, or the weight of each category: numbers from
  0, named by category or in the order of the categories.

## Value

An object of class `zcomp`, a list: `tab`, a data frame with one row per
unit (`unit`, `comp` the composite, `rank` with 1 the highest and ties
sharing the lowest rank); `cat`, one row per category (`cat`, `mean`,
`sd` and `w`); `z`, the matrix of standardised counts, units by
categories.

## Details

With \\x\_{uc}\\ the count of unit \\u\\ in category \\c\\, \\\bar x_c\\
and \\s_c\\ its mean and standard deviation over the \\m\\ units
(divisor \\m - 1\\), \$\$z\_{uc} = (x\_{uc} - \bar x_c) / s_c, \qquad
\mathrm{comp}\_u = \sum_c w_c z\_{uc}.\$\$ The composite ranks units
against one another in this set; it has no unit, and adding or removing
a unit changes every value.

Errors: `x` below 0; `unit` with fewer than two units; `cat` not one
label per row; `w` below 0, or unnamed and not one per category.

## Setting and notation

Units \\u = 1, \dots, m\\, categories \\c\\, counts \\x\_{uc}\\ (summed
over rows, 0 when absent), weights \\w_c\\ (1 each by default); the
symbols above.

## Algorithm

The units-by-categories matrix of counts, column means and standard
deviations, \\z\_{uc}\\ (0 for a category with \\s_c = 0\\), the
weighted row sums, and ranks with ties at the lowest rank
(`rank(-comp, ties.method = "min")`). Closed forms.

## Assumptions

Standardising treats a unit's excess in a rare category like the same
excess in a common one; with skewed counts a single extreme unit
dominates the standard deviation. Counts are not divided by population
here: give rates for units of different sizes.

## See also

[`crsev()`](https://rootcoder007.github.io/crimlab/reference/crsev.md).

## Examples

``` r
d <- data.frame(hood = rep(c("a", "b", "c"), 2),
                kind = rep(c("assault", "theft"), each = 3),
                n = c(5, 9, 1, 30, 22, 41))
zcomp(d$n, d$hood, d$kind)
#> zcomp: composite of 2 standardised categories
#>  unit        comp rank
#>     a -0.10482848    3
#>     b  0.05654365    1
#>     c  0.04828484    2
```
