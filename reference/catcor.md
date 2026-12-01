# Correlation of counts per unit between categories

Counts the events of each category (offence type, call type) by unit
(neighbourhood, beat, district), over the union of the units with a 0
where a category has none, and gives the Pearson correlations of those
counts between every pair of categories: whether the same places score
high on both.

## Usage

``` r
catcor(units)
```

## Arguments

- units:

  A named list, one element per category: the unit of each event (`NA`
  dropped).

## Value

A list of class `catcor`: `r` (categories by categories, `NA` for a
category of one count everywhere), `counts` (units by categories),
`units` and `cats` (sorted).

## Details

With \\c\_{up}\\ the count of category \\p\\ in unit \\u\\ of \\U\\
units and \\\bar c_p\\ its mean over the units, \$\$r\_{pq} =
\frac{\sum_u (c\_{up} - \bar c_p)(c\_{uq} - \bar c_q)}{\sqrt{\sum_u
(c\_{up} - \bar c_p)^2 \sum_u (c\_{uq} - \bar c_q)^2}}.\$\$ Only units
with at least one event of some category enter, so a place with no event
of any kind does not count. Larger units have more of everything, which
makes the correlations positive; divide by a population or area first
when that is not the question. No test is given: counts of events by
place are not independent.

Errors: `units` not a named list of two categories at least, of
character vectors; fewer than two units in all.

**Notation.** Units \\u = 1, \dots, U\\, categories \\p\\, counts
\\c\_{up}\\ as above.

**Algorithm.** One tabulation of the units by category, then Pearson's
correlations in closed form (`NA` for a category whose counts do not
vary).

**Assumptions.** Descriptive only (no test, as said above).

## References

Pearson, K. (1896). Mathematical contributions to the theory of
evolution. III. Regression, heredity, and panmixia. *Philosophical
Transactions of the Royal Society A*, 187, 253-318.
[doi:10.1098/rsta.1896.0007](https://doi.org/10.1098/rsta.1896.0007)

## See also

Other counts over time:
[`arimfc()`](https://rootcoder007.github.io/crimlab/reference/arimfc.md),
[`fpdens()`](https://rootcoder007.github.io/crimlab/reference/fpdens.md),
[`lvfit()`](https://rootcoder007.github.io/crimlab/reference/lvfit.md),
[`ousim()`](https://rootcoder007.github.io/crimlab/reference/ousim.md),
[`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)

## Examples

``` r
# simulated events of three categories in 20 areas
set.seed(1)
a <- sprintf("%02d", 1:20)
u <- list(theft = sample(a, 200, TRUE), assault = sample(a, 80, TRUE),
          fraud = sample(a, 50, TRUE))
catcor(u)$r
#>             assault       fraud       theft
#> assault  1.00000000 -0.39207576  0.06201737
#> fraud   -0.39207576  1.00000000 -0.05721296
#> theft    0.06201737 -0.05721296  1.00000000
```
