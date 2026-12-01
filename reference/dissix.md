# Indices of residential segregation

The evenness of groups across areal units (Massey and Denton 1988), from
a table of counts with one row per unit and one column per group:
Duncan's dissimilarity between each pair of groups \\k\\ and \\l\\,
\$\$D\_{kl} = \frac{1}{2} \sum_i \Big\| \frac{x\_{ik}}{X_k} -
\frac{x\_{il}}{X_l} \Big\|,\$\$ \\x\_{ik}\\ the count of group \\k\\ in
unit \\i\\ and \\X_k\\ its total (the share of either group that would
have to move for the two to be spread alike), and for each group \\k\\
against the rest, with \\t_i\\ the unit's total, \\T\\ the grand total,
\\p_i = x\_{ik} / t_i\\, \\P = X_k / T\\ and \\E(p) = -p \log p - (1 -
p) \log(1 - p)\\ (Massey and Denton 1988), \$\$IS = \frac{1}{2} \sum_i
\Big\| \frac{x\_{ik}}{X_k} - \frac{t_i - x\_{ik}}{T - X_k} \Big\|,
\qquad H = \sum_i \frac{t_i (E(P) - E(p_i))}{T \\ E(P)},\$\$ \$\$A = 1 -
\frac{P}{1 - P} \Big( \sum_i \frac{(1 - p_i)^{1-\delta} p_i^{\delta}
t_i}{P T} \Big)^{1/(1-\delta)}, \qquad G = \frac{\sum_i \sum_j t_i t_j
\|p_i - p_j\|}{2 T^2 P (1 - P)},\$\$ the segregation index, Theil's
entropy index, Atkinson's index with shape \\\delta\\ (`delta`) and the
Gini index; all four are 0 when every unit has the group's overall share
and 1 at complete separation (`NA` when the group is everyone). With
weights \\w\_{ij}\\ between the units, Morrill's (1991) adjusted
\$\$D^{adj}\_{kl} = D\_{kl} - \frac{\sum_i \sum_j w\_{ij} \|z_i -
z_j\|}{\sum_i \sum_j w\_{ij}}, \qquad z_i = \frac{x\_{ik}}{x\_{ik} +
x\_{il}}\$\$ (\\z_i = 0\\ when the unit has neither group) subtracts the
weighted mean absolute difference of the pair's shares between
neighbouring units, so that segregation across a boundary counts less
than segregation within. Units with no one in them are left out. The
indices describe how groups are spread over the units; they say nothing
about why, and they change with the size and the boundaries of the
units. That `D` lies between 0 and 1 is proved in Lean: see
`proof("dissix")`.

## Usage

``` r
dissix(x, delta = 0.5, w = NULL)
```

## Arguments

- x:

  The counts: a matrix or data frame of numbers from 0, units by groups
  (named columns), every group with a positive total.

- delta:

  Atkinson's shape, above 0 and below 1. Default `0.5`.

- w:

  `NULL` (no adjusted index: `dm` is `NULL`), or weights between the
  units (as
  [`gmoran()`](https://rootcoder007.github.io/crimlab/reference/gmoran.md)
  takes them), with a positive total.

## Value

A list of class `dissix`: `d`, the matrix of `D`; `grp`, a data frame of
`group`, `is`, `h`, `atk` and `gini`; `dm`, `NULL` or the matrix of
Morrill's `D`; and `delta`.

## Setting and notation

Units \\i = 1, \dots, n\\ (rows of `x`), groups \\k\\ (columns),
\\x\_{ik}\\, \\X_k\\, \\t_i\\, \\T\\, \\p_i\\, \\P\\ and \\w\_{ij}\\ as
above.

## Algorithm

Closed forms over the units with a positive total: \\O(n K^2)\\ for the
pairwise indices, \\O(n^2)\\ for the Gini index and for Morrill's
adjustment.

## Assumptions

The indices are descriptive; computed from samples (not full counts)
they are biased upwards, most in small units, and no correction or
standard error is given. They depend on the unit boundaries (the
modifiable areal unit problem).

## References

Duncan, O. D. and Duncan, B. (1955). A methodological analysis of
segregation indexes. *American Sociological Review*, 20(2), 210-217.
[doi:10.2307/2088328](https://doi.org/10.2307/2088328)

Massey, D. S. and Denton, N. A. (1988). The dimensions of residential
segregation. *Social Forces*, 67(2), 281-315.
[doi:10.2307/2579183](https://doi.org/10.2307/2579183)

Morrill, R. L. (1991). On the measure of geographic segregation.
*Geography Research Forum*, 11, 25-36.
[doi:10.64166/p1b4ca43](https://doi.org/10.64166/p1b4ca43)

## See also

[`spwt()`](https://rootcoder007.github.io/crimlab/reference/spwt.md) for
the weights,
[`gmoran()`](https://rootcoder007.github.io/crimlab/reference/gmoran.md)

## Examples

``` r
x <- cbind(a = c(90, 80, 10, 5, 50), b = c(10, 20, 85, 95, 50))
dissix(x)
#> dissix: dissimilarity between groups
#>           a         b
#> a 0.0000000 0.6284779
#> b 0.6284779 0.0000000
#>  group        is         h       atk      gini
#>      a 0.6284779 0.4052672 0.5217079 0.7680033
#>      b 0.6284779 0.4052672 0.5217079 0.7680033
dissix(x, w = spwt(nb = list(2, c(1, 3), c(2, 4), c(3, 5), 4),
                   type = "contig"))$dm
#>           a         b
#> a 0.0000000 0.3134779
#> b 0.3134779 0.0000000
```
