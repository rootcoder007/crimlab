# Gravity-model dissimilarities from a table of counts

Turns a square table of counts \\n\_{ij}\\ (for example citations of
journal \\i\\ by journal \\j\\) into dissimilarities and weights for
metric scaling by the gravity model of Groenen and Heiser (1996, eqs.
29-30, Case 4). Computed in the C++ core.

## Usage

``` r
smxgrv(N)
```

## Arguments

- N:

  A square matrix of non-negative counts (rows cited, columns citing);
  the diagonal (self-citations) is ignored.

## Value

A list: `D` (dissimilarities, `NA` where \\s\_{ij} = 0\\), `w`, `S` (the
symmetric part) and `m` (the masses), with the names of `N`.

## Details

The model \\d\_{ij}^2(X) = m_i m_j / n\_{ij}\\ (the force between two
masses falls with the squared distance) gives, on the symmetric part
\\s\_{ij} = (n\_{ij} + n\_{ji})/2\\ without the diagonal, with \\m_i =
\sum\_{j \ne i} s\_{ij}\\, \$\$\delta\_{ij} = \Big(\frac{m_i
m_j}{s\_{ij}}\Big)^{1/2},\quad w\_{ij} = 1 \\ (s\_{ij} \> 0),\quad
w\_{ij} = 0,\\ \delta\_{ij} = \mathrm{NA} \\ (s\_{ij} = 0).\$\$ The
paper symmetrises the table before applying the model but does not print
how; the mean of the two directions is used here. Its citation table
(Table 4, 28 journals, CWTS) is not shipped.

## References

Groenen, P. J. F. and Heiser, W. J. (1996). The tunneling method for
global optimization in multidimensional scaling. Psychometrika, 61(3),
529-550. [doi:10.1007/BF02294553](https://doi.org/10.1007/BF02294553)

## See also

[`smxloc()`](https://rootcoder007.github.io/crimlab/reference/smxloc.md),
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)

## Examples

``` r
set.seed(5)
N <- matrix(rpois(36, 8), 6)
g <- smxgrv(N)
smxloc(g$D, w = g$w, nstart = 10, anchor = 1:3)
#> 8 local minima of 10 starts
#>        stress starts pct
#> 1 0.044541179      1  10
#> 2 0.048289969      1  10
#> 3 0.060913398      1  10
#> 4 0.062219607      1  10
#> 5 0.064456735      2  20
#> 6 0.069835365      1  10
#> 7 0.080362252      2  20
#> 8 0.081607254      1  10
```
