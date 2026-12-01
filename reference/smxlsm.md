# Simulation of the number of local minima of SMACOF

The experiment of Groenen and Heiser (1996, section 6, Tables 2 and 3):
for every dimensionality, number of objects and error level a gauge is
generated and SMACOF is run from `nstart` random starts; the table
reports the number of distinct local minima and, in parentheses, the
starts that ended in the lowest. Computed in the C++ core.

## Usage

``` r
smxlsm(
  n = c(5, 10, 20, 40),
  ndim = c(1, 2, 3, 5, 10),
  err = c(0, 50, 100, 250),
  p = 2,
  nstart = 100,
  maxit = 1000,
  seed = 42,
  tol = 1e-07
)
```

## Arguments

- n:

  Numbers of objects (the paper: 5, 10, 20, 40; city-block 5, 10).
  Default `c(5, 10, 20, 40)`.

- ndim:

  Dimensionalities (the paper: 1, 2, 3, 5, 10). Default
  `c(1, 2, 3, 5, 10)`.

- err:

  Error levels \\a\\ in percent (the paper: 0, 50, 100, 250). Default
  `c(0, 50, 100, 250)`.

- p:

  2 (Table 2) or 1 (Table 3), or any exponent from 1 to 2 (default 2).

- nstart, maxit, seed, tol:

  As for
  [`smxloc()`](https://rootcoder007.github.io/crimlab/reference/smxloc.md)
  (100 starts in the paper).

## Value

A list of class `smxlsm`: a data frame `cells` (`ndim`, `n`, `err`,
`nmin`, `nbest`, `best` the lowest stress) and `p`.
[`print.smxlsm()`](https://rootcoder007.github.io/crimlab/reference/print.smxlsm.md)
prints it in the layout of their Tables 2 and 3.

## Details

A gauge: coordinates uniform on \\\[0, 1)\\ (\\n \times\\ `ndim`), their
Minkowski distances, each multiplied by \\e^{a\varepsilon/100}\\ with
\\\varepsilon\\ standard normal per pair (log-normal error, Wagenaar and
Padmos 1971, as the paper uses). Minima are counted as in
[`smxloc()`](https://rootcoder007.github.io/crimlab/reference/smxloc.md).
The cells are run in the order `ndim`, `n`, `err` from one generator, so
the paper's random gauges are not reproduced: the design is theirs, the
numbers differ.

## References

Groenen, P. J. F. and Heiser, W. J. (1996). The tunneling method for
global optimization in multidimensional scaling. Psychometrika, 61(3),
529-550. [doi:10.1007/BF02294553](https://doi.org/10.1007/BF02294553)

Wagenaar, W. A. and Padmos, P. (1971). Quantitative interpretation of
stress in Kruskal's multidimensional scaling technique. British Journal
of Mathematical and Statistical Psychology, 24(1), 101-110.
[doi:10.1111/j.2044-8317.1971.tb00452.x](https://doi.org/10.1111/j.2044-8317.1971.tb00452.x)

## See also

[`smxloc()`](https://rootcoder007.github.io/crimlab/reference/smxloc.md)

## Examples

``` r
s <- smxlsm(n = c(5, 6), ndim = 1:2, err = c(0, 50), nstart = 10)
s
#> Local minima (starts in the lowest), Minkowski p = 2 
#>  ndim n     0%    50%
#>     1 5  8 (2)  6 (1)
#>     1 6  8 (2) 10 (1)
#>     2 5 1 (10) 1 (10)
#>     2 6  2 (7) 1 (10)
```
