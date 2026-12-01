# Print the local-minimum simulation in the paper's layout

Print the local-minimum simulation in the paper's layout

## Usage

``` r
# S3 method for class 'smxlsm'
print(x, ...)
```

## Arguments

- x:

  A
  [`smxlsm()`](https://rootcoder007.github.io/crimlab/reference/smxlsm.md)
  result.

- ...:

  Not used.

## Value

Invisibly, `x`.

## Examples

``` r
print(smxlsm(n = 5, ndim = 1:2, err = c(0, 50), nstart = 5))
#> Local minima (starts in the lowest), Minkowski p = 2 
#>  ndim n    0%   50%
#>     1 5 5 (1) 5 (1)
#>     2 5 1 (5) 1 (5)
```
