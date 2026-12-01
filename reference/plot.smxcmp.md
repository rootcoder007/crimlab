# Plot a comparison of minimisation methods

Box plots of the stress-1 of the random starts, one box per method
(`smxcmp`), or per Minkowski exponent in one panel per method for one
dimensionality (`smxsim`; the layout of Groenen, Heiser and Meulman
1999, Figures 6-8), from the box statistics the core computed.

## Usage

``` r
# S3 method for class 'smxcmp'
plot(x, ..., main = NULL)

# S3 method for class 'smxsim'
plot(x, ndim = x$cells$ndim[1], ..., main = NULL)
```

## Arguments

- x:

  A
  [`smxcmp()`](https://rootcoder007.github.io/crimlab/reference/smxcmp.md)
  or
  [`smxsim()`](https://rootcoder007.github.io/crimlab/reference/smxsim.md)
  result.

- ...:

  Not used.

- main:

  Title, or `NULL` for the default.

- ndim:

  For `smxsim`: the dimensionality drawn (default `x$cells$ndim[1]`).

## Value

Invisibly, `x`.

## Examples

``` r
set.seed(2)
D <- as.matrix(dist(matrix(runif(20), 10)))
plot(smxcmp(D, nstart = 5, smooth = 5))
```
