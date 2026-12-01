# Plot the distributions of the line-of-sight simulation

Rabinowitz (1976), Figure 5: one panel per distribution, the ellipses
holding probability 1/2 of the objects (solid) and the individuals
(dashed), from the core result.

## Usage

``` r
# S3 method for class 'lossim'
plot(x, ...)
```

## Arguments

- x:

  A
  [`lossim()`](https://rootcoder007.github.io/crimlab/reference/lossim.md)
  result.

- ...:

  Not used.

## Value

Invisibly, `x`.

## Examples

``` r
plot(lossim(nind = 50, nobj = 6))
```
