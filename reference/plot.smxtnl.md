# Plot the tunnelling function and iterative majorization on a line

Draws, from the numbers
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)
computed in the core, the shapes of Groenen and Heiser (1996):
`which = "slice"`, their Figure 2, the logarithm of the tunnelling
function on the line from the first local minimum \\X^\*\\ (\\t = 0\\,
the pole) through the end \\X^o\\ of the first tunnelling step (\\t =
1\\, a zero) and beyond (towards the horizon); `which = "major"`, their
Figure 1, the stress on that line with two SMACOF majorizing functions,
touching at \\t_0\\ and at the minimum \\t_1\\ of the first.

## Usage

``` r
# S3 method for class 'smxtnl'
plot(x, which = c("slice", "major"), ..., main = NULL)
```

## Arguments

- x:

  A
  [`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)
  result with at least one tunnelling step.

- which:

  `"slice"` or `"major"` (default `"slice"`).

- ...:

  Not used.

- main:

  Title, or `NULL` for the default.

## Value

Invisibly, `x`.

## Examples

``` r
D <- matrix(1 / sqrt(6), 4, 4)
diag(D) <- 0
r <- smxtnl(D, X = cbind(c(-3, -1, 1, 3), 0) / 6, ntun = 1)
plot(r, which = "slice")

plot(r, which = "major")
```
