# Plot the local minima of random starts

From the numbers
[`smxloc()`](https://rootcoder007.github.io/crimlab/reference/smxloc.md)
computed in the core: `which = "hist"`, a histogram of the stress of the
distinct local minima (Groenen and Heiser 1996, Figure 4); `"minima"`,
the nine best configurations with their stress and percentage of starts
(Figure 5); `"config"`, the best one with labels (Figure 6).

## Usage

``` r
# S3 method for class 'smxloc'
plot(x, which = c("hist", "minima", "config"), lab = x$lab, ..., main = NULL)
```

## Arguments

- x:

  A
  [`smxloc()`](https://rootcoder007.github.io/crimlab/reference/smxloc.md)
  result (two dimensions for the configurations).

- which:

  `"hist"`, `"minima"` or `"config"` (default `"hist"`).

- lab:

  Object labels (default: the row names of `D`, else numbers).

- ...:

  Not used.

- main:

  Title, or `NULL` for the default.

## Value

Invisibly, `x`.

## Examples

``` r
set.seed(4)
D <- as.matrix(dist(matrix(runif(16), 8))) * exp(rnorm(64, sd = 0.3))
r <- smxloc((D + t(D)) / 2, nstart = 20, anchor = 1:3)
plot(r, which = "hist")

plot(r, which = "minima")
```
