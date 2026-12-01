# Plot the tuning experiment of the tunnelling step

A perspective plot of the iterations against \\1/\lambda\\ and
\\\omega\\, as Groenen and Heiser (1996), Figure 3.

## Usage

``` r
# S3 method for class 'smxtun'
plot(x, theta = 40, phi = 25, ..., main = NULL)
```

## Arguments

- x:

  A
  [`smxtun()`](https://rootcoder007.github.io/crimlab/reference/smxtun.md)
  result.

- theta, phi:

  Viewing angles of
  [`graphics::persp()`](https://rdrr.io/r/graphics/persp.html) (defaults
  40 and 25).

- ...:

  Not used.

- main:

  Title, or `NULL` for the default.

## Value

Invisibly, `x`.

## Examples

``` r
g <- as.matrix(expand.grid(1:3, 1:3))
set.seed(3)
r <- smxtun(as.matrix(dist(g)), X = matrix(rnorm(18), 9),
            lambda = 1 / c(2, 3, 4), omega = c(1, 2), tmax = 200)
plot(r)
```
