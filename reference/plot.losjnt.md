# Plot a line-of-sight joint space

`which = "config"`: the objects (Rabinowitz 1976, Figure 7); `"joint"`:
individuals and objects with the boundaries of the vote's regions
(Figures 8 and 12; `sub` one vote's individuals, Figures 9-11);
`"groups"`: the mean positions of the groups (Figure 13), labelled by
`glab`. Every position comes from the core result.

## Usage

``` r
# S3 method for class 'losjnt'
plot(
  x,
  which = "joint",
  sub = NULL,
  lines = TRUE,
  clab = NULL,
  glab = NULL,
  ...,
  main = NULL
)
```

## Arguments

- x:

  A
  [`losjnt()`](https://rootcoder007.github.io/crimlab/reference/losjnt.md)
  result.

- which:

  `"config"`, `"joint"` or `"groups"`. Default `"joint"`.

- sub:

  For `"joint"`: draw only the individuals who voted for this column of
  `R`. `NULL`, the default, draws all.

- lines:

  For `"joint"`: draw the boundaries. Default `TRUE`.

- clab:

  The labels of the objects (`NULL`: column names or numbers).

- glab:

  The labels of the groups (`NULL`: `"*"` for the population, then the
  group labels).

- ...:

  Not used.

- main:

  Title, or `NULL` for the default.

## Value

Invisibly, `x`.

## Examples

``` r
set.seed(7)
C <- cbind(cos(1:6), sin(1:6)) * 2
V <- matrix(rnorm(200), 100)
D <- sqrt(outer(V[, 1], C[, 1], "-")^2 + outer(V[, 2], C[, 2], "-")^2)
R <- round(100 - 25 * D + matrix(rnorm(600, 0, 5), 100))
j <- losjnt(R, vote = apply(D[, 1:3], 1, which.min))
plot(j, which = "config")
```
