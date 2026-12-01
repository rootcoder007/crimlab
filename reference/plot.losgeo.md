# Plot a line-of-sight geometry

Panel 1: the ideal points (dots, labelled with `vlab`), the objects
(labelled circles) and, with `line`, the line through the pair (dashed),
its segment (solid) and, filled, the individuals with the largest
difference and the smallest sum: the drawing of Rabinowitz (1976),
Figures 1-3, on data (his Figures 2 and 3 have no line: `line = FALSE`).
Panel 2:
[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)'s
order of the pairs against their true distances. Every position comes
from the core result (`lx`, `ly`, `lv`, `box`).

## Usage

``` r
# S3 method for class 'losgeo'
plot(x, which = 1:2, vlab = NULL, clab = NULL, line = TRUE, ..., main = NULL)
```

## Arguments

- x:

  A
  [`losgeo()`](https://rootcoder007.github.io/crimlab/reference/losgeo.md)
  result.

- which:

  The panels drawn (1, 2 or both). Default `1:2`.

- vlab:

  `NULL` (the default: no labels), `TRUE` (`V1`, `V2`, ...) or the
  labels of the ideal points.

- clab:

  The labels of the objects (`NULL`: `C1`, `C2`, ...).

- line:

  Draw the line and segment of the pair and fill the two individuals.
  Default `TRUE`.

- ...:

  Not used.

- main:

  Title, or `NULL` for the default.

## Value

Invisibly, `x`.

## Examples

``` r
set.seed(4)
V <- matrix(runif(400, -2, 2), 200)
C <- rbind(c(-1, 0), c(1, 0.5), c(0, -1), c(0.5, 1.2))
plot(losgeo(V, C))

# Rabinowitz's Figure 1: X, Y on the line through A and B
g <- losgeo(rbind(c(-3, 3), c(-2.3, 2.6), c(1.2, 0.6), c(1, -1)),
            rbind(c(-2, 2), c(2, -2)))
plot(g, which = 1, vlab = c("X", "X'", "Y'", "Y"), clab = c("A", "B"))
```
