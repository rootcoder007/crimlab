# Plot a line-of-sight ordering

Left: the adequacy \\\mathrm{DISCRIM} \cdot
\mathrm{DENSE}^{\mathrm{EXPO}}\\ of each row of \\\hat B\\ examined, the
row used marked. Right: the ranks of the pairs by the cumulative sums
against those by the cumulative differences at that row, whose Spearman
correlation is `rho` (Rabinowitz 1976, "Goodness of fit"). The paper has
no figure of these.

## Usage

``` r
# S3 method for class 'losord'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- x:

  A
  [`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)
  result.

- ...:

  Passed to the plotting frame.

- main:

  Title, or `NULL` for the default.

- col, pal:

  Colours, as for the package's other plots.

## Value

Invisibly, `x`.

## Examples

``` r
R <- cbind(c(20, 70, 70, 10, 30), c(40, 50, 30, 60, 20),
           c(20, 60, 60, 60, 20))
plot(losord(R))
```
