# Distributions by group: ridgelines, distribution functions, violins, hexagonal bins and concentration curves

Plots of many values, split by a group. `plotrdg()` stacks a kernel
density per group (a ridgeline plot); `plotcdfs()` overlays the
empirical distribution functions; `plotvln()` draws a violin per group
with its median and quartiles; `plothex()` counts two variables in
hexagonal bins, shaded by count; `plotgain()` overlays the concentration
(Lorenz) curves of the groups with their Gini coefficients.

## Usage

``` r
plotrdg(x, grp = NULL, bw = "nrd0", ..., main = NULL, col = NULL, pal = NULL)

plotcdfs(x, grp = NULL, ..., main = NULL, col = NULL, pal = NULL)

plotvln(x, grp = NULL, bw = "nrd0", ..., main = NULL, col = NULL, pal = NULL)

plothex(x, y, bins = 30L, ..., main = NULL, col = NULL, pal = NULL)

plotgain(x, grp = NULL, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- x:

  Numbers (non-negative for `plotgain()`).

- grp:

  `NULL` (one group) or a group per value of `x`.

- bw:

  The kernel bandwidth: one positive number or a rule known to
  [`stats::density()`](https://rdrr.io/r/stats/density.html) (`"nrd0"`,
  `"nrd"`, `"ucv"`, `"bcv"`, `"sj"`, `"sj-ste"`, `"sj-dpi"`). Default
  `"nrd0"`.

- ...:

  Passed to the base-graphics call that draws the frame.

- main:

  `NULL` (a default title) or one string.

- col:

  `NULL` (the palette) or colours.

- pal:

  `NULL` (the session palette, see
  [`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md))
  or a palette name for
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

- y:

  For `plothex()`, numbers, one per value of `x`.

- bins:

  The number of hexagons across: one whole number from 2 to 500, 30 by
  default.

## Value

Invisibly, a data frame of what was drawn: `grp`, `x` and `y` (the
density, or the share at or below), for `plotvln()` with the quartiles
as attribute `summary`; for `plothex()` the hexagon centres `x`, `y` and
`count`, by row of hexagons and then column; for `plotgain()` `grp`,
`pop` and `share`, with the Gini per group as attribute `gini`. Values
that are not finite are left out.

## Details

The ridgelines and violins draw the kernel density estimate of
[`stats::density()`](https://rdrr.io/r/stats/density.html) with its
default Gaussian kernel, \$\$\hat f(x) = \frac{1}{n h} \sum\_{i=1}^n
K\Big(\frac{x - x_i}{h}\Big),\$\$ with \\h\\ the bandwidth `bw` and
\\K\\ the standard normal density (Silverman 1986); a smaller `bw` shows
more bumps, some of them noise. The distribution functions are the
empirical \\\hat F(x) = \\\\i : x_i \le x\\ / n\\: the share of values
at or below \\x\\. Hexagonal binning (Carr et al. 1987) counts the
points in each cell of a hexagonal grid, which shows where points pile
up when a scatter plot would be a solid blot.

Notation: values \\x_i\\ in groups \\g\\ (in order of first appearance;
values that are not finite left out). Algorithm: the densities are those
of [`stats::density()`](https://rdrr.io/r/stats/density.html) on its
grid of 512 points (closed form, no iteration; a rule such as `"sj"`
solves its own equation), each group with its own bandwidth when `bw` is
a rule; the ridgelines are stacked at a step of 0.7 times the tallest
density. Assumptions: the kernel density is a smoothed description; its
bumps and tails depend on `bw`, and it spills beyond the range of the
data.

## References

Silverman, B. W. (1986). *Density Estimation for Statistics and Data
Analysis*. Chapman and Hall, London. Reissued by Routledge (2018).
[doi:10.1201/9781315140919](https://doi.org/10.1201/9781315140919)

Carr, D. B., Littlefield, R. J., Nicholson, W. L. and Littlefield, J. S.
(1987). Scatterplot matrix techniques for large N. *Journal of the
American Statistical Association*, 82(398), 424-436.
[doi:10.2307/2289444](https://doi.org/10.2307/2289444)

## See also

[`cconc()`](https://rootcoder007.github.io/crimlab/reference/cconc.md)
for the Gini coefficient and its interval.

## Examples

``` r
set.seed(1)
x <- c(rnorm(100), rnorm(100, 2))
g <- rep(c("a", "b"), each = 100)
plotrdg(x, g)

plotcdfs(x, g)

plotvln(x, g)

plothex(x, x + rnorm(200), bins = 10)

plotgain(rexp(200), g)
```
