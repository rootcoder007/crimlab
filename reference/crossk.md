# Cross-type K function and the segregation test

Whether incidents of one type (`i`) have incidents of another (`j`) near
them more than independence gives: the cross-type K function \$\$\hat
K\_{ij}(r) = \frac{A}{n_i n_j} \sum\_{a \in i} \sum\_{b \in j, b \ne a}
e\_{ab} \\ 1\\d\_{ab} \le r\\, \qquad \hat L(r) = \sqrt{\hat K(r) /
\pi},\$\$ with \\n_i\\ and \\n_j\\ the numbers of points of the two
types (\\n_i (n_i - 1)\\ in place of \\n_i n_j\\ when `i` equals `j`),
\\A\\ the area of the rectangle `win`, \\d\_{ab}\\ the distance between
points \\a\\ and \\b\\, and \\e\_{ab}\\ Ripley's (1977) isotropic
correction, the length of the circle about \\a\\ through \\b\\ over its
length inside `win` (1 for \\d\_{ab} = 0\\). The cross-type function is
that of Lotwick and Silverman (1982); \\L\\ is the square-root transform
Besag proposed in the discussion of Ripley (1977). Under independence
\\K(r) = \pi r^2\\ and \\L(r) = r\\: \\K\\ above `theo` says that points
of type `j` lie closer to points of type `i` than chance gives, below
says they keep apart. With `i` equal to `j` it is Ripley's K of that
type. These are the values of `spatstat.explore::Kcross()` with
`correction = "isotropic"`. The function makes no envelope (see
[`ripenv()`](https://rootcoder007.github.io/crimlab/reference/ripenv.md)
for one type): use the relabelling test below before reading a gap as
attraction.

## Usage

``` r
crossk(x, y = NULL, marks, i, j, win, r, sigma = NULL, nsim = 99, seed = NULL)
```

## Arguments

- x, y:

  The points in planar coordinates (project longitude and latitude with
  [`eqproj()`](https://rootcoder007.github.io/crimlab/reference/eqproj.md)
  first): `x` and `y` numeric vectors of equal length, or `x` a matrix
  or data frame with columns named `x` and `y`. At least two points; no
  missing values.

- marks:

  The type of each point: labels with no missing values.

- i, j:

  The two types, by label or number (of the sorted labels, or a factor's
  levels).

- win:

  The study rectangle `c(xmin, xmax, ymin, ymax)`, holding every point.

- r:

  The distances: increasing, from 0.

- sigma:

  `NULL` for no segregation test, or the kernel's standard deviation,
  positive.

- nsim:

  The number of relabellings: a whole number from 0. Default `99`.

- seed:

  `NULL` to draw the simulations' seed from R's generator (so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes them), or one
  whole number from 0.

## Value

A list of class `crossk`: `k`, a data frame of `r`, `k`, `l` and `theo`
(`pi r^2`); `seg`, `NULL` without `sigma`, or a named vector of `t`, `p`
(`NaN` without relabellings) and `nsim`; `i` and `j`, the types' labels.

## Details

With `sigma`, the segregation test of Diggle, Zheng and Durr (2005)
across all the types: at each point the share of each type among the
other points, weighted by a normal kernel of standard deviation `sigma`,
against the type's overall share, \$\$T = \sum\_{a=1}^{n} \sum\_{m}
\big(\hat p_m(a) - \bar p_m\big)^2, \qquad \hat p_m(a) = \frac{\sum\_{b
\ne a} k\_{ab} 1\\b \in m\\}{\sum\_{b \ne a} k\_{ab}}, \quad k\_{ab} =
\exp\Big(-\frac{d\_{ab}^2}{2 \sigma^2}\Big),\$\$ \\\bar p_m\\ the share
of type \\m\\ among all \\n\\ points, with the p-value \\(1 + \\\\T^\*
\ge T\\) / (n\_{sim} + 1)\\ from `nsim` random relabellings of the
types, the statistic of `spatstat.explore::segregation.test()`. A small
p-value says the mix of types varies over the area more than random
labels would make it.

## Setting and notation

Points \\a = 1, \dots, n\\ in the rectangle \\D\\ of area \\A\\, marks
\\m(a)\\; types \\i\\ and \\j\\ with \\n_i, n_j\\ points; \\d\_{ab}\\,
\\e\_{ab}\\ and \\k\_{ab}\\ as above; \\T^\*\\ the statistic of a
relabelling (the marks permuted over the points).

## Algorithm

All pairs \\(a, b)\\ of types \\(i, j)\\, their distances and
corrections (the arcs of the circle cut by each edge of the rectangle,
exact), accumulated into the radii by sorting; \\O(n_i n_j)\\. The test:
the \\n \times n\\ kernel once, then for each relabelling (drawn at
`seed`) the shares and \\T^\*\\, \\O(n^2)\\ each.

## Assumptions

The pattern is stationary and isotropic in the rectangle (the K
function's premise), and the window is the region where points could
have occurred: points missing near the edges, or a window that includes
areas where none could fall (water, parks), bias \\K\\ upwards. The
relabelling test conditions on the locations: it tests random labelling,
not independence of two processes.

## References

Ripley, B. D. (1977). Modelling spatial patterns. *Journal of the Royal
Statistical Society, Series B*, 39(2), 172-192.
[doi:10.1111/j.2517-6161.1977.tb01615.x](https://doi.org/10.1111/j.2517-6161.1977.tb01615.x)

Lotwick, H. W. and Silverman, B. W. (1982). Methods for analysing
spatial processes of several types of points. *Journal of the Royal
Statistical Society, Series B*, 44(3), 406-413.
[doi:10.1111/j.2517-6161.1982.tb01221.x](https://doi.org/10.1111/j.2517-6161.1982.tb01221.x)

Diggle, P. J., Zheng, P. and Durr, P. (2005). Nonparametric estimation
of spatial segregation in a multivariate point process: bovine
tuberculosis in Cornwall, UK. *Journal of the Royal Statistical Society,
Series C*, 54(3), 645-658.
[doi:10.1111/j.1467-9876.2005.05373.x](https://doi.org/10.1111/j.1467-9876.2005.05373.x)

## See also

[`ripk()`](https://rootcoder007.github.io/crimlab/reference/ripk.md) and
[`ripenv()`](https://rootcoder007.github.io/crimlab/reference/ripenv.md)
for one type,
[`nnidx()`](https://rootcoder007.github.io/crimlab/reference/nnidx.md),
[`qdrtst()`](https://rootcoder007.github.io/crimlab/reference/qdrtst.md)

## Examples

``` r
set.seed(1)
p <- cbind(x = runif(120), y = runif(120))
m <- ifelse(p[, 1] < 0.5, "burglary", "robbery")
crossk(p, marks = m, i = "burglary", j = "robbery",
       win = c(0, 1, 0, 1), r = c(0.05, 0.1, 0.2), sigma = 0.1,
       nsim = 19, seed = 1)
#> crossk: K of robbery about burglary
#>     r           k           l        theo
#>  0.05 0.000278474 0.009414936 0.007853982
#>  0.10 0.001113896 0.018829872 0.031415927
#>  0.20 0.023148107 0.085838634 0.125663706
#> segregation T 47.42, p 0.05 (19 relabellings)
```
