# Lowess smoothing

Robust locally weighted regression (Cleveland 1979) with the conventions
of the classic implementation, so that the fit equals that of
[`stats::lowess()`](https://rdrr.io/r/stats/lowess.html); the fitted
values come back in the order of the input, not sorted.

## Usage

``` r
lwss(x, y, f = 2/3, iter = 3, delta = NULL)
```

## Arguments

- x, y:

  The points: finite numbers of equal length.

- f:

  The share of points in each neighbourhood: positive (default `2/3`).

- iter:

  The number of robustness steps: a whole number from 0 (default 3).

- delta:

  Points within `delta` of the last fitted one are interpolated: `NULL`
  for 1 per cent of the range of `x`, or a number from 0.

## Value

A numeric vector of fitted values, one per point in input order.

## Details

With the points sorted by \\x\\ and \\q = \max(\min(\lfloor f n +
10^{-7} \rfloor, n), 2)\\, the fit at \\x_i\\ is the weighted
least-squares line through the \\q\\ nearest points, evaluated at
\\x_i\\, with tricube weights \$\$w_j = \delta_j \Big(1 -
\Big(\frac{\|x_j - x_i\|}{h_i}\Big)^3\Big)^3 \quad (\|x_j - x_i\| \le
0.999\\h_i;\\ w_j = \delta_j \text{ when } \|x_j - x_i\| \le
0.001\\h_i),\$\$ \\h_i\\ the distance to the farthest of the \\q\\
points and \\\delta_j\\ the robustness weights (1 in the first pass).
After each pass, with residuals \\e_j\\ and \\s = 6\\
\mathrm{median}\|e_j\|\\, \$\$\delta_j = \big(1 - (e_j / s)^2\big)^2
\quad (\|e_j\| \le 0.999 s), \quad 1 \quad (\|e_j\| \le 0.001 s), \quad
0 \text{ otherwise}\$\$ and the fit is repeated, `iter` times in all
after the first (sooner when \\s \< 10^{-7}\\ times the mean
\\\|e_j\|\\). Points within `delta` of the last point fitted are not
fitted but linearly interpolated (ties in \\x\\ share the fit). These
are the conventions of `clowess`, the C code behind
[`stats::lowess()`](https://rdrr.io/r/stats/lowess.html), whose fitted
values this function reproduces in input order.

**Notation.** Points \\(x_j, y_j)\\, \\j = 1, \dots, n\\, \\f\\ the
span, \\e_j\\ the residuals of a pass.

**Algorithm.** As above: one pass of weighted local lines, then `iter`
robustness passes; fixed work, no convergence test beyond the early stop
when the residuals vanish.

**Assumptions.** A smooth mean of \\y\\ in \\x\\; no standard errors or
bands are returned.

## References

Cleveland, W. S. (1979). Robust locally weighted regression and
smoothing scatterplots. *Journal of the American Statistical
Association*, 74(368), 829-836.
[doi:10.1080/01621459.1979.10481038](https://doi.org/10.1080/01621459.1979.10481038)

## Examples

``` r
lwss(c(3, 1, 2, 5, 4), c(2, 1, 3, 6, 4))
#> [1] 2 1 3 6 4
```
