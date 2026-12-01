# Multiple changes in mean by PELT

The exact penalised least-squares segmentation of a series into
stretches of constant mean (crime counts before and after a policy, a
patrol change, a recording change), found by the pruned exact linear
time (PELT) search of Killick, Fearnhead and Eckley (2012).

## Usage

``` r
cpelt(y, pen = NULL, s2 = NULL, minseg = 1)

# S3 method for class 'cpelt'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- y:

  The series in time order: finite numbers, at least two.

- pen:

  The penalty per change: one number from 0. `NULL` (the default) is
  `2 * log(length(y))`.

- s2:

  The noise variance: one number above 0. `NULL` (the default) takes the
  robust estimate above, or the variance of `y` when that is 0, or 1
  when both are 0.

- minseg:

  The shortest segment: one whole number from 1. Default `1`.

- x:

  A `cpelt` result.

- ...:

  Graphical parameters passed to
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- main:

  The title (default a description).

- col:

  Two colours: the series and the segment means.

- pal:

  A palette name for the colours.

## Value

A list of class `cpelt`: `cpts` the last period of every segment but the
final one; `seg`, a data frame (`start`, `end`, `n`, `mean`); `cost` the
penalised cost; `pen`, `s2`, `minseg`; `y`.

## Details

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
series with the mean of each segment as a horizontal line and the
changes as dotted vertical lines (the usual change-point display); it
returns the segments.

## Setting and notation

Values \\y_1, \dots, y_n\\ in time order; a segmentation \\0 = \tau_0 \<
\tau_1 \< \dots \< \tau_m \< \tau\_{m+1} = n\\ into \\m + 1\\ segments;
noise variance \\\sigma^2\\; penalty \\\beta\\ per change.

## Estimator

\$\$\min\_{m, \tau} \sum\_{i=0}^{m} \frac{1}{\sigma^2}
\sum\_{t=\tau_i+1}^{\tau\_{i+1}} (y_t - \bar y\_{(\tau_i,
\tau\_{i+1}\]})^2 + m\beta,\$\$ twice the negative normal log-likelihood
of a piecewise-constant mean with known variance plus the penalty. The
default \\\beta = 2\log n\\ is the BIC charge for the two parameters a
change adds (its place and the new mean); the default \\\sigma^2\\ is
the robust estimate \\(\mathrm{MAD}(\Delta y)/\sqrt 2)^2\\, which a
change in mean hardly moves.

## Algorithm

Optimal partitioning \\F(t) = \min\_{s \< t} \[F(s) + C(y\_{s+1:t}) +
\beta\]\\, \\F(0) = -\beta\\, with segment costs from cumulative sums of
the centred series, and the PELT pruning: \\s\\ is dropped for good once
\\F(s) + C(y\_{s+1:t}) \> F(t)\\ (valid because adding a change never
raises this cost). Exact; \\O(n)\\ expected when changes are spread
through the series, \\O(n^2)\\ at worst. Segments are at least `minseg`
long.

## Assumptions

Independent errors of constant variance around the segment means.
Autocorrelated or overdispersed counts produce too many changes: raise
`pen` or give `s2` from a model of the noise. The penalty sets the
number of changes; no test or interval for the change places is given.

## Relation to other software

With `s2 = 1` and `pen = p`, the changes are those of
`changepoint::cpt.mean(y, method = "PELT", penalty = "Manual", pen.value = p)`.

## References

Killick, R., Fearnhead, P. and Eckley, I. A. (2012). Optimal detection
of changepoints with a linear computational cost. *Journal of the
American Statistical Association* 107(500), 1590-1598.
[doi:10.1080/01621459.2012.737745](https://doi.org/10.1080/01621459.2012.737745)

Jackson, B., Scargle, J. D. et al. (2005). An algorithm for optimal
partitioning of data on an interval. *IEEE Signal Processing Letters*
12(2), 105-108.
[doi:10.1109/lsp.2001.838216](https://doi.org/10.1109/lsp.2001.838216)

## See also

[`stpcp()`](https://rootcoder007.github.io/crimlab/reference/stpcp.md)
for a single change.

## Examples

``` r
set.seed(1)
y <- c(rnorm(40, 10), rnorm(30, 14), rnorm(30, 11))
p <- cpelt(y)
p
#> cpelt: 2 changes in mean (pen = 9.21, s2 = 0.9479)
#>  start end  n  mean
#>      1  40 40 10.09
#>     41  70 30 14.24
#>     71 100 30 11.00
plot(p)
```
