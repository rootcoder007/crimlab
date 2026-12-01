# The density test of McCrary at a cutoff

Tests whether the density of a running variable jumps at the cutoff,
which manipulation of the running variable would cause, by the two-step
estimator of McCrary (2008): a finely binned histogram, then
local-linear smoothing of the bin heights on each side with the triangle
kernel.

## Usage

``` r
rddens(r, cut = 0, b = NULL, h = NULL, level = 0.95)

# S3 method for class 'rddens'
print(x, ...)

# S3 method for class 'rddens'
summary(object, ...)

# S3 method for class 'rddens'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- r:

  The running variable (numbers).

- cut:

  The cutoff. Default 0.

- b:

  `NULL` (the rule above) or the binsize.

- h:

  `NULL` (the rule above) or the bandwidth.

- level:

  The confidence level. Default `0.95`.

- x:

  An object of class `rddens`.

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html); for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), passed to
  the base-graphics call.

- object:

  An object of class `rddens`.

- main:

  `NULL` (a default title) or one string.

- col:

  `NULL` (the palette) or colours.

- pal:

  `NULL` (the session palette, see
  [`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md))
  or a palette name for
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

## Value

An object of class `rddens`, a list: `tab`, one row (`theta`, `se`,
`stat`, `p`, `lo`, `hi`, `fl`, `fr`, the densities left and right); `b`,
`h`, `nbin`, `n`, `cut`, `level`.
[`summary()`](https://rdrr.io/r/base/summary.html) returns `tab`.

The attribute `"plt"` of the result holds what
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws: `bins`,
the first-step histogram (`x` the bin midpoint, `y` the height, `side`),
and `fit`, the local-linear smooth of the heights on each side at 40
points up to the cutoff (`x`, `y`, `side`), whose values at the cutoff
are `fl` and `fr`.

## Details

The steps, as the paper states them. The bins: \\g(R) = \lfloor (R - c)
/ b \rfloor b + b / 2 + c\\ (equation 2, p. 702), with \\c\\ the cutoff,
so no bin straddles the cutoff, on a grid of width \\b\\ over the
support, each height the share of the rows in the bin over \\b\\; the
binsize by default \\b = 2 s n^{-1/2}\\ with \\s\\ the standard
deviation of the running variable and \\n\\ the rows (p. 705, step 1).
The bandwidth by default: a quartic in the bin midpoints on each side,
and \$\$h = 3.348 \left(\frac{\hat\sigma^2 (b\_{\max} -
b\_{\min})}{\sum_j \hat f''(X_j)^2}\right)^{1/5}\$\$ with
\\\hat\sigma^2\\ the quartic's mean squared error, \\b\_{\max} -
b\_{\min}\\ the side's length and \\\hat f''(X_j)\\ the quartic's second
derivative at bin midpoint \\X_j\\, averaged over the two sides (p. 705,
step 2; the paper calls it a guide for subjective choice and halves it
to undersmooth in its simulations, p. 702-703). The estimate and its
standard error (equation 5), from the two local-linear intercepts \\\hat
f^+\\ and \\\hat f^-\\: \$\$\hat\theta = \ln \hat f^+ - \ln \hat f^-,
\qquad \mathrm{se} = \sqrt{\frac{1}{n h} \\ \frac{24}{5}
\left(\frac{1}{\hat f^+} + \frac{1}{\hat f^-}\right)};\$\$ the test uses
the normal. A positive \\\hat\theta\\ is more mass just above the cutoff
than just below; a small p-value is evidence of sorting around the
cutoff, not proof of manipulation, and a large one does not prove its
absence.

Notation and algorithm: \\n\\ rows, bins \\j\\ with midpoints \\X_j\\
and heights \\Y_j\\; on each side the intercept at the cutoff of the
weighted least squares line of \\Y_j\\ on \\X_j - c\\ with weights
\\K((X_j - c) / h) = \max(0, 1 - \|X_j - c\| / h)\\ gives \\\hat
f^\pm\\; closed form, no iteration. Assumptions: the density of the
running variable is smooth on each side; the standard error is McCrary's
asymptotic one and treats the rows as independent.

Regression discontinuity as a test of the impact of a decision is row 4
of Barocas, Hardt and Narayanan (2023, Table 7.1); this test checks one
condition of that design.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the bin
heights and the smooth of each side, the log jump and its p-value in the
axis title, and returns a list of what it drew (`bins`, `fit`).

## References

McCrary, J. (2008). Manipulation of the running variable in the
regression discontinuity design: a density test. *Journal of
Econometrics*, 142(2), 698-714.
[doi:10.1016/j.jeconom.2007.05.005](https://doi.org/10.1016/j.jeconom.2007.05.005)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`rdloc()`](https://rootcoder007.github.io/crimlab/reference/rdloc.md)

## Examples

``` r
set.seed(6)
rddens(runif(3000, -1, 1))
#> rddens: McCrary density test at 0, 3000 rows, binsize 0.02105, bandwidth 0.484
#>     theta    se    stat     p      lo     hi    fl     fr
#>  -0.06265 0.115 -0.5447 0.586 -0.2881 0.1628 0.516 0.4846
# bunching just above the cutoff
r <- rddens(c(runif(3000, -1, 1), runif(300, 0, 0.1)))
r
#> rddens: McCrary density test at 0, 3300 rows, binsize 0.01901, bandwidth 0.3126
#>  theta     se  stat         p     lo    hi     fl    fr
#>  1.173 0.1196 9.805 1.073e-22 0.9383 1.407 0.4259 1.376
plot(r)
```
