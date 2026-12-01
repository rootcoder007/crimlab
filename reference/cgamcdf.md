# Regularized incomplete gamma function (C backend)

The lower regularized incomplete gamma function \\P(a, x)\\, the
distribution function of a gamma distribution with shape `a` and unit
rate; the p-value of a chi-square statistic \\q\\ on \\k\\ degrees of
freedom is \\1 - P(k/2, q/2)\\.

## Usage

``` r
cgamcdf(shape, x)
```

## Arguments

- shape:

  The shape \\a\\, one positive number.

- x:

  Numeric vector: the points at which the distribution function of the
  gamma variable is taken.

## Value

A numeric vector of probabilities, the length of `x`.

## Details

\$\$P(a, x) = \frac{1}{\Gamma(a)} \int_0^x t^{a-1} e^{-t} \\ dt,\$\$
computed by the package's own gamma kernel, which agrees with
`stats::pgamma(x, shape)` to rounding. For a rate \\r\\, pass `x * r`. A
negative `x` gives 0, `NA` gives `NA` and `Inf` gives 1; `shape = Inf`
gives 0 for every finite `x`, as
[`pgamma()`](https://rdrr.io/r/stats/GammaDist.html) does.

Algorithm (notation: \\a\\ the shape, \\x\\ the point, \\\epsilon\\ the
double epsilon): for \\a \< 1, x \< 1\\ the series \\P = x^a /
\Gamma(a + 1) \\1 + a \sum\_{n \ge 1} (-x)^n / (n! (a + n))\\\\, stopped
when a term is below \\\epsilon\\ times the sum; for \\a \ge 1, x \< a +
1\\ the series \\x^a e^{-x} / \Gamma(a + 1) \sum\_{n \ge 0} x^n /
((a + 1) \cdots (a + n))\\ with compensated summation; otherwise the
continued fraction for \\1 - P\\ by the modified Lentz method (Press et
al. 2007, section 6.2); for \\a \> 10^7\\ a 15-point Gauss-Kronrod
integral of the density over the smaller tail. No assumption about data:
a function is evaluated.

## References

Press, W. H., Teukolsky, S. A., Vetterling, W. T. and Flannery, B. P.
(2007). *Numerical Recipes: The Art of Scientific Computing*, 3rd ed.
Cambridge University Press.

## See also

[`stats::pgamma()`](https://rdrr.io/r/stats/GammaDist.html).

## Examples

``` r
cgamcdf(3.5, c(0.5, 1, 4, 12))
#> [1] 0.005171463 0.040159631 0.667406097 0.998860649
all.equal(cgamcdf(3.5, c(0.5, 1, 4, 12)),
          stats::pgamma(c(0.5, 1, 4, 12), shape = 3.5))
#> [1] TRUE
1 - cgamcdf(2 / 2, 5.99 / 2)
#> [1] 0.05003663
try(cgamcdf(0, 1))
#> Error : cgamcdf: `shape` must be one positive number.
```
