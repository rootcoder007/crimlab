# Plots of cyclic staffing: the figures of Green, Kolesar and Soares

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods for
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md),
[`erlinf()`](https://rootcoder007.github.io/crimlab/reference/erlinf.md)
and
[`erlisa()`](https://rootcoder007.github.io/crimlab/reference/erlisa.md),
drawn with the package's plotting layer as the figures of Green, Kolesar
and Soares (2001) and Green, Kolesar and Whitt (2007) show them;
`plotsvg()` draws the same in the other languages.

## Usage

``` r
# S3 method for class 'erlcyc'
plot(x, type = c("pd", "rate"), rule = NULL, ..., main = NULL, pal = NULL)

# S3 method for class 'erlinf'
plot(x, ..., main = NULL, pal = NULL)

# S3 method for class 'erlisa'
plot(x, ..., main = NULL, pal = NULL)
```

## Arguments

- x:

  A result of
  [`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md),
  [`erlinf()`](https://rootcoder007.github.io/crimlab/reference/erlinf.md)
  or
  [`erlisa()`](https://rootcoder007.github.io/crimlab/reference/erlisa.md).

- type:

  `"pd"` (the default) or `"rate"`.

- rule:

  `NULL` (the first rule of `x`) or the rule drawn.

- ...:

  Passed to the frame
  ([`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html)).

- main:

  `NULL` (the default title: for
  [`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
  the scenario) or a title: one string.

- pal:

  `NULL` (the session palette) or a palette name of
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

## Value

The data drawn, invisibly.

## What each draws

- erlcyc, `type = "rate"`:

  For a sinusoid (the paper's figure 1): the arrival rate over the cycle
  as a line against the left axis, and the staffing of `rule` as steps
  against the right axis ("Number of Servers"), the right axis scaled so
  that the largest staffing sits at the largest rate. For a step rate
  (figure 4): the rates as points joined by lines ("Actual") and the
  nearest sinusoid ("rate\$fit", "Sinusoidal Model").

- erlcyc, `type = "pd"`:

  The probability of delay \\p_D(t)\\ at the record points under `rule`
  (figures 2, 3, 5, 6), the target as a horizontal line labelled "Target
  pD".

- erlinf:

  The infinite-server mean, the pointwise stationary load and the lagged
  one over the cycle (2007, figures 4 and 5).

- erlisa:

  The staffing as steps with the offered load \\\lambda(t)/\mu\\, and
  the probability of delay it achieves against the target.

For
[`erlcyc()`](https://rootcoder007.github.io/crimlab/reference/erlcyc.md)
the title gives the scenario as the paper's figures print it (RA, PP, T
the target, Lam the mean rate, Mu, Method); the rate plot of a step rate
has no title unless `main` gives one.

## References

Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP
approach for staffing service systems that have cyclic demands.
*Operations Research*, 49(4), 549-564.
[doi:10.1287/opre.49.4.549.11228](https://doi.org/10.1287/opre.49.4.549.11228)

## Examples

``` r
e <- erlcyc(lbar = 256, ra = 1, mu = 16, tgt = 0.2, rules = "savg")
op <- par(no.readonly = TRUE)
plot(e, type = "rate")

plot(e)

par(op)
```
