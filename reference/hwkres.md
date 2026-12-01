# Hawkes process: time-rescaling residuals

Transforms event times by the compensator of a Hawkes process,
\\\Lambda(t) = \int_0^t \lambda\\: under the model the gaps \\\tau_i =
\Lambda(t_i) - \Lambda(t\_{i-1})\\ (with \\t_0 = 0\\) are independent
standard exponentials, so `u = 1 - exp(-tau)` are uniform on `[0, 1]`.
The Kolmogorov-Smirnov test compares `u` with the uniform, with R's
exact p-value below 100 events without ties and the limiting
distribution otherwise, as
[`stats::ks.test()`](https://rdrr.io/r/stats/ks.test.html) does.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
uniform quantile plot with the test's 95% band.

## Usage

``` r
hwkres(
  times,
  hor = NULL,
  par = NULL,
  kernel = "exp",
  base = "const",
  per = 365.25
)
```

## Arguments

- times:

  A fit from
  [`hwkfit()`](https://rootcoder007.github.io/crimlab/reference/hwkfit.md),
  or event times as there.

- hor, kernel, base, per:

  As for
  [`hwkfit()`](https://rootcoder007.github.io/crimlab/reference/hwkfit.md)
  (not read with a fit); one kernel and one baseline. `hor` has no
  usable default: with event times it must be given. Defaults
  `kernel = "exp"`, `base = "const"`, `per = 365.25`.

- par:

  The parameters, as `par` of
  [`hwkfit()`](https://rootcoder007.github.io/crimlab/reference/hwkfit.md)
  (not read with a fit; with event times the default `NULL` is an
  error).

## Value

An object of class `hwkres`, a list: `tau`, the rescaled gaps; `u`,
their uniform transforms; `d` and `p`, the Kolmogorov-Smirnov statistic
and p-value; and `n`.

## Setting and notation

\\t_1 \le \dots \le t_n\\ the events, \\\Lambda(t)\\ the compensator of
the fitted (or given) intensity, \\\tau_i\\ the rescaled gaps, \\u_i =
1 - e^{-\tau_i}\\, \\D\\ the Kolmogorov-Smirnov statistic \\\sup_x
\|F_n(x) - x\|\\ of the \\u_i\\.

## Algorithm

\\\Lambda\\ in closed form for the kernels (the baseline integral of the
`"cycle"` baseline by the Simpson rule of
[`hwkfit()`](https://rootcoder007.github.io/crimlab/reference/hwkfit.md)),
one pass over the events (\\O(n)\\ for the exponential kernel,
\\O(n^2)\\ otherwise); then the test of
[`stats::ks.test()`](https://rdrr.io/r/stats/ks.test.html).

## Assumptions

The time-rescaling theorem holds for the true intensity; with fitted
parameters the p-value is conservative (the parameters were chosen to
fit the same events).

## References

Ogata, Y. (1988). Statistical models for earthquake occurrences and
residual analysis for point processes. *Journal of the American
Statistical Association*, 83(401), 9-27.
[doi:10.1080/01621459.1988.10478560](https://doi.org/10.1080/01621459.1988.10478560)

## Examples

``` r
x <- hwksim(c(a0 = log(0.5), eta = 0.5, beta = 2), 200, seed = 1)
r <- hwkres(hwkfit(x$t, 200))
r
#> hwkres: 219 rescaled gaps, mean 0.9965042 (1 under the model)
#> Kolmogorov-Smirnov D 0.04543387, p 0.7566163
plot(r)
```
