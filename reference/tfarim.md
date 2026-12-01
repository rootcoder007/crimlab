# Transfer-function and intervention ARIMA models

The Box-Jenkins transfer-function model: a series driven by one or more
inputs through rational distributed lags (an intervention such as a new
law or a patrol change entered as a step or pulse, or a leading series
such as calls for service), plus ARIMA noise; fitted by conditional
least squares, with the estimated effect path of each input and
forecasts when future inputs are given.

## Usage

``` r
tfarim(
  y,
  x = NULL,
  tf = NULL,
  order = c(0, 0, 0),
  mean = order[2] == 0,
  xnew = NULL,
  level = 0.95
)

# S3 method for class 'tfarim'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- y:

  The series, oldest first: finite numbers.

- x:

  `NULL` (default; no inputs: an ARIMA model of `y`), or the inputs: a
  numeric vector, matrix or data frame with a row per time (a step:
  `as.numeric(seq_along(y) >= t0)`). For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), a result of
  `tfarim()`.

- tf:

  The orders of each input: `NULL` (all (0, 0, 0)), or a matrix (or one
  vector) with a row `c(r, s, b)` per input, whole numbers from 0.

- order:

  The ARIMA orders `c(p, d, q)` of the noise (default `c(0, 0, 0)`).

- mean:

  `TRUE` to fit \\\mu\\ (default when `d` is 0).

- xnew:

  `NULL` (default; no forecasts), or the inputs of the periods to
  forecast (a row per period; with no inputs, `matrix(0, h, 0)` for `h`
  periods).

- level:

  The level of the forecast intervals: one number in (0, 1). Default
  0.95.

- ...:

  Graphical parameters passed to
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), for
  `plot.tfarim()`.

- main:

  The title, for `plot.tfarim()`; `NULL` (default) gives
  `"Transfer-function model"`.

- col:

  Colours: the series, the fit, then one per input effect; `NULL`
  (default) takes them from `pal`.

- pal:

  A palette name for the colours, for `plot.tfarim()`; `NULL` (default)
  takes the palette of the option `crimlab.plot` (`"grey"` when unset).

## Value

A list of class `tfarim`: `coef`, a data frame (`term`, `est`, `se`,
`z`, `p`); `vcov`; `sigma2`; `sse`; `n` the residuals used; `res`; `fit`
(\\y_t - a_t\\, `NA` before the residuals start); `eff`, a matrix of the
effect path \\u\_{k,t}\\ of each input; `fc` (`h`, `mean`, `se`, `lo`,
`hi`) when `xnew` is given; `conv`; `y`, `tf`, `order`.

## Details

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
series with the fitted values and, below, the estimated effect path of
each input (the dynamic response to an intervention); it returns the
effect matrix invisibly.

## Setting and notation

Series \\y_t\\, \\t = 1, \dots, n\\; inputs \\x\_{k,t}\\, \\k = 1,
\dots, K\\ (0 before \\t = 1\\); \\B\\ the backshift operator, \\\nabla
= 1 - B\\. Input \\k\\ has orders \\(r_k, s_k, b_k)\\: denominator,
numerator, delay.

## Estimator

\$\$y_t = \mu + \sum_k \frac{\omega_k(B)}{\delta_k(B)} B^{b_k}
x\_{k,t} + N_t,\qquad \phi(B)\nabla^d N_t = \theta(B) a_t,\$\$ with
\\\omega(B) = \omega_0 - \omega_1 B - \dots - \omega_s B^s\\,
\\\delta(B) = 1 - \delta_1 B - \dots - \delta_r B^r\\ (Box, Jenkins and
Reinsel 2008, Chapters 11-13), \\\phi(B) = 1 - \phi_1 B - \dots\\,
\\\theta(B) = 1 + \theta_1 B + \dots\\ (the sign of
[`stats::arima()`](https://rdrr.io/r/stats/arima.html)), \\a_t\\ white
noise of variance \\\sigma^2\\, and \\\mu\\ present only when \\d = 0\\.
The effect of input \\k\\, \\u\_{k,t} = \sum_i \delta\_{k,i}
u\_{k,t-i} + \omega\_{k,0} x\_{k,t-b} - \sum_j \omega\_{k,j}
x\_{k,t-b-j}\\, starts from 0. With \\w_t = \nabla^d(y_t - \sum_k
u\_{k,t})\\, the residuals \\a_t = w_t - \mu - \sum_i \phi_i(w\_{t-i} -
\mu) - \sum_j \theta_j a\_{t-j}\\ for \\t \> p\\ (earlier \\a\\ = 0),
and the parameters minimise \\S = \sum a_t^2\\ (conditional sum of
squares). \\\hat\sigma^2 = S/(n_a - k)\\ over the \\n_a\\ residuals and
\\k\\ parameters.

## Variance

The covariance of the estimates is the inverse of the numerical Hessian
of \\\tfrac{n_a}{2}\log(S/n_a)\\ (central second differences, steps
\\10^{-4}\max(1, \|z_j\|)\\; all `NA` when it is singular), the
large-sample result for conditional least squares; `z` and `p` are the
Wald statistics against 0 (normal). Forecasts given future inputs `xnew`
continue the effect recursion and the ARIMA noise with future \\a\\ = 0;
their standard errors are \\\hat\sigma(\sum\_{j\<h}\psi_j^2)^{1/2}\\
with \\\psi\\ the weights of \\\theta(B)/(\phi(B) \nabla^d)\\ (input
coefficients taken as known).

## Algorithm

Starting values: \\\omega\_{k,0}\\ and \\\mu\\ from least squares of
\\\nabla^d y_t\\ on the differenced delayed inputs (the normal
equations; all 0 when they are singular), every other parameter 0. The
Nelder-Mead search of
[`hwfc()`](https://rootcoder007.github.io/crimlab/reference/hwfc.md)
(tolerance \\10^{-10}\\, at most 5000 evaluations) minimises
\\\tfrac{n_a}{2}\log(S/n_a)\\ over the raw parameters; stationarity and
invertibility are not imposed (check the estimates). \\O(n k)\\ per
evaluation. The fit is compiled in the C++ core: R and the command line
run the same code.

## Assumptions

Inputs fixed (exogenous) and known for the whole period; the noise
independent of the inputs; Gaussian or at least homoscedastic white
innovations; correct orders (identify them from the cross-correlation of
prewhitened series, or from the shape the intervention is expected to
have: a step through \\\omega_0/(1 - \delta_1 B)\\ rises gradually to
\\\omega_0/(1 - \delta_1)\\). Conditional least squares ignores the
first \\d + p\\ values in the fit.

## Relation to other software

With every input of orders (0, 0, 0) the model is regression with ARIMA
errors, the model of `stats::arima(y, order, xreg = x, method = "CSS")`,
whose estimates it reproduces up to the optimiser's tolerance;
`TSA::arimax()` fits the same transfer functions by maximum likelihood.
[`itsreg()`](https://rootcoder007.github.io/crimlab/reference/itsreg.md)
gives segmented regression for an interrupted series;
[`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)
seasonal ARIMA without inputs.

## References

Box, G. E. P., Jenkins, G. M. and Reinsel, G. C. (2008). *Time Series
Analysis: Forecasting and Control*, 4th ed. Wiley, Hoboken. Chapters
11-13 (transfer function models, their fitting, intervention analysis).
ISBN 978-0-470-27284-8.
[doi:10.1002/9781118619193](https://doi.org/10.1002/9781118619193)

Box, G. E. P. and Tiao, G. C. (1975). Intervention analysis with
applications to economic and environmental problems. *Journal of the
American Statistical Association* 70(349), 70-79.
[doi:10.1080/01621459.1975.10480264](https://doi.org/10.1080/01621459.1975.10480264)

## See also

[`itsreg()`](https://rootcoder007.github.io/crimlab/reference/itsreg.md),
[`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md),
[`arimfc()`](https://rootcoder007.github.io/crimlab/reference/arimfc.md).

## Examples

``` r
set.seed(3)
n <- 120
st <- as.numeric(seq_len(n) >= 61)
u <- stats::filter(5 * st, 0.6, method = "recursive")
y <- 20 + u + stats::arima.sim(list(ar = 0.5), n)
m <- tfarim(y, st, tf = c(1, 0, 0), order = c(1, 0, 0),
            xnew = matrix(1, 6, 1))
m
#> tfarim: transfer-function model with ARIMA(1,0,0) noise, 1 input; sigma2 = 0.738 on 119 residuals
#>   term     est      se      z         p
#>  x1.w0  5.5428 0.61547  9.006 2.140e-19
#>  x1.d1  0.5630 0.04893 11.506 1.224e-30
#>     mu 19.9143 0.21952 90.718 0.000e+00
#>    ar1  0.4992 0.07992  6.246 4.209e-10
#>  h  mean     se    lo    hi
#>  1 32.62 0.8591 30.94 34.31
#>  2 32.61 0.9601 30.73 34.49
#>  3 32.61 0.9837 30.68 34.53
#>  4 32.60 0.9895 30.66 34.54
#>  5 32.60 0.9909 30.66 34.54
#>  6 32.60 0.9913 30.66 34.54
plot(m)
```
