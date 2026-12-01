# Thin-plate spline regression surface of two predictors

Smooths a response over two predictors at once (Berk 2016, ch. 2): a
surface, not a sum of two curves, so the effect of one predictor may
change with the other (offending over age and prior record; calls for
service over the coordinates of a beat). The thin-plate smoothing spline
is the two-dimensional analogue of the cubic smoothing spline of
[`splfit()`](https://rootcoder007.github.io/crimlab/reference/splfit.md)
(`type = "ss"`).

## Usage

``` r
tpsreg(x, y, lambda = NULL, df = NULL, newx = NULL)

# S3 method for class 'tpsreg'
print(x, ...)

# S3 method for class 'tpsreg'
plot(x, ngrid = 40, main = NULL, pal = NULL, ...)
```

## Arguments

- x:

  The two predictors: a numeric matrix or data frame with two columns,
  no missing values. For [`print()`](https://rdrr.io/r/base/print.html)
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html), a
  `tpsreg` object.

- y:

  The response: one number per row of `x`.

- lambda:

  `NULL` (default; chosen by `df` or by GCV), or the smoothing
  parameter: one positive number.

- df:

  `NULL` (default), or the degrees of freedom to fit, above 3 and below
  \\n\\ (instead of `lambda`).

- newx:

  `NULL` (default; `pred` is `NULL`), or points at which to evaluate the
  surface: a matrix with two columns.

- ...:

  Not used.

- ngrid:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the grid
  points on each axis (default 40).

- main, pal:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): title
  and palette; `NULL` (default) gives the title `"Thin-plate spline"`
  and the palette `"sequential"`.

## Value

An object of class `tpsreg`, a list: `fit`, \\\hat f(t_i)\\; `pred` (at
`newx`, or `NULL`); `delta` and `a`; `lambda`; `df`; `rss`; `sigma`;
`gcv`; `grid`, the GCV grid (a data frame, or `NULL` when `lambda` or
`df` was given); `x`, `y`.
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (the surface on
a grid, shaded with contours, and the points) return their argument
invisibly.

## Model and estimator

Points \\t_i = (x\_{i1}, x\_{i2})\\, \\i = 1, \dots, n\\, response
\\y_i\\. The estimate minimises \$\$\sum_i (y_i - f(t_i))^2 + \lambda
J(f), \quad J(f) = \iint f\_{11}^2 + 2 f\_{12}^2 + f\_{22}^2 \\ dt_1 \\
dt_2,\$\$ and is (Wahba 1990, ch. 2; Green and Silverman 1994, sec. 7.3)
\$\$\hat f(t) = a_0 + a_1 t_1 + a_2 t_2 + \sum_i \delta_i \eta(\lVert
t - t_i \rVert), \quad \eta(r) = \frac{r^2 \log r}{8 \pi},\$\$ with
\\(E + \lambda I)\delta + T a = y\\, \\T'\delta = 0\\, \\E\_{ij} =
\eta(\lVert t_i - t_j \rVert)\\, \\T = \[1, t_1, t_2\]\\; then \\J(\hat
f) = \delta' E \delta\\. A plane is not penalised: as \\\lambda \to
\infty\\ the fit goes to the least-squares plane, as \\\lambda \to 0\\
to the interpolating spline.

## Degrees of freedom, GCV, algorithm

With \\T = Q\[R; 0\]\\ (Householder), \\Q = \[Q_1, Q_2\]\\ and \\B =
Q_2' E Q_2\\ (positive definite for distinct points not on a line),
\\\delta = Q_2 (B + \lambda I)^{-1} Q_2' y\\, \\\hat y = y - \lambda
\delta\\, \\a = R^{-1} Q_1' (\hat y - E \delta)\\ and \$\$df = tr H =
n - \lambda \\ tr (B + \lambda I)^{-1}.\$\$ \\B\\ is reduced once to
tridiagonal form by Householder reflections (\\O(n^3)\\); each
\\\lambda\\ then costs \\O(n)\\: an \\LDL'\\ solve and the diagonal of
the inverse by the recursion of Takahashi. `lambda` given: that value;
`df` given: bisection on \\\log \lambda\\; neither: GCV, \\n\\RSS/(n -
df)^2\\ (Craven and Wahba 1978), on the grid \\\lambda = \bar b \\
10^t\\, \\t = -10, -9.75, \dots, 2\\, refined by golden section to
\\10^{-6}\\ in \\t\\. Memory \\O(n^2)\\: at most 3000 points.

## Assumptions and what is not done

The two predictors enter on their own scales and the penalty is rotation
invariant: put them on comparable scales unless they are coordinates. No
standard errors (\\\hat\sigma^2 = RSS/(n - df)\\ is returned as
`sigma`); no more than two predictors (see
[`gamfit()`](https://rootcoder007.github.io/crimlab/reference/gamfit.md)
for additive smooths of many); duplicated points are allowed only with
\\\lambda \> 0\\; no weights, no missing values. `fields::Tps()` and
`mgcv::gam(y ~ s(x1, x2, bs = "tp", k = n))` fit the same family (their
\\\lambda\\ scales differ).

## References

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

Wahba, G. (1990). *Spline Models for Observational Data*. SIAM,
Philadelphia.
[doi:10.1137/1.9781611970128](https://doi.org/10.1137/1.9781611970128)

Green, P. J. and Silverman, B. W. (1994). *Nonparametric Regression and
Generalized Linear Models*. Chapman and Hall, London, ch. 7.
[doi:10.1007/978-1-4899-4473-3](https://doi.org/10.1007/978-1-4899-4473-3)

Craven, P. and Wahba, G. (1978). Smoothing noisy data with spline
functions. *Numerische Mathematik*, 31(4), 377-403.
[doi:10.1007/BF01404567](https://doi.org/10.1007/BF01404567)

## See also

[`splfit()`](https://rootcoder007.github.io/crimlab/reference/splfit.md),
[`gamfit()`](https://rootcoder007.github.io/crimlab/reference/gamfit.md),
[`rspfit()`](https://rootcoder007.github.io/crimlab/reference/rspfit.md).

## Examples

``` r
set.seed(4)
x <- cbind(age = runif(150, 15, 60), prior = runif(150, 0, 10))
y <- exp(-(x[, 1] - 20)^2 / 200) * x[, 2] / 3 + rnorm(150, sd = 0.3)
s <- tpsreg(x, y)
s
#> Thin-plate spline: 150 points, df 23.11, lambda 2.773, sigma 0.2815
plot(s)
```
