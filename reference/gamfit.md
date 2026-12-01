# Generalised additive model with a penalised spline for every column

Fits \\g(E\[Y\]) = \alpha + \sum_j f_j(x_j)\\: one smooth function per
column of `x`, each a cubic P-spline (B-splines with a difference
penalty), the smoothness of each chosen by generalised cross-validation,
for a numeric, binary or count outcome. Returns the effective degrees of
freedom of each smooth and their standard errors, and plots the smooths
with their bands (Berk 2016, ch. 2; Hastie et al. 2009, ch. 9; James et
al. 2021, ch. 7).

## Usage

``` r
gamfit(
  x,
  y,
  fam = c("gaussian", "binomial", "poisson"),
  nseg = 20,
  lambda = NULL,
  w = NULL,
  newx = NULL,
  level = 0.95
)

# S3 method for class 'gamfit'
predict(object, newx, type = c("response", "link"), ...)

# S3 method for class 'gamfit'
print(x, digits = 4L, ...)

# S3 method for class 'gamfit'
plot(x, main = NULL, col = NULL, pal = NULL, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix (or data frame of numeric columns) of
  at least two rows, no missing values; every column gets a smooth. For
  the methods, a `gamfit` object.

- y:

  The outcome: numbers (`"gaussian"`), 0/1 (`"binomial"`) or counts
  (`"poisson"`).

- fam:

  `"gaussian"` (identity link), `"binomial"` (logit) or `"poisson"`
  (log). Default `"gaussian"`.

- nseg:

  The segments of each spline's range (the basis has `nseg + 3`
  B-splines, one fewer after centring): from 1 to 100. Default `20`.

- lambda:

  `NULL` to choose the penalties by GCV, or one number from 0 (recycled)
  or one per column.

- w:

  `NULL` (every weight 1), or prior weights, positive.

- newx:

  `NULL`, or rows to forecast, inside the range of `x`.

- level:

  The probability of the pointwise bands. Default `0.95`.

- object:

  A `gamfit` object (for
  [`predict()`](https://rdrr.io/r/stats/predict.html)).

- type:

  For [`predict()`](https://rdrr.io/r/stats/predict.html): `"response"`
  (the default) or `"link"`.

- ...:

  Not used.

- digits:

  Significant digits printed. Default `4`.

- main, col, pal:

  Title, colours and palette of the plot.

## Value

An object of class `gamfit`, a list: `coef`; `fitted` and `eta`
(response and link scales); `edf`, the degrees of freedom of the
intercept and each smooth; `lambda`; `gcv`; `dev`; `phi`; `fam`;
`level`; `V`; with `newx`, `pred`; the bases for
[`plot()`](https://rdrr.io/r/graphics/plot.default.html); and `mdl`, the
kept model (format "crimlab model", kind "gamfit": `fam`, `nseg`, `lo`,
`hi`, `Z` (the centring of each column side by side), `coef`), from
which [`predict()`](https://rdrr.io/r/stats/predict.html),
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md),
the command line and Python forecast by the same kernel.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns the
forecasts at `newx`;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws each
smooth with its band and a rug of the data, one panel per column; both
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) return the
object invisibly.

## Model and penalty

Column \\j\\ has the cubic B-spline basis \\B_j\\ on `nseg` equal
segments of its range (as
[`splfit()`](https://rootcoder007.github.io/crimlab/reference/splfit.md)
with `type = "ps"`), and the second-order difference penalty
\\\beta_j^\top D^\top D \beta_j\\ (Eilers and Marx 1996). To identify
the intercept, each smooth is centred, \\\sum_i f_j(x\_{ij}) = 0\\: with
\\c_j = B_j^\top 1\\ and \\Z_j\\ the last columns of the Q factor of
\\c_j\\, the basis is \\X_j = B_j Z_j\\ and the penalty \\P_j = Z_j^\top
D^\top D Z_j\\ (Wood 2017, sec. 5.4.1). With \\X = \[1, X_1, \dots,
X_p\]\\ and \\S\_\lambda = \mathrm{diag}(0, \lambda_1 P_1, \dots,
\lambda_p P_p)\\, the coefficients maximise the penalised log-likelihood
\\\ell(\beta) - \tfrac12 \beta^\top S\_\lambda \beta\\ (penalised least
squares for `"gaussian"`), computed by penalised iteratively reweighted
least squares: \\\beta = (X^\top W X + S\_\lambda)^{-1} X^\top W z\\
with the working weights \\W\\ and response \\z\\ of the family, until
the penalised deviance changes by less than \\10^{-10}\\ relative (at
most 100 steps).

## Smoothness, degrees of freedom and bands

With \\F = (X^\top W X + S\_\lambda)^{-1} X^\top W X\\ at convergence,
the effective degrees of freedom are \\\tau = \mathrm{tr}(F)\\, of
smooth \\j\\ the sum of the diagonal of \\F\\ over its columns. When
`lambda` is `NULL`, \\\log \lambda_j\\ (bounded to \\\[-15, 15\]\\) are
chosen to minimise \$\$\mathrm{GCV}(\lambda) = \frac{n\\
D(\lambda)}{(n - \tau)^2}\$\$ with \\D\\ the deviance (residual sum of
squares for `"gaussian"`), by quasi-Newton (BFGS with a backtracking
line search) on central differences of step \\10^{-3}\\ in \\\log
\lambda\\, from \\\lambda_j = 1\\, in the portable core (so R, the
command line and Python agree), the fit at each \\\lambda\\ run to
convergence (Craven and Wahba 1979; for the other families Wood 2017,
sec. 6.2, "outer" GCV). The covariance of the coefficients is the
Bayesian \\V = (X^\top W X + S\_\lambda)^{-1} \phi\\, \\\phi = D / (n -
\tau)\\ for `"gaussian"`, 1 otherwise (Wahba 1983; Wood 2017, sec.
6.10); the band of smooth \\j\\ at \\x\\ is \\\hat f_j(x) \pm z\_{(1 +
level)/2} \sqrt{b^\top V_j b}\\, \\b\\ the row of \\X_j\\ at \\x\\,
ignoring the uncertainty of \\\lambda\\.

## Assumptions, failure cases and what is not done

Additivity: no interactions unless built into the columns. The bands are
pointwise, conditional on \\\lambda\\, and Bayesian (their frequentist
coverage is close to nominal on average over \\x\\, not at each \\x\\).
New rows outside the range of `x` are refused (the basis is not
extrapolated). Columns with fewer than four distinct values, a binary
outcome separated by the smooths, and singular systems are refused or
end at the bounds of \\\lambda\\. Not done: linear or categorical terms,
tensor-product smooths, REML, other families, shrinkage of whole smooths
to zero.
`mgcv::gam(y ~ s(x1, bs = "ps", k = nseg + 3) + ..., method = "GCV.Cp")`
fits the same model; its optimiser and its centring differ, so smooths
agree closely, not exactly.

## References

Eilers, P. H. C. and Marx, B. D. (1996). Flexible smoothing with
B-splines and penalties. *Statistical Science*, 11(2), 89-121.
[doi:10.1214/ss/1038425655](https://doi.org/10.1214/ss/1038425655)

Craven, P. and Wahba, G. (1978). Smoothing noisy data with spline
functions. *Numerische Mathematik*, 31(4), 377-403.
[doi:10.1007/BF01404567](https://doi.org/10.1007/BF01404567)

Wahba, G. (1983). Bayesian "confidence intervals" for the
cross-validated smoothing spline. *Journal of the Royal Statistical
Society B*, 45(1), 133-150.
[doi:10.1111/j.2517-6161.1983.tb01239.x](https://doi.org/10.1111/j.2517-6161.1983.tb01239.x)

Wood, S. N. (2017). *Generalized Additive Models: An Introduction with
R*, 2nd ed. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9781315370279](https://doi.org/10.1201/9781315370279)

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of
Statistical Learning*, 2nd ed. Springer, New York, ch. 9.
[doi:10.1007/978-0-387-84858-7](https://doi.org/10.1007/978-0-387-84858-7)

## See also

[`splfit()`](https://rootcoder007.github.io/crimlab/reference/splfit.md)
for one smooth,
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md),
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md).

## Examples

``` r
set.seed(1)
x <- cbind(age = runif(300, 18, 60), prior = runif(300, 0, 10))
y <- rbinom(300, 1, plogis(-1 + sin(x[, 1] / 8) + 0.2 * x[, 2]))
f <- gamfit(x, y, "binomial", nseg = 10)
f
#> Additive model (binomial), P-splines; GCV 1.307, deviance 378.3
#>         edf lambda
#> age   2.971  10.11
#> prior 1.366 317.69
plot(f)
```
