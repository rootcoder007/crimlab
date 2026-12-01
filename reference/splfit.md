# Spline regression: natural cubic, penalised B- or smoothing spline

Fits a smooth curve of `y` on one `x` (offences on age, say, or a risk
on a score) by least squares, with pointwise standard errors and
intervals, and predicts it at new values.

## Usage

``` r
splfit(
  y,
  x,
  type = c("ns", "ps", "ss"),
  k = 5,
  nseg = 20,
  lambda = NULL,
  newx = NULL,
  level = 0.95,
  df = NULL
)
```

## Arguments

- y:

  The response: finite numbers.

- x:

  The predictor: finite numbers, one per value of `y`.

- type:

  `"ns"` (the default), `"ps"` or `"ss"` (the exact smoothing spline).

- k:

  The knots of `"ns"`: 3 to 7, 5 by default.

- nseg:

  The segments of the B-spline basis of `"ps"`. Default `20`.

- lambda:

  `NULL` (chosen by GCV), or the smoothing parameter of `"ps"` or
  `"ss"`: one number from 0.

- newx:

  `NULL`, or values of `x` at which to predict.

- level:

  The confidence level of the intervals. Default `0.95`.

- df:

  `NULL`, or for `"ss"` the degrees of freedom to fit, above 2 and at
  most the distinct values of `x` (instead of `lambda`).

## Value

A list: `fit`, a data frame with a row per point (`x`, `y`, `fit`, `se`,
`lo`, `hi`); `pred`, the same for `newx` without `y` (`NULL` without
`newx`); `coef`, the coefficients of the basis; `edf`; `sigma`,
\\\hat\sigma\\; `lambda` (`NA` for `"ns"`); `gcv`, for `"ps"` without
`lambda` a data frame of the grid (`lambda`, `edf`, `gcv`), else `NULL`;
`knots`, the knots of `"ns"` or the segment ends of `"ps"`; and `type`.

## Details

`"ns"`: the natural (restricted) cubic spline with `k` knots \\t_1 \<
\dots \< t_k\\ at the quantiles of `x` that Harrell (2015, section
2.4.6, table 2.3) recommends, linear beyond the outer knots. Its basis
is \\1\\, \\x\\ and, for \\j = 1, \dots, k - 2\\, \$\$\frac{(x -
t_j)\_+^3 - (x - t\_{k-1})\_+^3 \frac{t_k - t_j}{t_k - t\_{k-1}} + (x -
t_k)\_+^3 \frac{t\_{k-1} - t_j}{t_k - t\_{k-1}}}{(t_k - t_1)^2},\$\$ the
truncated-power form (the basis of
[`jntx()`](https://rootcoder007.github.io/crimlab/reference/jntx.md));
it spans the same curves as
[`splines::ns()`](https://rdrr.io/r/splines/ns.html) with those knots,
so the fitted values are those of
`lm(y ~ ns(x, knots = t[2:(k - 1)], Boundary.knots = t[c(1, k)]))`. The
effective degrees of freedom are \\k\\.

`"ps"`: the P-spline of Eilers and Marx (1996): a cubic B-spline basis
\\B\\ (de Boor 2001) on `nseg` equal segments of the range of `x`
(`nseg + 3` functions), with a penalty on the second differences of
adjacent coefficients, \\\hat\beta = (B'B + \lambda D'D)^{-1} B'y\\. The
effective degrees of freedom are the trace of the hat matrix \\H = B
(B'B + \lambda D'D)^{-1} B'\\. Without `lambda` it is chosen on the grid
\\\lambda = 10^{-4}, 10^{-3.75}, \dots, 10^{8}\\ by generalised
cross-validation, \\GCV = n\\RSS / (n - tr H)^2\\ (Craven and Wahba
1978), the first smallest on a tie. As \\\lambda\\ grows the fit goes to
a straight line.

With \\\hat\sigma^2 = RSS / (n - tr H)\\, the standard error of the fit
at \\x\\ with basis row \\b\\ is \\\hat\sigma \sqrt{b' (B'B + \lambda
D'D)^{-1} b}\\: the usual one for `"ns"` (\\\lambda = 0\\) and the
Bayesian one of a penalised fit for `"ps"`, whose intervals hold their
level on average over `x` (Nychka 1988; Wood 2017, section 6.10). The
intervals use Student's t on \\n - tr H\\ degrees of freedom. A P-spline
is not defined outside the range of `x`; a natural spline goes on as a
straight line.

`"ss"`: the exact cubic smoothing spline (Berk 2016, ch. 2; Reinsch
1967; Green and Silverman 1994, chs. 2-3), the minimiser over all twice
differentiable \\f\\ of \$\$\sum_i (y_i - f(x_i))^2 + \lambda \int
f''(t)^2 \\ dt,\$\$ a natural cubic spline with a knot at each of the
\\m\\ distinct values \\u_1 \< \dots \< u_m\\ of `x`. With \\W =
\mathrm{diag}(n_j)\\ (the rows at each knot), \\\bar y\\ their means,
\\h_j = u\_{j+1} - u_j\\ and the band matrices \\Q\\ (\\m \times
(m-2)\\) and \\R\\ of Green and Silverman (1994, sec. 2.1.2), the values
\\f = (f(u_j))\\ and second derivatives \\\gamma\\ solve \$\$(R +
\lambda Q' W^{-1} Q) \gamma = Q' \bar y, \quad f = \bar y - \lambda
W^{-1} Q \gamma,\$\$ that is \\f = (W + \lambda K)^{-1} W \bar y\\ with
\\K = Q R^{-1} Q'\\. The pentadiagonal system is solved by \\LDL'\\ in
\\O(m)\\; the degrees of freedom \\tr H = \sum_j \[(W + \lambda
K)^{-1}\]\_{jj} n_j\\ come from the band of the inverse by the recursion
of Hutchinson and de Hoog (1985), also \\O(m)\\. `lambda` given: that
\\\lambda\\; `df` given: the \\\lambda\\ with \\tr H = df\\ (bisection
on \\\log \lambda\\, \\tr H\\ falls from \\m\\ to 2); neither: GCV,
\\n\\RSS/(n - tr H)^2\\, on the grid \\\lambda = \lambda_0 10^{t}\\, \\t
= -6, -5.75, \dots, 6\\, \\\lambda_0 = \bar n \bar h^3\\, refined by
golden-section search on \\t\\ between the neighbours of the grid
minimum (to \\10^{-6}\\). Standard errors at the data are the Bayesian
ones, \\\hat\sigma \sqrt{\[(W + \lambda K)^{-1}\]\_{jj}}\\ (Wahba 1983;
Nychka 1988), with \\\hat\sigma^2 = RSS/(n - tr H)\\; at `newx` the
spline is evaluated (straight beyond the ends) without a standard error
(`se`, `lo`, `hi` are `NA`). `coef` holds \\f\\ at the knots. With
`lambda = 0` the spline interpolates the means.
`smooth.spline(x, y, all.knots = TRUE, df = )` fits the same spline (its
\\\lambda\\ is on another scale).

Errors: `y` or `x` not finite numbers of one length; too few points for
the basis (`n` must be above its functions, `k` or `nseg + 3`); `x` with
too few distinct values for its knots; `type` not one of the two; `k`
not a whole number from 3 to 7; `nseg` not a whole number from 1 to 100;
`lambda` not a number from 0; `newx` not finite numbers, or outside the
range of `x` for `"ps"`; `level` outside (0, 1).

## Setting and notation

Points \\i = 1, \dots, n\\ with response \\y_i\\ and predictor \\x_i\\;
\\B\\ the \\n\\ by \\q\\ basis matrix (\\q = k\\ for `"ns"`, `nseg + 3`
for `"ps"`), \\D\\ the second difference matrix (\\q - 2\\ by \\q\\),
\\\lambda\\ the penalty, \\H\\ the hat matrix, \\RSS = \lVert y - H y
\rVert^2\\ and \\\hat\sigma\\ the residual scale.

## Algorithm

A closed form: the normal equations solved by a Cholesky factor of
\\B'B + \lambda D'D\\, once for `"ns"` or a given \\\lambda\\, once per
point of the 49-point grid for GCV. The B-spline knots are \\x\_{min} +
j\\\Delta\\, \\j = -3, \dots, nseg + 3\\, with \\\Delta = (x\_{max} -
x\_{min}) / nseg\\.

## Assumptions

Independent errors of constant variance about a smooth mean; the
intervals assume normal errors. The `"ps"` intervals are Bayesian (they
include the smoothing bias on average), not exact frequentist pointwise
intervals; \\\lambda\\ chosen by GCV is treated as known.

## References

de Boor, C. (2001). *A Practical Guide to Splines*, revised ed.
Springer, New York. ISBN 978-0-387-95366-3.

Eilers, P. H. C. and Marx, B. D. (1996). Flexible smoothing with
B-splines and penalties. *Statistical Science*, 11(2), 89-121.
[doi:10.1214/ss/1038425655](https://doi.org/10.1214/ss/1038425655)

Harrell, F. E. (2015). *Regression Modeling Strategies*, 2nd ed.
Springer.
[doi:10.1007/978-3-319-19425-7](https://doi.org/10.1007/978-3-319-19425-7)

Craven, P. and Wahba, G. (1978). Smoothing noisy data with spline
functions. *Numerische Mathematik*, 31(4), 377-403.
[doi:10.1007/BF01404567](https://doi.org/10.1007/BF01404567)

Nychka, D. (1988). Bayesian confidence intervals for smoothing splines.
*Journal of the American Statistical Association*, 83(404), 1134-1143.
[doi:10.1080/01621459.1988.10478711](https://doi.org/10.1080/01621459.1988.10478711)

Wood, S. N. (2017). *Generalized Additive Models: An Introduction with
R*, 2nd ed. Chapman and Hall/CRC.
[doi:10.1201/9781315370279](https://doi.org/10.1201/9781315370279)

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 2, pp. 55-127.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

Reinsch, C. H. (1967). Smoothing by spline functions. *Numerische
Mathematik*, 10(3), 177-183.
[doi:10.1007/BF02162161](https://doi.org/10.1007/BF02162161)

Green, P. J. and Silverman, B. W. (1994). *Nonparametric Regression and
Generalized Linear Models*. Chapman and Hall, London.
[doi:10.1007/978-1-4899-4473-3](https://doi.org/10.1007/978-1-4899-4473-3)

Hutchinson, M. F. and de Hoog, F. R. (1985). Smoothing noisy data with
spline functions. *Numerische Mathematik*, 47(1), 99-106.
[doi:10.1007/BF01389878](https://doi.org/10.1007/BF01389878)

Wahba, G. (1983). Bayesian "confidence intervals" for the
cross-validated smoothing spline. *Journal of the Royal Statistical
Society, Series B*, 45(1), 133-150.
[doi:10.1111/j.2517-6161.1983.tb01239.x](https://doi.org/10.1111/j.2517-6161.1983.tb01239.x)

## See also

[`jntx()`](https://rootcoder007.github.io/crimlab/reference/jntx.md) for
the tensor product of two restricted cubic splines in a count model.

## Examples

``` r
# arrests by age: the age-crime curve
set.seed(4)
age <- runif(300, 12, 60)
y <- 40 * dgamma(age - 10, 3, 0.3) + rnorm(300, 0, 0.3)
s <- splfit(y, age, newx = c(15, 20, 30, 50))
s$pred
#>    x       fit         se           lo        hi
#> 1 15 2.6406272 0.06688542 2.5089941499 2.7722603
#> 2 20 2.2216473 0.04837211 2.1264491690 2.3168455
#> 3 30 0.7812105 0.04727443 0.6881726700 0.8742484
#> 4 50 0.1108229 0.05606040 0.0004938782 0.2211519
p <- splfit(y, age, "ps")
c(edf = p$edf, lambda = p$lambda)
#>        edf     lambda 
#> 14.9889734  0.3162278 
try(splfit(y, age, "ps", newx = 70))
#> Error : splfit: `newx` must lie within the range of `x` for type "ps".
q <- splfit(y, age, "ss", newx = c(15, 70))
c(edf = q$edf, lambda = q$lambda)
#>       edf    lambda 
#> 17.119543  7.258604 
```
