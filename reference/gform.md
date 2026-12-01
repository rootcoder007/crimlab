# Parametric g-formula and g-estimation for a point treatment

Estimates the average causal effect of a 0/1 treatment `d` (an arrest, a
programme, a hot-spot patrol) on an outcome `y` adjusting for covariates
`x`, by two of Robins's g-methods: the parametric g-formula (`"gform"`),
which fits a model of the outcome and averages its predictions with
everyone treated and with no one treated (standardisation); and
g-estimation of a linear structural nested mean model (`"gest"`), which
finds the effect that makes the treatment-free outcome unrelated to
treatment given `x`, using a model of the treatment. Standard errors by
the nonparametric bootstrap from a seed.

## Usage

``` r
gform(
  y,
  d,
  x,
  est = c("gform", "gest"),
  fam = c("gauss", "binom"),
  int = FALSE,
  reps = 199,
  seed = NULL,
  level = 0.95
)
```

## Arguments

- y:

  The outcome: numbers (0 and 1 for `"binom"`).

- d:

  The treatment: 0 and 1 (or `FALSE` and `TRUE`), for `gform()`.

- x:

  The covariates: a numeric matrix, data frame or vector, one row per
  unit, for `gform()`.

- est:

  `"gform"` (the default) or `"gest"`.

- fam:

  The outcome model of `"gform"`: `"gauss"` (linear, the default) or
  `"binom"` (logistic).

- int:

  `TRUE` for products of the treatment with every column of `x` (in the
  outcome model, or as effect modifiers of `"gest"`). Default `FALSE`.

- reps:

  The bootstrap samples: a whole number from 0. Default `199`.

- seed:

  The seed of the bootstrap: `NULL` to draw it from R's generator, or a
  whole number from 0.

- level:

  The confidence level of the normal interval. Default `0.95`.

## Value

An object of class `gform`, a list: `res`, a data frame (`par`, `est`,
`se`, `lo`, `hi`) with rows `mu1`, `mu0`, `diff` (and `ratio` for
`"binom"`) for `"gform"`, or `psi`, `psi:<column>` (with `int`) and
`ate` for `"gest"`; `coef`, the coefficients of the outcome model
(`"gform"`) or of the treatment model (`"gest"`), named by column;
`fail`, the bootstrap samples refused; `est`, `fam`, `int`, `reps`,
`seed` and `level`.

## Notation

Units \\i = 1, \dots, n\\, treatment \\A_i \in \\0, 1\\\\ (`d`), outcome
\\Y_i\\, covariates \\L_i\\ (the rows of `x`, \\p\\ columns),
counterfactual outcomes \\Y^a\\. Estimands: \\\mu_a = E\[Y^a\]\\, the
average causal effect \\\mu_1 - \mu_0\\ and, for a 0/1 outcome, the
causal risk ratio \\\mu_1 / \mu_0\\.

## Parametric g-formula

The outcome model \\E\[Y \mid A, L\] = g^{-1}(\beta^\top h(A, L))\\ with
\\h(A, L) = (1, A, L)\\ and, with `int = TRUE`, the products \\A L_j\\
as well; \\g\\ the identity (`fam = "gauss"`, least squares) or the
logit (`"binom"`, maximum likelihood). The g-formula for a point
treatment (Hernan and Robins 2020, section 13.3, Technical Point 2.3),
\$\$\hat\mu_a = \frac{1}{n} \sum\_{i = 1}^{n} g^{-1}(\hat\beta^\top h(a,
L_i)),\$\$ standardises the fitted mean to the distribution of \\L\\ in
the sample. With every product term the model is saturated in \\A\\
within the covariate patterns of a discrete \\L\\ and \\\hat\mu_a\\ is
the nonparametric standardised mean.

## G-estimation

The structural nested mean model \\E\[Y^a - Y^{a = 0} \mid A = a, L\] =
a\\ \psi^\top q(L)\\, \\q(L) = 1\\ or, with `int = TRUE`, \\q(L) = (1,
L)\\. With the propensity \\\hat\pi_i = \widehat{P}(A = 1 \mid L_i)\\
from the logistic regression of \\A\\ on \\(1, L)\\, the g-estimate
solves \\\sum_i (Y_i - A_i \psi^\top q_i)(A_i - \hat\pi_i) q_i = 0\\, in
closed form (Technical Point 14.2) \$\$\hat\psi = \Big(\sum_i A_i (A_i -
\hat\pi_i) q_i q_i^\top \Big)^{-1} \sum_i Y_i (A_i - \hat\pi_i) q_i,\$\$
and the average effect is \\\frac{1}{n}\sum_i \hat\psi^\top q_i\\
(section 14.6). The outcome is modelled only through the effect, so
`fam` is not used: a 0/1 outcome gives an additive (risk difference)
model.

## Fitting, variance and intervals

Least squares by the Cholesky factor of \\H^\top H\\; logistic
regression by Newton-Raphson (iteratively reweighted least squares) from
\\\beta = 0\\, stopped when the change in deviance is below \\10^{-10}
(\|D\| + 0.1)\\, at most 50 steps. A Cholesky pivot below \\10^{-10}\\
times the largest diagonal of the cross-product refuses the data, naming
the column that is collinear with those before it; a logistic fit that
does not converge or ends with a linear predictor beyond \\\pm 30\\ is
refused as perfect separation. The standard error is the standard
deviation over `reps` bootstrap samples of the units (indices \\\lfloor
u n \rfloor + 1\\ from the uniforms of
[`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md),
\\n\\ per sample in order), every model refitted; samples where a fit is
refused are left out and counted (`fail`). Intervals are normal:
\\\hat\theta \pm z\_{1 - \alpha/2}\\ \mathrm{se}\\. With `reps = 0` no
standard error is computed. The fits and the bootstrap are compiled in
the C++ core: R and the command line run the same code.

## Assumptions

Both methods identify the causal effect under conditional
exchangeability (no unmeasured confounding given \\L\\), positivity (\\0
\< P(A = 1 \mid L) \< 1\\) and consistency. The g-formula also needs a
correct outcome model, g-estimation a correct treatment model and a
correct structural model (no effect modification beyond \\q(L)\\); when
the models are wrong the estimates are biased in different ways, so a
large gap between the two is a warning. Time-varying treatments (the
general g-formula by Monte Carlo simulation) are not done.

Reproduces Hernan and Robins (2020) Table 2.2 and section 2.3: the
standardised risks \\\Pr\[Y^{a=1} = 1\] = \Pr\[Y^{a=0} = 1\] = 0.5\\ and
a null effect, by both methods.

Errors: `y` or `d` not numbers of one length, `d` other than 0 and 1 or
with one arm empty; `y` other than 0 and 1 for `"binom"`; `x` not a
finite numeric matrix with one row per unit; missing values; collinear
columns or perfect separation; `reps` not a whole number from 0; `level`
not between 0 and 1; `seed` not a whole number from 0 to 2147483647.

## References

Hernan, M. A. and Robins, J. M. (2020). *Causal Inference: What If*.
Chapman and Hall/CRC, Boca Raton. Chapter 2 (Table 2.2, section 2.3),
chapter 13 (section 13.3) and chapter 14 (sections 14.4-14.6, Technical
Point 14.2).

Robins, J. M. (1986). A new approach to causal inference in mortality
studies with a sustained exposure period: application to control of the
healthy worker survivor effect. *Mathematical Modelling*, 7(9-12),
1393-1512.
[doi:10.1016/0270-0255(86)90088-6](https://doi.org/10.1016/0270-0255%2886%2990088-6)

Robins, J. M., Mark, S. D. and Newey, W. K. (1992). Estimating exposure
effects by modelling the expectation of exposure conditional on
confounders. *Biometrics*, 48(2), 479-495.
[doi:10.2307/2532304](https://doi.org/10.2307/2532304)

## See also

[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
(its `"gcomp"` is `gform(int = TRUE)` with a linear model, and inverse
probability weighting),
[`aipwx()`](https://rootcoder007.github.io/crimlab/reference/aipwx.md),
[`ebwt()`](https://rootcoder007.github.io/crimlab/reference/ebwt.md).

## Examples

``` r
# Hernan and Robins Table 2.2: L, A, Y of 20 individuals
l <- rep(c(0, 1), c(8, 12))
a <- c(0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, rep(1, 9))
y <- c(0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0)
gform(y, a, l, fam = "binom", int = TRUE, reps = 50, seed = 1)$res
#>     par          est        se         lo        hi
#> 1   mu1 5.000000e-01 0.1383224  0.2288931 0.7711069
#> 2   mu0 5.000000e-01 0.1834410  0.1404623 0.8595377
#> 3  diff 2.220446e-16 0.2359182 -0.4623911 0.4623911
#> 4 ratio 1.000000e+00 1.2582803 -1.4661840 3.4661840
gform(y, a, l, est = "gest", reps = 50, seed = 1)$res
#>   par          est        se         lo        hi
#> 1 psi 1.469152e-13 0.2472208 -0.4845438 0.4845438
#> 2 ate 1.469152e-13 0.2472208 -0.4845438 0.4845438
set.seed(2)
x <- matrix(rnorm(300), 150)
d <- rbinom(150, 1, plogis(x[, 1]))
yy <- 1 + 2 * d + x[, 1] + rnorm(150)
gform(yy, d, x, reps = 50, seed = 3)$res
#>    par       est        se        lo       hi
#> 1  mu1 3.1316118 0.1768071 2.7850762 3.478147
#> 2  mu0 0.9377171 0.1610139 0.6221356 1.253299
#> 3 diff 2.1938947 0.1847970 1.8316991 2.556090
```
