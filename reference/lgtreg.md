# Logistic regression

How the chance of a 0/1 outcome (rearrest, say) moves with the
predictors, on the log-odds scale. Maximum likelihood for a 0/1 outcome
and a logit link, \$\$\Pr(y_i = 1) = \frac{1}{1 + e^{-\eta_i}}, \quad
\eta_i = \beta_0 + x_i' \beta, \quad \ell = \sum_i \big\[y_i \eta_i -
\log(1 + e^{\eta_i})\big\],\$\$ by Newton's method on the design with
centred columns, the method [`glm()`](https://rdrr.io/r/stats/glm.html)
uses with `family = binomial()` when the columns are not collinear. Each
step solves \\(Z' W Z) \delta = Z' (y - \hat\pi)\\, with \\Z\\ the
design, \\\hat\pi\\ the fitted chances and \\W\\ the diagonal of
\\\hat\pi (1 - \hat\pi)\\. Standard errors come from the inverse Fisher
information \\(Z' W Z)^{-1}\\, and `dev` is \\-2 \ell\\. A coefficient
is a change in log-odds per unit of its predictor, the others held;
\\e^{\beta}\\ is the odds ratio. A predictor that separates the outcomes
perfectly has no finite estimate: the fit then stops with an error (no
convergence within `maxit` steps), as it does for collinear columns.

## Usage

``` r
lgtreg(x, y, tol = 1e-10, maxit = 50, w = NULL)
```

## Arguments

- x:

  The predictors: a numeric matrix with more rows than columns plus one,
  with no missing values; an intercept is always added.

- y:

  The outcome: 0 or 1, one per row of `x`, both present.

- tol:

  Newton steps stop when none moves a coefficient by more than
  `tol (1 + |coefficient|)`: one positive number. Default `1e-10`.

- maxit:

  The most Newton steps: one whole number. Default `50`.

- w:

  `NULL` (every row 1), or the case weight of each row: positive
  numbers.

## Value

A list: `coef` and `se`, named numeric vectors with the intercept first,
and `dev`, the residual deviance.

## Details

Case weights \\w_i\\ (`w`) multiply each row's term: \\\ell = \sum_i w_i
\big\[y_i \eta_i - \log(1 + e^{\eta_i})\big\]\\, \\W\\ becomes the
diagonal of \\w_i \hat\pi_i (1 - \hat\pi_i)\\, the columns are centred
at their weighted means, and the step solves \\(Z' W Z) \delta = Z'
\mathrm{diag}(w) (y - \hat\pi)\\: the fit of `glm(..., weights = w)`. A
weight of \\k\\ is \\k\\ copies of the row, and so the standard errors
treat the weights as frequencies; for costs of errors (Berk 2019,
section 5.3: a weight for the positives and another for the negatives)
the coefficients are the cost-weighted fit, and those standard errors
are not those of a sample of the size of `x`.

Kleinberg et al. (2018, sec. IV.A, Table II) compare such a logistic
regression with boosted trees on the same covariates: of the defendants
in the top percentile of predicted risk by the trees, 30.6 per cent are
in the top percentile by the logit, and those flagged by the logit alone
have a lower observed crime rate.

Liu, Kafadar, Garrett and Yaffe (2020, ch. 21, sec. 21.3.4) review
logistic regression of eyewitness identification accuracy on system and
estimator variables.

With a score (or its logit) and group indicators as columns, the group
coefficients give a logistic analogue of Cleary's criterion, a
relaxation of sufficiency; fitted within each group on the score alone
it is the Platt scaling by group of Barocas, Hardt and Narayanan (2023,
ch. 3).

## Setting and notation

Rows \\i\\ with outcome \\y_i \in \\0, 1\\\\, predictors \\x_i\\,
weights \\w_i\\, design \\Z\\ (an intercept and the predictors),
\\\eta_i = z_i'\beta\\, \\\hat\pi_i\\ the fitted chances, \\\ell\\ the
log likelihood.

## Algorithm

Newton-Raphson as above, on centred columns, stopping when no step moves
a coefficient by more than `tol (1 + |coefficient|)` (or an error after
`maxit` steps).

## Assumptions

Independent rows (given the predictors) with a logistic mean; the
standard errors are large-sample and model-based.

## References

McCullagh, P. and Nelder, J. A. (1989). *Generalized Linear Models* (2nd
ed.). Chapman and Hall.
[doi:10.1007/978-1-4899-3242-6](https://doi.org/10.1007/978-1-4899-3242-6)

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer, Cham.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

Liu, A. J., Kafadar, K., Garrett, B. L. and Yaffe, J. (2020). Bringing
new statistical approaches to eyewitness evidence. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, chapter 21. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-21](https://doi.org/10.1201/9780367527709-21)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## Examples

``` r
set.seed(1)
x <- matrix(rnorm(300 * 2), 300)
y <- rbinom(300, 1, plogis(0.5 + x[, 1] - x[, 2]))
lgtreg(x, y)$coef
#> (Intercept)          x1          x2 
#>   0.4864763   1.0070780  -0.8877568 
```
