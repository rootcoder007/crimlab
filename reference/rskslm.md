# Integer risk scores

Fits a scoring system: small integer points for each predictor and an
integer intercept, at most `size` of the points non-zero, chosen to
minimise the mean logistic loss (the risk score problem of Ustun and
Rudin 2019, RiskSLIM, whose risks are \\\mathrm{plogis}\\ of the total)
or the weighted 0-1 loss (SLIM, Zeng, Ustun and Rudin 2017) plus a
charge `c0` for each non-zero point. Small problems are solved exactly
by enumerating every candidate; larger ones by a heuristic (rounding the
continuous relaxation, then discrete coordinate descent) returned with a
certified lower bound and the optimality gap, labelled as a heuristic.
Returns the points, the table from score to risk, the loss, the bound
and gap, training and cross-validated AUC and calibration error.

## Usage

``` r
rskslm(
  x,
  y,
  size = 5,
  cmax = 5,
  imax = 10,
  c0 = 1e-06,
  loss = c("logistic", "01"),
  wpos = 1,
  exact = NULL,
  maxenum = 2e+05,
  fold = NULL
)

# S3 method for class 'rskslm'
print(x, digits = 4, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix or data frame, one row per case (0/1
  indicators in the usual use); for
  [`print()`](https://rdrr.io/r/base/print.html), a result of
  `rskslm()`.

- y:

  The outcomes: 0 or 1 (or `FALSE`/`TRUE`), one per case.

- size:

  The most non-zero points: one whole number, at least 0 (default 5).

- cmax:

  The largest absolute point: one whole number, at least 1 (default 5).

- imax:

  The largest absolute intercept: one whole number, at least 0 (default
  10).

- c0:

  The charge for each non-zero point: one number, at least 0 (default
  1e-6).

- loss:

  `"logistic"` (RiskSLIM) or `"01"` (SLIM). Default `"logistic"`.

- wpos:

  The weight of a case with \\y = 1\\ (that of \\y = 0\\ is 1): one
  positive number (default 1).

- exact:

  `NULL` (the default) to enumerate when there are at most `maxenum`
  candidates, `TRUE` to enumerate, `FALSE` for the heuristic.

- maxenum:

  The most candidates enumerated when `exact` is `NULL` (default 2e5).

- fold:

  `NULL` (the default) for no cross-validation, or the fold of each
  case: whole numbers from 1 to the number of folds, each used, at least
  two.

- digits:

  The number of significant digits printed. Default 4.

- ...:

  Not used here.

## Value

A list of class `"rskslm"`:

- points:

  The intercept and points, named `(Intercept)` and by the columns of
  `x`.

- tab:

  The score table: `score`, `n`, `events`, `obs`, `risk` (`NaN` for the
  0-1 loss).

- loss, obj:

  The loss term and the objective of the result.

- nnz:

  The number of non-zero points.

- lower, gap:

  A lower bound on the optimal objective and the relative gap (`obj` and
  0 for an exact search).

- mthd:

  `"enum"` or `"heuristic"`.

- ncand:

  The number of candidates of the lattice, \\N\\.

- auc, ece:

  On the training cases.

- cv:

  `NULL`, or a list with `auc` and `ece` of the held-out scores and `z`,
  the held-out score of each case.

## Setting and notation

Cases \\i = 1, \dots, n\\ have predictors \\x_i \in \mathbb{R}^d\\
(typically 0/1 indicators) and outcome \\y_i \in \\0, 1\\\\; \\m_i = 2
y_i - 1\\. A scoring system is an integer intercept \\b \in \\-B, \dots,
B\\\\ (`imax`) and integer points \\\lambda_j \in \\-C, \dots, C\\\\
(`cmax`) with \\\lVert \lambda \rVert_0 \le k\\ (`size`); the score of
case \\i\\ is \\z_i = b + x_i^\top \lambda\\. Case weights are \\w_i =
w\_+\\ (`wpos`) for \\y_i = 1\\ and 1 otherwise.

## The problem

\$\$\min\_{b, \lambda} \\ \frac{1}{n} \sum\_{i=1}^n w_i\\ \ell(m_i
z_i) + c_0 \lVert \lambda \rVert_0,\$\$ with \\\ell(v) = \log(1 +
e^{-v})\\ for `loss = "logistic"` (the predicted risk of a score \\z\\
is then \\1 / (1 + e^{-z})\\) and \\\ell(v) = \mathbf{1}\\v \le 0\\\\
for `loss = "01"` (a score of 0 counts as an error for either outcome,
as in SLIM; the forecast is positive when \\z_i \> 0\\). The intercept
is not charged. `loss` in the result is the first term, `obj` the whole
objective.

## Exact search

When the number of candidates \$\$N = (2B + 1) \sum\_{s=0}^{\min(k, d)}
\binom{d}{s} (2C)^s\$\$ is at most `maxenum` (or `exact = TRUE`), every
candidate is evaluated: supports in increasing size (in the order of
[`utils::combn()`](https://rdrr.io/r/utils/combn.html)), the non-zero
values of each, the intercept. The result is a global optimum
(`mthd = "enum"`, `lower = obj`, `gap = 0`). Ties within a relative
\\10^{-12}\\ go to the least \\\|b\| + \sum_j \|\lambda_j\|\\, then to
the first enumerated. Time is \\O(nN)\\.

## Heuristic search and its bound

Otherwise (`mthd = "heuristic"`): (i) the continuous relaxation, the
least mean weighted logistic loss over the box \\\|b\| \le B\\,
\\\|\lambda_j\| \le C\\ without the count of non-zeros, by cyclic
coordinate descent with projected Newton steps halved until the loss
does not rise (at most 500 sweeps; stop when no coordinate moves by more
than \\10^{-12}\\); (ii) the \\k\\ largest relaxed points in absolute
value rounded to the nearest integer (ties to even), the others set to
0, the intercept rounded; (iii) discrete coordinate descent: each
coordinate in turn, intercept first, moved to the integer value of least
objective in its range when that lowers the objective, never past \\k\\
non-zero points, until a sweep moves nothing (at most 100 sweeps). For
the logistic loss the lower bound is \$\$L = f(\tilde\beta) + \sum_j
\min\_{u_j \in \[-h_j, h_j\]} \nabla_j f(\tilde\beta)\\(u_j -
\tilde\beta_j) \le \min f \le \mathrm{obj}^\*,\$\$ with \\f\\ the mean
weighted logistic loss, \\\tilde\beta\\ the relaxed point and \\h_j\\
its box: valid because \\f\\ is convex, whether or not the descent
converged, and below the optimum of the integer problem since that
problem is the relaxation with more constraints and a non-negative
charge. `gap` is \\(\mathrm{obj} - L) / \mathrm{obj}\\. The 0-1 loss has
no convex relaxation: its heuristic starts from the logistic one's
rounding and has no bound (`lower` and `gap` are `NaN`).

This is not the lattice cutting-plane algorithm of Ustun and Rudin
(2019) nor the integer program of SLIM, which need a mixed-integer
solver; the heuristic results are not certified optimal, and the gap is
often loose because the bound ignores integrality and the charge for
non-zeros. Only naive rounding is tried (not their sequential rounding
or polishing), and there is no branch and bound.

## Score table, AUC and calibration

`tab` has one row per score value taken by the cases: `score`, `n`,
`events`, `obs` (the observed share of \\y = 1\\) and, for the logistic
loss, `risk` \\= 1 / (1 + e^{-z})\\. `auc` is the Mann-Whitney estimate
on the scores (ties count one half); `ece` the expected calibration
error of Ustun and Rudin (2019), \$\$\mathrm{ece} = \frac{1}{n} \sum_i
\|p_i - \bar y\_{z_i}\|,\$\$ with \\p_i\\ the predicted risk and \\\bar
y_z\\ the observed share among the cases of score \\z\\ (logistic loss
only). Both are unweighted and optimistic on the training cases. With
`fold`, the model is refitted (with the same settings and choice of
method) without each fold, the held-out cases are scored, and `cv` gives
the AUC and calibration error of the pooled held-out scores.

## Assumptions and conventions

The loss is the empirical risk on the cases given; the points are
bounded, so separation and collinear or constant columns cause no
failure (a constant column acts as a second intercept and is charged).
Missing values are refused; `y` must hold both outcomes. Columns are
named `x1`, `x2`, ... when `x` has no names. `size` above the number of
columns allows them all.

## What it does not do

It does not choose `c0`, `size` or the ranges (cross-validate them),
does not enforce other operational constraints, does not scale or
binarise the predictors, and gives no standard errors for the points.

## References

Ustun, B. and Rudin, C. (2019). Learning optimized risk scores. *Journal
of Machine Learning Research*, 20(150), 1-75.

Zeng, J., Ustun, B. and Rudin, C. (2017). Interpretable classification
models for recidivism prediction. *Journal of the Royal Statistical
Society, Series A*, 180(3), 689-722.
[doi:10.1111/rssa.12227](https://doi.org/10.1111/rssa.12227)

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

## See also

[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
and
[`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md)
for unrestricted coefficients;
[`cnftab()`](https://rootcoder007.github.io/crimlab/reference/cnftab.md),
[`cstcut()`](https://rootcoder007.github.io/crimlab/reference/cstcut.md)
for the table at a cut of the score.

## Examples

``` r
x <- cbind(a = c(1, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0),
           b = c(1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 1))
y <- c(1, 1, 1, 0, 1, 0, 0, 0, 1, 0, 0, 1)
r <- rskslm(x, y, size = 2, cmax = 2, imax = 3, c0 = 0.01)
r$points
#> (Intercept)           a           b 
#>          -2           2           2 
r$tab
#>   score n events obs      risk
#> 1    -2 3      0 0.0 0.1192029
#> 2     0 6      3 0.5 0.5000000
#> 3     2 3      3 1.0 0.8807971
rskslm(x, y, size = 2, cmax = 2, imax = 3, c0 = 0.01, loss = "01")$points
#> (Intercept)           a           b 
#>          -1           0           2 
```
