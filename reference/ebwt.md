# Entropy balancing weights

Weights for the control units that make their weighted means (and, with
`mom`, their second and third moments) of the covariates `x` exactly
equal to those of the treated, as close as possible to base weights `q`
(uniform by default) in the Kullback-Leibler sense: a reweighting of a
comparison group (non-arrested, untreated beats, other courts) to look
like the treated group, with balance holding by construction rather than
by checking a propensity model. With `y`, the effect on the treated, the
treated mean less the weighted control mean.
[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
(`est = "ebal"`) gives the same estimate with first moments and a
bootstrap standard error; this function gives the weights themselves,
higher moments, base weights and the balance table, for use in any
weighted analysis.

## Usage

``` r
ebwt(d, x, mom = 1, q = NULL, y = NULL, tol = 1e-08, maxit = 200)
```

## Arguments

- d:

  The treatment: 0 and 1 (or `FALSE` and `TRUE`).

- x:

  The covariates: a numeric matrix, data frame or vector, one row per
  unit.

- mom:

  The moments balanced: 1 (means, the default), 2 (and the squares) or 3
  (and the cubes).

- q:

  `NULL` (uniform), or base weights: positive numbers, one per unit
  (those of the treated are not used).

- y:

  `NULL`, or the outcome, one per unit, for the effect on the treated.
  With `NULL`, the default, `att` is `NA`.

- tol:

  The largest imbalance allowed, in standard deviations. Default `1e-8`.

- maxit:

  The most Newton steps, for `ebwt()`. Default `200`.

## Value

An object of class `ebwt`, a list: `w` (one per unit); `lam`, the
multipliers named by balance function; `bal`, a data frame (`var`, `m1`
the treated mean, `m0` the control mean, `m0w` the weighted control
mean); `att` (`NA` without `y`); `iter`, the steps taken; `maxg`, the
final largest imbalance (standardised).

## Notation and problem

Treated units \\T\\ (\\n_1\\ of them, `d = 1`) and controls \\C\\
(`d = 0`); \\c(x_i) \in R^K\\ the balance functions: the columns of `x`,
with their squares for `mom = 2` and also their cubes for `mom = 3`; \\m
= n_1^{-1} \sum\_{i \in T} c(x_i)\\ the treated moments; \\q_i \> 0\\
the base weights of the controls, normalised to sum to 1. The weights
solve \$\$\min\_{w} \sum\_{i \in C} w_i \log\frac{w_i}{q_i} \quad
\text{subject to} \quad \sum\_{i \in C} w_i c(x_i) = m, \quad \sum\_{i
\in C} w_i = 1, \quad w_i \ge 0,\$\$ whose solution is \\w_i = q_i
\exp(\lambda^\top (c(x_i) - m)) / \sum\_{j \in C} q_j \exp(\lambda^\top
(c(x_j) - m))\\ with \\\lambda\\ minimising the convex dual \\L(\lambda)
= \log \sum\_{i \in C} q_i \exp(\lambda^\top (c(x_i) - m))\\
(Hainmueller 2012, eq. 3-5).

## Algorithm

Each balance function is centred at \\m_k\\ and divided by its standard
deviation \\s_k\\ over all units (a constant column is refused).
Newton's method from \\\lambda = 0\\: the gradient \\g = \sum_C w_i
G_i\\ is the imbalance of the standardised moments, the Hessian \\H =
\sum_C w_i G_i G_i^\top - g g^\top\\, the step \\\Delta = -H^{-1} g\\
(Cholesky; a singular \\H\\ names the balance function collinear with
those before it), halved until \\L(\lambda + t\Delta) \le L(\lambda) +
10^{-4} t g^\top \Delta\\ (at most 60 halvings), the log-sum-exp formed
about its largest term. It stops when \\\max_k \|g_k\| \<\\ `tol` (the
imbalance in standard deviations); after `maxit` steps without that, the
treated moments lie outside (or on the edge of) what weights on the
controls can reach, and the data are refused. Each step costs \\O(n_0
K^2)\\. `lam` is reported on the scale of the original balance
functions, \\\lambda_k / s_k\\. The iteration is compiled in the C++
core: R and the command line run the same code.

## Effect on the treated

With `y`, \\\widehat{ATT} = n_1^{-1} \sum_T y_i - \sum_C w_i y_i\\. It
is consistent for the ATT under unconfoundedness and overlap when the
control outcome is linear in the balance functions or the propensity is
logistic in them (Zhao and Percival 2017, double robustness). No
standard error is given here: use
[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
for a bootstrap one, or the weights in a weighted regression.

## Output weights

`w` has one value per unit: 1 for each treated unit and \\n_1 w_i\\ for
each control, so that the control weights sum to \\n_1\\ (the convention
of the 'ebal' package). Missing values are refused.

Errors: `d` not 0 and 1 with both arms; `x` not a finite numeric matrix
with one row per unit; a constant or collinear balance function; `mom`
not 1, 2 or 3; `q` not positive, one per unit; `y` not finite numbers
one per unit; `tol` not positive; `maxit` not a whole number from 1; the
treated moments out of reach.

## References

Hainmueller, J. (2012). Entropy balancing for causal effects: a
multivariate reweighting method to produce balanced samples in
observational studies. *Political Analysis*, 20(1), 25-46.
[doi:10.1093/pan/mpr025](https://doi.org/10.1093/pan/mpr025)

Zhao, Q. and Percival, D. (2017). Entropy balancing is doubly robust.
*Journal of Causal Inference*, 5(1), 20160010.
[doi:10.1515/jci-2016-0010](https://doi.org/10.1515/jci-2016-0010)

Zubizarreta, J. R., Stuart, E. A., Small, D. S. and Rosenbaum, P. R.
(eds.) (2023). *Handbook of Matching and Weighting Adjustments for
Causal Inference*. Chapman and Hall/CRC. Chapter 16, Balancing weights
for causal inference, pp. 293 ff. ISBN 978-0-367-60952-8.

## See also

[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
for the effect with a standard error,
[`smdbal()`](https://rootcoder007.github.io/crimlab/reference/smdbal.md)
for balance with the weights (`smdbal(x, d, w = e$w)`),
[`gform()`](https://rootcoder007.github.io/crimlab/reference/gform.md).

## Examples

``` r
set.seed(1)
x <- cbind(age = rnorm(300, 30, 8), prior = rpois(300, 2))
d <- rbinom(300, 1, plogis(-1 + 0.05 * (x[, 1] - 30) + 0.3 * x[, 2]))
y <- 2 * d + 0.1 * x[, 1] + x[, 2] + rnorm(300)
e <- ebwt(d, x, mom = 2, y = y)
e$bal
#>       var          m1         m0         m0w
#> 1     age   32.016324  28.968098   32.016324
#> 2   prior    2.335938   1.755814    2.335938
#> 3   age^2 1080.430766 897.293277 1080.430766
#> 4 prior^2    7.929688   4.674419    7.929688
e$att
#> [1] 2.276263
try(ebwt(d, cbind(x, again = x[, 1])))
#> Error : ebwt: the column `again` is collinear with those before it.
```
