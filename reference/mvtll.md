# Group-based multivariate trajectories

The group-based trajectory model with several normal indicators per unit
(Nagin 1999; Magrini 2022): given group `k`, the `r` indicators of a
unit at period `t` are multivariate normal with mean `B_k' x_t` and
covariance `S_k`, independently over periods. `mvtll()` evaluates the
log-likelihood and posterior memberships; `mvtem()` fits by EM with
closed-form steps from the values given. A period with any missing
indicator is left out for that unit.

## Usage

``` r
mvtll(y, x, beta, sig, prob)

mvtem(y, x, beta, sig, prob, maxit = 500, tol = 1e-08)
```

## Arguments

- y:

  The indicators: an array of units by periods by indicators; `NA`
  allowed, not infinite values.

- x:

  The design: a matrix with one row per period.

- beta:

  The coefficients: an array of design columns by indicators by groups.

- sig:

  The covariances: an array of indicators by indicators by groups, each
  positive definite.

- prob:

  The group shares: positive numbers summing to 1.

- maxit:

  The most iterations: a whole number from 1 (default 500).

- tol:

  Stop when an iteration gains at most `tol (1 + |ll|)` (default 1e-8).

## Value

`mvtll()`: a list of `ll` and `post`. `mvtem()`: a list of the fitted
`beta`, `sig`, `prob`, `post`, `ll` and `iter`.

## Details

The log-likelihood is \$\$LL = \sum_i \log \sum_k \pi_k \prod_t
\phi_r(y\_{it}; B_k' x_t, S_k),\$\$ \\\phi_r\\ the \\r\\-variate normal
density and the product over the unit's complete periods. The M-step
sets \\\pi_k\\ to the mean posterior \\w\_{ik}\\, \\B_k\\ by least
squares with weights \\w\_{ik}\\ (one fit for all indicators, as the
design is shared) and \\S_k\\ to the \\w\_{ik}\\-weighted mean of the
residual cross products; the stopping rule is that of
[`zgem()`](https://rootcoder007.github.io/crimlab/reference/zgll.md).

**Notation.** Units \\i\\, periods \\t\\, indicators \\1, \dots, r\\,
groups \\k\\; \\y\_{it} \in \mathbb{R}^r\\; \\T_i\\ the complete periods
of unit \\i\\; \\w\_{ik}\\ the posterior memberships.

**Algorithm.** One EM iteration is the E-step (log-sum-exp over groups,
each density by a Cholesky factor of \\S_k\\) and the closed-form M-step
\$\$\hat B_k = \Big(\sum_i w\_{ik} \sum\_{t \in T_i} x_t x_t^\top
\Big)^{-1} \sum_i w\_{ik} \sum\_{t \in T_i} x_t y\_{it}^\top, \quad \hat
S_k = \frac{\sum_i w\_{ik} \sum\_{t \in T_i} e\_{it}
e\_{it}^\top}{\sum_i w\_{ik} \|T_i\|},\$\$ \\e\_{it} = y\_{it} - \hat
B_k^\top x_t\\ (the new coefficients). The loop stops as in
[`zgem()`](https://rootcoder007.github.io/crimlab/reference/zgll.md);
`iter` counts the iterations.

**Assumptions.** Indicators of a period multivariate normal given the
group, periods independent given the group, periods with a missing
indicator missing at random. No standard errors are computed.

Errors: a covariance that is not positive definite, a weighted design
that is singular, a residual variance that is zero to rounding.

## References

Magrini, A. (2022). Assessment of agricultural sustainability in
European Union countries: a group-based multivariate trajectory
approach. *AStA Advances in Statistical Analysis*, 106(4), 673-703.
[doi:10.1007/s10182-022-00437-9](https://doi.org/10.1007/s10182-022-00437-9)

## Examples

``` r
set.seed(1)
x <- cbind(1, 1:5)
y <- array(rnorm(40 * 5 * 2), c(40, 5, 2))
y[1:20, , 1] <- y[1:20, , 1] + 3
b <- array(c(0, 0, 0, 0, 3, 0, 0, 0), c(2, 2, 2))
s <- array(diag(2), c(2, 2, 2))
mvtem(y, x, b, s, prob = c(0.5, 0.5))$prob
#> [1] 0.5000024 0.4999976
```
