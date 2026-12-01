# Group-based trajectory model for counts

The finite mixture of Nagin (1999) for counts over time, zero-inflated
Poisson within groups (Lambert 1992; Nielsen et al. 2014): unit `i`
belongs to group `k` with probability `prob[k]`; given `k`, its counts
are independent Poisson with log mean `off + x_t' beta_k` and, when `z`
is given, zero with extra probability `plogis(z_t' gamma_k)`. `zgll()`
evaluates the log-likelihood and the posterior memberships; `zgem()`
fits by a generalised EM from the values given (the log-likelihood never
decreases). One start per call: the model has local maxima, so several
starts are the caller's loop, and the number of groups is the caller's
choice (compare the log-likelihoods with a penalty such as BIC).

## Usage

``` r
zgll(y, x, z = NULL, par, prob, off = NULL)

zgem(y, x, z = NULL, par, prob, off = NULL, maxit = 500, tol = 1e-08)
```

## Arguments

- y:

  Counts: a matrix with one row per unit and one column per period; `NA`
  or a negative value is a missing period.

- x:

  The design of the Poisson part: a matrix with one row per period
  (columns 1, t, t^2, say).

- z:

  `NULL` for a Poisson model, or the design of the zero-inflation part,
  one row per period.

- par:

  The coefficients: a matrix with one row per column of `x` (then of
  `z`) and one column per group.

- prob:

  The group shares: positive numbers summing to 1.

- off:

  `NULL` (the default: log exposure 0), or log exposures with the
  dimensions of `y`.

- maxit:

  The most iterations: a whole number from 1 (default 500).

- tol:

  Stop when an iteration gains at most `tol (1 + |ll|)` (default 1e-8).

## Value

`zgll()`: a list of `ll` and `post` (a matrix of posterior memberships,
one row per unit). `zgem()`: a list of the fitted `par`, `prob`, `post`,
`ll` and `iter` (iterations made).

## Details

With \\\eta\_{it} = o\_{it} + x_t'\beta_k\\, \\\lambda = e^\eta\\ and
\\\rho_t = 1 / (1 + e^{-z_t'\gamma_k})\\ (\\\rho = 0\\ without `z`), a
count has log-probability \$\$\ell(0) = \log(\rho + (1 - \rho)
e^{-\lambda}), \quad \ell(y) = \log(1 - \rho) + y \eta - \lambda - \log
y! \\ (y \> 0),\$\$ and the log-likelihood over units \\i\\ and their
observed periods is \$\$LL = \sum_i \log \sum_k \pi_k \exp\left(\sum_t
\ell_k(y\_{it}) \right),\$\$ \\\pi_k\\ = `prob[k]`; `post` holds \\\pi_k
\exp(\sum_t \ell_k) / \sum_l \pi_l \exp(\sum_t \ell_l)\\. Each EM step
sets \\\pi_k\\ to the mean posterior and raises each group's expected
log-likelihood by up to four damped Newton steps; it stops when the gain
is at most \\tol (1 + \|LL\|)\\. The returned `par` and `prob` are those
of the last M-step and `ll` and `post` are evaluated at them (the E-step
that follows it), so `zgll(y, x, z, f$par, f$prob)` reproduces `f$ll`
and `f$post`; `colMeans(post)` is the share the next M-step would set
and differs from `prob` by no more than the convergence allows
(Dempster, Laird and Rubin 1977, the E- and M-steps). Group membership
is a summary of the data, not a label for a person: a unit's posterior
can be spread over several groups.

**Notation.** Units \\i = 1, \dots, n\\, periods \\t = 1, \dots, T\\,
groups \\k = 1, \dots, K\\; \\y\_{it}\\ the count (missing when `NA` or
negative, then left out of the sum over \\t\\), \\o\_{it}\\ the log
exposure (0 without `off`), \\x_t\\ and \\z_t\\ the design rows of
period \\t\\; the parameters of group \\k\\ are the column \\(\beta_k,
\gamma_k)\\ of `par`.

**Algorithm.** The E-step computes `post` and \\LL\\ with log-sum-exp.
The M-step sets \\\pi_k = n^{-1} \sum_i w\_{ik}\\ and, for each group
with \\\pi_k \> 0\\, makes up to 4 Newton steps on \\Q_k = \sum_i
w\_{ik} \sum_t \ell_k(y\_{it})\\ with the analytic gradient and Hessian,
damped Levenberg-Marquardt style (\\-H + \mu I\\, \\\mu\\ raised tenfold
from \\10^{-8}(1 + \max\|H\_{jj}\|)\\ until a step does not lower
\\Q_k\\), stopping when the largest gradient element is at most
\\10^{-10} (1 + \|Q_k\|)\\. A group whose share falls to 0 keeps
\\10^{-300}\\. The loop ends when an iteration gains at most `tol`
\\(1 + \|LL\|)\\ or after `maxit` iterations; no convergence flag is
returned beyond `iter`. The returned `post` and `ll` are those of the
last E-step, after the last update of `prob`, so `prob` is the mean of
the previous posteriors.

**Assumptions.** Units independent; within a group, counts independent
over periods given the group (no serial dependence beyond the shared
trajectory); the number of groups fixed by the caller. Standard errors
are not computed.

## References

Dempster, A. P., Laird, N. M. and Rubin, D. B. (1977). Maximum
likelihood from incomplete data via the EM algorithm. *Journal of the
Royal Statistical Society, Series B*, 39(1), 1-22.
[doi:10.1111/j.2517-6161.1977.tb01600.x](https://doi.org/10.1111/j.2517-6161.1977.tb01600.x)

Nagin, D. S. (1999). Analyzing developmental trajectories: a
semiparametric, group-based approach. *Psychological Methods*, 4(2),
139-157.
[doi:10.1037/1082-989X.4.2.139](https://doi.org/10.1037/1082-989X.4.2.139)

Nielsen, J. D., Rosenthal, J. S., Sun, Y., Day, D. M., Bevc, I. and
Duchesne, T. (2014). Group-based criminal trajectory analysis using
cross-validation criteria. *Communications in Statistics - Theory and
Methods*, 43(20), 4337-4356.
[doi:10.1080/03610926.2012.719986](https://doi.org/10.1080/03610926.2012.719986)

Lambert, D. (1992). Zero-inflated Poisson regression, with an
application to defects in manufacturing. *Technometrics*, 34(1), 1-14.
[doi:10.2307/1269547](https://doi.org/10.2307/1269547)

## Examples

``` r
set.seed(1)
x <- cbind(1, (1:6 - 3.5) / 2.5)
b <- cbind(c(0.5, -1), c(1.5, 0.5))
y <- t(vapply(rep(1:2, each = 50),
              function(k) rpois(6, exp(x %*% b[, k])), integer(6)))
f <- zgem(y, x, par = b + 0.2, prob = c(0.5, 0.5))
f$par
#>            [,1]     [,2]
#> [1,]  0.4069311 1.530861
#> [2,] -1.1301323 0.481301
```
