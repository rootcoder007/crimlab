# Ornstein-Uhlenbeck (Langevin) fit and simulation of a count series

Treats a daily count series as a noisy mean-reverting intensity,
\$\$dX_t = \theta (\mu - X_t)\\ dt + \sigma\\ dW_t,\$\$ with \\W\\ a
Wiener process. \\\theta\\, \\\mu\\ and \\\sigma\\ come from the
least-squares line \\y\_{t+1} - y_t = a + b y_t\\: \\\theta = -b\\ (at
least \\10^{-6}\\), \\\mu = -a/b\\, and \\\sigma\\ the residual standard
error of that regression, \\\hat\sigma^2 = \sum_t \hat e_t^2 / (n - 3)\\
with \\n\\ the length of `y`: the regression has \\n - 1\\ pairs and
estimates two coefficients, \\a\\ and \\b\\, so its residuals have \\n -
3\\ degrees of freedom (as [`lm()`](https://rdrr.io/r/stats/lm.html)
gives; \\\mu\\ and \\\theta\\ are functions of \\a\\ and \\b\\, not
further parameters of the regression). With three values the fit is
exact and \\\sigma = 0\\. The time step of `y` is taken as 1. The paths
follow the Euler-Maruyama scheme (Kloeden and Platen 1992) \$\$X\_{k+1}
= X_k + \theta (\mu - X_k) \Delta + \sigma \sqrt\Delta\\ Z_k,\$\$
\\\Delta\\ = `dt`, \\Z_k\\ standard normal, from the last value: each
path takes \\m = \max(1, \lfloor \mathrm{days} / \Delta \rfloor)\\ steps
and has \\m + 1\\ points, the first the last value of `y`, the last at
time \\m \Delta\\ (`days` when `dt` divides it). `halflife` is \\\log 2
/ \theta\\, the time for a gap from \\\mu\\ to halve. Draws come from
`seed`, as [`set.seed()`](https://rdrr.io/r/base/Random.html) takes it.
The model is a smooth stand-in for a count: paths can go below 0, and
the quantiles are a spread of plausible levels, not a forecast interval
with a stated coverage.

## Usage

``` r
ousim(y, npath = 100, days = 365, dt = 1, seed = 42)
```

## Arguments

- y:

  The counts, in time order, three at least.

- npath:

  The paths (default 100).

- days:

  The horizon, in the time unit of `y` (default 365).

- dt:

  The step (default 1).

- seed:

  The seed of the random draws (default 42).

## Value

A list of class `ousim`: `theta`, `mu`, `sigma`, `halflife` (\\\log 2 /
\theta\\), `q` (the 5%, 50% and 95% points at the last time, `days`),
`paths` (paths by the \\m + 1\\ times) and `n`.

## Details

Errors: `y` with fewer than three values or not finite; `npath` not a
whole number from 1; `days` outside 0 to \\10^7\\; `dt` not positive;
`npath` times the steps above \\10^8\\.

**Notation.** Values \\y_t\\, \\t = 1, \dots, n\\; \\a\\, \\b\\ the
least-squares line above; \\X\\ a path.

**Algorithm.** Closed-form fit; `npath` Euler-Maruyama paths with normal
draws from R's generator after `set.seed(seed)`; the quantiles of the
path values at the last time.

**Assumptions.** A linear mean reversion with constant noise, the
discretely observed series approximated by its Euler step at unit time;
a stand-in for a count, as said above.

## References

Uhlenbeck, G. E. and Ornstein, L. S. (1930). On the theory of the
Brownian motion. *Physical Review*, 36(5), 823-841.
[doi:10.1103/PhysRev.36.823](https://doi.org/10.1103/PhysRev.36.823)

Kloeden, P. E. and Platen, E. (1992). *Numerical Solution of Stochastic
Differential Equations*. Springer.
[doi:10.1007/978-3-662-12616-5](https://doi.org/10.1007/978-3-662-12616-5)

## See also

Other counts over time:
[`arimfc()`](https://rootcoder007.github.io/crimlab/reference/arimfc.md),
[`catcor()`](https://rootcoder007.github.io/crimlab/reference/catcor.md),
[`fpdens()`](https://rootcoder007.github.io/crimlab/reference/fpdens.md),
[`lvfit()`](https://rootcoder007.github.io/crimlab/reference/lvfit.md),
[`sarfc()`](https://rootcoder007.github.io/crimlab/reference/sarfc.md)

## Examples

``` r
set.seed(1)
y <- rpois(200, 20)
ousim(y, npath = 20, days = 30)$q
#> [1] 12.07615 18.92129 24.61053
```
