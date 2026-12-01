# Maximum-likelihood rates of an observed M/M/1 queue

The arrival and service rates and the traffic intensity of a
single-server exponential queue estimated from one observation period,
with exact intervals from the gamma and F laws.

## Usage

``` r
qmlfit(na, nc, t, tb, level = 0.95)
```

## Arguments

- na:

  The arrivals seen: one whole number from 1.

- nc:

  The service completions seen: one whole number from 1.

- t:

  The length of the observation: one number above 0.

- tb:

  The time the server was busy: a number above 0, not above `t`.

- level:

  The confidence level: one number in (0, 1). Default 0.95.

## Value

A list of class `qmlfit`: `tab`, a data frame with rows `lam`, `mu`,
`rho` and columns `par`, `est`, `lo`, `hi`; and the arguments.

## Setting and notation

A queue watched for a time \\t\\: \\n_a\\ arrivals, \\n_c\\ service
completions, and \\t_b\\ the total time the server was busy.

## Estimator

The likelihood \\\lambda^{n_a} e^{-\lambda t} \mu^{n_c} e^{-\mu t_b}\\
(initial state ignored) gives (Shortle et al. 2018, equation 7.33)
\$\$\hat\lambda = n_a/t,\quad \hat\mu = n_c/t_b,\quad \hat\rho =
\hat\lambda/\hat\mu.\$\$

## Intervals

\\2\lambda t \sim \chi^2\_{2n_a}\\ and \\2\mu t_b \sim \chi^2\_{2n_c}\\,
so \\\lambda \in \[\chi^2\_{2n_a, \alpha/2}, \chi^2\_{2n_a,
1-\alpha/2}\] / (2t)\\, and likewise for \\\mu\\; and
\\(n_c/n_a)\hat\rho/\rho \sim F\_{2n_c, 2n_a}\\, so \$\$\rho_u =
\frac{n_c\hat\rho}{n_a F\_{2n_c,2n_a}(\alpha/2)},\qquad \rho_l =
\frac{n_c\hat\rho}{n_a F\_{2n_c,2n_a}(1-\alpha/2)},\$\$ with \\F(p)\\
the lower \\p\\ quantile and \\\alpha = 1 -\\ `level` (Cox 1965;
Lilliefors 1966).

## Assumptions

Poisson arrivals and exponential service; the intervals are exact when
the stopping rule makes \\n_a\\ and \\n_c\\ fixed and independent (for
example, stop after given counts) and approximate otherwise. The
interval for \\\rho\\ may pass 1: the data do not then rule out an
unstable queue.

## Relation to other software

Reproduces Shortle et al. (2018) Example 7.7 (\\\hat\rho = 3/4\\,
interval (0.52, 1.07)).

## References

Shortle, J. F., Thompson, J. M., Gross, D. and Harris, C. M. (2018).
*Fundamentals of Queueing Theory*, 5th ed. Wiley, Hoboken. ISBN
9781118943526. Section 7.7 (statistical inference in queueing, equation
7.33, Example 7.7).

Clarke, A. B. (1957). Maximum likelihood estimates in a simple queue.
*Annals of Mathematical Statistics* 28(4), 1036-1040.
[doi:10.1214/aoms/1177706808](https://doi.org/10.1214/aoms/1177706808)

Cox, D. R. (1965). Some problems of statistical analysis connected with
congestion. In W. L. Smith and W. E. Wilkinson (eds.), *Proceedings of
the Symposium on Congestion Theory*. University of North Carolina Press,
Chapel Hill.

Lilliefors, H. W. (1966). Some confidence intervals for queues.
*Operations Research*, 14(4), 723-727.
[doi:10.1287/opre.14.4.723](https://doi.org/10.1287/opre.14.4.723)

## Examples

``` r
# Example 7.7: 60 served in 400 hours, server busy 300 hours
qmlfit(na = 60, nc = 60, t = 400, tb = 300)
#> qmlfit: M/M/1 rates from 60 arrivals and 60 completions in 400 (busy 300); 95% intervals
#>  par  est     lo     hi
#>  lam 0.15 0.1145 0.1903
#>   mu 0.20 0.1526 0.2537
#>  rho 0.75 0.5235 1.0745
```
