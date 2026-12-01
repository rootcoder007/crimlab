# Multivariate Hawkes process: types that excite each other

Asks whether events of one kind raise the rate of events of another kind
soon after (retaliation between gangs, one crime type leading to
another). Fits a multivariate Hawkes process with exponential kernels to
event times of several types (offence types, gangs, areas):
\$\$\lambda_c(t) = \mu_c + \beta \sum_l A\_{cl} \sum\_{t_j \< t, \\
\mathrm{type}\_j = l} e^{-\beta (t - t_j)},\$\$ with \\\mu_c\\ the
background rate of type \\c\\, \\\beta\\ the decay rate shared by all
pairs, and \\A\_{cl}\\ the expected number of events of type \\c\\
triggered by one event of type \\l\\. The log-likelihood over `[0, hor]`
is \$\$\ell = \sum_i \log \lambda\_{c_i}(t_i) - \mathrm{hor} \sum_c
\mu_c - \sum_j \sum_c A\_{c\\l_j} \big(1 - e^{-\beta (\mathrm{hor} -
t_j)}\big),\$\$ with \\c_i\\ and \\l_j\\ the types of events \\i\\ and
\\j\\. The rates, the matrix and the shared decay `beta` (or a given
one) are fitted by maximum likelihood with the analytic gradient
(Ozaki's recursion, O(n k)) by BFGS over their logarithms, from \\\mu_c
= n_c / (2\\ \mathrm{hor})\\ (\\n_c\\ the events of type \\c\\), every
\\A\_{cl} = 0.1\\ and \\\beta = n / \mathrm{hor}\\, or from `start`.
Standard errors come from the numerical Hessian. `aic` is \\-2\ell +
2q\\, with \\q = k + k^2\\ parameters plus one when `beta` is estimated.
The process is stationary when the spectral radius `rad` of \\A\\ (its
largest eigenvalue, found by power iteration) is below 1; with one type
it is the exponential process of
[`hwkfit()`](https://rootcoder007.github.io/crimlab/reference/hwkfit.md)
with `eta` \\= A\\. Events at one instant do not excite each other.

## Usage

``` r
mvhwk(times, type, hor, beta = NULL, start = NULL, maxit = 500)
```

## Arguments

- times:

  Event times: numbers sorted in `[0, hor]`, at least 10.

- type:

  The type of each event: labels, at most 10 types.

- hor:

  The end of the window: one positive number.

- beta:

  `NULL` to estimate the decay, or a given one: one positive number.

- start:

  `NULL` or the starting parameters in the order of `par` (positive).

- maxit:

  The most BFGS steps: one whole number from 1. Default 500.

## Value

An object of class `mvhwk`, a list: `par`, `se` and `cov` (named
`mu.<type>`, `a.<to>.<from>`, `beta`); `mu`, the rates; `a`, the matrix
(rows the triggered type, columns the triggering type); `beta`; `rad`;
`loglik`, `aic`; `conv`, `iter`; `n` and `hor`.

## Details

An entry of \\A\\ is a pattern in the timing of recorded events: it does
not show that events of one type cause those of another, and a shared
trend or season (both types rising in summer) can show up as mutual
excitation.

Errors: fewer than 10 times, times not sorted or outside `[0, hor]`,
more than 10 types, a `beta` not above 0, a `start` with a value not
above 0.

## Setting and notation

Events \\i\\ at times \\t_i\\ of types \\c_i \in \\1, \dots, k\\\\;
\\\mu_c\\, \\A = (A\_{cl})\\, \\\beta\\, \\n_c\\ as above; `rad` the
spectral radius of \\A\\.

## Assumptions

A multivariate Hawkes process with exponential kernels of one shared
decay and constant backgrounds, on the window, started empty;
stationarity needs `rad` below 1. Standard errors are large-sample.

## References

Hawkes, A. G. (1971). Spectra of some self-exciting and mutually
exciting point processes. *Biometrika*, 58(1), 83-90.
[doi:10.1093/biomet/58.1.83](https://doi.org/10.1093/biomet/58.1.83)

Linderman, S. W. and Adams, R. P. (2014). Discovering latent network
structure in point process data. *Proceedings of the 31st International
Conference on Machine Learning*, 32(2), 1413-1421.
<https://proceedings.mlr.press/v32/linderman14.html>

## Examples

``` r
a <- hwksim(c(log(0.3), 0.3, 1), 400, seed = 1)
b <- hwksim(c(log(0.2), 0.4, 1), 400, seed = 2)
d <- rbind(data.frame(t = a$t, type = "a"), data.frame(t = b$t, type = "b"))
d <- d[order(d$t), ]
mvhwk(d$t, d$type, 400)
#> mvhwk: 302 events of 2 types; beta 0.9417787, spectral radius 0.2974369
#> background rates:
#>         a         b 
#> 0.3202407 0.2003798 
#> excitation (row: triggered, column: triggering):
#>              a          b
#> a 2.794820e-01 0.06558192
#> b 5.088176e-09 0.29743689
```
