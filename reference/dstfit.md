# Fit and rank candidate distributions

Fits candidate distributions to one numeric variable by maximum
likelihood, ranks them by AIC, and reports for each the BIC, a
Kolmogorov-Smirnov distance, an Anderson-Darling statistic and
percentile bootstrap intervals for its parameters. A Hill estimate of
the tail index is added for positive data. Use it to choose the model of
a count of offences, a sentence length or a time to reoffending before
modelling it.

## Usage

``` r
dstfit(x, fams = NULL, nboot = 200L, conflvl = 0.95, seed = 1L, k = NULL)

# S3 method for class 'dstfit'
print(x, ...)
```

## Arguments

- x:

  Numeric vector, the variable.

- fams:

  Character vector of families (see Details), or `NULL` for every family
  the data allow.

- nboot:

  Whole number from 0 to 100,000, default 200: bootstrap resamples (0
  for none).

- conflvl:

  Number in (0, 1), default 0.95: the bootstrap and Hill interval level.

- seed:

  Whole number, default 1: the seed of the bootstrap.

- k:

  Whole number from 2 to \\n - 1\\ or `NULL`: the upper order statistics
  of the Hill estimate. `NULL`, the default, takes \\\lfloor\sqrt
  n\rfloor\\.

- ...:

  Not used here.

## Value

A list of class `c("dstfit", "list")`:

- `table`:

  data frame, one row per family ranked by AIC: `rank`, `family`,
  `npar`, `loglik`, `aic`, `bic`, `ks`, `ad`, `converged` and `params`
  (the estimates as text).

- `fits`:

  named list of the estimates (named numeric vectors) of the converged
  fits.

- `boot`:

  data frame: `family`, `param`, `estimate`, `lower`, `upper` (`NA`
  without a bootstrap).

- `hill`:

  list: `k`, `alpha`, `lower`, `upper`, or `NULL` for data that are not
  all positive or fewer than ten values.

- `x`, `nmiss`, `discrete`, `conflvl`:

  the data used (sorted), the count dropped, whether the data are
  counts, and the level.

## Details

The families and their parameters: `normal` (`mean`, `sd`), `lognormal`
(`meanlog`, `sdlog`), `exponential` (`rate`), `gamma` (`shape`, `rate`),
`weibull` (`shape`, `scale`), `t` (`location`, `scale`, `df`: a
location-scale Student t), `pareto` (`xmin`, `alpha`, with `xmin` the
smallest value, its maximum likelihood estimate), `beta` (`shape1`,
`shape2`) for proportions, and for counts `poisson` (`lambda`), `negbin`
(`size`, `mu`), `zip` (`pi`, `lambda`) and `zinb` (`pi`, `size`, `mu`),
the zero-inflated forms with `pi` the share of structural zeros. The
normal, lognormal, exponential, Pareto and Poisson estimates are closed
form; the negative binomial searches its size alone (its mu estimate is
the mean) by Brent's method on the log scale over (-10, 15), as
[`optimize()`](https://rdrr.io/r/stats/optimize.html); the rest are
maximised on a log or logit scale by the Nelder-Mead simplex (at most
4000 evaluations, relative tolerance 1e-12) and then BFGS (at most 500
iterations, relative tolerance 1e-14, central-difference gradients), the
algorithms of [`optim()`](https://rdrr.io/r/stats/optim.html), in the
compiled core. For counts whose variance is at most their mean the
negative binomial likelihood rises with the size without bound (the
Poisson limit), so the maximum likelihood size is infinite and the size
reported is a large finite number near the upper end of the search,
\\e^{15}\\ (about 3.3e6).

With `fams = NULL` every family the data allow is fitted: for whole
numbers of 0 or more the count families (`zip` and `zinb` only when a
value is 0); otherwise the positive families for values above 0
(`exponential` for values of 0 or more) and `beta` for values strictly
between 0 and 1; and `normal` and `t` always. A family named in `fams`
that the data do not allow is refused. A fit that fails (the optimiser
stops at a non-finite likelihood) is a row with `converged = FALSE` and
no statistics.

AIC is \\2p - 2\ell\\ and BIC \\p \log n - 2\ell\\, \\p\\ the parameters
and \\\ell\\ the maximised log-likelihood; the smaller, the better the
trade of fit against parameters. With \\u_i = \hat F(x\_{(i)})\\ the
fitted distribution function at the sorted values, \$\$KS = \max_i
\max\Big(\frac{i}{n} - u_i, \\ u_i - \frac{i - 1}{n}\Big), \qquad AD =
-n - \frac{1}{n} \sum\_{i=1}^{n} (2i - 1)\big\[\log u_i + \log(1 -
u\_{n+1-i})\big\];\$\$ for the count families `ks` is the largest
\\\|F_n(k) - \hat F(k)\|\\ over the whole numbers \\k\\ and `ad` is
`NA`. The Kolmogorov-Smirnov and Anderson-Darling statistics use the
fitted parameters, so their usual null distributions do not apply; they
rank fits, they are not tests. The bootstrap resamples the data `nboot`
times and refits; the interval is the percentile interval at `conflvl`.
The Hill estimator uses the `k` largest values (default \\\lfloor\sqrt
n\rfloor\\): \$\$\hat\alpha = \frac{k}{\sum\_{i=1}^{k} \log(x\_{(n-i+1)}
/ x\_{(n-k)})},\$\$ with the asymptotic interval \\\hat\alpha (1 \pm z /
\sqrt k)\\. A smaller \\\hat\alpha\\ is a heavier tail: below 2 the
variance is infinite and means of samples are unstable.

Missing values are dropped and counted (`nmiss`). Errors: `x` not
numeric, an infinite value, fewer than five values, all values equal, an
unknown family or one the data do not allow. The bootstrap is drawn from
R's generator seeded with `seed` for this call only; the session's
random stream is left as it was.

## Setting and notation

Values \\x_1, \dots, x_n\\ (the non-missing ones), taken as independent
draws from one distribution; a family \\F(\cdot; \vartheta)\\ with \\p\\
parameters, \\\hat\vartheta\\ its maximum likelihood estimate, \\\ell\\
the maximised log-likelihood, \\x\_{(i)}\\ the order statistics, \\F_n\\
the empirical distribution function, \\B\\ = `nboot` resamples.

## Assumptions

The values are independent and identically distributed; AIC and BIC
compare the families as approximations, and the best by AIC need not be
adequate (look at `ks` and `ad`, and at the data). The Hill estimator
assumes a Pareto-type tail above the \\k\\-th largest value; its
interval is asymptotic and its value moves with \\k\\. The percentile
bootstrap intervals are rough for \\B\\ below about 1000 and for
parameters near a boundary.

## References

Hill, B. M. (1975). A simple general approach to inference about the
tail of a distribution. *The Annals of Statistics*, 3(5), 1163-1174.
[doi:10.1214/aos/1176343247](https://doi.org/10.1214/aos/1176343247)

Anderson, T. W. and Darling, D. A. (1954). A test of goodness of fit.
*Journal of the American Statistical Association*, 49(268), 765-769.
[doi:10.1080/01621459.1954.10501232](https://doi.org/10.1080/01621459.1954.10501232)

Nelder, J. A. and Mead, R. (1965). A simplex method for function
minimization. *The Computer Journal*, 7(4), 308-313.
[doi:10.1093/comjnl/7.4.308](https://doi.org/10.1093/comjnl/7.4.308)

Akaike, H. (1974). A new look at the statistical model identification.
*IEEE Transactions on Automatic Control*, 19(6), 716-723.
[doi:10.1109/TAC.1974.1100705](https://doi.org/10.1109/TAC.1974.1100705)

## See also

[`profcols`](https://rootcoder007.github.io/crimlab/reference/profcols.md)
for the column's summaries.

## Examples

``` r
set.seed(1)
x <- stats::rgamma(300, shape = 2, rate = 0.5) # simulated
f <- dstfit(x, nboot = 20)
f
#> Distributions fitted by maximum likelihood: 300 values
#>  rank      family npar loglik  aic  bic      ks      ad
#>     1     weibull    2 -673.5 1351 1359 0.02543  0.1965
#>     2       gamma    2 -674.3 1353 1360 0.03906  0.5089
#>     3   lognormal    2 -691.7 1387 1395 0.07364  3.4610
#>     4 exponential    1 -709.4 1421 1424 0.14763 13.0561
#>     5           t    3 -711.2 1428 1440 0.08261  3.4834
#>     6      normal    2 -717.2 1438 1446 0.09560  4.6589
#>     7      pareto    2 -945.7 1895 1903 0.36066 73.1955
#>                                       params
#>                 shape = 1.523, scale = 4.349
#>                shape = 2.0060, rate = 0.5125
#>               meanlog = 1.095, sdlog = 0.812
#>                                rate = 0.2555
#>  location = 3.686, scale = 2.283, df = 8.140
#>                     mean = 3.914, sd = 2.642
#>                xmin = 0.1680, alpha = 0.3474
#> Hill tail index (k = 17): 5.66 (2.97 to 8.35)
f$fits$gamma
#>     shape      rate 
#> 2.0061190 0.5125443 

# simulated counts with extra zeros
n <- ifelse(stats::runif(300) < 0.3, 0, stats::rpois(300, 4))
dstfit(n, nboot = 0)$table[, c("family", "aic")]
#>    family      aic
#> 1     zip 1183.895
#> 2    zinb 1185.895
#> 3  negbin 1280.316
#> 4  normal 1382.649
#> 5       t 1384.649
#> 6 poisson 1448.838

# a family the data do not allow
try(dstfit(c(-1, 2, 3, 4, 5), fams = "gamma"))
#> Error : dstfit: `gamma` needs every value above 0.
```
