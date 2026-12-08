# Quantile regression

The conditional quantiles of an outcome (sentence length, bail amount,
days to disposition, loss) as linear functions of covariates (Koenker
and Bassett 1978), for one or several quantiles, solved exactly as a
linear programme. Where least squares describes the mean, the
coefficients at \\\tau = 0.5\\ describe the median and those at 0.9 the
top of the distribution, so that a disparity that differs between
typical and long sentences shows (Britt 2009). Reported are the
coefficients at each `tau` with standard errors by the bootstrap (rows
or clusters) or by the iid or sandwich formulas, Wald tests that the
slopes are equal across `tau`, the goodness of fit \\R^1\\, and a
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
coefficient against `tau`.

## Usage

``` r
qntreg(
  y,
  x,
  tau = c(0.25, 0.5, 0.75),
  se = c("boot", "iid", "nid"),
  nboot = 200,
  clus = NULL,
  w = NULL,
  seed = NULL,
  level = 0.95
)

# S3 method for class 'qntreg'
print(x, ...)

# S3 method for class 'qntreg'
plot(x, ..., term = NULL, main = NULL, col = NULL, pal = NULL)
```

## Arguments

- y:

  The outcome: numbers, one per row.

- x:

  The covariates: a data frame (numbers and logicals as they are,
  factors and text as indicators of each level but the first) or a
  numeric matrix, one row per outcome; an intercept is added.

- tau:

  The quantiles: distinct numbers strictly between 0 and 1 (reported in
  increasing order). Default `c(0.25, 0.5, 0.75)`.

- se:

  `"boot"` (the default), `"iid"` or `"nid"`: how the standard errors
  are found.

- nboot:

  The bootstrap samples, for `se = "boot"`. Default 200.

- clus:

  `NULL`, or the cluster of each row, for the cluster bootstrap
  (`se = "boot"` only).

- w:

  `NULL` or a case weight from 0 for each row.

- seed:

  The seed of the bootstrap, a whole number from 0 below \\2^{53}\\;
  `NULL` draws one from R's generator.

- level:

  The confidence level of each interval. Default 0.95.

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html); passed to
  the plot by [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- term:

  The term to draw; `NULL` for the first covariate's.

- main:

  The title, or `NULL` for the default.

- col, pal:

  Two colours (the quantile coefficients, the least-squares line), or a
  palette of the package to take them from.

## Value

An object of class `qntreg`, a list: `coef`, one row per `tau` and term
(`tau`, `term`, `est`, `se`, `z`, `p`, `lo`, `hi`); `fit`, one row per
`tau` (`tau`, `obj`, `obj0`, `r1`, `iter` the simplex steps, `uniq`);
`eq`, `NULL` for one `tau`, else the tests of equal coefficients across
`tau` (`term`, `stat`, `df`, `p`); `ols`, the least-squares
coefficients; `vcov`, the joint covariance, named `tau:term`; `n`, the
rows used; `se`; `nboot`, the bootstrap samples used (`NA` otherwise);
`seed` (`NA` otherwise); `ncl`, the clusters (`NA` without `clus`);
`level`; `notes`.

## Details

It does not handle censored outcomes (a sentence capped at a maximum),
gives no rank-inversion intervals, and does not prevent the fitted
quantiles of different `tau` from crossing.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns,
invisibly, the rows drawn: `tau`, `est`, `lo`, `hi` and `ols`.

## Setting and notation

Rows \\i = 1, \dots, n\\ with outcome \\y_i\\, the row \\x_i \in
\mathbb{R}^p\\ of the design \\X\\ (a 1, then the covariates; a factor
contributes an indicator of each level but the first) and a fixed case
weight \\w_i \ge 0\\ (1 without `w`). For \\0 \< \tau \< 1\\ the
estimand is the coefficient vector of the conditional quantile, assumed
linear, \$\$Q\_\tau(y \mid x) = \inf\\q : P(y \le q \mid x) \ge \tau\\ =
x^\top\beta(\tau).\$\$ \\\beta_j(\tau)\\ is the change of the
\\\tau\\-quantile of \\y\\ per unit of covariate \\j\\, the others
fixed; under a pure location shift it is the same at every \\\tau\\.

## Estimator

\$\$\begin{aligned} & \hat\beta(\tau) \in \arg\min\_{b} \sum\_{i =
1}^{n} w_i\\ \rho\_\tau(y_i - x_i^\top b), \\ \rho\_\tau(e) &=
e\\\\\tau - 1(e \< 0)\\ \end{aligned}\$\$ (`obj` is the minimum). As \\w
\rho\_\tau(e) = \rho\_\tau(w e)\\, this is the unweighted problem on the
rows \\\tilde y_i = w_i y_i\\, \\\tilde x_i = w_i x_i\\, written \\y\\,
\\X\\ below. It is a linear programme whose dual is \\\max_a y^\top a\\
subject to \\X^\top a = (1 - \tau) X^\top 1\\, \\a \in \[0, 1\]^n\\. A
minimum is attained at a vertex \\b = X_h^{-1} y_h\\, the fit through a
set \\h\\ of \\p\\ rows, and a vertex with residuals \\r = y - Xb\\ is a
minimum if and only if, with \\a_i = 1\\ where \\r_i \> 0\\ and \\a_i =
0\\ where \\r_i \< 0\\ (for a row off \\h\\ with \\r_i = 0\\, some
choice of 0 or 1), \$\$a_h = X_h^{-\top}\Big\\(1 - \tau) X^\top 1 -
\sum\_{i \notin h} a_i x_i\Big\\ \in \[0, 1\]^p.\$\$ The fit returned
satisfies this certificate (to \\10^{-10}\\), so it is an exact minimum
and does not rest on a tolerance of convergence. On data in general
position the minimum is unique and is the one any exact method gives. It
may not be unique when a component of \\a_h\\ is at 0 or 1 (as for the
median of an even number of rows): `uniq` is then `FALSE`, `obj` is
still the minimum, the vertex reported is the one the algorithm below
reaches, and another order of the rows may give another minimiser.

## Algorithm

A simplex method on the vertices, started from the first \\p\\ linearly
independent rows in the order of the pivoted QR decomposition of
\\X^\top\\ (for the second and later `tau`, from the vertex of the `tau`
before). At a vertex that fails the certificate, the row \\l\\ of \\h\\
whose \\a_l\\ lies furthest outside \\\[0, 1\]\\ leaves; \\b\\ moves
along the edge on which the other rows of \\h\\ still fit, in the
direction that lowers the objective (its slope there is \\1 - a_l\\ when
\\a_l \> 1\\ and \\a_l\\ when \\a_l \< 0\\), past every row whose
residual changes sign while the slope, which rises by \\\|x_i^\top d\|\\
at each such row (\\d\\ the direction), is still negative; the row where
it turns non-negative enters \\h\\. This is the weighted-median line
search of Barrodale and Roberts (1973), here in the form of a dual
simplex step with bound flipping. A residual within \\10^{-10} \max(1,
\max_i \|y_i\|)\\ of 0 is taken as 0; after a step of length 0 (possible
only with ties) the lowest-numbered row outside \\\[0, 1\]\\ leaves and
ties between entering rows go to the lowest row, against cycling. A step
costs \\O(np + n \log n + p^3)\\; the number of steps (`iter`) grows
slowly with \\n\\, so tens of thousands of rows are practical. Should
the steps not end within \\50n + 1000\\ (not seen), an error is raised:
no uncertified fit is returned.

## Variance and intervals

`se` chooses the covariance \\\hat V\\ of the stacked coefficients
\\(\hat\beta(\tau_1), \dots, \hat\beta(\tau_m))\\ (`vcov`); `z` \\=
\hat\beta / se\\, `p` \\= 2\Phi(-\|z\|)\\ and the interval \\\hat\beta
\pm z\_{(1 + c)/2}\\ se\\ at `level` \\c\\ are asymptotic normal.

`"boot"`: the pairs bootstrap. For \\r = 1, \dots, B\\ (`nboot`), \\n\\
rows \\(y_i, x_i, w_i)\\ are drawn with replacement, row \\\lfloor n u
\rfloor + 1\\ for the uniforms \\u\\ of
[`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)
from `seed` in order, and every `tau` is refitted; \\\hat V\\ is the
sample covariance (divisor \\B - 1\\) of the \\B\\ stacked replicates.
With `clus`, the \\G\\ clusters are drawn instead, \\G\\ of them with
replacement, each with all its rows (the cluster bootstrap), which keeps
the dependence within a judge or a court. A sample whose design is not
of full rank (a rare level absent) is left out and counted in `notes`.

`"iid"`: errors \\y_i - x_i^\top\beta(\tau)\\ with one distribution
whatever \\x\\ (Koenker and Bassett 1978), \$\$\begin{aligned} \hat
V(\tau) &= \tau(1 - \tau)\\ \hat s(\tau)^2\\ (X^\top X)^{-1}, \\ \hat
s(\tau) &= \frac{\hat Q(\tau + h) - \hat Q(\tau - h)}{2h},
\end{aligned}\$\$ \\\hat s\\ the difference-quotient estimate (Siddiqui
1960) of the sparsity \\s(\tau) = 1 / f(F^{-1}(\tau))\\, with \\\hat Q\\
the sample quantile (type 7 of
[`stats::quantile()`](https://rdrr.io/r/stats/quantile.html)) of the
residuals \\\|r_i\| \ge \sqrt{\epsilon}\\ (\\\epsilon\\ the machine
precision: the \\p\\ or more residuals that are 0 at the fit are set
aside).

`"nid"`: errors whose density at the quantile varies with \\x\\, the
sandwich (Hendricks and Koenker 1992; Koenker 2005) \$\$\begin{aligned}
\hat V(\tau) &= \tau(1 - \tau)\\ H^{-1} X^\top X H^{-1}, \\ H &= \sum_i
\hat f_i\\ x_i x_i^\top, \\ \hat f_i &= \max\Big\[0,
\frac{2h}{x_i^\top\\\hat\beta(\tau + h) - \hat\beta(\tau - h)\\ -
\sqrt{\epsilon}}\Big\], \end{aligned}\$\$ from two further fits at
\\\tau \pm h\\.

In both, \\h\\ is the bandwidth of Hall and Sheather (1988) at \\\alpha
= 0.05\\, \$\$h = n^{-1/3}\\ z\_{0.975}^{2/3} \left\[\frac{1.5\\
\phi(\Phi^{-1}(\tau))^2}{2\\ \Phi^{-1}(\tau)^2 + 1}\right\]^{1/3},\$\$
halved until \\0 \< \tau - h\\ and \\\tau + h \< 1\\; with weights the
formulas are applied to the rows multiplied by their weights (\\y\\,
\\X\\, \\r\\ as redefined above). The covariance between two quantiles
is \$\$\widehat{Cov}\\\hat\beta(\tau_1), \hat\beta(\tau_2)\\ =
\\\min(\tau_1, \tau_2) - \tau_1\tau_2\\\\ H_1^{-1} X^\top X
H_2^{-1},\$\$ with \\H^{-1} = \hat s(\tau) (X^\top X)^{-1}\\ for `"iid"`
(Koenker and Bassett 1978 for iid errors; Koenker 2005 for the general
form). When \\\hat s\\ or \\H\\ cannot be formed (an exact fit; \\H\\
not positive definite) the standard errors at that `tau` are `NA`, with
a note.

## Tests and fit statistics

With several `tau`, `eq` tests for each column \\j \ge 2\\ of the design
\\H_0: \beta_j(\tau_1) = \dots = \beta_j(\tau_m)\\ (the covariate shifts
the location only), and in the row `(all)` the same for every \\j \ge
2\\ jointly, by the Wald statistic \$\$W = (R\hat\beta)^\top (R \hat V
R^\top)^{-1} (R\hat\beta),\$\$ \\R\\ taking the differences between
successive `tau`, referred to \\\chi^2\\ on the rows of \\R\\ (\\m -
1\\, or \\(m - 1)(p - 1)\\; asymptotic). `fit` has, for each `tau`,
`obj`, the minimum `obj0` with an intercept only, and the goodness of
fit of Koenker and Machado (1999), \$\$R^1(\tau) = 1 - \frac{\min_b
\sum_i w_i \rho\_\tau(y_i - x_i^\top b)}{\min_q \sum_i w_i
\rho\_\tau(y_i - q)}:\$\$ the share of the weighted check loss at `tau`
that the covariates remove, a local measure not comparable with least
squares' \\R^2\\ (`NA` when `obj0` is 0). `ols` holds the (weighted)
least-squares coefficients, which
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws as a
dashed line beside the coefficient of one term against `tau` with its
intervals.

## Assumptions

The conditional quantile is linear in \\x\\ at each `tau`; the rows are
independent (`"iid"`, `"nid"`, the pairs bootstrap) or independent
between clusters (the cluster bootstrap); the outcome has a positive
density at the quantile (a heavily tied outcome, such as sentences in
whole years, strains the `"iid"` and `"nid"` formulas: prefer the
bootstrap). `"iid"` further assumes that the covariates shift the
location only, and is not valid otherwise. The weights are frequencies
of rows. No distribution is assumed for the errors. If the quantile is
not linear, the fit is the best linear approximation in a weighted
mean-square sense (Angrist, Chernozhukov and Fernandez-Val 2006) and the
bootstrap remains valid for it.

## Edge cases

Missing values are refused. Rows of weight 0 are left out. `tau` is
reported in increasing order. The levels of a text covariate are in the
order of their bytes (`sort(method = "radix")`), the first its
reference. A column of the design that is constant or a combination of
the others is refused by name; there must be more rows than columns.
Ties and repeated rows are handled exactly (the objective is the
minimum), with `uniq` `FALSE` and a note where the minimiser may not be
unique. An outcome fitted exactly has `obj` 0, \\R^1 = 1\\ and no
`"iid"` or `"nid"` standard errors.

## Other software

The coefficients are those of `quantreg::rq(method = "br")` whenever the
minimum is unique, and `se = "nid"` reproduces
`summary(rq(...), se = "nid")`, weights included. `se = "iid"` uses the
sparsity estimate above, not the one 'quantreg' uses (the slope of a
median regression through the ordered residuals nearest 0), so its
standard errors are close to but not equal to
`summary(..., se = "iid")`. `se = "boot"` is the scheme of
`bsmethod = "xy"` with another generator. `eq` is the Wald statistic of
`anova(rq1, rq2, ..., se = "nid")` (its `Tn` times the numerator degrees
of freedom), which 'quantreg' refers to an F distribution and this
function to chi-square.

Errors: `y` not finite numbers; `x` not a data frame or numeric matrix
of as many rows, or with a column that is constant or a combination of
the others (named); no more rows than columns; `tau` not distinct
numbers strictly between 0 and 1; `se` not one of the three; `nboot` not
a whole number from 2 to 100000; `clus` with `se` other than `"boot"`,
with a missing label or fewer than two clusters; weights negative or all
0; `seed` not a whole number from 0 below \\2^{53}\\; `level` outside
(0, 1); fewer than two bootstrap samples of full rank.

## References

Koenker, R. and Bassett, G. (1978). Regression quantiles.
*Econometrica*, 46(1), 33-50.
[doi:10.2307/1913643](https://doi.org/10.2307/1913643) (The estimator;
the iid covariance, within and between quantiles.)

Koenker, R. (2005). *Quantile Regression*. Cambridge University Press.
[doi:10.1017/CBO9780511754098](https://doi.org/10.1017/CBO9780511754098)
(The linear programme and its dual; the sandwich covariance.)

Barrodale, I. and Roberts, F. D. K. (1973). An improved algorithm for
discrete \\l_1\\ linear approximation. *SIAM Journal on Numerical
Analysis*, 10(5), 839-848.
[doi:10.1137/0710069](https://doi.org/10.1137/0710069)

Hall, P. and Sheather, S. J. (1988). On the distribution of a
studentized quantile. *Journal of the Royal Statistical Society Series
B*, 50(3), 381-391. (The bandwidth.)
[doi:10.1111/j.2517-6161.1988.tb01735.x](https://doi.org/10.1111/j.2517-6161.1988.tb01735.x)

Hendricks, W. and Koenker, R. (1992). Hierarchical spline models for
conditional quantiles and the demand for electricity. *Journal of the
American Statistical Association*, 87(417), 58-68. (The densities of
`"nid"`.)
[doi:10.1080/01621459.1992.10475175](https://doi.org/10.1080/01621459.1992.10475175)

Siddiqui, M. M. (1960). Distribution of quantiles in samples from a
bivariate population. *Journal of Research of the National Bureau of
Standards*, 64B(3), 145-150. (The sparsity estimate.)
[doi:10.6028/jres.064b.017](https://doi.org/10.6028/jres.064b.017)

Koenker, R. and Machado, J. A. F. (1999). Goodness of fit and related
inference processes for quantile regression. *Journal of the American
Statistical Association*, 94(448), 1296-1310.
[doi:10.1080/01621459.1999.10473882](https://doi.org/10.1080/01621459.1999.10473882)

Angrist, J., Chernozhukov, V. and Fernandez-Val, I. (2006). Quantile
regression under misspecification, with an application to the U.S. wage
structure. *Econometrica*, 74(2), 539-563.
[doi:10.1111/j.1468-0262.2006.00671.x](https://doi.org/10.1111/j.1468-0262.2006.00671.x)

Britt, C. L. (2009). Modeling the distribution of sentence length
decisions under a guidelines system: an application of quantile
regression models. *Journal of Quantitative Criminology*, 25(4),
341-370.
[doi:10.1007/s10940-009-9066-x](https://doi.org/10.1007/s10940-009-9066-x)

## See also

[`oaxbd()`](https://rootcoder007.github.io/crimlab/reference/oaxbd.md)
for differences in means,
[`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md)
for counts.

## Examples

``` r
set.seed(8)
n <- 300
d <- data.frame(prior = rpois(n, 2), trial = rbinom(n, 1, 0.3))
# months: the penalty for a trial grows towards the top
mo <- 6 + 4 * d$prior + (2 + 10 * d$trial) * rexp(n)
r <- qntreg(mo, d, tau = c(0.25, 0.5, 0.9), nboot = 50, seed = 1)
r
#> qntreg: quantile regression, 300 rows; standard errors from 50 bootstrap samples
#>   tau        term    est      se      z          p     lo     hi
#>  0.25 (Intercept)  6.728 0.10956 61.404  0.000e+00  6.513  6.942
#>  0.25       prior  3.947 0.04441 88.876  0.000e+00  3.860  4.034
#>  0.25       trial  2.400 0.43713  5.489  4.033e-08  1.543  3.256
#>  0.50 (Intercept)  7.780 0.27804 27.981 2.781e-172  7.235  8.325
#>  0.50       prior  3.853 0.09205 41.862  0.000e+00  3.673  4.034
#>  0.50       trial  5.600 1.70680  3.281  1.033e-03  2.255  8.946
#>  0.90 (Intercept) 10.953 0.65729 16.664  2.404e-62  9.665 12.241
#>  0.90       prior  3.871 0.30910 12.523  5.613e-36  3.265  4.477
#>  0.90       trial 23.534 6.18321  3.806  1.411e-04 11.416 35.653
#> R1: 0.549 (tau 0.25), 0.486 (tau 0.50), 0.451 (tau 0.90)
#> equal slopes across tau: Wald 19.6 on 4 df, p 0.000599
#> note: tau 0.25, 0.5: the minimum may not be unique (a dual value at its bound); the vertex reported depends on the order of the rows
r$eq
#>    term      stat df            p
#> 1 prior  1.796906  2 0.4071991702
#> 2 trial 13.341137  2 0.0012676780
#> 3 (all) 19.598334  4 0.0005993302
plot(r, term = "trial")

qntreg(mo, d, tau = 0.5, se = "nid")$coef
#>   tau        term      est         se         z             p       lo       hi
#> 1 0.5 (Intercept) 7.779680 0.29916419 26.004716 4.379842e-149 7.193329 8.366031
#> 2 0.5       prior 3.853345 0.08537216 45.135845  0.000000e+00 3.686018 4.020671
#> 3 0.5       trial 5.172726 1.41774720  3.648553  2.637213e-04 2.393993 7.951459
try(qntreg(mo, d, tau = 1))
#> Error : qntreg: `tau` must be distinct numbers strictly between 0 and 1.
```
