# Count regression: rate ratios between groups

Fits a log-linear model of a count on a group, with adjustment columns,
an exposure and clusters, by Poisson and negative binomial maximum
likelihood, and reports the incidence rate ratio (IRR) of each group
against the reference with its interval. The same model serves counts of
people, placements, days or deaths in the cells of a published table and
counts per person or per area.

## Usage

``` r
cntreg(
  y,
  grp = NULL,
  adj = NULL,
  expo = NULL,
  clus = NULL,
  ref = NULL,
  gee = FALSE,
  cadj = TRUE,
  level = 0.95
)
```

## Arguments

- y:

  The counts: finite numbers from 0, not all 0; or a `clpre` list from
  [`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md),
  whose elements fill the arguments by name (arguments given here
  override them).

- grp:

  `NULL` (a regression on `adj` alone) or the group of each count:
  labels (a factor by its levels, text or numbers by their sorted
  values), at least two groups.

- adj:

  `NULL` or adjustment columns: a data frame or list of columns, a
  numeric matrix, or one vector, one value per count. Factor, text and
  logical columns enter as indicators of each level but the first; give
  a number such as a year as a factor for one effect per value.

- expo:

  `NULL` or the exposure of each count (person-days, population):
  positive numbers; its logarithm is the offset.

- clus:

  `NULL` or the cluster of each count (institution, region, year):
  labels, at least two clusters.

- ref:

  The reference group: a label or a position; the first group by
  default. Only with `grp`.

- gee:

  `TRUE` to fit the exchangeable GEE as well (needs `clus`). Default
  `FALSE`.

- cadj:

  `TRUE` for the `G / (G - 1)` factor on the cluster-robust variances.
  Default `TRUE`.

- level:

  The confidence level of the intervals: one number strictly between 0
  and 1 (default 0.95).

## Value

An object of class `cntreg`, a list: `irr`, a data frame with one row
per fit and group (`fit`, `term`, `irr`, `lo`, `hi`, `p`, `sep`);
`coef`, every coefficient of every fit on the log scale (`fit`, `term`,
`est`, `se`, `z`, `p`) with its rate ratio and interval (`irr`, `lo`,
`hi`); `fit`, one row per model (`fit`, `loglik`, `aic`, `theta`,
`setheta`, `alpha`, `iter`, `conv`, `rank`); `ref`, the reference group
(`NA` without `grp`); `n`, the number of counts; `ncl`, the number of
clusters (0 without `clus`); `level`; `lr` and `plr`, the
likelihood-ratio test of overdispersion (`NA` when the negative binomial
fit failed).

## Details

With \\y_i\\ the count, \\g(i)\\ its group, \\x_i\\ the adjustment
columns and \\E_i\\ the exposure (1 without `expo`), \$\$\log E(y_i) =
\log E_i + \beta_0 + \beta\_{g(i)} + x_i^\top \gamma,\$\$ \\\beta\_{ref}
= 0\\, and the IRR of group \\g\\ is \\\exp(\beta_g)\\: the ratio of its
expected rate to the reference group's at the same adjustment values. An
IRR of 1.5 is a rate half as high again; 0.8 is one fifth lower.

The Poisson fit takes the steps of
[`stats::glm()`](https://rdrr.io/r/stats/glm.html) (iteratively
reweighted least squares from `y + 0.1`, stopping when the relative
change of the deviance is below 1e-8), and the negative binomial fit
(variance `mu + mu^2 / theta`) those of
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html): `theta` by
maximum likelihood and the coefficients in turn. A column of the design
that the columns before it explain (an adjustment level the group
determines, say) is aliased and dropped, as R does: its coefficients are
`NA`.

With `clus`, each fit also gets cluster-robust (sandwich) standard
errors, rows `"poiscl"` and `"nbcl"`: \$\$V = c\\ (X^\top W X)^{-1}
\Big(\sum\_{h=1}^{G} U_h U_h^\top\Big) (X^\top W X)^{-1}\$\$ over the
clusters' scores \\U_h\\, with \\c = G / (G - 1)\\ for \\G\\ clusters
when `cadj` (the default of `sandwich::vcovCL()`; `cadj = FALSE` gives
the independence GEE variance of 'geepack'). With `gee = TRUE` the
Poisson model is also fitted by generalised estimating equations with an
exchangeable working correlation (row `"gee"`), as
`geepack::geeglm(corstr = "exchangeable")` estimates it.

Without `grp` the model is a regression of the count on the adjustment
columns alone (an intercept when there are none): `irr` then has no
rows, `ref` is `NA`, and the rate ratios are those of `coef`, which
gives, for every term of every fit, \\\exp(\hat\beta)\\ and its
interval.

`lr` is the likelihood-ratio statistic of overdispersion, \\LR =
2(\ell\_{NB} - \ell\_{P})\\, the negative binomial log-likelihood
against the Poisson one. The Poisson model is the negative binomial at
\\1/\theta = 0\\, on the boundary of the parameter space, so its null
distribution is the half-and-half mixture of a point mass at 0 and
\\\chi^2_1\\ (Self and Liang 1987; Cameron and Trivedi 2013), and `plr`
is \\\frac12 P(\chi^2_1 \> LR)\\ (1 when \\LR = 0\\). A small `plr` says
the counts vary more than a Poisson model allows, and the negative
binomial rows are the ones to read.

Intervals are Wald intervals on the log scale, \\\exp(\hat\beta \pm z\\
\mathrm{se})\\, with \\z\\ the normal quantile for `level`. `sep` flags
a ratio whose group or reference has no counts at all: the estimate then
runs off towards 0 or infinity and its interval means nothing.

Counts need not be whole numbers (a median duration, say): the
estimating equations are those of the Poisson pseudo-likelihood, and the
log-likelihood uses `lgamma(y + 1)`, where
[`stats::glm()`](https://rdrr.io/r/stats/glm.html) reports an infinite
AIC.

A rate ratio between groups describes the counts; it is not by itself a
measure of unequal treatment, which depends on what the exposure and the
adjustment leave out.

Errors: `y` not finite numbers from 0, or all 0; `grp` not one label per
count, or one group only; `adj`, `expo` or `clus` not one value per
count, `expo` not positive; `clus` with one cluster; `gee = TRUE`
without `clus`; `ref` not a group; `level` not between 0 and 1.

## Setting and notation

Counts \\i = 1, \dots, n\\, groups \\g\\ with reference \\r\\, clusters
\\h = 1, \dots, G\\; \\X\\ the design (intercept, group indicators,
adjustment columns), \\W\\ the working weights at the fit, \\U_h =
\sum\_{i \in h} x_i (y_i - \hat\mu_i) / (1 + \hat\mu_i / \hat\theta)\\
the cluster scores (\\\hat\theta = \infty\\ for the Poisson fit);
\\\ell_P, \ell\_{NB}\\ the maximised log-likelihoods. Model-based
standard errors are \\(X^\top W X)^{-1}\\ (dispersion 1).

## Assumptions

The mean is log-linear in the design with the exposure as an offset of
coefficient 1; the Poisson model-based errors need the variance to equal
the mean, the negative binomial ones the NB2 variance, and both
independent counts. The cluster-robust errors keep only the mean model
and independence across clusters (with few clusters they are too small).
The GEE estimates are population-averaged and need the mean model alone.

`proof("cntreg")` (rr_swap, ci_swap) checks that swapping the groups
inverts the rate ratio and its interval.

## References

Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics
with S*, 4th ed. New York: Springer.
[doi:10.1007/978-0-387-21706-2](https://doi.org/10.1007/978-0-387-21706-2)

Liang, K.-Y. and Zeger, S. L. (1986). Longitudinal data analysis using
generalized linear models. *Biometrika*, 73(1), 13-22.
[doi:10.1093/biomet/73.1.13](https://doi.org/10.1093/biomet/73.1.13)

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*, 82(398),
605-610.
[doi:10.1080/01621459.1987.10478472](https://doi.org/10.1080/01621459.1987.10478472)

Cameron, A. C. and Trivedi, P. K. (2013). *Regression Analysis of Count
Data*, 2nd ed. Cambridge University Press.
[doi:10.1017/CBO9781139013567](https://doi.org/10.1017/CBO9781139013567)

Cameron, A. C. and Miller, D. L. (2015). A practitioner's guide to
cluster-robust inference. *Journal of Human Resources*, 50(2), 317-372.
[doi:10.3368/jhr.50.2.317](https://doi.org/10.3368/jhr.50.2.317)

## See also

[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
for clusters as random effects,
[`didfe()`](https://rootcoder007.github.io/crimlab/reference/didfe.md)
for counts in a panel.

## Examples

``` r
# placements by group in eight institutions over three years
d <- data.frame(
  n = c(12, 30, 8, 25, 14, 41, 9, 22, 11, 35, 7, 28),
  female = rep(c("no", "yes"), 6),
  year = factor(rep(c(2021, 2022, 2023), each = 4)),
  inst = rep(c("A", "B", "C", "D"), each = 2, length.out = 12)
)
cntreg(d$n, d$female, adj = d["year"], clus = d$inst)
#> cntreg: 12 counts, 4 clusters; reference no
#> rate ratios (95% intervals):
#>     fit term      irr       lo       hi            p   sep
#>    pois  yes 2.967213 2.219882 3.966137 2.036053e-13 FALSE
#>      nb  yes 2.967220 2.211509 3.981170 4.108785e-13 FALSE
#>  poiscl  yes 2.967213 2.610266 3.372972 4.107025e-62 FALSE
#>    nbcl  yes 2.967220 2.610217 3.373050 4.296535e-62 FALSE
#> negative binomial theta 581.5672; AIC Poisson 74.68582, negative binomial 76.67518
# rates: a count per person-days of exposure
cntreg(c(5, 12), c("a", "b"), expo = c(1000, 1500))
#> Warning: cntreg: the negative binomial fit failed (theta has no finite estimate); its rows are NA.
#> cntreg: 2 counts; reference a
#> rate ratios (95% intervals):
#>   fit term irr       lo       hi         p   sep
#>  pois    b 1.6 0.563681 4.541576 0.3772454 FALSE
#>    nb    b  NA       NA       NA        NA FALSE
# no group: rate ratios of the adjustment columns, and the test of
# overdispersion
r <- cntreg(d$n, adj = d[c("female", "year")])
r$coef[r$coef$fit == "nb", ]
#>   fit       term        est        se          z            p      irr
#> 5  nb  intercept 2.24673131 0.1620057 13.8682269 9.868617e-44 9.456774
#> 6  nb female=yes 1.08762535 0.1499774  7.2519286 4.108785e-13 2.967220
#> 7  nb  year=2022 0.13695191 0.1612903  0.8491018 3.958246e-01 1.146773
#> 8  nb  year=2023 0.07550146 0.1635582  0.4616184 6.443550e-01 1.078425
#>          lo        hi
#> 5 6.8840425 12.990997
#> 6 2.2115089  3.981170
#> 7 0.8359627  1.573142
#> 8 0.7826524  1.485973
c(r$lr, r$plr)
#> [1] 0.01064134 0.45891924
try(cntreg(d$n, adj = d["year"], ref = "a"))
#> Error : cntreg: `ref` needs `grp`.
```
