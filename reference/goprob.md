# Predicted probabilities of an ordered outcome at profiles

After a fit of an ordered outcome (a risk level, a security
classification, a sentence band) or of a 0/1 outcome, the probability of
each level for chosen kinds of person, and how two of them compare: the
difference in percentage points and the ratio ("1.67 times as likely").
O'Connell and Laniyonu (2025) report their models of risk scores this
way: the probability of a low, medium and high score for White, Black
and Indigenous men and women at the mean age, and ratios of those
probabilities between groups.

## Usage

``` r
goprob(fit, at, ref = 1, x = NULL, level = 0.95, nsim = 0, seed = NULL)
```

## Arguments

- fit:

  A result of
  [`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md),
  [`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md),
  [`bayord()`](https://rootcoder007.github.io/crimlab/reference/bayord.md)
  or
  [`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md).

- at:

  A data frame of covariate profiles, one per row, with a column for
  every covariate of the fit (other columns are ignored).

- ref:

  The row of `at` the others are compared with. Default `1`.

- x:

  For a fit of
  [`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
  only: the matrix of predictors it was given (needed there; `NULL`, the
  default, otherwise).

- level:

  The confidence level of each interval. Default 0.95.

- nsim:

  0 for delta-method intervals, or the number of simulated coefficient
  vectors (from 2). Default `0`.

- seed:

  The seed of the simulation, a whole number from 0 below \\2^{53}\\;
  `NULL` draws one from R's generator.

## Value

A list of three data frames. `prob`, one row per profile and level:
`prof` (the row of `at`), `lev`, `p`, `se`, `lo` and `hi`. `diff`, one
row per other profile and level: `prof`, `ref`, `lev`, `d` (percentage
points), `se`, `lo`, `hi`. `ratio`, the same with `r` in place of `d`.

## Details

A profile is a row of `at`: one value for each covariate of the fit.
With \\\eta_j = a_j + x'b_j\\ for the thresholds \\j = 1, \dots, M - 1\\
and \\F(t) = 1 / (1 + e^{-t})\\: for a cumulative fit
([`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md),
or
[`bayord()`](https://rootcoder007.github.io/crimlab/reference/bayord.md)
with `fam = "cum"`), \\p_1 = 1 - F(\eta_1)\\, \\p_m = F(\eta\_{m-1}) -
F(\eta_m)\\ and \\p_M = F(\eta\_{M-1})\\; for an adjacent-category fit
([`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md),
[`bayord()`](https://rootcoder007.github.io/crimlab/reference/bayord.md)
with `fam = "acat"`), \$\$p_m = \exp(s_m) / \sum\_{k=1}^M \exp(s_k),
\quad s_m = \sum\_{l \< m} \eta_l;\$\$ for
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md),
\\p = F(\eta_1)\\ for the level `"1"` and \\1 - p\\ for `"0"`.

Standard errors are by the delta method: \\se(p) = \sqrt{g'Vg}\\, with
\\g\\ the gradient of \\p\\ in the coefficients and \\V\\ their
covariance, and the interval \\p \pm z\\se\\ is kept within 0 and 1. A
difference between a profile \\a\\ and the reference \\r\\ is \\100
(p_a - p_r)\\ percentage points, gradient \\100 (g_a - g_r)\\; a ratio
\\p_a / p_r\\ has its interval \\\exp(\log(p_a / p_r) \pm z s)\\, \\s^2
= h'Vh\\, \\h = g_a / p_a - g_r / p_r\\, and `se` is \\(p_a / p_r) s\\.
With `nsim > 0` the intervals are instead the quantiles
([`quantile()`](https://rdrr.io/r/stats/quantile.html)'s type 7) of the
quantities computed at `nsim` coefficient vectors \\\hat\theta + L z\\,
\\L L' = V\\, \\z\\ standard normal by the Box-Muller transform of
[`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)'s
uniforms from `seed`, and `se` is their standard deviation; the point
estimates stay those of the fit. A
[`bayord()`](https://rootcoder007.github.io/crimlab/reference/bayord.md)
fit kept with its draws (`keep = TRUE`) is summarised over its draws:
posterior means, standard deviations and credible intervals; without
them it is treated as a normal with the posterior means and covariance.

For
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md),
which returns no covariance, `x` must be the matrix the fit was given:
the covariance is rebuilt as the inverse of \\X'WX\\ at the estimates,
\\W\\ the diagonal of \\p (1 - p)\\, whose diagonal gives
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)'s
standard errors.

A difference between profiles is a difference of the fitted model,
adjusted only for what the model holds; it is an estimate of disparity,
not a finding that anyone discriminated.

Errors: `fit` not a result of
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md),
[`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md),
[`bayord()`](https://rootcoder007.github.io/crimlab/reference/bayord.md)
or
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md);
`x` missing for
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md),
or of another number of columns; `at` not a data frame with rows,
without a column for a covariate of the fit, or with values that are not
finite numbers; `ref` not a row of `at`; `level` outside (0, 1); `nsim`
not 0 or a whole number from 2; `seed` not a whole number from 0 below
\\2^{53}\\; a covariance that is not positive definite.

## Setting and notation

Levels \\m = 1, \dots, M\\, thresholds \\j\\, a profile \\x\\ (a row of
`at`), \\\eta_j\\, \\p_m\\ its probabilities, \\\hat\theta\\ the
coefficients with covariance \\V\\, \\g\\ the gradient of a quantity in
\\\theta\\, \\z = z\_{(1 + \mathrm{level})/2}\\.

## Algorithm

Closed forms and analytic gradients (delta method), or `nsim` normal
draws of the coefficients through the Cholesky factor \\L\\ of \\V\\.

## Assumptions

The fitted model; the delta method and the simulation assume the
coefficients approximately normal with covariance \\V\\ (large-sample).

## References

O'Connell, S. and Laniyonu, A. (2025). Race, gender, and risk
assessments in Canadian federal prison. *Race and Justice*, 15(3),
428-453.
[doi:10.1177/21533687231153993](https://doi.org/10.1177/21533687231153993)

Agresti, A. (2010). *Analysis of Ordinal Categorical Data* (2nd ed.).
Wiley.
[doi:10.1002/9780470594001](https://doi.org/10.1002/9780470594001)

## See also

[`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md),
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md),
[`bayord()`](https://rootcoder007.github.io/crimlab/reference/bayord.md)
and
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
for the fits.

## Examples

``` r
set.seed(3)
n <- 600
d <- data.frame(black = rbinom(n, 1, 0.3), female = rbinom(n, 1, 0.2),
                agec = rnorm(n))
e1 <- 0.6 + 0.5 * d$black - 0.8 * d$female
e2 <- -1.8 + 0.1 * d$black - 0.3 * d$female
u <- runif(n)
p1 <- 1 / (1 + exp(e1) + exp(e1 + e2))
p3 <- exp(e1 + e2) * p1
d$risk <- factor(1 + (u > p1) + (u > 1 - p3), 1:3,
                 c("low", "medium", "high"))
f <- acatlg(d, "risk", c("black", "female", "agec"), par = "agec")
at <- data.frame(black = c(0, 1, 0), female = c(0, 0, 1), agec = 0)
goprob(f, at)
#> $prob
#>   prof    lev          p         se         lo         hi
#> 1    1    low 0.30434134 0.02421223 0.25688624 0.35179645
#> 2    1 medium 0.59561270 0.02586431 0.54491959 0.64630581
#> 3    1   high 0.10004596 0.01603478 0.06861837 0.13147354
#> 4    2    low 0.18077956 0.02800334 0.12589402 0.23566510
#> 5    2 medium 0.65683262 0.03575508 0.58675395 0.72691128
#> 6    2   high 0.16238783 0.02915869 0.10523785 0.21953780
#> 7    3    low 0.48823325 0.05262617 0.38508785 0.59137864
#> 8    3 medium 0.48360701 0.05208619 0.38151994 0.58569407
#> 9    3   high 0.02815975 0.01451615 0.00000000 0.05661087
#> 
#> $diff
#>   prof ref    lev          d       se          lo         hi
#> 1    2   1    low -12.356179 3.469881 -19.1570205 -5.5553366
#> 2    2   1 medium   6.121992 4.209121  -2.1277348 14.3717181
#> 3    2   1   high   6.234187 3.274749  -0.1842024 12.6525762
#> 4    3   1    low  18.389190 5.453200   7.7011141 29.0772669
#> 5    3   1 medium -11.200570 5.459934 -21.9018441 -0.4992949
#> 6    3   1   high  -7.188621 1.975955 -11.0614222 -3.3158196
#> 
#> $ratio
#>   prof ref    lev         r         se        lo        hi
#> 1    2   1    low 0.5940026 0.09814455 0.4296828 0.8211619
#> 2    2   1 medium 1.1027848 0.07314867 0.9683443 1.2558903
#> 3    2   1   high 1.6231323 0.38334571 1.0216923 2.5786223
#> 4    3   1    low 1.6042291 0.19892938 1.2580989 2.0455873
#> 5    3   1 medium 0.8119488 0.08929274 0.6545143 1.0072520
#> 6    3   1   high 0.2814681 0.14460720 0.1028290 0.7704473
#> 
goprob(f, at, nsim = 500, seed = 1)$ratio
#>   prof ref    lev         r         se         lo        hi
#> 1    2   1    low 0.5940026 0.09927396 0.42005810 0.7994798
#> 2    2   1 medium 1.1027848 0.07024245 0.97178311 1.2442850
#> 3    2   1   high 1.6231323 0.36430515 1.06741379 2.4826735
#> 4    3   1    low 1.6042291 0.19687034 1.25449769 2.0405792
#> 5    3   1 medium 0.8119488 0.08845576 0.64236636 0.9746743
#> 6    3   1   high 0.2814681 0.15537192 0.09971035 0.6622577
try(goprob(f, data.frame(black = 1)))
#> Error : goprob: `at` has no column for female, agec.
```
