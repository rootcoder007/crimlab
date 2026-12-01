# Age-period-cohort model by the intrinsic estimator

Asks how much of the change in a rate (arrests, imprisonment,
victimisation per head) over the years belongs to age, to the period and
to the generation (cohort) people were born into. From a table of counts
by age group (rows) and period (columns), with equal widths, and the
population at risk in each cell, the Poisson log-linear model \$\$\log
E(y\_{ij}) = \log(expo\_{ij}) + \mu + \alpha_i + \beta_j + \gamma\_{j -
i + A}\$\$ has effects of age, period and cohort, each summing to 0.
Because cohort = period - age, the three linear trends cannot be told
apart: the design has one null direction, and the data fit equally well
along it. The intrinsic estimator (Yang, Fu and Land 2004) picks the
solution with no component along that direction, the one a
principal-components (minimum-norm) fit gives; its covariance is the
model-based one projected the same way. With \\A\\ ages, \\P\\ periods
and \\C = A + P - 1\\ cohorts, \\b\\ the effect-coded coefficients (the
intercept, then the first \\A - 1\\ age, \\P - 1\\ period and \\C - 1\\
cohort effects) of any one solution and \\V\\ its covariance, the null
vector \\B_0\\ has 0 for the intercept, \\i - (A + 1)/2\\ for age \\i\\,
\\-(j - (P + 1)/2)\\ for period \\j\\ and \\k - (C + 1)/2\\ for cohort
\\k\\, and \$\$\hat b\_{IE} = \Big(I - \frac{B_0 B_0'}{B_0'B_0}\Big) b,
\qquad V\_{IE} = \Big(I - \frac{B_0 B_0'}{B_0'B_0}\Big) V \Big(I -
\frac{B_0 B_0'}{B_0'B_0}\Big);\$\$ the last level of each factor is
minus the sum of the others. An effect of 0.2 for an age group means a
rate \\e^{0.2}\\ times the geometric mean over ages, the period and
cohort held. The model is fitted by iteratively reweighted least squares
in the compiled core of
[`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md),
the steps of [`glm.fit()`](https://rdrr.io/r/stats/glm.html).

## Usage

``` r
apcie(y, expo, level = 0.95, maxit = 100)
```

## Arguments

- y:

  The counts: a numeric matrix with one row per age group (youngest
  first) and one column per period (earliest first), at least three of
  each, numbers from 0, not all 0. Row and column names label the
  effects.

- expo:

  The population at risk of each cell: a matrix of the same dimensions,
  positive.

- level:

  The confidence level of the Wald intervals: one number strictly
  between 0 and 1. Default `0.95`.

- maxit:

  The steps of the fit: one whole number from 1. Default `100`.

## Value

An object of class `apcie`, a list: `coef`, one row for the intercept
and for every age group, period and cohort (`term`, `level`, `est`,
`se`, `lo`, `hi`; cohorts numbered from 1, the oldest, the oldest age
group in the first period); `fit`, a named vector (`deviance`, `df`,
`loglik`, `iter`, `conv`); and `dims`.

## Details

The constraint is a choice, like any other that identifies the model:
the age, period and cohort trends it reports are one of many that fit
the same counts, and differ from another constraint's by a linear trend
in each. The curvatures (deviations from the trends) are identified
whatever the constraint.

## Setting and notation

Age groups \\i = 1, \dots, A\\ (rows of `y`), periods \\j = 1, \dots,
P\\ (columns), cohorts \\k = j - i + A\\, \\k = 1, \dots, C\\ (1 the
oldest); \\y\_{ij}\\ the count and \\expo\_{ij}\\ the population at
risk, \\y\_{ij} \sim \mathrm{Poisson}(expo\_{ij} \lambda\_{ij})\\
independent, with \\\log \lambda\_{ij} = \mu + \alpha_i + \beta_j +
\gamma_k\\, \\\sum_i \alpha_i = \sum_j \beta_j = \sum_k \gamma_k = 0\\.
\\X\\ the \\AP\\ by \\q = A + P + C - 2\\ effect-coded design (rank
\\q - 1\\, \\X B_0 = 0\\) and \\P_0 = I - B_0 B_0^\top / (B_0^\top
B_0)\\.

## Variance and intervals

\\V\\ is the model-based covariance of the Poisson fit with dispersion
1, \\(X_r^\top W X_r)^{-1}\\ for the design \\X_r\\ without its aliased
column (zeros there), \\W\\ the fitted means. \\V\_{IE} = P_0 V P_0\\ is
the Moore-Penrose inverse of \\X^\top W X\\ whichever solution \\b\\ it
starts from. The se of a last level, \\-\sum\_{l \< L} b_l\\, is
\\(L^\top V\_{IE} L)^{1/2}\\ with \\L\\ the vector of \\-1\\s. The
interval is the Wald interval \\\hat b \pm z\_{(1 + \mathrm{level})/2}\\
\mathrm{se}\\ on the log-rate scale (no back-transformation; \\e^{lo},
e^{hi}\\ are the limits of the rate ratios). No overdispersion
correction is made. `df` is \\AP - (q - 1)\\ and `deviance` the Poisson
deviance.

## Algorithm

\(1\) The effect-coded design and the offset \\\log expo\_{ij}\\. (2)
The Poisson fit of
[`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md):
iteratively reweighted least squares as
[`glm.fit()`](https://rdrr.io/r/stats/glm.html) runs it, from \\\mu =
y + 0.1\\, stopping when the relative change of the deviance, \\\|D -
D\_{old}\| / (\|D\| + 0.1)\\, is below \\10^{-10}\\, at most `maxit`
steps (`conv` 0 when that is reached), the pivoted QR setting the one
aliased coefficient to 0 (an error if not exactly one column is
aliased). (3) \\\hat b\_{IE} = P_0 b\\, \\V\_{IE} = P_0 V P_0\\, and the
last levels. Cost \\O(AP q^2)\\ per step.

## Assumptions

Independent Poisson counts with the exposure as offset, effects additive
on the log scale (no interactions beyond the cohort), equal widths of
the age groups and periods (so the cohorts are diagonals). The intrinsic
estimator is unbiased for the parameters only when the true parameter
vector has no component along \\B_0\\; in general it estimates the
projection \\P_0 \theta\\, and its trends can mislead when the true
trends are not of that kind.

## References

Yang, Y., Fu, W. J. and Land, K. C. (2004). A methodological comparison
of age-period-cohort models: the intrinsic estimator and conventional
generalized linear models. *Sociological Methodology*, 34(1), 75-110.
[doi:10.1111/j.0081-1750.2004.00148.x](https://doi.org/10.1111/j.0081-1750.2004.00148.x)

## See also

[`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md)
for the Poisson fit with other designs

## Examples

``` r
# arrests by five-year age group (rows) and five-year period (columns)
set.seed(11)
ag <- c(-1, 0.5, 0.2, -0.3, -0.6)
pe <- c(-0.2, 0, 0.1, 0.1)
co <- seq(-0.4, 0.4, length.out = 8)
ck <- outer(1:5, 1:4, function(i, j) j - i + 5)
eta <- outer(ag, pe, "+") + matrix(co[ck], 5)
pop <- matrix(1e5, 5, 4)
y <- matrix(rpois(20, pop * exp(-6 + eta)), 5,
            dimnames = list(c("15-19", "20-24", "25-29", "30-34", "35-39"),
                            c(2000, 2005, 2010, 2015)))
apcie(y, pop)
#> apcie: 5 ages, 4 periods, 8 cohorts; deviance 7.1182 on 6 df
#>         term level           est         se           lo           hi
#>  (Intercept)       -6.2524461958 0.02235638 -6.296263896 -6.208628495
#>          age 15-19 -0.5967910284 0.04565097 -0.686265286 -0.507316770
#>          age 20-24  0.8181347740 0.02738804  0.764455203  0.871814345
#>          age 25-29  0.4571013806 0.03144387  0.395472536  0.518730225
#>          age 30-34 -0.1427156034 0.03780542 -0.216812864 -0.068618343
#>          age 35-39 -0.5357295228 0.04059046 -0.615285353 -0.456173692
#>       period  2000 -0.3837793842 0.03014061 -0.442853889 -0.324704880
#>       period  2005 -0.0003931638 0.02913733 -0.057501287  0.056714960
#>       period  2010  0.1501259914 0.02581925  0.099521189  0.200730794
#>       period  2015  0.2340465566 0.02873443  0.177728103  0.290365010
#>       cohort     1  0.1133769341 0.07568888 -0.034970536  0.261724405
#>       cohort     2 -0.1340621684 0.06597129 -0.263363521 -0.004760816
#>       cohort     3 -0.0913148531 0.05301973 -0.195231623  0.012601917
#>       cohort     4 -0.0613495318 0.04112454 -0.141952150  0.019253087
#>       cohort     5 -0.0350107914 0.03827002 -0.110018660  0.039997077
#>       cohort     6  0.0636191215 0.03380790 -0.002643152  0.129881395
#>       cohort     7  0.0937161963 0.03550707  0.024123611  0.163308782
#>       cohort     8  0.0510250929 0.08760061 -0.120668942  0.222719128
```
