# Specification curve

The estimate of a treatment effect under every reasonable specification
at once, and whether the specifications as a whole show an effect: the
specification curve of Simonsohn, Simmons and Nelson (2020). A finding
that holds under one specification only is fragile; one that survives
the choices an analyst could defensibly have made is not.

## Usage

``` r
specrv(
  data,
  y,
  d,
  x = NULL,
  opt = NULL,
  se = c("hc1", "iid"),
  level = 0.95,
  null = c("perm", "boot"),
  nsim = 500,
  seed = NULL
)

# S3 method for class 'specrv'
print(x, ...)
```

## Arguments

- data:

  A data frame, one row per unit.

- y:

  The names of the outcome columns (numbers): each is a specification of
  the outcome.

- d:

  The name of the treatment column (numbers; it must vary).

- x:

  `NULL` (the default: none) or the names of the covariates in every
  specification (numbers); for
  [`print()`](https://rdrr.io/r/base/print.html), an object of class
  `specrv`.

- opt:

  `NULL` (the default: none, one specification per outcome) or the names
  of the optional covariates (numbers), at most ten.

- se:

  `"hc1"` (the default) or `"iid"`.

- level:

  The level of the intervals and of significance: one number strictly
  between 0 and 1 (default 0.95).

- null:

  `"perm"` or `"boot"` (default `"perm"`).

- nsim:

  The data sets under the null: a whole number from 1 to 100000 (default
  500).

- seed:

  `NULL` (drawn from R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it) or a
  whole number from 0 to 2147483647.

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html).

## Value

An object of class `specrv`, a list: `spec`, one row per specification
(`outcome`, `ctrl`, the optional covariates in it or `"none"`, `est`,
`se`, `stat`, `p`, `lo`, `hi`, `sig`); `test`, one row per summary
(`stat`: `median`, `nsig`, `z`; `obs`; `p`); `sign`, the dominant
direction; `dist`, the summaries under the null (a matrix, `NA` for a
draw left out); `nok`; and `null`, `nsim`, `seed`.

## Details

The specifications are every outcome in `y` crossed with every subset of
the optional covariates `opt` (`2^length(opt)` subsets, from none to
all), the covariates `x` always in. Each is the least squares fit of the
outcome on an intercept, the covariates and `d`, giving the coefficient
of `d` with a classical or HC1 standard error and Student's t. The curve
is summarised three ways (their sec. 3): the median estimate; the number
of specifications significant at `1 - level` in the dominant direction
(the sign of the median); and the sum of the specifications' t
statistics over the square root of their number. Each summary is
compared with its values on `nsim` data sets where the null holds: with
`null = "perm"` the treatment is permuted across rows (for a randomised
treatment); with `null = "boot"` each specification's estimate is
removed from its outcome (`y - b d`) and rows are drawn with
replacement. With \\K\\ specifications, estimates \\\hat b_s\\, t
statistics \\t_s\\ and two-sided p-values \\p_s\\, and \\\sigma =
\mathrm{sign}(\mathrm{median}\_s \hat b_s)\\ (+1 at a median of 0), the
summaries are \$\$M = \mathrm{median}\_s\\ \hat b_s, \qquad N = \\\\s :
p_s \< 1 - \mathrm{level},\\ \sigma \hat b_s \> 0\\, \qquad Z =
\frac{\sum_s t_s}{\sqrt K}.\$\$ The p-value of a summary is \\(1 + k) /
(1 + n\_{ok})\\, with \\k\\ the \\n\_{ok}\\ usable null data sets whose
summary is at least as extreme in the dominant direction (\\\sigma M^\*
\ge \sigma M\\, \\N^\* \ge N\\, \\\sigma Z^\* \ge \sigma Z\\); a
bootstrap draw whose fit is singular is left out. The specifications are
not independent, so the count of significant ones means nothing without
its null distribution; the curve shows how much the analyst's choices
move the estimate, not which choice is right.

**Notation.** Rows \\i = 1, \dots, n\\; \\D_i\\ the treatment `d`;
specification \\s\\ pairs an outcome \\y^{(s)}\\ with the design \\X_s =
\[1, x, \text{the optional covariates of its subset}\]\\ of \\q_s - 1\\
columns, \\q_s\\ counting the intercept and \\D\\. Specifications are
listed outcome by outcome, the subsets within an outcome in the order of
their bit patterns (bit \\j\\ set: the \\j\\-th optional covariate in).

**Estimator and standard error.** With \\\tilde D\\ and \\\tilde y\\ the
residuals of \\D\\ and \\y^{(s)}\\ on \\X_s\\ (Frisch-Waugh-Lovell), \\e
= \tilde y - \hat b_s \tilde D\\ and \\\nu_s = n - q_s\\, \$\$\hat b_s =
\frac{\sum_i \tilde D_i \tilde y_i}{\sum_i \tilde D_i^2}, \quad
\widehat{\mathrm{Var}}\_{HC1} = \frac{n}{\nu_s} \frac{\sum_i \tilde
D_i^2 e_i^2}{(\sum_i \tilde D_i^2)^2}, \quad
\widehat{\mathrm{Var}}\_{iid} = \frac{\sum_i e_i^2 / \nu_s}{\sum_i
\tilde D_i^2},\$\$ \\t_s = \hat b_s / \mathrm{se}\_s\\, \\p_s = 2
F\_{t,\nu_s}(-\|t_s\|)\\ and the interval \\\hat b_s \pm t\_{\nu_s, (1 +
\mathrm{level})/2}\\ \mathrm{se}\_s\\: Student's t with \\\nu_s\\
degrees of freedom for both standard errors (exact only for the
classical one under normal errors). A specification whose treatment
keeps less than \\10^{-10}\\ of its centred sum of squares after \\X_s\\
is refused.

**Algorithm.** One least squares projection per subset, reused for every
outcome. `"perm"`: each null data set is a uniform random permutation of
\\D\\ (Fisher-Yates), refitted against the stored \\\tilde y\\.
`"boot"`: each draws \\n\\ rows with replacement as frequency weights,
refits every specification by weighted least squares and reports \\\hat
b^\*\_s - \hat b_s\\ (the estimate on \\y - \hat b_s D\\) with its
weighted standard error; a draw with a singular fit or a zero standard
error is left out. One stream of the package's generator from `seed`. A
null value of \\\sigma M^\*\\ or \\\sigma Z^\*\\ counts as at least as
extreme when it is within \\10^{-9} \|M\|\\ (or \\10^{-9} \|Z\|\\) below
the observed value, so that rounding does not decide ties. Cost
\\O(\mathrm{nsim} \cdot K n q)\\.

**Assumptions.** The permutation null is exact for the sharp null of no
effect when \\D\\ was randomised independently of the rows; for
observational data it tests exchangeability of \\D\\, which confounding
breaks. The bootstrap null is asymptotic and assumes independent rows.
Every specification is weighted equally: the curve is only as reasonable
as the set of choices listed.

## References

Simonsohn, U., Simmons, J. P. and Nelson, L. D. (2020). Specification
curve analysis. *Nature Human Behaviour*, 4(11), 1208-1214.
[doi:10.1038/s41562-020-0912-z](https://doi.org/10.1038/s41562-020-0912-z)

Steegen, S., Tuerlinckx, F., Gelman, A. and Vanpaemel, W. (2016).
Increasing transparency through a multiverse analysis. *Perspectives on
Psychological Science*, 11(5), 702-712.
[doi:10.1177/1745691616658637](https://doi.org/10.1177/1745691616658637)

## Examples

``` r
set.seed(7)
n <- 200
d <- data.frame(t = rbinom(n, 1, 0.5), age = runif(n, 18, 60),
                prior = rpois(n, 2), male = rbinom(n, 1, 0.5))
d$arrest <- 0.3 * d$t + 0.1 * d$prior + rnorm(n)
d$charge <- 0.2 * d$t + 0.1 * d$prior + rnorm(n)
s <- specrv(d, c("arrest", "charge"), "t", opt = c("age", "prior",
            "male"), nsim = 200, seed = 1)
s
#> specrv: 16 specifications, 0 significant; perm null, 200 data sets
#>    stat    obs       p
#>  median 0.1427 0.06468
#>    nsig 0.0000 1.00000
#>       z 3.9272 0.07463
head(s$spec)
#>   outcome        ctrl       est        se     stat          p          lo
#> 1  arrest        none 0.2145197 0.1434022 1.495931 0.13626394 -0.06827189
#> 2  arrest         age 0.2124390 0.1436782 1.478575 0.14085117 -0.07090585
#> 3  arrest       prior 0.2389817 0.1435041 1.665330 0.09743638 -0.04401974
#> 4  arrest age + prior 0.2373957 0.1437597 1.651337 0.10027101 -0.04611867
#> 5  arrest        male 0.2095342 0.1439181 1.455926 0.14700476 -0.07428369
#> 6  arrest  age + male 0.2077787 0.1442450 1.440457 0.15133357 -0.07669274
#>          hi   sig
#> 1 0.4973113 FALSE
#> 2 0.4957839 FALSE
#> 3 0.5219832 FALSE
#> 4 0.5209100 FALSE
#> 5 0.4933520 FALSE
#> 6 0.4922501 FALSE
```
