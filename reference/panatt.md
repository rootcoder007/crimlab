# Panel attrition: response model, weights and worst-case bounds

For a panel in person-period form: the response rate of each period, a
model of response on baseline covariates (logistic, or weighting
classes), the inverse-probability weights that restore the baseline
sample among those who remain, their spread, the balance of the
covariates before and after weighting, and, for an outcome, its weighted
mean beside the bounds that hold whatever the reasons for attrition. It
uses baseline covariates only (none that change over time), gives no
standard error for the weighted mean, and no bounds under partial
assumptions on the attrition.

## Usage

``` r
panatt(
  d,
  id,
  time,
  resp = NULL,
  x = NULL,
  y = NULL,
  base = NULL,
  meth = c("logit", "class"),
  mono = TRUE,
  trim = c(0.01, 0.99),
  stab = TRUE,
  rng = NULL,
  level = 0.95
)
```

## Arguments

- d:

  The panel in person-period form (as
  [`wdlng()`](https://rootcoder007.github.io/crimlab/reference/wdlng.md)
  makes it): a data frame, one row per person and period.

- id, time:

  The names of the columns of `d` holding the person and the period
  (numbers in their order, or labels in sorted order).

- resp:

  `NULL` (a person responds where `y` is not missing) or the name of the
  column holding response: 0 and 1, or `TRUE` and `FALSE`.

- x:

  `NULL` (no covariates: one response rate per period) or the names of
  the baseline covariates. Factor, text and logical columns enter as
  indicators of each level but the first.

- y:

  `NULL` or the name of a numeric outcome column.

- base:

  `NULL` or the name of the column holding the baseline weight: positive
  numbers.

- meth:

  `"logit"` (the default), the logistic response model, or `"class"`,
  weighting classes.

- mono:

  `TRUE` (the default) for monotone attrition (cumulative weights),
  `FALSE` for a model of each period on its own.

- trim:

  The two quantiles at which the factors are cut: two increasing numbers
  from 0 to 1; `NULL` or `c(0, 1)` for no cut. Default `c(0.01, 0.99)`.

- stab:

  `TRUE` (the default) for stabilised weights.

- rng:

  `NULL` or the two limits between which `y` must lie, for the bounds:
  two increasing numbers.

- level:

  The confidence level of `blo` and `bhi`: one number strictly between 0
  and 1. Default 0.95.

## Value

An object of class `panatt`, a list: `per`, one row per period (`time`,
`elig`, `resp`, `rate`, `cum`, `effn`, `deff`, `cv`, and with `y`: `ny`
the outcomes observed, `raw`, `est`, `lo`, `hi`, `blo`, `bhi`); `w`, one
row per respondent and period (`id`, `time`, `p` the fitted probability,
`a` the attrition factor, `w` the weight); `coef`, the response models
(`time`, `term`, `est`, `se` robust to the weights, `or`; `NULL` for
`"class"`); `bal` (`time`, `term`, `base`, `raw`, `adj`, `smd0`, `smd1`;
`NULL` without `x`); `rr` (`time`, `var`, `lev`, `elig`, `rate`; `NULL`
without `x`); `n`, the baseline persons; `ndrop`, the persons left out
for not responding in the first period; `meth`, `mono` and `level`.

## Setting and notation

Persons \\i = 1, \dots, n\\ are the baseline sample: those who respond
in the first of the periods \\t = 1, \dots, T\\ (the sorted values of
`time`). \\b_i \> 0\\ is the baseline weight (`base`; 1 without) and
\\x_i\\ the row of the design matrix of the baseline covariates `x` (an
intercept, numeric columns, and indicators of each level but the first
of a factor, text or logical column), both read on the first period's
rows. \\r\_{it}\\, 0 or 1, is response at \\t\\ (`resp`, or `y` not
missing; a person without a row at \\t\\ did not respond) and
\\y\_{it}\\ the outcome, seen when \\r\_{it} = 1\\. With `mono = TRUE`
response is made monotone, \\R\_{it} = \prod\_{s \le t} r\_{is}\\ (a
later return is not used), and the set \\E_t\\ of persons eligible at
\\t\\ is those with \\R\_{i, t - 1} = 1\\; with `mono = FALSE`,
\\R\_{it} = r\_{it}\\ and \\E_t\\ is the whole baseline sample. The
estimand is the mean of the outcome at \\t\\ over the population the
baseline sample represents, \\\mu_t = E(b_i y\_{it}) / E(b_i)\\.

## Response model and weights

For \\t \ge 2\\ and \\i \in E_t\\, \\p\_{it}\\ is the fitted probability
of response. `meth = "logit"`: \\p\_{it} = \operatorname{expit}(x_i^\top
\hat\gamma_t)\\ with \\\hat\gamma_t\\ the solution of \$\$\sum\_{i \in
E_t} b_i x_i \big(R\_{it} - \operatorname{expit}(x_i^\top \gamma)\big) =
0\$\$ (the weighted logistic regression of
[`svyglr()`](https://rootcoder007.github.io/crimlab/reference/svyglr.md),
by its algorithm, with tolerance \\10^{-10}\\ and at most 50 iterations;
columns that are 0 among those eligible are dropped; when everyone or no
one responds, \\p\_{it}\\ is that rate and the coefficients are `NA`).
`meth = "class"`: with \\c(i)\\ the cell of `x` crossed, \$\$p\_{it} =
\frac{\sum\_{k \in E_t,\\ c(k) = c(i)} b_k R\_{kt}}{\sum\_{k \in E_t,\\
c(k) = c(i)} b_k}.\$\$ The attrition factor of a respondent (\\R\_{it} =
1\\) and its weight are \$\$A\_{it} = \prod\_{s = 2}^{t} \frac{\bar
r_s}{p\_{is}} \quad \textrm{(monotone)}, \qquad A\_{it} = \frac{\bar
r_t}{p\_{it}} \quad \textrm{(otherwise)}, \qquad w\_{it} = b_i
A\_{it},\$\$ \\A\_{i1} = 1\\, with \\\bar r_s = \sum\_{E_s} b_i R\_{is}
/ \sum\_{E_s} b_i\\, the weighted response rate among those eligible
(`stab = TRUE`, stabilised weights) or \\\bar r_s = 1\\ (Robins,
Rotnitzky and Zhao 1995; Fitzgerald, Gottschalk and Moffitt 1998). With
`trim` = \\(q_1, q_2)\\ the factors reported and used at \\t\\ are
\\\min(\max(A\_{it}, Q\_{q_1}), Q\_{q_2})\\, \\Q_q\\ the quantile (type
7 of [`stats::quantile()`](https://rdrr.io/r/stats/quantile.html)) of
the factors of the respondents of \\t\\; the products run on the factors
before the cut. The weighted mean is \$\$\hat\mu_t = \frac{\sum\_{i:
R\_{it} = 1,\\ y\_{it} \textrm{ seen}} w\_{it}\\ y\_{it}}{\sum\_{i:
R\_{it} = 1,\\ y\_{it} \textrm{ seen}} w\_{it}}\$\$ (`est`); `raw` is
the same with \\b_i\\ for \\w\_{it}\\.

`coef` reports \\\hat\gamma_t\\ with the standard errors of the sandwich
\\A^{-1} B A^{-1}\\, \\A = \sum\_{E_t} b_i p\_{it} (1 - p\_{it}) x_i
x_i^\top\\ and \\B = \frac{m}{m - 1} \sum\_{E_t} (u_i - \bar u)(u_i -
\bar u)^\top\\, \\u_i = b_i x_i (R\_{it} - p\_{it})\\, \\m\\ the persons
eligible (each person a first-stage unit: the baseline design is not
used).

## Diagnostics

`per` reports for each period the persons eligible and responding, the
weighted response rate `rate` \\= \bar r_t\\, the weighted share `cum`
\\= \sum_i b_i R\_{it} / \sum_i b_i\\ of the baseline sample that
responds, and of the weights \\w\_{it}\\ of its \\n_t\\ respondents
Kish's (1965) design effect, effective size and coefficient of
variation: \$\$\mathrm{deff} = \frac{n_t \sum_i w\_{it}^2}{(\sum_i
w\_{it})^2}, \qquad n\_{\mathrm{eff}} = \frac{n_t}{\mathrm{deff}},
\qquad \mathrm{cv} = 100 \sqrt{\mathrm{deff} - 1}\$\$ (`cv` is 0 when
\\\mathrm{deff} - 1 \< 10^{-12}\\: equal weights). `bal` gives for each
period and column \\k\\ of the design matrix the baseline mean \\m\_{0k}
= \sum_i b_i x\_{ik} / \sum_i b_i\\ (`base`), the respondents' means
with the weights \\b_i\\ (`raw`) and \\w\_{it}\\ (`adj`), and both as
standardised differences \$\$\mathrm{smd} = \frac{m -
m\_{0k}}{\mathrm{sd}\_{0k}}, \qquad \mathrm{sd}\_{0k}^2 = \frac{\sum_i
b_i (x\_{ik} - m\_{0k})^2}{\sum_i b_i}\$\$ (`smd0`, `smd1`; a value
within \\10^{-12}\\ of 0 is given as 0; `NA` for a constant column):
`smd1` near 0 says the weights restore the baseline distribution of that
covariate, not that attrition is ignorable. `rr` gives \\\sum b_i
R\_{it} / \sum b_i\\ among those eligible by each level of a text,
factor or logical covariate and, for a numeric one, at or below
(`"low"`) and above (`"high"`) its baseline median.

## Worst-case bounds

Without any assumption on the persons lost, an outcome known to lie
between \\y_0\\ and \\y_1\\ (`rng`; 0 and 1 for an outcome of 0 and 1)
has \\\mu_t\\ between \$\$L_t = c_t \bar y_t + (1 - c_t) y_0 \quad
\textrm{and} \quad U_t = c_t \bar y_t + (1 - c_t) y_1,\$\$ \\c_t\\ the
weighted share of the baseline sample whose outcome is observed at \\t\\
and \\\bar y_t\\ their weighted mean (`raw`), weights \\b_i\\: the
worst-case bounds of Manski (2003, ch. 1; Horowitz and Manski 2000), of
width \\(1 - c_t)(y_1 - y_0)\\. Each bound is the weighted mean over the
baseline sample of \\v_i\\, the outcome with \\y_0\\ (or \\y_1\\) in
place of a value not observed, and `blo` and `bhi` are \$\$\max(L_t -
z\\ \mathrm{se}(L_t),\\ y_0), \quad \min(U_t + z\\ \mathrm{se}(U_t),\\
y_1), \qquad \mathrm{se}^2 = \frac{n}{n - 1} \frac{\sum_i b_i^2 (v_i -
\bar v)^2}{(\sum_i b_i)^2},\$\$ \\\bar v\\ the bound and \\z\\ the
normal quantile at \\(1 + \mathtt{level}) / 2\\: the standard error of a
weighted mean of independent persons (the baseline design is not used),
and an interval that covers the whole identified range with at least
that confidence in large samples.

## Assumptions

The weighted respondents represent the baseline sample if attrition is
ignorable given `x` (at each period, response is independent of the
outcomes given the baseline covariates, among those eligible), if every
\\p\_{it} \> 0\\, and if the response model is right (`"logit"`) or
response is unrelated to the outcome within classes (`"class"`). None of
this can be checked from the data: `est` moves towards \\\mu_t\\ only as
far as `x` explains both response and outcome. The bounds need only the
range of the outcome. All quantities are conditional on the baseline
sample: non-response at the first period is outside this function.

## Edge cases

Persons who do not respond in the first period are left out and counted
in `ndrop`. Missing values: `id` and `time` must be complete; a missing
`resp` is no response; a missing `y` is an outcome not observed; the
baseline rows of `x` and `base` must be complete. Numeric periods are in
their order, other periods sorted as text.

Errors: `d` not a data frame, or with no rows; a column name that is not
one piece of text, or names no column; a person with two rows in one
period; fewer than two periods; `resp` other than 0, 1, `TRUE`, `FALSE`
or missing; neither `resp` nor `y`; no respondent in the first period;
baseline covariates or weights missing, weights not positive; a response
model that does not converge (a covariate that separates the
respondents: use fewer covariates or `meth = "class"`); `trim` not two
increasing numbers from 0 to 1; `rng` not two increasing numbers, or not
holding every `y`; `level` outside 0 to 1.

## Relation to other software

The fitted probabilities are those of
`stats::glm(R ~ x, binomial, weights = b)` among those eligible, period
by period, and the weights their inverse products. For weights from a
propensity already estimated see
[`cipw()`](https://rootcoder007.github.io/crimlab/reference/cipw.md).

## References

Robins, J. M., Rotnitzky, A. and Zhao, L. P. (1995). Analysis of
semiparametric regression models for repeated outcomes in the presence
of missing data. *Journal of the American Statistical Association*,
90(429), 106-121.
[doi:10.1080/01621459.1995.10476493](https://doi.org/10.1080/01621459.1995.10476493)

Fitzgerald, J., Gottschalk, P. and Moffitt, R. (1998). An analysis of
sample attrition in panel data: the Michigan Panel Study of Income
Dynamics. *Journal of Human Resources*, 33(2), 251-299.
[doi:10.2307/146433](https://doi.org/10.2307/146433)

Horowitz, J. L. and Manski, C. F. (2000). Nonparametric analysis of
randomized experiments with missing covariate and outcome data. *Journal
of the American Statistical Association*, 95(449), 77-84.
[doi:10.1080/01621459.2000.10473902](https://doi.org/10.1080/01621459.2000.10473902)

Manski, C. F. (2003). *Partial Identification of Probability
Distributions*. Springer, New York.
[doi:10.1007/b97478](https://doi.org/10.1007/b97478)

Kish, L. (1965). *Survey Sampling*. Wiley, New York. ISBN
978-0-471-48900-9.

## See also

[`wdlng()`](https://rootcoder007.github.io/crimlab/reference/wdlng.md)
for the person-period form,
[`cipw()`](https://rootcoder007.github.io/crimlab/reference/cipw.md) and
[`smdbal()`](https://rootcoder007.github.io/crimlab/reference/smdbal.md)
for weights from a propensity already estimated,
[`mnarsn()`](https://rootcoder007.github.io/crimlab/reference/mnarsn.md)
for the sensitivity of a comparison to outcomes missing not at random,
[`svyglr()`](https://rootcoder007.github.io/crimlab/reference/svyglr.md).

## Examples

``` r
set.seed(1)
n <- 300
p <- data.frame(id = rep(1:n, 3), wave = rep(1:3, each = n),
                age = rep(round(runif(n, 16, 60)), 3),
                sex = rep(sample(c("f", "m"), n, TRUE), 3))
p$arrest <- rbinom(3 * n, 1, 0.3 - 0.003 * (p$age - 16))
# the young leave more often, and stay out
gone <- rbinom(n, 1, plogis(-1.5 - 0.04 * (p$age[1:n] - 38)))
gone3 <- pmax(gone, rbinom(n, 1, 0.15))
p$arrest[p$wave == 2 & gone == 1] <- NA
p$arrest[p$wave == 3 & gone3 == 1] <- NA
r <- panatt(p, "id", "wave", x = c("age", "sex"), y = "arrest")
r$per
#>   time elig resp      rate       cum     effn     deff       cv  ny       raw
#> 1    1  300  300 1.0000000 1.0000000 300.0000 1.000000 0.000000 300 0.2433333
#> 2    2  300  233 0.7766667 0.7766667 230.7137 1.009910 9.954685 233 0.2103004
#> 3    3  233  200 0.8583691 0.6666667 198.4011 1.008059 8.977250 200 0.2050000
#>         est        lo        hi        blo       bhi
#> 1 0.2433333 0.2433333 0.2433333 0.19469647 0.2919702
#> 2 0.2115962 0.1633333 0.3866667 0.12143216 0.4418654
#> 3 0.2046960 0.1366667 0.4700000 0.09773231 0.5265717
r$bal
#>   time term     base        raw        adj        smd0          smd1
#> 1    2  age 37.55333 38.6523605 37.5335950  0.09105999 -0.0016354204
#> 2    2 sexm  0.46000  0.4463519  0.4596286 -0.02738391 -0.0007451192
#> 3    3  age 37.55333 38.4200000 37.4933438  0.07180774 -0.0049704360
#> 4    3 sexm  0.46000  0.4400000  0.4611841 -0.04012862  0.0023757565
try(panatt(p, "id", "wave"))
#> Error : panatt: give `resp`, the response column, or `y`, whose missing values mark no response.
```
