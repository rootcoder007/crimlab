# Confusion table read by row and by column, for K classes

Cross-tabulates the actual class of each case against the class forecast
for it and reads the table both ways (Berk 2019, sec. 5.4): by row, the
classification accuracy of each actual class (how often cases of that
class were forecast correctly; its complement is the false negative or
false positive rate); by column, the forecasting accuracy of each
forecast class (how often that forecast was right). It adds the base
rate and the use (selection) rate of each class, the ratio of the two
kinds of error for every pair of classes (the relative cost of the
errors that the table implies), the skill of each forecast against
forecasting that class for everyone, the mean loss under a loss matrix,
Wilson or bootstrap intervals, and, with `grp`, the same for each group
with the differences from a base group.

## Usage

``` r
cnftab(
  y,
  pred,
  grp = NULL,
  loss = NULL,
  base = 1,
  level = 0.95,
  nboot = 0,
  seed = NULL
)

# S3 method for class 'cnftab'
print(x, digits = 4, ...)
```

## Arguments

- y:

  The actual class of each case: numbers, text, a factor or
  `TRUE`/`FALSE`, no missing values.

- pred:

  The class forecast for each case, in the labels of `y`.

- grp:

  `NULL`, or the group of each case: labels, no missing values.

- loss:

  `NULL` for the 0-1 loss, or a K x K matrix: entry `[a, b]` the loss of
  forecasting class `b` for a case of class `a`, non-negative, 0 on the
  diagonal.

- base:

  The group the differences are taken against: its label or its position
  from 1. Default 1, the first group.

- level:

  The confidence level, strictly between 0 and 1. Default 0.95.

- nboot:

  0 (the default) for Wilson and Newcombe intervals, or the number of
  bootstrap replicates for percentile intervals.

- seed:

  `NULL` to draw from R's generator (so that
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes the draws),
  or one whole number: the generator is set from it and restored
  afterwards.

- x:

  A result of `cnftab()`.

- digits:

  The number of decimals printed. Default 4.

- ...:

  Not used here.

## Value

A list of class `"cnftab"`:

- tab:

  The table of counts, rows the actual class and columns the forecast;
  with `grp`, a named list of one table per group.

- cls:

  A data frame with one row per group and class: `group` (`"all"`
  without `grp`), `class`, `n` (cases of the class), `nf` (cases
  forecast in it), `base`, `use`, `cacc`, `facc`, each followed by its
  limits (`baselo`, `basehi`, ...), `cerr`, `ferr`, `fpt`, and `skill`
  with `skilllo`, `skillhi`.

- pair:

  A data frame with one row per group and pair of classes: `group`, `a`,
  `b`, `nab` (actual `a` forecast `b`), `nba`, `ratio` (`nab / nba`),
  `lo`, `hi`.

- sum:

  A data frame with one row per group: `group`, `n`, `acc`, `acclo`,
  `acchi`, `err`, `loss`, `losslo`, `losshi`, `lossk`, `skill`,
  `skilllo`, `skillhi`.

- dif:

  `NULL` with one group; otherwise a data frame with one row per other
  group, statistic (`stat`: `"base"`, `"use"`, `"cacc"`, `"facc"`) and
  class: `est` (the group's value minus the base group's), `lo`, `hi`.

- lev:

  The class labels.

- base:

  The base group's label.

- ci:

  `"wilson"` or `"bootstrap"`.

- level, nboot:

  As given.

## Setting and notation

Cases \\i = 1, \dots, n\\ are taken as independent draws of a pair
(actual class \\Y\\, forecast class \\\hat Y\\) with values in the
classes \\1, \dots, K\\; the forecasts are fixed functions of the cases
(the tool is not refitted). The table is \\n\_{ab} = \\\\i: Y_i = a,
\hat Y_i = b\\\\, rows the actual class and columns the forecast, with
margins \\n\_{a\cdot}\\, \\n\_{\cdot b}\\. The estimands and their
estimators (sample proportions) are, for class \\a\\,
\$\$\begin{aligned} \mathrm{base}\_a &= \Pr(Y = a), &
\widehat{\mathrm{base}}\_a &= n\_{a\cdot} / n, \\ \mathrm{use}\_a &=
\Pr(\hat Y = a), & \widehat{\mathrm{use}}\_a &= n\_{\cdot a} / n, \\
\mathrm{cacc}\_a &= \Pr(\hat Y = a \mid Y = a), &
\widehat{\mathrm{cacc}}\_a &= n\_{aa} / n\_{a\cdot}, \\ \mathrm{facc}\_a
&= \Pr(Y = a \mid \hat Y = a), & \widehat{\mathrm{facc}}\_a &= n\_{aa} /
n\_{\cdot a}, \end{aligned}\$\$ with \\\mathrm{cerr}\_a = 1 -
\mathrm{cacc}\_a\\ and \\\mathrm{ferr}\_a = 1 - \mathrm{facc}\_a\\. With
two classes, negative (first) and positive (second), `cerr` of the
negative class is the false positive rate, `cerr` of the positive class
the false negative rate, `cacc` the specificity and the sensitivity, and
`facc` the negative and the positive predictive value. Overall,
\\\mathrm{acc} = \sum_a n\_{aa} / n\\ and `err` is its complement.

## Error ratios (implied relative costs)

For classes \\a\\ before \\b\\, `ratio` is \$\$r\_{ab} =
\frac{n\_{ab}}{n\_{ba}}, \quad \text{estimating} \quad \frac{\Pr(Y = a,
\hat Y = b)}{\Pr(Y = b, \hat Y = a)}.\$\$ With classes 0 and 1 this is
false positives over false negatives. A procedure that accepts \\r\\
false positives for each false negative behaves as if a false negative
cost \\r\\ times a false positive (Berk 2019, secs. 5.3 and 7.1): the
ratio is the cost ratio of false negatives to false positives implied by
the table, to be compared with the ratio the stakeholders asked for. It
is `Inf` when \\n\_{ba} = 0 \< n\_{ab}\\ and `NaN` when both are 0.

## Loss and skill

With loss matrix \\L\\ (\\L\_{ab}\\ the loss of forecasting \\b\\ for a
case of class \\a\\; the 0-1 loss when `loss` is `NULL`), the mean loss
and the least mean loss of one forecast for everyone are
\$\$\mathrm{loss} = \frac{1}{n} \sum\_{a,b} n\_{ab} L\_{ab}, \qquad
\mathrm{lossk} = \min_b \frac{1}{n} \sum_a n\_{a\cdot} L\_{ab}, \qquad
\mathrm{skill} = 1 - \frac{\mathrm{loss}}{\mathrm{lossk}}.\$\$ Under the
0-1 loss, `loss` is `err` and `lossk` is one minus the largest base
rate: the error of forecasting the modal class for everyone. `skill` is
positive when the forecasts do better than that, and can be very
negative for a tool tuned to unequal costs when it is judged by the 0-1
loss. By class, the skill of forecast \\a\\ compares its forecasting
error with the error of forecasting \\a\\ for every case, which is \\1 -
\mathrm{base}\_a\\: \$\$\mathrm{skill}\_a = 1 - \frac{1 -
\widehat{\mathrm{facc}}\_a}{1 - \widehat{\mathrm{base}}\_a}.\$\$

## Wrong forecasts per right forecast

For forecast class \\a\\, `fpt` is the number of wrong forecasts of
\\a\\ for each right one, \$\$\mathrm{fpt}\_a = \frac{n\_{\cdot a} -
n\_{aa}}{n\_{aa}}, \qquad \widehat{\mathrm{facc}}\_a = \frac{1}{1 +
\mathrm{fpt}\_a}.\$\$ With two classes it is false positives per true
positive. The identity is the ceiling Berk and Hyatt (2015) point to: a
tool tuned to accept \\r\\ false positives for each true positive cannot
have a forecasting accuracy of the positive class above \\1 / (1 + r)\\
(one third for \\r = 2\\), whatever the learner. `fpt` is `Inf` for a
class forecast but never rightly, `NaN` for one never forecast.

## Intervals

With `nboot = 0`, each proportion \\x / m\\ above (`base`, `use`,
`cacc`, `facc`, `acc`) has the Wilson (1927) score interval at normal
quantile \\z = \Phi^{-1}((1 + \mathrm{level}) / 2)\\: \$\$\frac{x + z^2
/ 2}{m + z^2} \pm \frac{z}{m + z^2} \sqrt{\frac{x (m - x)}{m} +
\frac{z^2}{4}},\$\$ the set of \\p\\ with \\(x - m p)^2 \le z^2 m p (1 -
p)\\; for `cacc` and `facc` it is conditional on the margin \\m\\. The
ratio \\r\_{ab}\\ is the odds \\\pi / (1 - \pi)\\ of \\\pi = n\_{ab} /
(n\_{ab} + n\_{ba})\\, a binomial proportion given the number of errors
of the pair: its limits are the odds of the Wilson limits of \\\pi\\.
The skills and the loss have no interval (`NaN`). A difference between a
group and the base group has Newcombe's (1998) hybrid score interval
(his method 10): with \\(l_1, u_1)\\, \\(l_2, u_2)\\ the Wilson limits
of the two proportions \\p_1\\, \\p_2\\, \$\$\Big(p_1 - p_2 -
\sqrt{(p_1 - l_1)^2 + (u_2 - p_2)^2}, \\ p_1 - p_2 + \sqrt{(u_1 -
p_1)^2 + (p_2 - l_2)^2}\Big).\$\$ These intervals are asymptotic (score
intervals keep close to nominal coverage for small \\m\\); they are not
simultaneous.

With `nboot > 0`, all intervals (the skills and the loss included) are
percentile bootstrap intervals (Efron and Tibshirani 1993): the cases of
each group are resampled with replacement `nboot` times, separately by
group (group sizes fixed), every statistic is recomputed, and the limits
are the \\(1 - \mathrm{level}) / 2\\ and \\(1 + \mathrm{level}) / 2\\
quantiles (type 7 of
[`stats::quantile()`](https://rdrr.io/r/stats/quantile.html)) of the
finite replicates; for a ratio the quantiles are taken of \\\pi\\ and
turned into odds. Resampling cases is drawing the \\K^2\\ cell counts
from a multinomial distribution with the observed shares, which is how
it is computed. A replicate with an empty denominator is left out of
that statistic. The bootstrap treats the forecasts as given: it does not
carry the uncertainty of fitting the tool (see
[`optbs()`](https://rootcoder007.github.io/crimlab/reference/optbs.md)
for that).

## Algorithm and assumptions

One pass tabulates the \\K \times K\\ counts of each group; every
statistic is a closed form of the counts; a bootstrap replicate is a
multinomial draw of the cells from R's generator at `seed` (restored
afterwards). Nothing is iterated. The intervals assume the cases are
independent draws and the forecasts fixed (see Setting); with clustered
cases (several per person or officer) they are too narrow.

## Conventions

Missing values are refused. Classes are the union of the values of `y`
and `pred`: a factor's levels in their order (those of `y` first),
otherwise sorted as text, byte by byte (so `"10"` before `"2"`; use a
factor for another order); a class never forecast has `facc` `NaN`, one
never observed `cacc` `NaN`. Groups are ordered the same way. The result
does not depend on the order of the cases. Computing time is linear in
`n` plus `nboot` times \\K^2\\ per group.

## What it does not do

It does not choose a cut-off (see
[`cstcut()`](https://rootcoder007.github.io/crimlab/reference/cstcut.md)),
measure discrimination or calibration of a score (see
[`rskval()`](https://rootcoder007.github.io/crimlab/reference/rskval.md),
[`lnroc()`](https://rootcoder007.github.io/crimlab/reference/lnroc.md)),
or test whether the groups differ; it does not say which of the rates
ought to be equal between groups, and when base rates differ they cannot
all be
([`impfpr()`](https://rootcoder007.github.io/crimlab/reference/impfpr.md)).
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md)
gives the two-class rates with ratios to a base group and
[`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md)
the differences in flagging; `cnftab()` adds the reading by column for
any number of classes, the error ratios, the skill and the loss. With
two classes its `cacc`, `facc` and Wilson limits equal `tnr`/`tpr` and
`npv`/`ppv` of
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md).

## References

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Berk, R. and Hyatt, J. (2015). Machine learning forecasts of risk to
inform sentencing decisions. *Federal Sentencing Reporter*, 27(4),
222-228.
[doi:10.1525/fsr.2015.27.4.222](https://doi.org/10.1525/fsr.2015.27.4.222)

Wilson, E. B. (1927). Probable inference, the law of succession, and
statistical inference. *Journal of the American Statistical
Association*, 22(158), 209-212.
[doi:10.1080/01621459.1927.10502953](https://doi.org/10.1080/01621459.1927.10502953)

Newcombe, R. G. (1998). Interval estimation for the difference between
independent proportions: comparison of eleven methods. *Statistics in
Medicine*, 17(8), 873-890.
[doi:10.1002/(SICI)1097-0258(19980430)17:8\<873::AID-SIM779\>3.0.CO;2-I](https://doi.org/10.1002/%28SICI%291097-0258%2819980430%2917%3A8%3C873%3A%3AAID-SIM779%3E3.0.CO%3B2-I)

Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the
Bootstrap*. New York: Chapman and Hall.
[doi:10.1007/978-1-4899-4541-9](https://doi.org/10.1007/978-1-4899-4541-9)

## See also

[`cstcut()`](https://rootcoder007.github.io/crimlab/reference/cstcut.md)
for the cut that gives a wanted ratio;
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md),
[`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md)
and
[`impfpr()`](https://rootcoder007.github.io/crimlab/reference/impfpr.md)
for two-class fairness tables;
[`eqthr()`](https://rootcoder007.github.io/crimlab/reference/eqthr.md)
and
[`eqbase()`](https://rootcoder007.github.io/crimlab/reference/eqbase.md)
for remedies.

## Examples

``` r
set.seed(1)
y <- rbinom(400, 1, 0.2)
p <- as.integer(plogis(rnorm(400, 2 * y - 1.5)) > 0.4)
r <- cnftab(y, p)
r
#> Actual class by row, forecast by column
#>             0        1   n   cacc
#> 0    283.0000  45.0000 328 0.8628
#> 1     14.0000  58.0000  72 0.8056
#> nf   297.0000 103.0000 400       
#> facc   0.9529   0.5631           
#> errors 0 as 1 : 1 as 0 = 3.2143
#> accuracy 0.8525, loss 0.1475, skill 0.1806
#> Intervals: wilson, level 0.95
r$pair
#>   group a b nab nba    ratio       lo       hi
#> 1   all 0 1  45  14 3.214286 1.779717 5.805212
g <- rep(c("a", "b"), 200)
cnftab(y, p, g)$dif
#>   group stat class         est          lo         hi
#> 1     b base     0  0.01000000 -0.06559273 0.08550591
#> 2     b base     1 -0.01000000 -0.08550591 0.06559273
#> 3     b  use     0  0.01500000 -0.07050749 0.10022853
#> 4     b  use     1 -0.01500000 -0.10022853 0.07050749
#> 5     b cacc     0  0.03216211 -0.04312819 0.10772535
#> 6     b cacc     1  0.10038610 -0.08613200 0.27753751
#> 7     b facc     0  0.02789116 -0.02323189 0.08234940
#> 8     b facc     1  0.07169811 -0.11657683 0.25253056
```
