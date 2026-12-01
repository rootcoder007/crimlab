# Cut-off for a target cost ratio or a cap on the share flagged

Finds the cut on a risk score (a case is flagged when its score exceeds
the cut) that delivers what the stakeholders asked for: a target ratio
of the cost of a false negative to the cost of a false positive, a cap
on the share of cases flagged, or both; and reports the confusion table
the cut produces, for all cases and by group, with bootstrap intervals
that carry the uncertainty of choosing the cut.

## Usage

``` r
cstcut(
  score,
  y,
  ratio = NULL,
  cap = NULL,
  grp = NULL,
  mthd = c("ratio", "cost", "bayes"),
  level = 0.95,
  nboot = 0,
  seed = NULL
)

# S3 method for class 'cstcut'
print(x, digits = 4, ...)
```

## Arguments

- score:

  The risk scores: finite numbers, one per case; higher means riskier.
  Probabilities in \[0, 1\] for `mthd = "bayes"`.

- y:

  The outcomes: 0 or 1 (or `FALSE`/`TRUE`), one per case, both present.

- ratio:

  `NULL`, or the target cost ratio of a false negative to a false
  positive: one positive number.

- cap:

  `NULL`, or the largest share of cases that may be flagged: one number
  from 0 to 1.

- grp:

  `NULL`, or the group of each case, for the table by group.

- mthd:

  With `ratio`: `"ratio"` (the default), `"cost"` or `"bayes"`.

- level:

  The confidence level, strictly between 0 and 1. Default 0.95.

- nboot:

  0 (the default) for no intervals, or the number of bootstrap
  replicates.

- seed:

  `NULL` to draw from R's generator, or one whole number: the generator
  is set from it and restored afterwards.

- x:

  A result of `cstcut()`.

- digits:

  The number of significant digits printed. Default 4.

- ...:

  Not used here.

## Value

A list of class `"cstcut"`:

- cut:

  The cut chosen (`-Inf` when every case is flagged).

- cutlo, cuthi:

  Its bootstrap limits (`NaN` when `nboot` is 0).

- capped:

  `TRUE` when the cap changed the choice.

- bayes:

  \\1 / (1 + r)\\ (`NaN` without `ratio`).

- tab:

  A data frame with a row for all cases (`group` `"all"`) and, with
  `grp`, one per group: `group`, `n`, `tp`, `fp`, `tn`, `fn`, `use`,
  `tpr`, `fpr`, `ppv`, `npv`, `fpfn`, `fpt`, `loss`.

- lo, hi:

  `NULL` when `nboot` is 0; otherwise data frames of the limits: `group`
  and the eight statistics from `use` to `loss`.

- path:

  A data frame of every candidate cut on all cases: `cut`, `tp`, `fp`,
  `tn`, `fn`, `use`, `fpfn`, `loss`, `ok` (meets the cap).

- mthd, ratio, cap, level, nboot:

  As used (`ratio` and `cap` `NaN` when not given).

## Setting and notation

Cases \\i = 1, \dots, n\\ are independent draws of a score \\S\\ and an
outcome \\Y \in \\0, 1\\\\ (1 the event the tool is meant to forecast).
The rule with cut \\c\\ flags \\\hat Y_c = 1\\S \> c\\\\, with counts
\\TP(c)\\, \\FP(c)\\, \\TN(c)\\, \\FN(c)\\ and use rate \\u(c) =
(TP(c) + FP(c)) / n\\. Let \\R\_{fn}\\ and \\R\_{fp}\\ be the costs of a
false negative and of a false positive and \\r = R\_{fn} / R\_{fp}\\
(`ratio`). The candidate cuts are \\-\infty\\ (flag every case) and each
distinct score (the largest flags none): every rule of this form on
these cases is among them.

## The four choices

`mthd = "ratio"` (Berk 2019, sec. 7.1) takes the cut whose table shows
the target ratio: a rule that makes \\r\\ false positives for each false
negative treats a false negative as \\r\\ times as costly, so \$\$\hat c
= \arg\min_c \left\| \log \frac{FP(c)}{FN(c)} - \log r \right\|\$\$ over
the candidates with \\FP(c) \> 0\\ and \\FN(c) \> 0\\. \\FP(c) / FN(c)\\
does not increase with \\c\\, so the minimum is where the ratio crosses
\\r\\.

`mthd = "cost"` takes the cut of least total cost on these cases,
\$\$\hat c = \arg\min_c \\FP(c) + r \\ FN(c)\\,\$\$ the empirical risk
minimiser under the loss \\R\_{fp} = 1\\, \\R\_{fn} = r\\.

`mthd = "bayes"` uses no outcomes: for a calibrated probability \\S =
\Pr(Y = 1 \mid X)\\, flagging costs \\(1 - S) R\_{fp}\\ in expectation
and not flagging \\S R\_{fn}\\, so the cost-minimising rule flags when
\$\$S \> c_B = \frac{R\_{fp}}{R\_{fp} + R\_{fn}} = \frac{1}{1 + r}.\$\$
The result always reports \\c_B\\ (`bayes`) next to the cut chosen: a
`"cost"` cut far from it says the score is not calibrated (see
[`rskval()`](https://rootcoder007.github.io/crimlab/reference/rskval.md),
[`plotcal()`](https://rootcoder007.github.io/crimlab/reference/plotcal.md)).

With `ratio = NULL`, the cut is the lowest one that meets the cap
(`mthd` is then `"cap"`): \\\hat c = \min\\c: u(c) \le \mathrm{cap}\\\\.

With both `ratio` and `cap`, the choice is made among the candidates
with \\u(c) \le \mathrm{cap}\\ (for `"bayes"`: the lowest such cut at or
above \\c_B\\); `capped` is `TRUE` when the cap changed the choice, the
conflict between a cost ratio and a resource limit of Berk (2019, sec.
7.2). Ties go to the highest cut (fewest flagged).

## The table at the cut

For all cases and for each group, at the one cut \\\hat c\\: \\u\\,
\\tpr = TP / (TP + FN)\\, \\fpr = FP / (FP + TN)\\, \\ppv = TP / (TP +
FP)\\, \\npv = TN / (TN + FN)\\, \\fpfn = FP / FN\\ (the cost ratio the
table implies), \\fpt = FP / TP\\ (false positives per true positive;
\\ppv = 1 / (1 + fpt)\\, the ceiling of Berk and Hyatt 2015) and the
cost per case in units of one false positive, \$\$\mathrm{loss} =
\frac{FP + r \\ FN}{n}\$\$ (\\r = 1\\ when `ratio` is `NULL`). The same
cut applies to every group; cuts that differ by group are
[`eqthr()`](https://rootcoder007.github.io/crimlab/reference/eqthr.md).

## Uncertainty

With `nboot > 0` the cases are resampled with replacement `nboot` times;
in each resample the cut is chosen again by the same rule (among the
scores of that resample) and its table recomputed, so the intervals
include the uncertainty of the choice. Limits are percentile limits
(quantile type 7 at \\(1 \mp \mathrm{level}) / 2\\) of the finite
replicates (for the cut itself, which moves over the scores, the order
statistics: quantile type 1); `fpfn` and `fpt` take the limits of the
shares \\FP / (FP + FN)\\ and \\FP / (FP + TP)\\, turned into odds. A
resample in which no cut qualifies is left out. The percentile interval
of a cut is a description of its sampling variation: the cut is a
non-smooth functional (it moves over the observed scores), for which
bootstrap coverage is not guaranteed. The score is taken as given:
refitting the model is not repeated (see
[`optbs()`](https://rootcoder007.github.io/crimlab/reference/optbs.md)).
Wilson intervals of the rates at a fixed cut are in
[`cnftab()`](https://rootcoder007.github.io/crimlab/reference/cnftab.md).

## Algorithm and assumptions

The scores are sorted once and the counts \\TP(c)\\, \\FP(c)\\ at every
candidate cut follow by cumulative sums (\\O(n \log n)\\); the chosen
cut is found by a scan of the candidates. The resamples are drawn by R's
generator at `seed`. The intervals assume independent cases and a score
fixed in advance; `"bayes"` assumes the score is a calibrated
probability.

## Conventions

Missing values are refused. Tied scores fall on the same side of any
cut. `"ratio"` needs a candidate with both kinds of error and refuses
otherwise. A rate with an empty denominator is `NaN`. The result does
not depend on the order of the cases. Sorting costs \\O(n \log n)\\;
each bootstrap replicate \\O(n)\\.

## What it does not do

It does not fit or recalibrate the score, does not weight the learner by
costs (Berk's own route changes the fit, by stratified sampling or case
weights; this function moves the cut of a given score, which changes the
classes but not the ranking), and does not choose the cost ratio: that
is a decision for stakeholders.

## References

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Berk, R. and Hyatt, J. (2015). Machine learning forecasts of risk to
inform sentencing decisions. *Federal Sentencing Reporter*, 27(4),
222-228.
[doi:10.1525/fsr.2015.27.4.222](https://doi.org/10.1525/fsr.2015.27.4.222)

Elkan, C. (2001). The foundations of cost-sensitive learning. In
*Proceedings of the Seventeenth International Joint Conference on
Artificial Intelligence (IJCAI-01)*, 973-977.

Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the
Bootstrap*. New York: Chapman and Hall.
[doi:10.1007/978-1-4899-4541-9](https://doi.org/10.1007/978-1-4899-4541-9)

## See also

[`cnftab()`](https://rootcoder007.github.io/crimlab/reference/cnftab.md)
for the table and its intervals at a given cut;
[`eqthr()`](https://rootcoder007.github.io/crimlab/reference/eqthr.md)
for cuts by group;
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md).

## Examples

``` r
set.seed(1)
y <- rbinom(500, 1, 0.2)
s <- plogis(rnorm(500, 1.5 * y - 1.8))
r <- cstcut(s, y, ratio = 5)
r$cut
#> [1] 0.245505
r$tab
#>    group   n tp  fp  tn fn   use       tpr       fpr       ppv       npv fpfn
#> tp   all 500 74 105 300 21 0.358 0.7789474 0.2592593 0.4134078 0.9345794    5
#>         fpt loss
#> tp 1.418919 0.42
cstcut(s, y, ratio = 5, cap = 0.3)$capped
#> [1] TRUE
cstcut(s, y, cap = 0.1, nboot = 99, seed = 1)$cuthi
#> [1] 0.564444
```
