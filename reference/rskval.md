# Validation of a risk score: discrimination, Brier score, calibration

How well does a risk score (an actuarial tool's level, a predicted
probability of reconviction or of failing to appear) separate the cases
that had the outcome from those that did not, and, when it is a
probability, do the outcomes happen as often as it says? `rskval()`
gives the area under the ROC curve with DeLong's variance, overall and
by group, the test that two groups' areas are equal, the paired test of
two scores on the same cases, the Brier score with Murphy's
decomposition and its reference values, the calibration intercept and
slope, calibration in the large, the expected and maximum calibration
errors, the Hosmer-Lemeshow statistic, the table behind a calibration
plot, the outcome rates in risk bands, and sensitivity, specificity and
the predictive values at given cuts with a cost-weighted error. The
outcome is given as 0/1, or as a time and an event indicator with a
horizon. Report the table at the cut in use as well as the area:
discrimination alone does not show the costs of the two kinds of error
(Berk 2019, sec. 5.4).

## Usage

``` r
rskval(
  score,
  y = NULL,
  grp = NULL,
  w = NULL,
  score2 = NULL,
  bins = 10,
  cut = NULL,
  cuts = NULL,
  cost = 1,
  time = NULL,
  event = NULL,
  at = NULL,
  cens = c("ipcw", "drop"),
  prob = NULL,
  alt = NULL,
  level = 0.95
)

# S3 method for class 'rskval'
print(x, ...)

# S3 method for class 'rskval'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- score:

  The score of each case: finite numbers, none missing; higher means
  more risk.

- y:

  The outcome of each case: 0 or 1 (or `FALSE` or `TRUE`), both present;
  `NULL` when `time`, `event` and `at` give it.

- grp:

  `NULL` or the group of each case: labels.

- w:

  `NULL` or the number of cases each row stands for: positive numbers.

- score2:

  `NULL` or a second score of the same cases, compared with `score` by
  the paired test.

- bins:

  The number of bins: one whole number from 2 (default 10).

- cut:

  `NULL` or the cuts at which to classify: finite numbers.

- cuts:

  `NULL` or the limits between risk bands: increasing finite numbers.

- cost:

  The cost of a missed outcome relative to a false alarm: one positive
  number (default 1).

- time, event, at:

  `NULL`, or the time of each case (finite numbers from 0), whether it
  ended in the event (1 or `TRUE`) or was censored (0 or `FALSE`), and
  the horizon (one positive number): the outcome is the event by `at`.

- cens:

  With a horizon, `"ipcw"` (the default) to weight for the cases
  censored before it, or `"drop"` to leave them out.

- prob:

  `NULL` (the score is taken as a probability when every value lies in 0
  to 1), or `TRUE` or `FALSE` to say whether it is one. The Brier score
  and the calibration measures are computed for probabilities only.

- alt:

  `NULL` or another measure of the same cases (a count or any number,
  such as later contacts, days in custody, a need): finite numbers, one
  per case. Its mean is given by bin of the score and group (`alt`,
  `altdif`): the label-choice audit below.

- level:

  The confidence level of the intervals: one number strictly between 0
  and 1. Default `0.95`.

- x:

  A result of `rskval()`.

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html); passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html) by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- main:

  `NULL` (a default title) or one string.

- col:

  `NULL` (the palette) or colours, one per group drawn.

- pal:

  `NULL` (the session palette, see
  [`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md))
  or a palette name for
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

## Value

An object of class `rskval`, a list of data frames with the group in
`grp` (`"all"` for all cases, then one row per group): `auc` (`grp`,
`n`, `n1`, `n0`, the cases with and without the outcome, `auc`, `se`,
`lo`, `hi`); `dif`, `NULL` without `grp`, otherwise one row per pair of
groups (`g1`, `g2`, `dif`, the first area less the second, `se`, `z`,
`p`); `pair`, `NULL` without `score2`, otherwise (`grp`, `auc1`, `auc2`,
`dif`, `se`, `z`, `p`); `brier` (`grp`, `brier`, `rel`, `res`, `unc`,
`zero`, `scaled`) and `cal` (`grp`, `int`, `intlo`, `inthi`, `slope`,
`slopelo`, `slopehi`, `citl`, `citllo`, `citlhi`, `oe`, `ece`, `mce`,
`hl`, `hldf`, `hlp`), both `NULL` when the score is not a probability;
`tab`, one row per group and bin (`grp`, `bin`, `n`, `events`, `pred`,
the mean score, `obs`, the outcome rate, `lo`, `hi`); `thr`, `NULL`
without `cut`, otherwise one row per group and cut (`grp`, `cut`, `tp`,
`fp`, `tn`, `fn`, then `sens`, `spec`, `ppv` and `npv` each followed by
its interval, as `senslo`, `senshi`, and `cerr`); `band`, `NULL` without
`cuts`, otherwise one row per group and band (`grp`, `band`, `n`,
`events`, `pred`, `obs`, `lo`, `hi`); `alt`, `NULL` without `alt`,
otherwise one row per group and bin of `tab` for all cases (`grp`,
`bin`, `n`, `mean`, `se`, `lo`, `hi`); `altdif`, `NULL` without `alt` or
`grp`, otherwise one row per pair of groups and bin (`bin`, `g1`, `g2`,
`dif`, the first mean less the second, `se`, `z`, `p`); and `n`, `prob`,
`bins`, `cost`, `at`, `cens` (both `NULL` without a horizon) and
`level`. A measure that cannot be computed in a group is `NA`.

## Details

[`print()`](https://rdrr.io/r/base/print.html) gives the areas under the
curve, their differences, the risk bands, the Brier score and the
calibration. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
draws the observed rate in each bin of the score against its mean
prediction, with its interval, one line per group (the groups only when
there are several), the diagonal for probabilities; it returns the rows
drawn invisibly.

## Setting and notation

Case \\i = 1, \dots, N\\ has the score \\s_i\\ (higher means more risk),
the outcome \\y_i \in \\0, 1\\\\, a count \\w_i \> 0\\ (`w`, 1 when not
given: the number of identical cases the row stands for) and a group.
Sums over cases are weighted by \\w_i\\ throughout, so every result is
that of the rows repeated \\w_i\\ times; \\m = \sum_i w_i y_i\\ cases
have the outcome, \\n = \sum_i w_i (1 - y_i)\\ do not, \\N = m + n\\.
When every score lies in 0 to 1 (or `prob = TRUE`) it is read as a
probability \\p_i = s_i\\ of the outcome. Everything is computed for all
cases (`grp` `"all"`) and again within each group. The scores are taken
as fixed, the outcomes as independent draws.

## Discrimination

The estimand is \\A = P(s_i \> s_j) + \frac12 P(s_i = s_j)\\ for a
random case \\i\\ with the outcome and \\j\\ without. Its estimate is
the Mann-Whitney statistic (Hanley and McNeil 1982) \$\$\hat A =
\frac{1}{m n} \sum\_{i : y_i = 1} \sum\_{j : y_j = 0} w_i w_j\\
\psi(s_i, s_j), \qquad \psi(a, b) = \begin{cases} 1 & a \> b \\ \tfrac12
& a = b \\ 0 & a \< b. \end{cases}\$\$ With the components \$\$V\_{10,i}
= \frac1n \sum\_{j : y_j = 0} w_j\\ \psi(s_i, s_j), \qquad V\_{01,j} =
\frac1m \sum\_{i : y_i = 1} w_i\\ \psi(s_i, s_j),\$\$ DeLong, DeLong and
Clarke-Pearson (1988) estimate \$\$\widehat{\mathrm{var}}(\hat A) =
\frac{S\_{10}}{m} + \frac{S\_{01}}{n}, \quad S\_{10} = \frac{\sum\_{i :
y_i = 1} w_i (V\_{10,i} - \hat A)^2}{m - 1}, \quad S\_{01} =
\frac{\sum\_{j : y_j = 0} w_j (V\_{01,j} - \hat A)^2}{n - 1}\$\$ (`NA`
unless \\m \> 1\\ and \\n \> 1\\). The interval is on the logit scale,
\$\$\mathrm{expit}\Big(\mathrm{logit}\\\hat A \pm z\_{(1 + level)/2}\\
\frac{\mathrm{se}}{\hat A (1 - \hat A)}\Big),\$\$ `NA` when \\\hat A\\
is 0 or 1. Two groups \\g, h\\ are independent samples: `dif` gives
\\\hat A_g - \hat A_h\\ with standard error
\\(\widehat{\mathrm{var}}\_g + \widehat{\mathrm{var}}\_h)^{1/2}\\ and a
two-sided normal test of equal areas. For a second score on the same
cases (`score2`), `pair` gives \\\hat A_1 - \hat A_2\\ with the variance
above computed from the differences \\V^{(1)}\_{10,i} -
V^{(2)}\_{10,i}\\ and \\V^{(1)}\_{01,j} - V^{(2)}\_{01,j}\\ centred at
the difference of the areas, which is DeLong's \\L S L^\top\\ for the
contrast \\L = (1, -1)\\, and the normal test. The sums are taken over
the sorted distinct scores with cumulative counts, in order \\N \log N\\
(the midrank identity of Sun and Xu 2014); no matrix of pairs is formed.
The area does not depend on the base rate, and it is not a measure of
fairness by itself: groups can have equal areas and unequal error rates
at any cut.

## Brier score

For probabilities, \\\mathrm{BS} = \frac1N \sum_i w_i (p_i - y_i)^2\\
(Brier 1950). With the cases in bins \\b\\ of \\n_b\\ cases, mean score
\\\bar p_b\\ and outcome rate \\\bar o_b\\, and \\\bar o = m / N\\,
Murphy (1973) splits it into \$\$\mathrm{rel} = \frac1N \sum_b n_b (\bar
p_b - \bar o_b)^2, \quad \mathrm{res} = \frac1N \sum_b n_b (\bar o_b -
\bar o)^2, \quad \mathrm{unc} = \bar o (1 - \bar o),\$\$ and
\\\mathrm{BS} = \mathrm{rel} - \mathrm{res} + \mathrm{unc}\\ exactly
when every bin holds one value of the score (at most `bins` distinct
values); with more values the bins pool neighbouring scores and the
identity holds for the binned score only. Two reference forecasts stand
beside it: `unc` is the Brier score of the cohort rate \\\bar o\\ given
to everyone, and `zero`, equal to \\\bar o\\, that of the forecast 0 for
everyone. `scaled` is \\1 - \mathrm{BS} / \mathrm{unc}\\, the share of
the uncertainty the score removes (0 for the cohort rate, negative for a
worse forecast).

## Calibration

The model \\\mathrm{logit}\\ P(y_i = 1) = a + b\\ \mathrm{logit}\\ p_i\\
(Cox 1958) has \\a = 0\\, \\b = 1\\ for a calibrated score; \\b \< 1\\
says the scores are too extreme. `int` and `slope` are the
maximum-likelihood estimates (Newton-Raphson from 0 until every
coefficient moves by less than 1e-10, at most 100 steps), with Wald
intervals \\\hat a \pm z\\ \mathrm{se}\\ from the inverse information
\\(X^\top W X)^{-1}\\, \\W = \mathrm{diag}\\w_i \hat\pi_i (1 -
\hat\pi_i)\\\\. `citl`, calibration in the large, is \\\hat a\\ with
\\b\\ fixed at 1 (an offset). `oe` is \\\sum_i w_i y_i / \sum_i w_i
p_i\\, observed over expected. The three regressions are `NA` when a
score is exactly 0 or 1 or the likelihood has no finite maximum
(separation: taken as a coefficient past 30 in absolute value, or an
information matrix that is not positive definite). On the bins,
\$\$\mathrm{ece} = \frac1N \sum_b n_b \|\bar o_b - \bar p_b\|, \qquad
\mathrm{mce} = \max_b \|\bar o_b - \bar p_b\|, \qquad \mathrm{hl} =
\sum_b \frac{(O_b - E_b)^2}{E_b (1 - E_b / n_b)},\$\$ with \\O_b = n_b
\bar o_b\\ and \\E_b = n_b \bar p_b\\; with at most `bins` distinct
scores `ece` is the mean over cases of the gap between a score and the
outcome rate of the cases that share it. The Hosmer-Lemeshow statistic
`hl` is referred to the chi-square distribution on the number of bins
less 2 degrees of freedom (`hldf`; `hlp` is `NA` below 1); a bin
predicted exactly 0 or 1 adds 0 when it is right and infinity when not.
That reference distribution was derived for a model fitted to the same
cases by deciles of risk; the statistic depends on the bins, has little
power in small samples and rejects trivial miscalibration in large ones:
read it with the slope and the table, not alone.

## Bins, bands and cuts

With at most `bins` distinct scores every distinct score is a bin (the
levels of a tool). Otherwise a case goes to bin \\\lceil \mathrm{bins}
\cdot c_i / N - 10^{-9} \rceil\\, \\c_i\\ the number of cases with a
score at or below its own, so that the bins hold about equal numbers and
equal scores stay together; empty bins are dropped. `tab` gives per bin
the cases, the outcomes, the mean score and the outcome rate. With
`cuts` \\k_1 \< \dots \< k_K\\, `band` gives the same for the risk bands
\\s \le k_1\\, \\k_1 \< s \le k_2\\, ..., \\s \> k_K\\ (low, medium,
high). The interval of a rate of \\x\\ outcomes in \\n\\ cases is the
exact one of Clopper and Pearson (1934), \$\$\mathrm{lo} = B^{-1}(\alpha
/ 2;\\ x,\\ n - x + 1), \qquad \mathrm{hi} = B^{-1}(1 - \alpha / 2;\\
x + 1,\\ n - x),\$\$ \\B^{-1}\\ the quantile of the beta distribution
and \\\alpha = 1 - level\\ (0 at \\x = 0\\, 1 at \\x = n\\).

With `cut`, a case is predicted to have the outcome when \\s_i \> k\\
(as in
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md)).
`thr` gives per group and cut the counts \\TP, FP, TN, FN\\, the
sensitivity \\TP / (TP + FN)\\, the specificity \\TN / (TN + FP)\\, the
positive and negative predictive values \\TP / (TP + FP)\\ and \\TN /
(TN + FN)\\, each with its exact interval, and the cost-weighted error
\$\$\mathrm{cerr} = \frac{c\\ FN + FP}{c\\ (TP + FN) + FP + TN},\$\$ the
share of cases misclassified when a missed outcome weighs \\c\\ = `cost`
times a false alarm (Berk 2019); with `cost = 1` it is the error rate.
The predictive values depend on the base rate of these cases. The table
read both ways for any number of classes, and the choice of a cut for a
cost ratio, are the business of
[`cnftab()`](https://rootcoder007.github.io/crimlab/reference/cnftab.md)
and
[`cstcut()`](https://rootcoder007.github.io/crimlab/reference/cstcut.md);
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md)
compares the rates between groups.

## Outcome by a time horizon

With `time` \\t_i\\, `event` \\\delta_i\\ and one horizon `at` \\=
\tau\\ in place of `y`, the outcome is \\y_i = 1\\ for an event by the
horizon (\\\delta_i = 1\\, \\t_i \le \tau\\) and \\y_i = 0\\ for a case
still followed at the horizon without one (\\t_i \> \tau\\, or \\t_i =
\tau\\ and censored). A case censored before the horizon has no known
outcome.

`cens = "drop"` leaves those cases out and proceeds as above, as Fazel
et al. (2016) did. The cases kept are not a random sample: every early
event is kept while early censored cases, most of whom would have had no
event, are not, so the outcome rate is too high and the calibration
measures are biased towards "predicts too little"; the area is affected
less. The variances are those of the cases kept.

`cens = "ipcw"` (the default) weights each case with a known outcome by
the inverse of its probability of not being censored first (Graf et al.
1999; Uno et al. 2007): with the Kaplan-Meier estimate of remaining
uncensored just before \\u\\, \$\$\hat G(u-) = \prod\_{c \< u} \Big(1 -
\frac{q_c}{r_c}\Big), \qquad r_c = \sum_i w_i 1\\t_i \> c\\ + \sum_i w_i
1\\t_i = c,\\ \delta_i = 0\\,\$\$ over the distinct censoring times
\\c\\, \\q_c\\ the (weighted) number censored at \\c\\ (events at a time
come before censorings at it), the count of case \\i\\ becomes
\$\$w_i^\* = \frac{w_i}{\hat G(t_i-)} \\ (y_i = 1), \qquad w_i^\* =
\frac{w_i}{\hat G(\tau-)} \\ (y_i = 0),\$\$ and every estimate above is
computed with \\w^\*\\ (the area is then the cumulative/dynamic area at
\\\tau\\; the Brier score is that of Graf et al.). \\\hat G\\ is
estimated from all cases together, whatever their group or score. The
estimates are consistent when censoring is unrelated to the event time,
the score and the group. The formulas for standard errors, intervals and
tests above do not hold for estimated weights, so they are returned as
`NA` whenever a weight differs from 1 (no case censored before an event
or the horizon: then the two methods agree and the variances stand); use
`cens = "drop"` or resampling for them. `n`, `n1`, `n0` and the counts
of the tables are then sums of \\w^\*\\.

## By group

With `grp` every table is computed within each group as well. One use is
the check of Kleinberg et al. (2018) on whether strict and lenient
decision-makers select on things a score does not see: fit a model on
the cases released by the most lenient group of decision-makers, predict
for held-out released cases, and give `rskval()` those predictions,
their outcomes and the leniency group as `grp`. If stricter groups
screened out risk the score misses, their released cases fail less often
than predicted, `oe` below 1 and `citl` below 0, the more so the
stricter the group; equal calibration across the groups says they did
not. The comparison is of calibration within released cases only and
takes the cases as allotted to decision-makers as good as at random.

## Label choice

A score is validated against the outcome it was built to predict, and
that outcome is a choice of label: a recorded rearrest stands for
offending, a cost of care for a need. Where the label is recorded more
often for one group than the target is (more patrols, more contact), a
score can be calibrated for the label in every group and not for the
target (Obermeyer et al. 2019; Barocas, Hardt and Narayanan 2023, ch.
2). Two checks follow. (1) Validate the same score against each
candidate label in turn, `rskval(p, y = rearrest, grp = g)` and
`rskval(p, y = reconviction, grp = g)`, and compare `cal` (`oe`, `citl`)
and `tab` by group: calibration that holds by group for one label and
not for the other says the groups differ in how the two labels relate.
(2) Give a measure that is not 0/1 as `alt`. With the bins \\b\\ of the
score for all cases (those of `tab` for group `"all"`) and \\a_i\\ the
measure, `alt` gives for all cases and for each group \\g\\ in each bin
the count \\n\_{gb} = \sum\_{i \in g, b} w_i\\, the mean and its
standard error \$\$\bar a\_{gb} = \frac{1}{n\_{gb}} \sum\_{i \in g, b}
w_i a_i, \qquad \mathrm{se}\_{gb} = \Big(\frac{\sum\_{i \in g, b} w_i
(a_i - \bar a\_{gb})^2}{(n\_{gb} - 1)\\ n\_{gb}}\Big)^{1/2}\$\$ (the
mean `NA` in an empty cell, the standard error `NA` unless \\n\_{gb} \>
1\\) and the normal interval \\\bar a\_{gb} \pm z\\ \mathrm{se}\_{gb}\\.
`altdif` gives \\\bar a\_{gb} - \bar a\_{hb}\\ for each pair of groups
in each bin, with standard error \\(\mathrm{se}\_{gb}^2 +
\mathrm{se}\_{hb}^2)^{1/2}\\ and a two-sided normal test (independent
groups; one test per bin, no correction for their number). A higher mean
of the other measure in one group at the same score is the pattern
Obermeyer et al. found: at equal risk scores one group was sicker. The
comparison holds the score fixed, not the cases: it does not say why the
measures differ, and a measure recorded with the same bias as the label
repeats it. With weights from a horizon (`cens = "ipcw"`) the standard
errors are `NA` as above.

## Assumptions and limits

The cases are independent; `w` are counts, not sampling weights, and no
survey design enters any variance. DeLong's variance is asymptotic.
Calibration of a score on the cases it was fitted to is optimistic. The
measures describe the score on these cases; they say nothing about any
one person scored. Not offered: time-dependent areas over a range of
horizons, decision curves, smoothed calibration curves.

## Edge cases

Missing values are refused. `y` must hold both outcomes overall; a group
with one outcome only gets `NA` for the measures that need both. Equal
scores count one half in the area; all scores equal gives 0.5. Groups
are ordered by their labels sorted in the C locale. A score that is not
a probability (a level 1 to K) gets the area, `tab`, `band` and `thr`;
`brier` and `cal` are `NULL`.

## Relation to other software

`auc`, its variance and the tests are those of `pROC::auc()`,
`pROC::var(method = "delong")` and `pROC::roc.test(method = "delong")`,
paired and unpaired (pROC's default interval is symmetric, not on the
logit scale). `int`, `slope` and `citl` are
`stats::glm(y ~ qlogis(p), binomial)` and
`glm(y ~ offset(qlogis(p)), binomial)`. The intervals of rates are
[`stats::binom.test()`](https://rdrr.io/r/stats/binom.test.html)'s.

## References

Hanley, J. A. and McNeil, B. J. (1982). The meaning and use of the area
under a receiver operating characteristic (ROC) curve. *Radiology*,
143(1), 29-36.
[doi:10.1148/radiology.143.1.7063747](https://doi.org/10.1148/radiology.143.1.7063747)

DeLong, E. R., DeLong, D. M. and Clarke-Pearson, D. L. (1988). Comparing
the areas under two or more correlated receiver operating characteristic
curves: a nonparametric approach. *Biometrics*, 44(3), 837-845.
[doi:10.2307/2531595](https://doi.org/10.2307/2531595)

Sun, X. and Xu, W. (2014). Fast implementation of DeLong's algorithm for
comparing the areas under correlated receiver operating characteristic
curves. *IEEE Signal Processing Letters*, 21(11), 1389-1393.
[doi:10.1109/LSP.2014.2337313](https://doi.org/10.1109/LSP.2014.2337313)

Brier, G. W. (1950). Verification of forecasts expressed in terms of
probability. *Monthly Weather Review*, 78(1), 1-3.
[doi:10.1175/1520-0493(1950)078\<0001:VOFEIT\>2.0.CO;2](https://doi.org/10.1175/1520-0493%281950%29078%3C0001%3AVOFEIT%3E2.0.CO%3B2)

Murphy, A. H. (1973). A new vector partition of the probability score.
*Journal of Applied Meteorology*, 12(4), 595-600.
[doi:10.1175/1520-0450(1973)012\<0595:ANVPOT\>2.0.CO;2](https://doi.org/10.1175/1520-0450%281973%29012%3C0595%3AANVPOT%3E2.0.CO%3B2)

Cox, D. R. (1958). Two further applications of a model for binary
regression. *Biometrika*, 45(3-4), 562-565.
[doi:10.1093/biomet/45.3-4.562](https://doi.org/10.1093/biomet/45.3-4.562)

Hosmer, D. W. and Lemeshow, S. (1980). Goodness of fit tests for the
multiple logistic regression model. *Communications in Statistics -
Theory and Methods*, 9(10), 1043-1069.
[doi:10.1080/03610928008827941](https://doi.org/10.1080/03610928008827941)

Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
fiducial limits illustrated in the case of the binomial. *Biometrika*,
26(4), 404-413.
[doi:10.1093/biomet/26.4.404](https://doi.org/10.1093/biomet/26.4.404)

Graf, E., Schmoor, C., Sauerbrei, W. and Schumacher, M. (1999).
Assessment and comparison of prognostic classification schemes for
survival data. *Statistics in Medicine*, 18(17-18), 2529-2545.
[doi:10.1002/(sici)1097-0258(19990915/30)18:17/18\<2529::aid-sim274\>3.0.co;2-5](https://doi.org/10.1002/%28sici%291097-0258%2819990915/30%2918%3A17/18%3C2529%3A%3Aaid-sim274%3E3.0.co%3B2-5)

Obermeyer, Z., Powers, B., Vogeli, C. and Mullainathan, S. (2019).
Dissecting racial bias in an algorithm used to manage the health of
populations. *Science*, 366(6464), 447-453.
[doi:10.1126/science.aax2342](https://doi.org/10.1126/science.aax2342)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press, Cambridge, MA.

Uno, H., Cai, T., Tian, L. and Wei, L. J. (2007). Evaluating prediction
rules for t-year survivors with censored regression models. *Journal of
the American Statistical Association*, 102(478), 527-537.
[doi:10.1198/016214507000000149](https://doi.org/10.1198/016214507000000149)

Steyerberg, E. W., Vickers, A. J., Cook, N. R., Gerds, T., Gonen, M.,
Obuchowski, N., Pencina, M. J. and Kattan, M. W. (2010). Assessing the
performance of prediction models: a framework for traditional and novel
measures. *Epidemiology*, 21(1), 128-138.
[doi:10.1097/EDE.0b013e3181c30fb2](https://doi.org/10.1097/EDE.0b013e3181c30fb2)

Fazel, S., Chang, Z., Fanshawe, T., Langstrom, N., Lichtenstein, P.,
Larsson, H. and Mallett, S. (2016). Prediction of violent reoffending on
release from prison: derivation and external validation of a scalable
tool. *The Lancet Psychiatry*, 3(6), 535-543.
[doi:10.1016/S2215-0366(16)00103-6](https://doi.org/10.1016/S2215-0366%2816%2900103-6)

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer, Cham.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

## See also

[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md) and
[`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md)
for error rates at one cut by group,
[`coxphr()`](https://rootcoder007.github.io/crimlab/reference/coxphr.md)
for the risks of a Cox model by a horizon,
[`lnroc()`](https://rootcoder007.github.io/crimlab/reference/lnroc.md)
for lineup ROC curves.

## Examples

``` r
set.seed(3)
n <- 500
g <- sample(c("a", "b"), n, TRUE)
lp <- rnorm(n, -0.5)
y <- rbinom(n, 1, plogis(lp))
p <- plogis(1.4 * lp + 0.2) # too extreme, and too high
r <- rskval(p, y, grp = g, cut = 0.5, cuts = c(0.2, 0.5))
r
#> rskval: 500 cases; area under the ROC curve (95% intervals)
#>  grp   n  n1  n0       auc         se        lo        hi
#>  all 500 199 301 0.7117147 0.02319551 0.6642184 0.7549711
#>    a 250  99 151 0.6651950 0.03448768 0.5946021 0.7290960
#>    b 250 100 150 0.7545333 0.03097765 0.6889309 0.8101140
#> difference of areas between groups:
#>  g1 g2         dif         se         z         p
#>   a  b -0.08933834 0.04635747 -1.927162 0.0539595
#> at the cuts (cost of a missed outcome 1):
#>  grp cut tp fp  tn  fn      sens    senslo    senshi      spec    speclo
#>  all 0.5 98 70 231 101 0.4924623 0.4210595 0.5640930 0.7674419 0.7155464
#>    a 0.5 42 37 114  57 0.4242424 0.3254762 0.5276638 0.7549669 0.6784212
#>    b 0.5 56 33 117  44 0.5600000 0.4571875 0.6591640 0.7800000 0.7051459
#>     spechi       ppv     ppvlo     ppvhi       npv     npvlo     npvhi  cerr
#>  0.8139875 0.5833333 0.5048878 0.6587852 0.6957831 0.6431972 0.7448356 0.342
#>  0.8212316 0.5316456 0.4159522 0.6448955 0.6666667 0.5906547 0.7367853 0.376
#>  0.8434627 0.6292135 0.5202981 0.7292701 0.7267081 0.6509903 0.7938785 0.308
#> risk bands:
#>  grp       band   n events      pred       obs         lo        hi
#>  all     <= 0.2 132     21 0.1101361 0.1590909 0.10125998 0.2328487
#>  all (0.2, 0.5] 200     80 0.3423008 0.4000000 0.33154626 0.4714643
#>  all      > 0.5 168     98 0.6995206 0.5833333 0.50488784 0.6587852
#>    a     <= 0.2  56     10 0.1026505 0.1785714 0.08910095 0.3039716
#>    a (0.2, 0.5] 115     47 0.3462909 0.4086957 0.31794079 0.5042709
#>    a      > 0.5  79     42 0.6914533 0.5316456 0.41595218 0.6448955
#>    b     <= 0.2  76     11 0.1156518 0.1447368 0.07452894 0.2442340
#>    b (0.2, 0.5]  85     33 0.3369025 0.3882353 0.28437845 0.5001163
#>    b      > 0.5  89     56 0.7066815 0.6292135 0.52029811 0.7292701
#> Brier score:
#>  grp     brier         rel      res      unc  zero     scaled
#>  all 0.2145825 0.007718755 0.034036 0.239596 0.398 0.10439862
#>    a 0.2318176 0.013758939 0.020624 0.239184 0.396 0.03079795
#>    b 0.1973474 0.006909946 0.048320 0.240000 0.400 0.17771919
#> calibration:
#>  grp         int     slope         citl        oe        ece          hlp
#>  all -0.14965030 0.6015369 -0.017185382 0.9924316 0.06835763 0.0002894785
#>    a -0.21440773 0.4589611 -0.026280755 0.9880566 0.09588038 0.0019459165
#>    b -0.08995536 0.7416454 -0.007503103 0.9968012 0.05843063 0.1052825002
r$cal[1, c("int", "slope", "citl", "oe")]
#>          int     slope        citl        oe
#> 1 -0.1496503 0.6015369 -0.01718538 0.9924316
op <- par(no.readonly = TRUE)
plot(r)

par(op)
# a tool with four levels, given as a table of counts
lv <- rskval(c(1, 2, 3, 4, 1, 2, 3, 4), rep(0:1, each = 4),
             w = c(120, 90, 60, 20, 10, 25, 40, 35), cut = 2:3,
             cost = 5)
lv$tab
#>   grp bin   n events pred        obs         lo        hi
#> 1 all   1 130     10    1 0.07692308 0.03750331 0.1369151
#> 2 all   2 115     25    2 0.21739130 0.14589728 0.3039643
#> 3 all   3 100     40    3 0.40000000 0.30329477 0.5027908
#> 4 all   4  55     35    4 0.63636364 0.49563145 0.7618616
lv$thr[c("cut", "sens", "spec", "ppv", "npv", "cerr")]
#>   cut      sens      spec       ppv       npv      cerr
#> 1   2 0.6818182 0.7241379 0.4838710 0.8571429 0.3035714
#> 2   3 0.3181818 0.9310345 0.6363636 0.7826087 0.4702381
# the outcome by day 365 from follow-up times
tt <- rexp(n, 0.002 * exp(lp))
cc <- runif(n, 100, 900)
rskval(1 - exp(-0.002 * 365 * exp(lp)), time = pmin(tt, cc),
       event = tt <= cc, at = 365)$cal[c("oe", "slope")]
#>          oe    slope
#> 1 0.9939384 1.000348
# label choice: the same score against rearrest and against
# reconviction, and a count of later contacts by score bin and group
grp <- sample(c("a", "b"), n, TRUE)
off <- rbinom(n, 1, plogis(lp))
rearr <- pmax(off, rbinom(n, 1, ifelse(grp == "b", 0.25, 0.05)))
conv <- off * rbinom(n, 1, 0.8)
cont <- rpois(n, exp(0.5 + lp + 0.6 * (grp == "b")))
ph <- plogis(lp)
rskval(ph, rearr, grp = grp)$cal[c("grp", "oe", "citl")]
#>   grp       oe      citl
#> 1 all 1.221009 0.4257488
#> 2   a 1.071403 0.1334686
#> 3   b 1.352247 0.7058057
rskval(ph, conv, grp = grp)$cal[c("grp", "oe", "citl")]
#>   grp        oe       citl
#> 1 all 0.7561061 -0.5086530
#> 2   a 0.7434226 -0.5154659
#> 3   b 0.7672324 -0.5023259
rskval(ph, off, grp = grp, bins = 4, alt = cont)$altdif
#>   bin g1 g2         dif        se          z            p
#> 1   1  a  b -0.06845085 0.1173377 -0.5833662 5.596468e-01
#> 2   2  a  b -0.49667179 0.1602952 -3.0984816 1.945150e-03
#> 3   3  a  b -1.31168831 0.2565577 -5.1126453 3.176785e-07
#> 4   4  a  b -4.80604134 1.1269055 -4.2648132 2.000695e-05
# calibration by leniency group: the strict judges also see `u`
m <- 3000
len <- sample(c("lenient", "middle", "strict"), m, TRUE)
x <- rnorm(m)
u <- rnorm(m)
fail <- rbinom(m, 1, plogis(-1 + x + u))
out <- ifelse(len == "strict", x + u, x) <
  c(lenient = 1.5, middle = 0.7, strict = 0.7)[len]
fit <- glm(fail ~ x, binomial, subset = out & len == "lenient")
ph <- predict(fit, data.frame(x), type = "response")
rskval(ph[out], fail[out], grp = len[out])$cal[c("grp", "oe", "citl")]
#>       grp        oe          citl
#> 1     all 0.9129802 -1.299215e-01
#> 2 lenient 1.0000000 -4.928977e-14
#> 3  middle 1.0061151  8.450780e-03
#> 4  strict 0.6714978 -5.367977e-01
try(rskval(c(0.1, 0.2), c(1, 1)))
#> Error : rskval: `y` must hold both outcomes, 0 and 1.
```
