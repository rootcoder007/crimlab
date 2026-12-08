# Fairness metrics of a binary risk tool by group

The confusion matrix of a risk score cut at `cut` within each group, and
the usual rates computed from it: accuracy, sensitivity (true positive
rate), specificity, false positive and false negative rates, positive
and negative predictive values, the share and number predicted positive
and the Matthews correlation, each with its ratio to the base group and,
for the first eight, a Wilson score interval (Wilson 1927). A case is
predicted positive when its score exceeds its group's `cut`. No single
metric defines fairness, and when base rates differ between groups the
error rates and the predictive values cannot all be equal at once
(Chouldechova 2017); the table shows which differ, not which should not.

## Usage

``` r
fair(score, y, grp, cut = 0.5, base = 1, conf = 0.95, nboot = 0, seed = NULL)
```

## Arguments

- score:

  Risk scores: finite numbers, one per case.

- y:

  Outcomes: 0 or 1 (or `FALSE`/`TRUE`), one per case.

- grp:

  Group labels: numbers, text or a factor, one per case, no missing
  values. Groups are ordered as the factor's levels, or sorted.

- cut:

  The cut: one number, or one number per group in the order of the
  groups (default 0.5).

- base:

  The group the ratios are taken against: its label, or its position
  from 1 (default 1).

- conf:

  The confidence level of the intervals, strictly between 0 and 1
  (default 0.95).

- nboot:

  The bootstrap replicates: a whole number from 0 (none). Default 0.

- seed:

  `NULL` to draw the seed of the bootstrap from R's generator, so that
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it, or one
  whole number from 0.

## Value

A list of data frames, one row per group with its label in `group`:
`cnt` (`tp`, `fp`, `tn`, `fn`, `n`), `met` (`acc`, `tpr`, `tnr`, `fpr`,
`fnr`, `ppv`, `npv`, `ppos`, `npos`, `mcc`, `fnfp`; `NaN` where a rate
has an empty denominator), `rat` (each metric over the base group's),
`lo` and `hi` (the Wilson ends of the first eight metrics); with
`nboot > 0` also `blo`, `bhi`, `rlo` and `rhi`, the bootstrap ends of
the metrics and of the ratios.

## Details

In group \\g\\, with \\TP\\, \\FP\\, \\TN\\, \\FN\\ the counts of true
and false positives and negatives and \\n\\ the group's size,
\$\$\begin{aligned} acc &= \frac{TP + TN}{n}, \\ tpr &= \frac{TP}{TP +
FN}, \\ tnr &= \frac{TN}{TN + FP}, \\ ppv &= \frac{TP}{TP + FP}, \\ npv
&= \frac{TN}{TN + FN}, \end{aligned}\$\$ \\fpr = 1 - tnr\\, \\fnr = 1 -
tpr\\, \\ppos = (TP + FP) / n\\, \\npos = TP + FP\\ and \$\$mcc =
\frac{TP \cdot TN - FP \cdot FN}{\sqrt{(TP + FP)(TP + FN) (TN + FP)(TN +
FN)}}.\$\$ Each of the first eight is a proportion \\x / m\\; its Wilson
interval is the set of \\p\\ with \\(x - m p)^2 \le z^2 m p (1 - p)\\,
that is \\c \pm h\\ with \\c = (x + z^2/2) / (m + z^2)\\ and \\h =
\frac{z}{m + z^2} \sqrt{x (m - x) / m + z^2 / 4}\\, \\z\\ the normal
quantile of \\(1 + conf) / 2\\. The ratios are plain divisions by the
base group's value (`Inf` or `NaN` when that value is 0). The rates
describe the tool on these cases; they say nothing about any one person
scored.

The column `fnfp` is \\FN / FP\\, the false negatives per false
positive: the cost ratio row of the tables of Berk (2019, sec. 7.3), and
the quantity whose equality across groups Berk et al. (2021) call
treatment equality. It is an IEEE division: `Inf` when there are false
negatives and no false positive, `NaN` when there are neither.

A cut per group (`cut` with one value for each group, in the order of
the groups) gives group \\g\\ the rule \\s_i \> c_g\\: the device by
which Berk (2019, sec. 7.3) trades the rates of one group against
another's. Every count, rate and interval is then that of group \\g\\
under its own cut.

**Notation.** Cases \\i = 1, \dots, n\\ with score \\s_i\\, outcome
\\y_i \in \\0, 1\\\\ and group \\g_i \in \\1, \dots, G\\\\; \\c_g\\ the
cut of group \\g\\; the prediction is \\\hat y_i = 1\\s_i \>
c\_{g_i}\\\\ (a score equal to the cut is negative). \\TP = \sum\_{i \in
g} \hat y_i y_i\\, \\FP = \sum\_{i \in g} \hat y_i (1 - y_i)\\, and so
on, within the group \\g\\.

**Algorithm.** One pass counts the four cells of each group; the rates,
the Wilson ends (closed form, no iteration) of acc, tpr, tnr, fpr (\\FP
/ (FP + TN)\\), fnr (\\FN / (FN + TP)\\), ppv, npv and ppos, and the
ratios follow from the counts. The bootstrap is that of the section
below.

**Assumptions.** The Wilson intervals treat the cases of a group as
independent draws with the group's rates (binomial sampling of a fixed
number of cases); they are pointwise, with no adjustment for the many
metrics and groups compared. No interval is given for the ratios except
by the bootstrap.

## Bootstrap

With `nboot` \\= B \> 0\\, each replicate redraws the \\n_g\\ cases of
each group \\g\\ with replacement, the group sizes held (a stratified
bootstrap; since a case enters only through its cell, this is a
multinomial draw of the four counts of each group at their observed
shares), and recomputes the eleven metrics and their ratios to the base
group. `blo`, `bhi` (metrics) and `rlo`, `rhi` (ratios) are the
percentile ends, R's quantile of type 7 at \\(1 - conf) / 2\\ and \\(1 +
conf) / 2\\ over the replicates in which the value is defined (a
replicate with an empty denominator is left out; `NaN` when none is
defined; an infinite value is kept, so an end can be `Inf`); the base
group's own ratios, 1 in every replicate, get `NaN`. These are
percentile intervals (Efron and Tibshirani 1993, ch. 13): no bias
correction, and with few cases in a cell they can be far from their
nominal coverage; the Wilson intervals of the first eight metrics in
`lo` and `hi` do not change.

Errors: `score` not finite, `y` not 0 or 1, missing or mismatched `grp`,
`cut` neither one number nor one per group, an unknown `base`, `conf`
outside (0, 1), `nboot` not a whole number from 0.

Berk (2019, sec. 5.4) calls the rates given the outcome (`tpr`, `tnr`,
`fpr`, `fnr`) classification error and those given the prediction
(`ppv`, `npv`) forecasting accuracy; in sec. 6.4 he reads fairness as
their equality across groups (classification error equality, forecasting
accuracy equality) and that of `ppos` (forecasting equality).

Berk and Hyatt (2015, sec. III) argue that at sentencing a judge needs
the rates given the forecast (`ppv`, `npv`), not only those given the
outcome.

At the cut, `met` holds the three criteria of Barocas, Hardt and
Narayanan (2023, ch. 3) for the decision: independence through `ppos`,
separation through `tpr` and `fpr`, and sufficiency through `ppv` and
`npv`.

## References

Wilson, E. B. (1927). Probable inference, the law of succession, and
statistical inference. *Journal of the American Statistical
Association*, 22(158), 209-212.
[doi:10.1080/01621459.1927.10502953](https://doi.org/10.1080/01621459.1927.10502953)

Chouldechova, A. (2017). Fair prediction with disparate impact: a study
of bias in recidivism prediction instruments. *Big Data*, 5(2), 153-163.
[doi:10.1089/big.2016.0047](https://doi.org/10.1089/big.2016.0047)

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer, Cham.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Berk, R., Heidari, H., Jabbari, S., Kearns, M. and Roth, A. (2021).
Fairness in criminal justice risk assessments: the state of the art.
*Sociological Methods & Research*, 50(1), 3-44.
[doi:10.1177/0049124118782533](https://doi.org/10.1177/0049124118782533)

Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the
Bootstrap*. New York: Chapman and Hall.
[doi:10.1007/978-1-4899-4541-9](https://doi.org/10.1007/978-1-4899-4541-9)

Berk, R. A. and Hyatt, J. M. (2015). Machine learning forecasts of risk
to inform sentencing decisions. *Federal Sentencing Reporter*, 27(4),
222-228.
[doi:10.1525/fsr.2015.27.4.222](https://doi.org/10.1525/fsr.2015.27.4.222)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## Examples

``` r
set.seed(1)
g <- rep(c("a", "b"), each = 100)
y <- rbinom(200, 1, ifelse(g == "a", 0.3, 0.5))
s <- plogis(rnorm(200, ifelse(y == 1, 0.8, -0.8)))
fair(s, y, g)$met
#>   group acc       tpr       tnr       fpr       fnr       ppv       npv ppos
#> 1     a 0.8 0.8125000 0.7941176 0.2058824 0.1875000 0.6500000 0.9000000 0.40
#> 2     b 0.8 0.8148148 0.7826087 0.2173913 0.1851852 0.8148148 0.7826087 0.54
#>   npos       mcc      fnfp
#> 1   40 0.5776155 0.4285714
#> 2   54 0.5974235 1.0000000
# a cut per group, and bootstrap ends of the ratios
r <- fair(s, y, g, cut = c(0.5, 0.6), nboot = 199, seed = 1)
r$rat[, c("group", "fpr", "fnfp")]
#>   group       fpr     fnfp
#> 1     a 1.0000000 1.000000
#> 2     b 0.7391304 4.333333
r$rlo[, c("group", "fpr", "fnfp")]
#>   group       fpr fnfp
#> 1     a       NaN  NaN
#> 2     b 0.2822829  1.2
```
