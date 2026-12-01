# Differences between groups in a risk tool's decisions

How the share of cases a tool flags (predicts positive) differs between
groups, as a difference and as a ratio against a base group, each with
an interval; with the outcomes, how its true and false positive rates
differ; and the bias amplification score, the largest parity gap times
the Gini coefficient of the groups' shares.

## Usage

``` r
fairdf(
  pred,
  grp = NULL,
  y = NULL,
  base = NULL,
  conf = 0.95,
  nboot = 0,
  seed = NULL
)
```

## Arguments

- pred:

  The tool's decisions: 1 (or `TRUE`) for a case it flags, 0 (or
  `FALSE`) otherwise, one per case. A `clpre` list from
  [`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md)
  is taken too: its elements fill the arguments by name.

- grp:

  Group labels: numbers, text or a factor, one per case, no missing
  values. Groups are ordered as the factor's levels, or sorted.

- y:

  `NULL`, or the outcomes: 0 or 1 (or `FALSE`/`TRUE`), one per case.

- base:

  The base group: `NULL` for the group with the largest share flagged
  (the first in order on ties), its label, or its position from 1.

- conf:

  The confidence level of the intervals, strictly between 0 and 1
  (default 0.95).

- nboot:

  The bootstrap replicates for the intervals of the Gini coefficient and
  the score: a whole number from 0 (none) to 33554432 (2^25; two values
  are kept for each). Default `0`.

- seed:

  `NULL` to draw the seed of the bootstrap (or the permutations) from
  R's generator, so that
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it, or one
  whole number from 0.

## Value

A list: `tab`, a data frame with one row per group (in the order of
`grp`): `group`, `n`, `npos` (cases flagged), `ppos` (their share) with
`lo` and `hi`, `dp` with `dplo` and `dphi`, `di` with `dilo` and `dihi`,
and with `y` also `tpr`, `fpr`, `dtpr` (`dtprlo`, `dtprhi`), `dfpr`
(`dfprlo`, `dfprhi`), `aod` (`aodlo`, `aodhi`), `eo`, `ppv`, `npv`,
`dppv` (`dppvlo`, `dppvhi`) and `dnpv` (`dnpvlo`, `dnpvhi`); the base
group's own intervals are `NaN`. `sum`, a named vector: `di` (the
smallest finite ratio of another group), `dp` (the gap of largest size,
signed), `gini`, `bas`, `ginilo`, `ginihi`, `baslo`, `bashi` (`NaN` when
`nboot` is 0) and with `y` also `aod` and `eo` (those of largest size,
signed). `base`, the base group's label.

## Details

[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md)
reports each group's rates and their ratios; `fairdf()` reports the
comparisons the fairness literature names. The parity gap `dp` is a
group's share flagged minus the base group's (demographic parity holds
when every gap is 0), with Newcombe's (1998) hybrid score interval. The
ratio `di` is the disparate impact ratio, with the log interval of Katz
et al. (1978); under the four-fifths rule a ratio below 0.8 against the
group with the highest selection rate is the usual sign of adverse
impact, so by default that group is the base. With the outcomes `y`,
`dtpr` and `dfpr` are the gaps in true and false positive rates (both 0
is equalized odds), `aod` their mean (the average odds difference) with
the interval of Zou and Donner (2008) built from the two Newcombe
intervals, and `eo` the larger of the two gaps in size. Also with `y`,
`ppv` and `npv` are the predictive values and `dppv`, `dnpv` their gaps
to the base group, each with Newcombe's interval: both gaps 0 is the
forecasting accuracy equality of Berk (2019, sec. 7.3; conditional use
accuracy equality in Berk et al. 2021). The bias amplification score of
Barman and Barman (2026) is large only when a sizeable gap comes with
unequal shares across all the groups; its bootstrap interval, and the
Gini coefficient's, are percentile intervals from redrawing each group's
decisions with replacement (Efron and Tibshirani 1993), the base group
held.

With \\x_g\\ of the \\n_g\\ cases of group \\g\\ flagged, \\p_g = x_g /
n_g\\ and base group \\b\\, \$\$dp_g = p_g - p_b, \qquad di_g = p_g /
p_b, \qquad \exp\Big(\log di_g \pm z \sqrt{\frac{1}{x_g} -
\frac{1}{n_g} + \frac{1}{x_b} - \frac{1}{n_b}}\Big)\$\$ the Katz
interval of `di`. With \\TP_g\\ the flagged cases with \\y = 1\\ and
\\TN_g\\ the unflagged cases with \\y = 0\\, \$\$ppv_g =
\frac{TP_g}{x_g}, \quad npv_g = \frac{TN_g}{n_g - x_g}, \quad dppv_g =
ppv_g - ppv_b, \quad dnpv_g = npv_g - npv_b,\$\$ and the interval of a
gap \\p_1 - p_2\\ of independent proportions with Wilson intervals
\\(l_1, u_1)\\, \\(l_2, u_2)\\ is Newcombe's hybrid \$\$\Big(p_1 - p_2 -
\sqrt{(p_1 - l_1)^2 + (u_2 - p_2)^2},\\ p_1 - p_2 + \sqrt{(u_1 -
p_1)^2 + (p_2 - l_2)^2}\Big).\$\$ The predictive values condition on the
decision, so their denominators are themselves random; the interval
treats them as fixed, as for the rates. The score is \\\mathrm{bas} =
dp^\* \cdot G(p_1, \dots, p_k)\\, \\dp^\*\\ the signed gap \\dp_g\\ of
largest absolute value (the first on ties; negative when that group is
flagged less than the base) and \\G\\ the Gini coefficient of the
groups' shares flagged, each group counted once.

These numbers describe what the tool did to each group. They do not say
why: a gap in shares flagged can come from a gap in the outcomes the
tool was built to predict, from how those outcomes were recorded, or
from the tool; and when the groups' base rates differ, equal error rates
and equal predictive values cannot all hold at once (Chouldechova 2017,
see
[`impfpr()`](https://rootcoder007.github.io/crimlab/reference/impfpr.md)).
A ratio's interval is `NaN` when either share is 0, and a ratio against
a base group with no case flagged is `Inf` (or `NaN` for 0 over 0).

Berk (2019, sec. 7.3, Tables 7.6 and 7.7) tabulates such rates by race
for a juvenile risk tool and shows that reweighting the groups to one
base rate brings their error rates and forecasting accuracy together,
but only through very different cost ratios and at a large loss of
accuracy.

Leaving a protected attribute out of the predictors does not keep it out
of the forecasts, which can carry it through proxy predictors (Berk and
Hyatt 2015, sec. V); `grp` is separate from the decisions, so the
comparison by group does not depend on which predictors were used.

`di` against the group with the largest share flagged (the default
`base`) is the ratio form of independence that Barocas, Hardt and
Narayanan (2023, ch. 3) relate to the four-fifths rule (ch. 6); `dtpr`
and `dfpr` both 0 is separation, called equalized odds there, and `dtpr`
alone 0 the relaxation called equal opportunity (Table 3.5).

## Setting and notation

Cases \\i = 1, \dots, n\\ with decision \\\hat y_i \in \\0, 1\\\\
(`pred`), outcome \\y_i\\ (`y`, when given) and group \\g = 1, \dots,
G\\ (`grp`, in its order); \\n_g\\, \\x_g\\, \\p_g\\, \\TP_g\\, \\TN_g\\
as above, \\b\\ the base group, \\z = z\_{1-\alpha/2}\\ with \\1 -
\alpha = \\ `conf`, and \\k\\ the number of groups in the Gini
coefficient. The decisions are taken as fixed; the intervals treat each
group's cases as a binomial sample of its population.

## Algorithm

Closed forms for every rate, gap, ratio and interval (Wilson, Newcombe,
Katz). The bootstrap redraws the \\n_g\\ decisions of every group with
replacement (a count of \\\mathrm{Bin}(n_g, p_g)\\ flagged) `nboot`
times from the package's generator seeded by `seed`, the base group kept
as chosen, recomputes `gini` and `bas`, and takes the type 7 quantiles
at \\\alpha/2\\ and \\1 - \alpha/2\\.

## Assumptions

Independent cases within and between groups (binomial sampling); the
intervals are large-sample (Wilson, Newcombe, Katz are good down to
moderate counts; Katz needs \\x_g \> 0\\). The bootstrap keeps the
choice of base group fixed, so the uncertainty of that choice is not in
the intervals of `gini` and `bas`.

## References

Newcombe, R. G. (1998). Interval estimation for the difference between
independent proportions: comparison of eleven methods. *Statistics in
Medicine*, 17(8), 873-890.
[doi:10.1002/(SICI)1097-0258(19980430)17:8\<873::AID-SIM779\>3.0.CO;2-I](https://doi.org/10.1002/%28SICI%291097-0258%2819980430%2917%3A8%3C873%3A%3AAID-SIM779%3E3.0.CO%3B2-I)

Katz, D., Baptista, J., Azen, S. P. and Pike, M. C. (1978). Obtaining
confidence intervals for the risk ratio in cohort studies. *Biometrics*,
34(3), 469-474. [doi:10.2307/2530610](https://doi.org/10.2307/2530610)

Zou, G. Y. and Donner, A. (2008). Construction of confidence limits
about effect measures: a general approach. *Statistics in Medicine*,
27(10), 1693-1702.
[doi:10.1002/sim.3095](https://doi.org/10.1002/sim.3095)

Barman, P. K. and Barman, P. K. (2026). Spatial disparities in simulated
patrol detection: a reproducible generative-model audit across Baltimore
and Chicago.
[doi:10.48550/arXiv.2603.18987](https://doi.org/10.48550/arXiv.2603.18987)

Efron, B. and Tibshirani, R. J. (1993). *An Introduction to the
Bootstrap*. New York: Chapman and Hall.
[doi:10.1007/978-1-4899-4541-9](https://doi.org/10.1007/978-1-4899-4541-9)

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer, Cham.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Berk, R., Heidari, H., Jabbari, S., Kearns, M. and Roth, A. (2021).
Fairness in criminal justice risk assessments: the state of the art.
*Sociological Methods & Research*, 50(1), 3-44.
[doi:10.1177/0049124118782533](https://doi.org/10.1177/0049124118782533)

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
g <- rep(c("a", "b"), each = 200)
y <- rbinom(400, 1, 0.3)
p <- rbinom(400, 1, ifelse(g == "a", 0.4, 0.25))
r <- fairdf(p, g, y, nboot = 199, seed = 1)
r$tab[, c("group", "ppos", "dp", "dplo", "dphi", "di", "dilo", "dihi")]
#>   group  ppos     dp       dplo        dphi        di      dilo      dihi
#> 1     a 0.435  0.000        NaN         NaN 1.0000000       NaN       NaN
#> 2     b 0.260 -0.175 -0.2640056 -0.08182849 0.5977011 0.4507581 0.7925463
r$sum
#>           di           dp         gini          bas       ginilo       ginihi 
#>  0.597701149 -0.175000000  0.125899281 -0.022032374  0.059494196  0.194227687 
#>        baslo        bashi          aod           eo 
#> -0.054404735 -0.004745647 -0.159044465 -0.202023149 
```
