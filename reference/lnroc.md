# Eyewitness lineups: ROC curves, partial areas and confidence-accuracy

Asks how well a lineup procedure lets witnesses tell the culprit from an
innocent suspect, and how much a witness's confidence is worth. Each
witness saw a lineup that held the culprit (target present, `tp`) or did
not (target absent), picked the suspect, a filler or nobody (`pick`),
and stated a confidence (`conf`, higher is surer). Counting only the
identifications made at confidence `c` or above gives, at each cut `c`
from the highest down, the hit rate (suspect identifications in
target-present lineups over those lineups) and the false alarm rate
(innocent-suspect identifications in target-absent lineups over those
lineups). The points trace the receiver operating characteristic (ROC)
of Mickes, Flowe and Wixted (2012); a procedure whose curve lies higher
discriminates better. When target-absent lineups have no designated
innocent suspect, give the lineup `size`: every identification in a
target-absent lineup then counts, divided by `size` (the rate at which
an innocent suspect would be picked in a fair lineup).

## Usage

``` r
lnroc(
  tp,
  pick,
  conf,
  proc = NULL,
  size = NULL,
  far = NULL,
  nboot = 0,
  seed = NULL,
  level = 0.95,
  prev = NULL
)
```

## Arguments

- tp:

  Whether each witness's lineup held the culprit: 0 or 1 (or `FALSE` or
  `TRUE`).

- pick:

  What each witness picked: `"suspect"`, `"filler"` or `"none"`.

- conf:

  The confidence of each witness: numbers, higher for surer; `NA` is
  allowed where `pick` is `"none"`.

- proc:

  `NULL` (the default) for one procedure, or the procedure of each
  witness (simultaneous, sequential): labels.

- size:

  `NULL` (the default) when target-absent lineups hold a designated
  innocent suspect, or the number of people in a lineup: one whole
  number from 2.

- far:

  `NULL` (the default) for the smallest of the procedures' largest false
  alarm rates, or the false alarm rate up to which the partial area
  runs: one number above 0, at most 1.

- nboot:

  The bootstrap samples: one whole number from 0 (none). Default `0`.

- seed:

  The seed of the bootstrap: `NULL` (the default) to draw it from R's
  generator, or one whole number from 0.

- level:

  The confidence level of the intervals: one number strictly between 0
  and 1 (default 0.95).

- prev:

  `NULL` (the default) for no predictive values, or the prior chance
  that the suspect is the culprit, for the predictive values: one number
  strictly between 0 and 1.

## Value

An object of class `lnroc`, a list: `roc`, one row per procedure
(`proc`, when given) and cut (`conf`, `hr`, `far`, `dr`, `dprime`,
`dpp`, and with `prev` `ppv` and `npv`); `cac`, one row per procedure
and confidence level (`conf`, `hr`, `far`, `acc`); `pauc`, one row per
procedure (`pauc`, `se`, `lo` and `hi`, the normal interval `pauc` \\\pm
z\\ `se` at `level`; `diff`, `dse` and `p`, the two-sided normal p-value
of `diff / dse`, against the first procedure; the standard errors `NA`
without the bootstrap; `dpp`, the mean deviation from perfect
performance); `far`, the false alarm rate used; `size`; and `nboot`.

## Details

With \\N\_{TP}\\ and \\N\_{TA}\\ the target-present and target-absent
lineups of a procedure, \\S\_{TP}(c)\\ the suspect identifications at
confidence \\c\\ or above in the first and \\S\_{TA}(c)\\ those of the
innocent suspect in the second (or every identification over `size`),
\$\$\mathrm{hr}(c) = \frac{S\_{TP}(c)}{N\_{TP}}, \quad \mathrm{far}(c) =
\frac{S\_{TA}(c)}{N\_{TA}}, \quad \mathrm{dr}(c) =
\frac{\mathrm{hr}(c)}{\mathrm{far}(c)},\$\$ and with the points \\(f_0,
h_0) = (0, 0), (f_1, h_1), \dots\\ in order of falling cut, cut at \\F\\
= `far`, \$\$\mathrm{pauc} = \sum_r \tfrac12 (f_r - f\_{r-1}) (h_r +
h\_{r-1}).\$\$

- `roc`: the hit rate `hr`, false alarm rate `far` and diagnosticity
  ratio `dr = hr / far` at each cut.

- `pauc`: the partial area under the curve from a false alarm rate of 0
  to `far` (by default the smallest of the procedures' largest false
  alarm rates, so all are compared over the same range), by the
  trapezoid rule. A curve that ends before `far` is continued by the
  straight line from its last point to the point where every lineup
  counts as an identification (false alarm rate 1, or `1 / size` with
  `size`, and hit rate 1), as the package pROC that Mickes, Flowe and
  Wixted (2012) used joins a curve to (1, 1). With `nboot` the standard
  errors come from resampling the target-present and target-absent
  witnesses of each procedure, and each procedure is compared with the
  first by `z = diff / dse`, their `D` statistic, as
  `pROC::roc.test(method =` `"bootstrap")` compares partial areas. Their
  partial areas (0.13 and 0.09 in Experiment 1a, p. 371) are on the
  scale of all identifications in target-absent lineups, not divided by
  the lineup's size as the false alarm rates of their Table 3 are: with
  `size`, `size * pauc` is on their scale.

- `cac`: the confidence-accuracy characteristic (Mickes 2015): at each
  confidence level alone, the share of suspect identifications that are
  correct, \\\mathrm{acc} = h_c / (h_c + f_c)\\, with \\h_c\\ and
  \\f_c\\ the hit and false alarm rates of that level alone, which
  assumes guilty and innocent suspects equally common.

## Discriminability, DPP and predictive values

Liu, Kafadar, Garrett and Yaffe (2020, ch. 21) add three summaries of
each point of the curve, given here as columns of `roc`:

- `dprime`, the discriminability \\d' = z(\mathrm{hr}) -
  z(\mathrm{far})\\ (their eq. 21.2), \\z\\ the standard normal
  quantile; infinite when a rate is 0 or 1. Under the equal-variance
  normal model it equals \\\sqrt 2\\ z(\mathrm{AUC})\\; that model is
  not checked here.

- `dpp`, the deviation from perfect performance of Smith et al. (2019)
  as their eq. 21.6 gives it, \\\mathrm{DPP}(c) = \[1 -
  \mathrm{hr}(c)\] + \mathrm{far}(c)\\, 0 for a perfect procedure; the
  column `dpp` of `pauc` is its mean over the procedure's cuts, the
  index of the whole curve.

- With `prev`, the chance \\p\\ that the suspect is the culprit, the
  positive and negative predictive values of an identification at the
  cut (their eqs. 21.20 to 21.23), \$\$\mathrm{ppv} =
  \frac{\mathrm{hr}\\ p}{\mathrm{hr}\\ p + \mathrm{far}\\ (1 - p)},
  \quad \mathrm{npv} = \frac{(1 - \mathrm{far}) (1 - p)}{(1 -
  \mathrm{hr})\\ p + (1 - \mathrm{far}) (1 - p)},\$\$ that is \\1 / (1 +
  1 / (O \cdot \mathrm{dr}))\\ and \\1 / (1 + O \cdot \mathrm{LR}^-)\\
  with \\O = p / (1 - p)\\ and \\\mathrm{LR}^- = (1 - \mathrm{hr}) /
  (1 - \mathrm{far})\\. The value of \\p\\ is an assumption about how
  often the police put the culprit in a lineup, which the experiment
  does not show.

No intervals are given for these columns, and the simultaneous
confidence bands and the over/underconfidence statistic that chapter
reviews are not computed, because the chapter does not print their
formulas.

The curves compare procedures over many witnesses; they do not say
whether one witness's identification is correct, and the accuracy of a
confidence level depends on how often the police put an innocent suspect
in a lineup, which the data do not show.

The ROC points and the partial areas reproduce the rates of Table 3 of
Mickes, Flowe and Wixted (2012) and, on their scale, its partial areas
(see the tests).

Liu, Kafadar, Garrett and Yaffe (2020, ch. 21, secs. 21.3.1 to 21.3.3)
review diagnosticity ratios, ROC curves and partial areas for lineups.

## Setting and notation

Witnesses \\i\\ with \\tp_i\\, pick and confidence; per procedure,
\\N\_{TP}\\, \\N\_{TA}\\, cuts \\c\\ (the distinct confidences, highest
first), \\S\_{TP}(c)\\, \\S\_{TA}(c)\\, the ROC points \\(f_r, h_r)\\,
\\F\\ the false alarm limit, \\p\\ the prior of `prev`.

## Algorithm

Cumulative counts over the sorted confidences (closed forms); the
partial area by the trapezoid rule, the last segment interpolated as
said; with `nboot`, resamples of the target-present and target-absent
witnesses within each procedure from `seed`, the standard error the
standard deviation of the replicate areas.

## Assumptions

Independent witnesses; the bootstrap is a large-sample approximation;
`cac` and the predictive values assume the stated base rates.

## References

Mickes, L., Flowe, H. D. and Wixted, J. T. (2012). Receiver operating
characteristic analysis of eyewitness memory: comparing the diagnostic
accuracy of simultaneous versus sequential lineups. *Journal of
Experimental Psychology: Applied*, 18(4), 361-376.
[doi:10.1037/a0030609](https://doi.org/10.1037/a0030609)

Mickes, L. (2015). Receiver operating characteristic analysis and
confidence-accuracy characteristic analysis in investigations of system
variables and estimator variables that affect eyewitness memory.
*Journal of Applied Research in Memory and Cognition*, 4(2), 93-102.
[doi:10.1016/j.jarmac.2015.01.003](https://doi.org/10.1016/j.jarmac.2015.01.003)

Smith, A. M., Lampinen, J. M., Wells, G. L., Smalarz, L. and
Mackovichova, S. (2019). Deviation from perfect performance measures the
diagnostic utility of eyewitness lineups but partial area under the ROC
curve does not. *Journal of Applied Research in Memory and Cognition*,
8(1), 50-59.
[doi:10.1016/j.jarmac.2018.09.003](https://doi.org/10.1016/j.jarmac.2018.09.003)

Liu, A. J., Kafadar, K., Garrett, B. L. and Yaffe, J. (2020). Bringing
new statistical approaches to eyewitness evidence. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, ch. 21. Chapman and Hall/CRC, Boca Raton. ISBN
978-1-138-29540-7.
[doi:10.1201/9780367527709-21](https://doi.org/10.1201/9780367527709-21)

## See also

[`lnsize()`](https://rootcoder007.github.io/crimlab/reference/lnsize.md)
for the fairness of a lineup.

## Examples

``` r
set.seed(3)
n <- 400
tp <- rep(0:1, each = n / 2)
proc <- rep(c("sim", "seq"), n / 2)
ch <- c("suspect", "filler", "none")
pick <- ifelse(tp == 1, sample(ch, n, TRUE, c(0.5, 0.15, 0.35)),
               sample(ch, n, TRUE, c(0.1, 0.3, 0.6)))
conf <- ifelse(pick == "none", NA, sample(1:5, n, TRUE))
r <- lnroc(tp, pick, conf, proc = proc, nboot = 200, seed = 1)
r$pauc
#>   proc    pauc          se          lo         hi   diff         dse         p
#> 1  seq 0.02375 0.006495450 0.011019152 0.03648085  0.000          NA        NA
#> 2  sim 0.01475 0.004086343 0.006740914 0.02275909 -0.009 0.007738077 0.2447972
#>     dpp
#> 1 0.724
#> 2 0.792
plot(r$roc$far, r$roc$hr, col = factor(r$roc$proc))

# predictive values if one lineup in three holds the culprit
lnroc(tp, pick, conf, proc = proc, prev = 1 / 3)$roc
#>    proc conf   hr  far        dr    dprime  dpp       ppv       npv
#> 1   seq    5 0.12 0.01 12.000000 1.1513611 0.89 0.8571429 0.6923077
#> 2   seq    4 0.24 0.02 12.000000 1.3474463 0.78 0.8571429 0.7205882
#> 3   seq    3 0.33 0.05  6.600000 1.2049405 0.72 0.7674419 0.7392996
#> 4   seq    2 0.41 0.06  6.833333 1.3272286 0.65 0.7735849 0.7611336
#> 5   seq    1 0.50 0.08  6.250000 1.4050716 0.58 0.7575758 0.7863248
#> 6   sim    5 0.11 0.00       Inf       Inf 0.89 1.0000000 0.6920415
#> 7   sim    4 0.22 0.06  3.666667 0.7825804 0.84 0.6470588 0.7067669
#> 8   sim    3 0.31 0.10  3.100000 0.7857012 0.79 0.6078431 0.7228916
#> 9   sim    2 0.37 0.13  2.846154 0.7945378 0.76 0.5873016 0.7341772
#> 10  sim    1 0.47 0.15  3.133333 0.9611635 0.68 0.6103896 0.7623318
```
