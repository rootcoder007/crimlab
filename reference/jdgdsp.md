# Disparity between decision-makers assigned cases as if at random

How much judges (or officers, adjudicators) differ in the rate of a
yes-or-no decision (detention, a custodial sentence, a search) when the
cases reach them as if at random within cells of court and period: each
one's rate with an interval, the test that all decide alike, the spread
of their effects net of the noise of their caseloads, shrunken rates,
and, by a group of defendants, whether the gap between groups differs
from one judge to the next.

## Usage

``` r
jdgdsp(
  judge,
  d,
  strata = NULL,
  grp = NULL,
  nperm = 0,
  seed = NULL,
  level = 0.95,
  q = NULL
)
```

## Arguments

- judge:

  The judge of each case: labels.

- d:

  The decision of each case: 0 or 1 (or `FALSE`, `TRUE`).

- strata:

  `NULL`, or the cell of each case within which cases are assigned at
  random (court by month, say): labels.

- grp:

  `NULL`, or the group of each defendant: labels, two groups.

- nperm:

  The permutations of the test: one whole number from 0 (no permutation
  test). Default `0`.

- seed:

  `NULL` (drawn from R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it) or a
  whole number from 0 to 2147483647.

- level:

  The confidence level of the intervals. Default `0.95`.

- q:

  `NULL`, or the number of leniency groups of judges within each
  stratum: one whole number from 2 (5 for quintiles).

## Value

A list: `judges`, a data frame with a row per judge in sorted order
(`judge`, `n`, `d` its decisions, `rate`, `lo`, `hi`, `exp` the expected
rate, `eff`, `se` the root of \\v_j\\, `b` the shrinkage and `shr` the
shrunken rate); `test`, one row (`q`, `df`, `p`, `pperm` and `nperm`;
`pperm` `NA` without permutations); `spread`, one row (`tau2`, `sdnet`,
`sdraw`, `range` and `rangeshr`, that of the shrunken effects); with
`grp`, `gap`, a data frame with a row per judge (`judge`, `n1`, `n2`,
`r1`, `r2`, `gap`, `se`) and `gaptest`, one row (`q`, `df`, `p`, `tau2`,
`pooled` the weighted mean gap), else `NULL` for both; and `seed`
(`NULL` without permutations). With `q`, also `lgrp`, a data frame with
a row per stratum and judge (`strata`, `judge`, `n`, `rate`, `len` the
group), `len`, the group of each case, and `loo`, its leave-one-out
leniency.

## Details

With \\n\_{js}\\ the cases of judge \\j\\ in stratum \\s\\ (the cell
within which assignment is random; one stratum without `strata`),
\\p_s\\ the decision rate of the stratum and \\O_j\\ the judge's
decisions, the expected decisions under equal treatment are \\E_j =
\sum_s n\_{js} p_s\\. The judge's rate \\O_j / n_j\\ has a Wilson
interval; its effect is \\a_j = (O_j - E_j) / n_j\\, the rate less the
rate expected from the judge's mix of strata, with sampling variance
\\v_j = \sum_s n\_{js} p_s (1 - p_s) / n_j^2\\ under equal treatment.

The test of equal treatment within strata is the generalised
Cochran-Mantel-Haenszel statistic (Landis, Heyman and Koch 1978) \\Q =
u' V^{-} u\\ with \\u = O - E\\ and \\V = \sum_s \frac{D_s (n_s -
D_s)}{n_s^2 (n_s - 1)} (n_s\\ \mathrm{diag}(n\_{\cdot s}) - n\_{\cdot s}
n\_{\cdot s}')\\, the hypergeometric variance of the judges' decisions
given the margins of each stratum (\\D_s\\ its decisions), on as many
degrees of freedom as the rank of \\V\\ (the judges less one when the
strata link them all). It is what
[`stats::mantelhaen.test()`](https://rdrr.io/r/stats/mantelhaen.test.html)
gives for the table of judge by decision by stratum, and with one
stratum it is \\(n - 1) / n\\ times Pearson's chi-square of
[`jmono()`](https://rootcoder007.github.io/crimlab/reference/jmono.md)'s
`homog`. The rank and a generalised inverse come from a Cholesky
factorisation that passes over a pivot below \\10^{-10}\\ times the
largest diagonal element. With `nperm`, the decisions are also permuted
within strata `nperm` times, each from a seed of its own drawn from
`seed` by
[`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)
(as
[`drftcal()`](https://rootcoder007.github.io/crimlab/reference/drfttab.md)
draws them), and the permutation p-value is \\(1 + \\\\Q^\* \ge Q\\) /
(1 + nperm)\\, values within \\10^{-9} (1 + Q)\\ of \\Q\\ counting as
ties: exact in small strata, where the chi-square law is poor.

The spread of the judges' true effects, net of the noise, is estimated
by the method of moments, \\\hat\tau^2 = \max(0, \frac1J \sum_j a_j^2 -
\frac1J \sum_j v_j)\\, whose root is the standard deviation of judge
effects in the sense of Anderson, Kling and Stith (1999) and Fischman
(2014): the noise of small caseloads is not counted as disparity. The
empirical-Bayes rate shrinks each effect toward 0 by \\B_j = v_j /
(v_j + \hat\tau^2)\\ (1 when both are 0): \\E_j / n_j + (1 - B_j) a_j\\,
the shrinkage of
[`ebshr()`](https://rootcoder007.github.io/crimlab/reference/ebshr.md)
with a noise variance for each judge. The range and standard deviation
are given raw and net; the raw range overstates the disparity, the more
so the smaller the caseloads.

With `grp` (two groups of defendants, the first in sorted order the
reference), each judge's gap is \\g_j = r\_{2j} - r\_{1j}\\, with
\\r\_{gj}\\ the share of the \\n\_{gj}\\ cases of group \\g\\ before
judge \\j\\ that got the decision, and its standard error is \$\$s_j =
\sqrt{r\_{1j} (1 - r\_{1j}) / n\_{1j} + r\_{2j} (1 - r\_{2j}) /
n\_{2j}};\$\$ the judges with both groups and \\s_j \> 0\\ give the
weighted mean gap \\\bar g = \sum w_j g_j / \sum w_j\\ (`pooled`), \\w_j
= 1 / s_j^2\\, Cochran's heterogeneity statistic \\Q_g = \sum w_j (g_j -
\bar g)^2\\ on their number less one degrees of freedom, and the
between-judge variance of the gap \\\max(0, (Q_g - df) / (\sum w - \sum
w^2 / \sum w))\\. Gaps that differ across judges, all of whom see the
same mix of cases, are the evidence of differential treatment that
Abrams, Bertrand and Mullainathan (2012) look for; the gaps are within
judges, not adjusted for strata.

How the pieces relate:
[`jmono()`](https://rootcoder007.github.io/crimlab/reference/jmono.md)
checks the monotonicity a judge-leniency design rests on;
[`jdgiv()`](https://rootcoder007.github.io/crimlab/reference/jdgiv.md)
uses the leniency as an instrument for the effect of the decision on an
outcome, as Kling (2006) does for the length of incarceration;
[`outtst()`](https://rootcoder007.github.io/crimlab/reference/outtst.md)
is the outcome test of a group's threshold; and Arnold, Dobbie and Yang
(2018) combine leniency with outcomes to measure bias in bail. This
function measures the disparity itself. A difference between judges is a
screen, not a finding that any judge decided wrongly: assignment may be
less random than it looks, and the cases a judge hears may differ in
what the data do not show.

Errors: `judge`, `strata` or `grp` not labels, with a missing value or
of another length; `d` not 0 or 1 (or `TRUE` or `FALSE`), one per case;
`grp` without exactly two groups; `nperm` not a whole number from 0 to
1000000; `seed` not a whole number from 0 to 2147483647; `level` outside
(0, 1). A warning, and `NA` for `q`, `df` and `p`, when the test has 0
degrees of freedom: no stratum holds two decision makers who made both
decisions (decision makers nested in strata, or a decision constant
within each stratum).

Leniency groups (`q`; Kleinberg et al. 2018, section IV.B): in each
stratum the judges are ordered by their rate of `d = 1`, largest first
(equal rates by the judge's label in byte order), and the judge in
position \\p\\ of \\J\\ gets group \\\lceil q p / J \rceil\\: quantiles
of judges, not of cases. A stratum with fewer than `q` judges gets no
groups (`NA`). This is the rule
[`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md),
[`rernkr()`](https://rootcoder007.github.io/crimlab/reference/rernkr.md),
[`jdgbal()`](https://rootcoder007.github.io/crimlab/reference/jdgbal.md)
and
[`jdgdm()`](https://rootcoder007.github.io/crimlab/reference/jdgdm.md)
apply when they are not given `len`, with one weight per case, so `len`
here can be passed to them. `loo` is the leave-one-out leniency of each
case, the rate of its judge in its stratum over the judge's other cases
there, \\(D\_{jc} - d_i) / (n\_{jc} - 1)\\ (`NA` for a judge with one
case in the stratum), the instrument of the judge-leniency designs (see
[`jdgiv()`](https://rootcoder007.github.io/crimlab/reference/jdgiv.md)).

Kleinberg et al. (2018, sec. IV.B) form such leniency quintiles of
judges within cells of borough, court house, year, month and day of
week, after a permutation test of balance, and use the stricter groups
as benchmarks for a risk tool's release rule.

## Setting and notation

Cases \\i = 1, \dots, n\\ with decision \\d_i \in \\0, 1\\\\; judges \\j
= 1, \dots, J\\ (sorted labels); strata \\s\\ (cells, written \\c\\ in
`loo`); \\n\_{js}\\, \\n_s\\, \\D_s\\, \\p_s = D_s / n_s\\, \\O_j\\,
\\E_j\\ as above; groups \\g = 1, 2\\ of defendants for the gap. The
estimand of the spread is \\\tau^2\\, the variance across judges of the
true effects.

## Algorithm

Counts in one pass; \\V\\ by strata; a Cholesky factorisation of \\V\\
with pivots below \\10^{-10}\\ times the largest diagonal passed over
(their rows dropped), which gives the rank and \\u'V^-u\\; permutations
reuse that factor. No iteration.

## Assumptions

Cases assigned to judges at random within strata (the identifying
assumption: then \\E_j\\ is the expected count under equal treatment and
the test is exact by permutation); independent cases. The method of
moments \\\hat\tau^2\\ and the shrinkage treat \\v_j\\ as known. The gap
test treats the judges' gaps as independent normal estimates (a
large-sample approximation, poor when a judge has few cases of a group).

## References

Anderson, J. M., Kling, J. R. and Stith, K. (1999). Measuring interjudge
sentencing disparity: before and after the federal sentencing
guidelines. *The Journal of Law and Economics*, 42(S1), 271-308.
[doi:10.1086/467426](https://doi.org/10.1086/467426)

Abrams, D. S., Bertrand, M. and Mullainathan, S. (2012). Do judges vary
in their treatment of race? *The Journal of Legal Studies*, 41(2),
347-383. [doi:10.1086/666006](https://doi.org/10.1086/666006)

Arnold, D., Dobbie, W. and Yang, C. S. (2018). Racial bias in bail
decisions. *The Quarterly Journal of Economics*, 133(4), 1885-1932.
[doi:10.1093/qje/qjy012](https://doi.org/10.1093/qje/qjy012)

Kling, J. R. (2006). Incarceration length, employment, and earnings.
*American Economic Review*, 96(3), 863-876.
[doi:10.1257/aer.96.3.863](https://doi.org/10.1257/aer.96.3.863)

Fischman, J. B. (2014). Measuring inconsistency, indeterminacy, and
error in adjudication. *American Law and Economics Review*, 16(1),
40-85. [doi:10.1093/aler/aht011](https://doi.org/10.1093/aler/aht011)

Landis, J. R., Heyman, E. R. and Koch, G. G. (1978). Average partial
association in three-way contingency tables: a review and discussion of
alternative tests. *International Statistical Review*, 46(3), 237-254.
[doi:10.2307/1402373](https://doi.org/10.2307/1402373)

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

## See also

[`jmono()`](https://rootcoder007.github.io/crimlab/reference/jmono.md),
[`jdgiv()`](https://rootcoder007.github.io/crimlab/reference/jdgiv.md),
[`outtst()`](https://rootcoder007.github.io/crimlab/reference/outtst.md),
[`ebshr()`](https://rootcoder007.github.io/crimlab/reference/ebshr.md).

## Examples

``` r
set.seed(8)
n <- 1500
cell <- sample(sprintf("court%d-q%d", rep(1:3, 4), rep(1:4, each = 3)),
               n, TRUE)
judge <- paste0(substr(cell, 1, 6), "-j", sample(1:3, n, TRUE))
race <- sample(c("black", "white"), n, TRUE)
len <- 0.3 + 0.05 * (substr(judge, 9, 9) == "1")
d <- rbinom(n, 1, len + 0.04 * (race == "black"))
r <- jdgdsp(judge, d, strata = cell, grp = race, nperm = 199, seed = 1)
r$test
#>          q df           p pperm nperm
#> 1 16.86719  6 0.009783922 0.015   199
r$spread
#>         tau2      sdnet      sdraw     range   rangeshr
#> 1 0.00115933 0.03404893 0.04982563 0.1481154 0.06953751
head(r$judges)
#>       judge   n  d      rate        lo        hi       exp         eff
#> 1 court1-j1 169 67 0.3964497 0.3257901 0.4717122 0.3279841  0.06846563
#> 2 court1-j2 167 44 0.2634731 0.2025215 0.3350615 0.3266223 -0.06314922
#> 3 court1-j3 185 58 0.3135135 0.2510311 0.3835830 0.3190528 -0.00553931
#> 4 court2-j1 164 66 0.4024390 0.3304493 0.4788946 0.3174728  0.08496623
#> 5 court2-j2 157 43 0.2738854 0.2101560 0.3484156 0.3239545 -0.05006912
#> 6 court2-j3 158 45 0.2848101 0.2201974 0.3596383 0.3232507 -0.03844057
#>           se         b       shr
#> 1 0.03596742 0.5273800 0.3603423
#> 2 0.03615929 0.5300314 0.2969441
#> 3 0.03414363 0.5013887 0.3162909
#> 4 0.03622093 0.5308799 0.3573322
#> 5 0.03719829 0.5441170 0.3011288
#> 6 0.03706308 0.5423099 0.3056568
r$gaptest
#>          q df         p tau2      pooled
#> 1 3.091479  8 0.9284862    0 -0.03814897
try(jdgdsp(judge, d, grp = rep("a", n)))
#> Error : jdgdsp: `grp` must hold exactly two groups.
```
