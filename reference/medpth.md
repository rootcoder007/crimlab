# Controlled and natural direct and indirect effects of a group

Splits the gap in an outcome between two groups (in detention, in
charging, in admission) into the part that runs through a mediator
(prior record, offence seriousness, the department applied to) and the
part that does not: the natural direct and indirect effects of Pearl
(2001), both ways round, their interaction, and the controlled direct
effect at fixed mediator values, by the mediation formula on cells or by
two linear regressions.

## Usage

``` r
medpth(
  y,
  a,
  m,
  x = NULL,
  n = NULL,
  ref = NULL,
  mval = NULL,
  est = c("plug", "reg"),
  w = NULL,
  level = 0.95,
  nboot = 0,
  seed = NULL,
  narm = FALSE
)
```

## Arguments

- y:

  The outcomes: numbers, one per case; with `n`, counts of 1s.

- a:

  The group of each case: labels, or a list of label vectors.

- m:

  The mediator: labels for `"plug"` (numbers are taken as labels),
  numbers for `"reg"`.

- x:

  `NULL`, or pre-group covariates: labels (or a list of them) for
  `"plug"`, a numeric vector, matrix or data frame for `"reg"`.

- n:

  `NULL`, or for `"plug"` the people of each row, `y` then counting the
  outcomes equal to 1 (from 0 to `n`).

- ref:

  The reference group: `NULL` for the first, a label or a position.

- mval:

  `NULL` or mediator values for the controlled direct effects: by
  default every level for `"plug"`, none for `"reg"`.

- est:

  `"plug"` (mediation formula on cells, the default) or `"reg"` (linear
  regressions).

- w:

  `NULL`, or frequency weights: numbers from 0.

- level:

  The confidence level, between 0 and 1. Default 0.95.

- nboot:

  0 (the default) for the delta method, or the bootstrap replicates.

- seed:

  `NULL` to use R's generator as it stands, or one whole number (the
  caller's stream is restored).

- narm:

  `TRUE` to drop cases with a missing value.

## Value

An object of class `medpth`, a list: `eff`, one row per non-reference
group and effect (`te`, `nde0`, `nie1`, `nde1`, `nie0`, `int`, then
`cde` at each of `mval`): `group`, `effect`, `mval`, `est`, `se`, `lo`,
`hi`, `p`, `pm`; `cells` for `"plug"` (`a`, `m`, `x`, `w` the people,
`mean` of `y`, `share` of the mediator level within group and covariate
cell) or the two fits' coefficients `coef` for `"reg"`; `assum`, the
assumptions in words; `ref`, `est`, `n` (people), `ndrop`, `nboot`,
`nfail`.

## Setting and notation

Cases \\i = 1, \dots, n\\ with outcome \\y_i\\, group \\A_i\\ (`a`),
mediator \\M_i\\ (`m`) and pre-group covariates \\C_i\\ (`x`), each case
standing for \\w_i\\ people (`w`: frequency weights, 1 by default; \\N =
\sum_i w_i\\). \\a_0\\ is the reference group `ref`, \\a_1\\ each other
group in turn. \\Y(a, m)\\ is the outcome under group \\a\\ and mediator
\\m\\, \\M(a)\\ the mediator under group \\a\\, and \$\$\Psi(a, a^\*) =
E\big\[Y(a, M(a^\*))\big\].\$\$ The estimands, for the contrast \\a_1\\
against \\a_0\\: \$\$\begin{aligned} \mathrm{te} &= \Psi(a_1, a_1) -
\Psi(a_0, a_0), \\ \mathrm{nde0} &= \Psi(a_1, a_0) - \Psi(a_0, a_0), &
\mathrm{nie1} &= \Psi(a_1, a_1) - \Psi(a_1, a_0), \\ \mathrm{nde1} &=
\Psi(a_1, a_1) - \Psi(a_0, a_1), & \mathrm{nie0} &= \Psi(a_0, a_1) -
\Psi(a_0, a_0), \\ \mathrm{int} &= \mathrm{nde1} - \mathrm{nde0} =
\mathrm{nie1} - \mathrm{nie0}, & \mathrm{cde}(m) &= E\[Y(a_1, m) -
Y(a_0, m)\], \end{aligned}\$\$ so that \\\mathrm{te} = \mathrm{nde0} +
\mathrm{nie1} = \mathrm{nde1} + \mathrm{nie0}\\ exactly. `nde0` and
`nie0` are the pure natural direct and indirect effects, the "natural
direct effect" \\E\[Y\_{X:=1, Z:=Z\_{X:=0}} - Y\_{X:=0,
Z:=Z\_{X:=0}}\]\\ and "natural indirect effect" \\E\[Y\_{X:=0,
Z:=Z\_{X:=1}} - Y\_{X:=0, Z:=Z\_{X:=0}}\]\\ of Barocas, Hardt and
Narayanan (2023, ch. 5); these two do not add up to `te` unless `int` is
0. `nie1` is the total indirect effect, the one that completes `nde0` to
`te`. `pm` is each row over `te` (the share mediated, for `nie1` and
`nie0`).

## Estimator est = "plug"

Discrete \\M\\ and \\C\\: with cell means \\\hat\mu(a, m, c)\\ of \\y\\,
mediator shares \\\hat p(m \mid a, c)\\, group shares \\\hat P(a \mid
c)\\ and covariate shares \\\hat P(c)\\, all weighted by \\w\\, the
mediation formula (Pearl 2001) \$\$\begin{aligned} \hat\Psi(a, a^\*) &=
\sum_c \hat P(c) \sum_m \hat\mu(a, m, c)\\ \hat p(m \mid a^\*, c), \\
\widehat{\mathrm{cde}}(m) &= \sum_c \hat P(c) \big(\hat\mu(a_1, m, c) -
\hat\mu(a_0, m, c)\big). \end{aligned}\$\$ With `n`, `y` is the count of
outcomes equal to 1 among `n` people of the row (a cell table): the row
becomes two rows of outcome 1 and 0 with weights \\w y\\ and \\w (n -
y)\\.

## Estimator est = "reg"

Numeric \\M\\ (and numeric or factor columns \\C\\): weighted least
squares fits of \$\$\begin{aligned} E\[Y \mid a, m, c\] &= \theta_0 +
\theta_1' d + \theta_2 m + \theta_3' d\\ m + \theta_4' c, \\ E\[M \mid
a, c\] &= \beta_0 + \beta_1' d + \beta_2' c, \end{aligned}\$\$ \\d\\ the
indicators of the non-reference groups. For group \\g\\ with \\\bar c\\
the weighted mean of \\C\\ and \\b = \beta_0 + \beta_2'\bar c\\
(VanderWeele 2015, ch. 2, averaged over \\C\\ at its mean because the
formulas are linear in \\c\\): \$\$\begin{aligned} \mathrm{nde0} &=
\theta\_{1g} + \theta\_{3g} b, & \mathrm{nie1} &= \beta\_{1g}
(\theta_2 + \theta\_{3g}), \\ \mathrm{nde1} &= \theta\_{1g} +
\theta\_{3g} (b + \beta\_{1g}), & \mathrm{nie0} &= \beta\_{1g} \theta_2,
\\ \mathrm{int} &= \theta\_{3g} \beta\_{1g}, & \mathrm{cde}(m) &=
\theta\_{1g} + \theta\_{3g} m . \end{aligned}\$\$ Only the mean of \\M\\
given \\a, c\\ enters, so a 0/1 mediator fitted as a linear probability
model is allowed; the outcome is on the difference scale (a 0/1 outcome
as a linear probability model). The logistic forms of VanderWeele (2015)
and weighting estimators are not implemented.

## Variance and tests

Delta method on influence functions. For `"plug"`, the plug-in is the
nonparametric maximum likelihood estimate and its influence function is
the efficient one (Tchetgen Tchetgen and Shpitser 2012):
\$\$\begin{aligned} \phi_i(a, a^\*) ={}& \frac{1\\A_i = a\\\\ p(M_i \mid
a^\*, C_i)}{P(a \mid C_i)\\ p(M_i \mid a, C_i)} \big(y_i - \mu(a, M_i,
C_i)\big) \\ &+ \frac{1\\A_i = a^\*\\}{P(a^\* \mid C_i)} \big(\mu(a,
M_i, C_i) - \eta(C_i)\big) + \eta(C_i) - \Psi(a, a^\*),
\end{aligned}\$\$ \\\eta(c) = \sum_m \mu(a, m, c) p(m \mid a^\*, c)\\;
an effect's function is the difference of those of its two terms (for
`cde(m)`: \\1\\A_i = a_1, M_i = m\\/(P(a_1, m \mid C_i))(y_i - \mu(a_1,
m, C_i))\\ minus the same at \\a_0\\, plus \\\mu(a_1, m, C_i) - \mu(a_0,
m, C_i) - \mathrm{cde}(m)\\), and \\\widehat{\mathrm{Var}} = \sum_i w_i
\hat\phi_i^2 / N^2\\. For `"reg"`, the influence rows of the two fits,
\\(X'WX)^{-1} x_i w_i e_i\\, and of \\\bar c\\, \\w_i (c_i - \bar c) /
N\\, are stacked and multiplied by the gradient of each effect (HC0: no
small-sample factor; the two fits' covariance is kept). Intervals
\\\hat\theta \pm z\_{(1+\mathrm{level})/2}\\\mathrm{se}\\; `p` is the
two-sided normal p-value for the hypothesis that the effect is 0
(asymptotic). With `nboot` \\\> 0\\: for `"plug"` each replicate draws
\\N\\ people with replacement (multinomial weights; whole weights
needed), for `"reg"` cases with replacement; standard errors are the
replicates' standard deviation and intervals their percentile intervals.

## Algorithm

Closed form: cell sums (\\O(n)\\) or two QR fits (\\O(n q^2)\\).

## Assumptions

The effects are causal only under: (1) no unmeasured confounding of
group and outcome given \\C\\; (2) of mediator and outcome given group
and \\C\\; (3) of group and mediator given \\C\\; (4) no confounder of
mediator and outcome that the group itself affects (the cross-world
assumption the natural effects need; the controlled effect does not).
The book's example: a state of residence that drives both the department
applied to and admission breaks (2), and conditioning on the department
then opens a path through it. Group membership is not an intervention;
read the effects as a decomposition of a disparity (Jackson and
VanderWeele 2018). Positivity: every mediator value given under \\a^\*\\
must occur under \\a\\ in each covariate cell. For a confounder the data
do not hold, see
[`evlx()`](https://rootcoder007.github.io/crimlab/reference/evlx.md) for
a sensitivity bound; none is applied here.

## Edge cases

A cell needed by an estimand that holds no one (an empty \\(a, m, c)\\)
makes that row `NA`, with a warning naming the cells. Missing values:
refused unless `narm = TRUE`, which drops the cases (`ndrop`). Groups
and mediator levels are sorted as
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md)
sorts groups; `a` and `x` may be lists of label vectors (their
intersections).

## Relation to other functions

[`clrsmp()`](https://rootcoder007.github.io/crimlab/reference/clrsmp.md)
splits a change of aggregate rate by Kitagawa's (1955) midpoint weights:
its rate effect weighs the within-cell differences by the mean of the
two groups' mediator shares and its mix effect the shift of shares by
the mean of the two groups' cell rates. That split is a symmetric
average of the two natural splits, not either of them. On the Berkeley
admissions of 1973 (the book's Table 5.1, women against men, departments
as \\M\\) `te` is -0.1332, `nde0` 0.0759 and `nie0` -0.1337 (the book's
natural direct and indirect effects), `nie1` -0.2091 and `nde1` 0.0005;
[`clrsmp()`](https://rootcoder007.github.io/crimlab/reference/clrsmp.md)
gives a rate effect of 0.0382 and a mix effect of -0.1714. With one
level of \\C\\ and the reference group's mediator shares, `nde0` is
direct standardisation
([`dastd()`](https://rootcoder007.github.io/crimlab/reference/dastd.md)).

## References

Pearl, J. (2001). Direct and indirect effects. *Proceedings of the 17th
Conference on Uncertainty in Artificial Intelligence*, 411-420.

VanderWeele, T. J. (2015). *Explanation in Causal Inference: Methods for
Mediation and Interaction*. New York: Oxford University Press.

Tchetgen Tchetgen, E. J. and Shpitser, I. (2012). Semiparametric theory
for causal mediation analysis: efficiency bounds, multiple robustness
and sensitivity analysis. *Annals of Statistics*, 40(3), 1816-1845.
[doi:10.1214/12-AOS990](https://doi.org/10.1214/12-AOS990)

Jackson, J. W. and VanderWeele, T. J. (2018). Decomposition analysis to
identify intervention targets for reducing disparities. *Epidemiology*,
29(6), 825-835.
[doi:10.1097/ede.0000000000000901](https://doi.org/10.1097/ede.0000000000000901)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`clrsmp()`](https://rootcoder007.github.io/crimlab/reference/clrsmp.md)
for Kitagawa's split,
[`gelbd()`](https://rootcoder007.github.io/crimlab/reference/gelbd.md),
[`dagcol()`](https://rootcoder007.github.io/crimlab/reference/dagcol.md).

## Examples

``` r
# Berkeley 1973, six largest departments (Barocas et al. 2023, Table 5.1)
app <- c(825, 520, 325, 417, 191, 373, 108, 25, 593, 375, 393, 341)
rate <- c(62, 60, 37, 33, 28, 6, 82, 68, 34, 35, 24, 7) / 100
sex <- rep(c("men", "women"), each = 6)
dep <- rep(LETTERS[1:6], 2)
r <- medpth(app * rate, sex, dep, n = app, ref = "men")
r$eff[1:6, ]
#>   group effect mval           est         se          lo          hi
#> 1 women     te <NA> -0.1331869173 0.01442035 -0.16145028 -0.10492356
#> 2 women   nde0 <NA>  0.0759260656 0.02397986  0.02892641  0.12292572
#> 3 women   nie1 <NA> -0.2091129829 0.02116486 -0.25059535 -0.16763062
#> 4 women   nde1 <NA>  0.0005449591 0.01589253 -0.03060382  0.03169374
#> 5 women   nie0 <NA> -0.1337318764 0.01053585 -0.15438176 -0.11308199
#> 6 women    int <NA> -0.0753811065 0.02221261 -0.11891702 -0.03184520
#>              p           pm
#> 1 2.557873e-20  1.000000000
#> 2 1.544215e-03 -0.570071499
#> 3 5.073340e-23  1.570071499
#> 4 9.726457e-01 -0.004091687
#> 5 6.463429e-37  1.004091687
#> 6 6.897578e-04  0.565979813
```
