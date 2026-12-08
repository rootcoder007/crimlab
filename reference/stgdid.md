# Effects of a policy adopted at different times

Difference-in-differences estimators for staggered adoption that never
use an already-treated unit as a control: the group-time effects of
Callaway and Sant'Anna (2021), optionally with covariates; the
regression on cohort-period cells of Wooldridge (2021); and, for a
treatment that switches on and off, the estimator of de Chaisemartin and
D'Haultfoeuille (2020) with its placebo. Standard errors come from the
cluster bootstrap.

## Usage

``` r
stgdid(
  y,
  unit,
  time,
  first = NULL,
  trt = NULL,
  mthd = "csa",
  ctrl = "notyet",
  adj = NULL,
  est = "dr",
  clus = NULL,
  reps = 499,
  seed = NULL,
  level = 0.95
)
```

## Arguments

- y:

  The outcome: finite numbers, one per row (counts from 0 for
  `fam = "pois"` or `"nb"`).

- unit:

  The unit of each row: labels.

- time:

  The period of each row: numbers (a year, a month index); each unit at
  most once per period.

- first:

  The period each row's unit is first treated (constant within units;
  `NA`, 0 or `Inf` for never), or `NULL` with `trt`.

- trt:

  The treatment of each row, 0 or 1, or `NULL` with `first`. For
  `mthd = "csa"` and `"wool"` it must stay on once on.

- mthd:

  `"csa"`, `"wool"` or `"dcdh"` (default `"csa"`).

- ctrl:

  `"notyet"` or `"never"`: the comparison units of `"csa"` (default
  `"notyet"`).

- adj:

  `NULL` (the default: no covariates) or covariates for `"csa"`: a data
  frame or list of columns, a numeric matrix or one vector, one value
  per row.

- est:

  With `adj`: `"dr"`, `"ipw"` or `"reg"` (default `"dr"`).

- clus:

  `NULL` (resample units) or the cluster of each row, constant within
  units.

- reps:

  The bootstrap samples: a whole number from 0 (no standard errors).
  Default 499.

- seed:

  The seed of the bootstrap: `NULL` to draw it from R's generator (so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it), or a
  whole number from 0.

- level:

  The confidence level of the intervals: one number strictly between 0
  and 1 (default 0.95).

## Value

An object of class `stgdid`, a list: `att`, the group-time effects
(`cohort`, `period`, `evtm`, `est`, `se`, `lo`, `hi`, `ncoh` the
cohort's size; `NULL` for `"dcdh"`); `overall` (`term`, `est`, `se`,
`lo`, `hi`, and for `"dcdh"` the rows `"effect"` and `"placebo"` with
`n`, the switchers); `dynamic`, by event time (`evtm`, `est`, `se`,
`lo`, `hi`; `NULL` for `"dcdh"`); `mthd`; `ctrl`; `reps`; and `level`.

## Details

Let cohort \\g\\ be the units first treated in period \\g\\, with
\\n_g\\ units, \\Y\_{it}\\ the outcome of unit \\i\\ in period \\t\\,
and the comparison units \\C\_{gt}\\ those never treated
(`ctrl = "never"`) or not yet treated by period \\\max(t, b)\\
(`"notyet"`, outside cohort \\g\\). For `mthd = "csa"` the group-time
effect is the cohort's mean change from the base period \\b\\ less the
comparison units', \$\$\begin{aligned} \widehat{\mathrm{ATT}}(g, t) &=
\frac{1}{n_g} \sum\_{i \in g} \Delta_i - \frac{1}{\|C\_{gt}\|} \sum\_{i
\in C\_{gt}} \Delta_i, \\ \Delta_i &= Y\_{it} - Y\_{ib},
\end{aligned}\$\$ with \\b = g - 1\\ from adoption on (\\t \ge g\\) and
\\b = t - 1\\ before (the `"varying"` base of the 'did' package), so an
effect before adoption is a placebo over one period. With `adj`,
parallel trends need hold only given the covariates \\X_i\\, taken at
the base period, and each cell is the estimator of Sant'Anna and Zhao
(2020) on the cohort and its comparison units: \$\$\begin{aligned}
\widehat{\mathrm{ATT}}\_{dr}(g, t) &= \frac{1}{n_g} \sum\_{i \in g}
\\\Delta_i - \hat m(X_i)\\ - \frac{\sum\_{i \in C} \omega_i \\\Delta_i -
\hat m(X_i)\\}{\sum\_{i \in C} \omega_i}, \\ \omega_i &= \frac{\hat
p(X_i)}{1 - \hat p(X_i)}, \end{aligned}\$\$ with \\\hat m\\ the
least-squares fit of \\\Delta\\ on \\X\\ among the comparison units and
\\\hat p\\ the logistic propensity of belonging to the cohort, fitted on
the cohort and its comparison units (capped at \\1 - 10^{-6}\\). `"ipw"`
is the same with \\\hat m = 0\\; `"reg"` is the first term alone,
\\n_g^{-1} \sum\_{i \in g} \\\Delta_i - \hat m(X_i)\\\\. Comparison
units with \\\hat p \ge 0.995\\ get weight 0, as 'DRDID' does. Use
covariates fixed before treatment.

For `mthd = "wool"`, the regression of the outcome on unit and period
effects and one indicator for every treated cohort-period cell,
\$\$Y\_{it} = \alpha_i + \lambda_t + \sum\_{g} \sum\_{s \ge g}
\tau\_{gs} 1\\G_i = g, t = s\\ + \varepsilon\_{it},\$\$ gives each
\\\mathrm{ATT}(g, t)\\ after adoption as \\\hat\tau\_{gt}\\ (without
covariates this is the imputation estimator); without units never
treated, the periods from the last adoption on are left out.

The overall effect averages the effects after adoption weighted by
cohort size (the `"simple"` aggregation of 'did'), and the effect at
event time \\e\\ averages over the cohorts observed at \\e\\:
\$\$\begin{aligned} \hat\theta &= \frac{\sum\_{(g, t): t \ge g} n_g
\widehat{\mathrm{ATT}}(g, t)}{\sum\_{(g, t): t \ge g} n_g}, \\
\hat\theta(e) &= \frac{\sum_g n_g \widehat{\mathrm{ATT}}(g, g + e)}
{\sum_g n_g}, \end{aligned}\$\$ over the cells that could be estimated.
Event time counts observed periods, so \\e \< 0\\ are the placebo cells.
Units treated from the first period are left out.

For `mthd = "dcdh"`, in each period \\t\\ the \\N\_{+,t}\\ units that
switch into treatment are compared with the units untreated in \\t - 1\\
and \\t\\, and the \\N\_{-,t}\\ units that switch out with the units
treated in both: \$\$\begin{aligned} \mathrm{DID}\_{+,t} &=
\bar\Delta\_{\mathrm{join}} - \bar\Delta\_{\mathrm{stay\\0}}, \\
\mathrm{DID}\_{-,t} &= \bar\Delta\_{\mathrm{stay\\1}} -
\bar\Delta\_{\mathrm{leave}}, \\ \mathrm{DID}\_M &= \frac{\sum_t
(N\_{+,t} \mathrm{DID}\_{+,t} + N\_{-,t} \mathrm{DID}\_{-,t})}{\sum_t
(N\_{+,t} + N\_{-,t})}, \end{aligned}\$\$ with \\\bar\Delta\\ the mean
change \\Y\_{it} - Y\_{i,t-1}\\ of each group; a period enters only for
the switchers that have a comparison group in it, and `n` counts those
switchers. The placebo runs the same comparison one period earlier
(change from \\t - 2\\ to \\t - 1\\), for units whose treatment did not
change over those two periods; it should be near zero.

Standard errors are the standard deviations (on \\R - 1\\) over the
\\R\\ = `reps` bootstrap samples of the clusters (units by default),
drawn with replacement, with everything recomputed; a sample in which an
estimate cannot be computed is dropped for that estimate. Intervals are
normal: \\\hat\theta \pm z\_{1 - \alpha/2}\\ \mathrm{se}\\, with \\1 -
\alpha\\ the `level`.

The effects are averages over the treated places under the parallel
trends assumption; they say nothing about why one place changed, and a
placebo far from zero is a warning that the assumption fails.

Errors: an unbalanced panel; both or neither of `first` and `trt`;
`first` not one of the periods; `trt` not 0 or 1, or switching off for
`"csa"` and `"wool"`; `adj` with another `mthd`; `clus` not constant
within units, or one cluster; no unit first treated after the first
period; for `"dcdh"`, no switcher with a comparison; `reps` not a whole
number from 0; `level` outside 0 to 1.

**Notation.** Units \\i\\, periods \\t = 1, \dots, T\\ (the sorted
distinct values of `time`), \\G_i\\ the first treated period of unit
\\i\\ (\\\infty\\ for never), cohort \\g = \\i : G_i = g\\\\, \\D\_{it}
\in \\0, 1\\\\ the treatment for `"dcdh"`; the other symbols as in the
displays above. The estimand of each cell is \\\mathrm{ATT}(g, t) =
E\[Y\_{it}(g) - Y\_{it}(\infty) \mid G_i = g\]\\.

**Algorithm.** `"csa"` without `adj`: means of changes, closed form.
With `adj`: the outcome regression by least squares and the propensity
by logistic regression, each by iteratively reweighted least squares
(tolerance \\10^{-10}\\, at most 50 steps); a cell whose fit fails is
`NaN` and left out of the aggregates. `"wool"`: the two-way
fixed-effects fit of
[`didfe()`](https://rootcoder007.github.io/crimlab/reference/didfe.md)
(its iterative projections, tolerance \\10^{-10}\\, at most 10000
iterations) with one indicator per treated cohort-period cell. `"dcdh"`:
means of changes per period, closed form. The bootstrap redraws whole
clusters (only clusters with a unit the estimate uses), a unit drawn
twice entering twice, and recomputes everything, `reps` times from one
stream of the package's generator.

**Assumptions.** Parallel trends (unconditional, or given \\X_i\\ with
`adj`) for the comparison chosen; no anticipation before \\g\\; for
`"dcdh"` also that the effect does not depend on past treatment beyond
the current one; with `adj`, overlap (propensities below 1). Clusters
independent. The bootstrap intervals are pointwise and normal; with few
clusters they are unreliable.

## Worked example

The Golub Capital Social Impact Lab (2023, ch. 7) compares difference in
differences, synthetic control and synthetic difference in differences
on the California tobacco panel (sec. 7.2.2 for difference in
differences, with an event-study output for staggered adoption).

## References

Callaway, B. and Sant'Anna, P. H. C. (2021). Difference-in-differences
with multiple time periods. *Journal of Econometrics*, 225(2), 200-230.
[doi:10.1016/j.jeconom.2020.12.001](https://doi.org/10.1016/j.jeconom.2020.12.001)

Sant'Anna, P. H. C. and Zhao, J. (2020). Doubly robust
difference-in-differences estimators. *Journal of Econometrics*, 219(1),
101-122.
[doi:10.1016/j.jeconom.2020.06.003](https://doi.org/10.1016/j.jeconom.2020.06.003)

Wooldridge, J. M. (2021). Two-way fixed effects, the two-way Mundlak
regression, and difference-in-differences estimators.
[doi:10.2139/ssrn.3906345](https://doi.org/10.2139/ssrn.3906345)

de Chaisemartin, C. and D'Haultfoeuille, X. (2020). Two-way fixed
effects estimators with heterogeneous treatment effects. *American
Economic Review*, 110(9), 2964-2996.
[doi:10.1257/aer.20181169](https://doi.org/10.1257/aer.20181169)

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## See also

[`didfe()`](https://rootcoder007.github.io/crimlab/reference/didfe.md)
for two-way fixed effects with one adoption date,
[`polex()`](https://rootcoder007.github.io/crimlab/reference/polex.md)
for the simulated panel.

## Examples

``` r
d <- expand.grid(year = 2015:2024, town = LETTERS[1:12])
i <- match(d$town, LETTERS)
d$first <- c(2019, 2019, 2019, 2019, 2021, 2021, 2021, 2021,
             NA, NA, NA, NA)[i]
on <- !is.na(d$first) & d$year >= d$first
d$rate <- 30 + i + 0.5 * (d$year - 2015) - 4 * on + sin(seq_len(120))
s <- stgdid(d$rate, d$town, d$year, d$first, reps = 99, seed = 1)
s$overall
#>   term       est        se        lo        hi
#> 1  att -4.034678 0.4943916 -5.003667 -3.065688
s$dynamic
#>    evtm         est        se         lo         hi
#> 1    -5 -0.37997631 0.3609287 -1.0873837  0.3274310
#> 2    -4 -0.22087536 0.4097379 -1.0239469  0.5821962
#> 3    -3  0.17184724 0.3162810 -0.4480521  0.7917466
#> 4    -2  0.12208141 0.3516011 -0.5670441  0.8112069
#> 5    -1  0.03901677 0.3476043 -0.6422751  0.7203086
#> 6     0 -4.07991970 0.3376486 -4.7416987 -3.4181407
#> 7     1 -4.20529807 0.6010068 -5.3832497 -3.0273464
#> 8     2 -4.06033981 0.7271590 -5.4855453 -2.6351344
#> 9     3 -4.07107236 0.6724557 -5.3890612 -2.7530835
#> 10    4 -3.58751419 0.6612129 -4.8834677 -2.2915606
#> 11    5 -3.92600168 0.1549628 -4.2297231 -3.6222803
# a by-law some towns repeal
d$law <- as.integer(on & !(i == 1 & d$year >= 2022))
stgdid(d$rate, d$town, d$year, trt = d$law, mthd = "dcdh", reps = 49,
       seed = 1)$overall
#>      term        est        se         lo         hi n
#> 1  effect -3.6698465 0.4276516 -4.5080282 -2.8316647 9
#> 2 placebo -0.0742311 0.3569557 -0.7738514  0.6253892 9
# the simulated panel of polex(): a reform with a known effect of -3
p <- polex()
stgdid(p$crmrate, p$district, p$month, p$refmonth, reps = 49,
       seed = 1)$overall
#>   term       est        se       lo        hi
#> 1  att -2.825844 0.3376925 -3.48771 -2.163979
```
