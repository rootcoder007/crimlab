# Case weights that give every group the same base rate

A remedy applied before fitting (Berk 2019, secs. 6.4 and 7.3): weights
for the training cases under which each group has the same share of
positive outcomes, so that a learner fitted with them no longer sees
different base rates. With the pooled base rate as the target these are
the reweighing weights of Kamiran and Calders (2012), which make the
outcome independent of the group. Returns the weights, the base rates
before and after, the effective sample size the weighting leaves, and,
when forecasts are supplied, the table of fairness measures by group
before and after.

## Usage

``` r
eqbase(y, grp, target = NULL, ref = NULL, w = NULL, pred = NULL, pred2 = NULL)

# S3 method for class 'eqbase'
print(x, digits = 4, ...)
```

## Arguments

- y:

  The outcomes: 0 or 1 (or `FALSE`/`TRUE`), one per case.

- grp:

  The group of each case: labels, no missing values.

- target:

  `NULL`, or the base rate every group is given: one number strictly
  between 0 and 1.

- ref:

  `NULL`, or the label of the group whose base rate is the target. With
  `target` and `ref` both `NULL` the pooled base rate is used.

- w:

  `NULL`, or prior case weights: positive numbers, one per case.

- pred:

  `NULL`, or 0/1 forecasts from the model fitted without the weights.

- pred2:

  `NULL`, or 0/1 forecasts from the model refitted with the weights.

- x:

  A result of `eqbase()`.

- digits:

  The number of significant digits printed. Default 4.

- ...:

  Not used here.

## Value

A list of class `"eqbase"`:

- w:

  The weights, one per case in the order given.

- fac:

  A data frame with one row per group: `group`, `n`, `base` (the base
  rate before), `fpos` and `fneg` (the factors for its positive and
  negative cases), `basew` (the base rate under the weights: the
  target), `ess`, `essr`.

- target:

  The target base rate.

- tab, tab2:

  `NULL`, or the tables by group for `pred` and `pred2`: `group`, `n`,
  `base`, `use`, `tpr`, `fpr`, `fnr`, `ppv`, `npv`, `fpfn`.

## Setting and notation

Cases \\i = 1, \dots, n\\ have an outcome \\y_i \in \\0, 1\\\\, a group
\\g_i\\ and a prior weight \\w_i\\ (1 when `w` is `NULL`). The base rate
of group \\g\\ is \$\$p_g = \frac{\sum\_{i: g_i = g} w_i y_i}{\sum\_{i:
g_i = g} w_i},\$\$ estimating \\\Pr(Y = 1 \mid G = g)\\. The target
\\p^\*\\ is the pooled rate \\\sum_i w_i y_i / \sum_i w_i\\ (the
default), the rate of the group `ref`, or the number `target`.

## The weights

Each case's weight is multiplied by a factor that depends on its group
and outcome, \$\$w_i^\* = w_i \times \begin{cases} p^\* / p\_{g_i} & y_i
= 1, \\ (1 - p^\*) / (1 - p\_{g_i}) & y_i = 0, \end{cases}\$\$ the only
factors constant within group and outcome that leave each group's total
weight unchanged and give it the base rate \\p^\*\\: \$\$\sum\_{i: g_i =
g} w_i^\* = W_g p_g \frac{p^\*}{p_g} + W_g (1 - p_g) \frac{1 - p^\*}{1 -
p_g} = W_g, \qquad \frac{\sum\_{i: g_i = g} w_i^\* y_i}{\sum\_{i: g_i =
g} w_i^\*} = p^\*,\$\$ with \\W_g\\ the group's total prior weight. With
the pooled target, the factor is \\\Pr(G = g) \Pr(Y = y) / \Pr(G = g, Y
= y)\\ in sample shares, the reweighing of Kamiran and Calders (2012).
Example: a group with base rate 0.4 moved to 0.2 has factors 0.5 for its
positives and 4/3 for its negatives.

Unequal weights cost precision. `ess` is Kish's effective sample size of
each group after weighting, \$\$\mathrm{ess}\_g = \frac{(\sum\_{i: g_i =
g} w_i^\*)^2}{\sum\_{i: g_i = g} w_i^{\*2}},\$\$ and `essr` its ratio to
the same quantity under the prior weights.

## Before and after tables

With `pred` (0/1 forecasts of a model fitted without the weights) and
`pred2` (those of the model refitted with them: the refit is the
analyst's, with a learner that takes case weights), `tab` and `tab2`
give for each group, on the cases as observed (unweighted, as Berk's
tables on test data): the base rate, the use rate, `tpr`, `fpr`, `fnr`,
`ppv`, `npv` and `fpfn` (false positives over false negatives, the cost
ratio the table implies), each as defined in
[`cnftab()`](https://rootcoder007.github.io/crimlab/reference/cnftab.md)
and
[`cstcut()`](https://rootcoder007.github.io/crimlab/reference/cstcut.md).
Comparing the two shows what the remedy changed and what it cost: Berk
(2019, sec. 7.3) finds the error rates and forecasting accuracies of two
groups brought together while the implied cost ratios move apart and
accuracy falls.

## Assumptions and what the weights mean

The weights change the data a learner sees, not the cases: they treat a
positive outcome in one group as counting for less (or more) than in
another, which is itself unequal treatment, and they are a remedy only
on the view that the difference in recorded base rates should not inform
the forecasts (for instance because it reflects how outcomes are
recorded; see
[`nsbnd()`](https://rootcoder007.github.io/crimlab/reference/nsbnd.md)).
Equal base rates make it possible, not certain, for error rates and
forecasting accuracy to be equal across groups together
([`impfpr()`](https://rootcoder007.github.io/crimlab/reference/impfpr.md)).
The weights are functions of estimated base rates: there is no interval
here, and an analysis that uses them should repeat the weighting inside
any resampling
([`optbs()`](https://rootcoder007.github.io/crimlab/reference/optbs.md)).

## Algorithm

Two passes: the group base rates and the target, then the factors and
Kish's sums; closed form, \\O(n)\\, no iteration and no randomness.

## Conventions

Missing values are refused. A group whose base rate is 0 or 1 cannot be
moved to another rate and is refused by name, as is a target of 0 or 1.
Groups are ordered as a factor's levels, otherwise sorted as text.
Computing time is linear in `n`.

## What it does not do

It does not fit a model, choose the target (the pooled rate and a
group's own rate give different answers, and Berk notes that the choice
of which group's rate to adopt is a policy decision), or adjust
forecasts after fitting (see
[`eqthr()`](https://rootcoder007.github.io/crimlab/reference/eqthr.md)).
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md) and
[`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md)
measure disparities; `eqbase()` is a remedy and shows its price.

## References

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Kamiran, F. and Calders, T. (2012). Data preprocessing techniques for
classification without discrimination. *Knowledge and Information
Systems*, 33(1), 1-33.
[doi:10.1007/s10115-011-0463-8](https://doi.org/10.1007/s10115-011-0463-8)

Kish, L. (1965). *Survey Sampling*. New York: Wiley.

## See also

[`eqthr()`](https://rootcoder007.github.io/crimlab/reference/eqthr.md)
for a remedy after fitting;
[`fairfr()`](https://rootcoder007.github.io/crimlab/reference/fairfr.md)
for the trade-off;
[`cnftab()`](https://rootcoder007.github.io/crimlab/reference/cnftab.md),
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md),
[`impfpr()`](https://rootcoder007.github.io/crimlab/reference/impfpr.md).

## Examples

``` r
set.seed(1)
g <- rep(c("a", "b"), each = 200)
y <- rbinom(400, 1, ifelse(g == "a", 0.4, 0.2))
r <- eqbase(y, g, ref = "b")
r$fac
#>   group   n  base      fpos     fneg basew      ess      essr
#> 1     a 200 0.415 0.4457831 1.393162 0.185 164.2175 0.8210873
#> 2     b 200 0.185 1.0000000 1.000000 0.185 200.0000 1.0000000
tapply(r$w * y, g, sum) / tapply(r$w, g, sum)
#>     a     b 
#> 0.185 0.185 
```
