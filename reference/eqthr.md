# Cut-offs by group for a common error rate or stated detention rates

A remedy applied after fitting: for each group, the rule on a given
score that flags the cases above a group-specific cut, and those at the
cut with a stated probability, so that the group's false positive rate
(`crit = "fpr"`), true positive rate (`"tpr"`, equality of opportunity
in the sense of Hardt, Price and Srebro 2016) or share flagged (`"use"`,
a detention quota such as the judges' detention rate for the group,
Kleinberg et al. 2018, sec. V.B) equals a target; or the randomised
rules of least expected cost under equal opportunity (`"opp"`) or
equalised odds (`"odds"`), the post-processing of Hardt, Price and
Srebro (2016) over the convex hulls of the groups' ROC curves. Returns
the rules, each case's probability of being flagged, the groups' ROC
points, the cost and its price against each group's own best cut, and
the table of fairness measures by group under the new rule and under the
one common cut.

## Usage

``` r
eqthr(
  score,
  y = NULL,
  grp = NULL,
  crit = c("fpr", "tpr", "use", "opp", "odds"),
  target = NULL,
  cut = 0.5,
  ratio = 1
)

# S3 method for class 'eqthr'
print(x, digits = 4, ...)
```

## Arguments

- score:

  The score of each case: finite numbers, higher meaning higher risk.

- y:

  The outcomes: 0 or 1 (or `FALSE`/`TRUE`), one per case; may be `NULL`
  with `crit = "use"`.

- grp:

  The group of each case: labels, no missing values. Required: the
  default `NULL` is refused.

- crit:

  The rate made equal to the target: `"fpr"`, `"tpr"` or `"use"` (the
  share flagged); or `"opp"` (equal opportunity) or `"odds"` (equalised
  odds) at least cost, where `target` is not used (default `"fpr"`).

- target:

  `NULL` (the default) for the pooled rate of the common rule at `cut`,
  one rate in \[0, 1\] for all groups, or one per group (in the order of
  the groups, or named by them).

- cut:

  The common cut whose pooled rate is the default target and whose table
  is `tab0` (default 0.5).

- ratio:

  The cost of a false negative relative to a false positive,
  \\\lambda\\: a positive number (default 1).

- x:

  A result of `eqthr()`.

- digits:

  The number of significant digits printed. Default 4.

- ...:

  Not used here.

## Value

A list of class `"eqthr"`:

- rule:

  A data frame with one row per group: `group`, `target`, `cut`
  (\\t_g\\), `q` (\\q_g\\); `NULL` for `"opp"` and `"odds"`.

- mix:

  For `"opp"` and `"odds"`, a data frame with one row per group and cut
  used: `group`, `cut` (flag when the score exceeds it), `w` (its
  probability), `fpr`, `tpr` (of that cut); otherwise `NULL`.

- p:

  Each case's probability of being flagged, in the order given.

- tab, tab0:

  The tables by group of the rule and of the common cut: `group`, `n`,
  `base`, `use`, `tpr`, `fpr`, `fnr`, `ppv`, `npv`, `fpfn`, `fnn`,
  `acc`.

- roc:

  With `y`, the ROC points of every group: `group`, `cut`, `fpr`, `tpr`,
  `up` and `low` (on the upper or lower hull).

- cost:

  With `y`, `con`, `unc`, `price` as above.

- crit, cut, ratio:

  As given.

## Setting and notation

Cases \\i = 1, \dots, n\\ have a score \\s_i\\ (higher meaning higher
risk), a group \\g_i\\ and, unless `crit = "use"`, an outcome \\y_i \in
\\0, 1\\\\. In group \\g\\ the rule \\(t_g, q_g)\\ flags case \\i\\ with
probability \$\$\pi_i = \mathbf{1}\\s_i \> t_g\\ + q_g\\ \mathbf{1}\\s_i
= t_g\\, \qquad 0 \le q_g \< 1.\$\$ Its rates are expectations over that
randomisation, computed exactly (no draw is made): with \\TP_g =
\sum\_{i \in g} \pi_i y_i\\, \\FP_g = \sum\_{i \in g} \pi_i (1 - y_i)\\,
\\P_g\\ and \\N_g\\ the numbers of positive and negative cases and
\\n_g\\ the group size, \$\$\mathrm{fpr}\_g = FP_g / N_g, \quad
\mathrm{tpr}\_g = TP_g / P_g, \quad \mathrm{use}\_g = (TP_g + FP_g) /
n_g.\$\$

## The rule chosen

Write \\R_g\\ for the reference count of the criterion (\\FP_g\\,
\\TP_g\\ or \\TP_g + FP_g\\) and \\M_g\\ for its denominator (\\N_g\\,
\\P_g\\ or \\n_g\\). With the distinct scores of the group \\u_1 \>
\dots \> u_m\\, the rules \\(u_j, q)\\, \\q \in \[0, 1\]\\, form a path
from "flag nobody" to "flag everybody" along which \\TP_g\\, \\FP_g\\
and \\R_g\\ are non-decreasing and linear in \\q\\. For the target rate
\\\rho_g\\ the rule chosen is a point of this path with \$\$R_g = \rho_g
M_g;\$\$ such a point always exists, and where several do (a stretch of
the path on which only cases of the other outcome are added) it is the
last one for `"fpr"` (the most true positives at that false positive
rate) and the first one for `"tpr"` (the fewest false positives at that
true positive rate). Among rules that flag by the score within a group
these maximise \\TP_g\\ at the stated \\\mathrm{fpr}\_g\\ and minimise
\\FP_g\\ at the stated \\\mathrm{tpr}\_g\\. A point at a vertex is
reported with \\q_g = 0\\ and the next lower distinct score as cut
(\\t_g = -\infty\\ when everybody is flagged). With `crit = "use"` and
integer quotas \\\rho_g n_g\\ and no tied scores at the boundary, the
rule flags exactly the \\\rho_g n_g\\ highest scores of the group, as
the constrained reranking of Kleinberg et al. (2018, Table VII) does.

The target is one rate for every group or one per group. Left out, it is
the rate of the common rule \\s_i \> c\\ (`cut`) over all cases pooled,
so that the new rule matches the pooled rate in every group.

## Equal opportunity and equalised odds at least cost

With `crit = "opp"` or `"odds"` the target is not stated but chosen. In
group \\g\\, the ROC points of the cuts, \\(f\_{gj}, t\_{gj}) =
(FP\_{gj} / N_g, TP\_{gj} / P_g)\\ for the rules flagging the \\j\\
highest distinct scores (\\j = 0\\ flags nobody, the last everybody),
span a convex hull \\H_g\\; a rule that draws one of these cuts at
random with probabilities \\w\_{gj}\\ attains every point of \\H_g\\ and
nothing else among rules that use the score and the group only through
cuts. The expected cost of rates \\(f_g, t_g)\\ in every group is \$\$C
= \sum_g \left\[ N_g f_g + \lambda P_g (1 - t_g) \right\],\$\$ with
\\\lambda\\ = `ratio`. Equalised odds asks for a common point \\(f, t)
\in \bigcap_g H_g\\, and then \\C = N f + \lambda P (1 - t)\\: since
each hull contains the diagonal and lies between its lower hull \\L_g\\
and upper hull \\U_g\\, the intersection is \\\\(f, t): \max_g L_g(f)
\le t \le \min_g U_g(f)\\\\ for every \\f \in \[0, 1\]\\, so the best
point is \\t = U(f) = \min_g U_g(f)\\ with \\f\\ minimising \\N f -
\lambda P U(f)\\, a convex piecewise-linear function whose breaks are
the abscissae of the hull vertices and of the crossings of two groups'
upper hulls: all of them are evaluated, and the result is the exact
optimum of the linear programme of Hardt, Price and Srebro (2016) on the
empirical hulls, found without a solver. A group whose upper hull passes
through the point mixes two adjacent vertices; any other mixes its upper
and lower hull at \\f\\ (at most four cuts). Equal opportunity asks only
for a common \\t\\: each group then takes the least \\f_g\\ on its upper
hull at \\t\\, the total \\\sum_g N_g f_g(t) + \lambda P (1 - t)\\ is
convex and piecewise linear in \\t\\ with breaks at the ordinates of the
upper hull vertices, all of which are evaluated. Ties go to the smallest
\\f\\ (odds) or \\t\\ (opp). The mixture reported is one of possibly
several that give the same rates.

`cost` gives, per case, the expected cost of the rule (`con`), the cost
of each group's own least-cost cut (`unc`, a vertex of its path) and
their difference (`price`), for every `crit`.

## The tables

`tab` (the rule by group) and `tab0` (the common cut, \\\pi_i =
\mathbf{1}\\s_i \> c\\\\) give for each group, in expected counts: `n`,
`base`, `use`, `tpr`, `fpr`, `fnr`, `ppv`, `npv`, `fpfn` (false
positives over false negatives), `fnn` (false negatives per case of the
group: with flagging meaning detention, the failures among those
released per case heard, the "crime rate" of Kleinberg et al. 2018) and
`acc`; with `crit = "use"` and no `y`, only `n` and `use`. These are the
measures of
[`cnftab()`](https://rootcoder007.github.io/crimlab/reference/cnftab.md)
and
[`eqbase()`](https://rootcoder007.github.io/crimlab/reference/eqbase.md)
for two classes.

## Assumptions and what the rule means

The score is taken as given; nothing is refitted. A randomised rule
(\\q_g \> 0\\) treats cases with the same score differently by chance;
Berk (2019, sec. 6.4) cautions that equalising one rate moves others
(compare `tab` with `tab0`) and that different cuts by group is itself
unequal treatment by group. The rates are those of the cases given: on
training cases they are optimistic; set the cuts on evaluation cases.

## Conventions

Missing values are refused. A group with no negative case (for `"fpr"`)
or no positive case (for `"tpr"`) is refused by name. A rate with an
empty denominator is `NaN`. Groups are ordered as a factor's levels,
otherwise sorted as text. Computing time is \\O(n \log n)\\.

## What it does not do

It does not choose a stated target, which is a policy decision, and does
not draw the randomised flags: `p` gives the probabilities. The rates
and costs are those of the cases given, without intervals (a bootstrap
that repeats the choice in each resample is not provided). Rules are
mixtures of cuts on the score within group: a derived predictor that
reverses the score is not considered. For the best accuracy within a
tolerated gap, and the comparison of policies, see
[`fairfr()`](https://rootcoder007.github.io/crimlab/reference/fairfr.md).

## References

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org/>, ch. 3 (separation, pp. 56-60).

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Hardt, M., Price, E. and Srebro, N. (2016). Equality of opportunity in
supervised learning. *Advances in Neural Information Processing
Systems*, 29. Curran Associates.
<https://proceedings.neurips.cc/paper_files/paper/2016/hash/6a9659feb1216f14f7384ba499518b38-Abstract.html>

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

## See also

[`fairfr()`](https://rootcoder007.github.io/crimlab/reference/fairfr.md)
for the trade-off;
[`eqbase()`](https://rootcoder007.github.io/crimlab/reference/eqbase.md)
for a remedy before fitting;
[`cstcut()`](https://rootcoder007.github.io/crimlab/reference/cstcut.md),
[`cnftab()`](https://rootcoder007.github.io/crimlab/reference/cnftab.md),
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md).

## Examples

``` r
g <- rep(c("a", "b"), each = 4)
s <- c(0.9, 0.7, 0.3, 0.1, 0.8, 0.6, 0.4, 0.2)
r <- eqthr(s, NULL, g, crit = "use", target = c(a = 0.25, b = 0.5))
r$rule
#>   group target cut q
#> 1     a   0.25 0.7 0
#> 2     b   0.50 0.4 0
r$p
#> [1] 1 0 0 0 1 1 0 0
set.seed(1)
g <- rep(c("a", "b"), each = 200)
y <- rbinom(400, 1, ifelse(g == "a", 0.4, 0.2))
s <- plogis(-1 + 2 * y + rnorm(400))
eqthr(s, y, g, crit = "fpr", target = 0.1)
#> Cuts by group for a stated fpr
#>  group target    cut   q
#>      a    0.1 0.5407 0.7
#>      b    0.1 0.5700 0.3
#> By group under these cuts:
#>  group   n  base    use    tpr fpr    fnr    ppv    npv   fpfn  fnn    acc
#>      a 200 0.415 0.4035 0.8313 0.1 0.1687 0.8550 0.8826 0.8357 0.07 0.8715
#>      b 200 0.185 0.2165 0.7297 0.1 0.2703 0.6236 0.9362 1.6300 0.05 0.8685
#> Under the common cut 0.5:
#>  group   n  base   use    tpr    fpr    fnr    ppv    npv  fpfn   fnn   acc
#>      a 200 0.415 0.440 0.8554 0.1453 0.1446 0.8068 0.8929 1.417 0.060 0.855
#>      b 200 0.185 0.295 0.8649 0.1656 0.1351 0.5424 0.9645 5.400 0.025 0.840
#> Cost per case (constrained, unconstrained, price):
#>   con  unc price
#>  0.13 0.12  0.01
eqthr(s, y, g, crit = "odds")$cost
#>         con  unc      price
#> 1 0.1421655 0.12 0.02216548
```
