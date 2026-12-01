# The accuracy and fairness trade-off of cut-offs by group

For each tolerated gap \\\delta\\ between groups in a chosen rate (false
positive rate, true positive rate or share flagged), the least expected
cost per case, and the best accuracy, that rules with one cut per group
(and a probability at the cut) can reach on the cases given, with the
rules that reach it. The curve gives in numbers the trade-off Berk
(2019, secs. 6.4 and 7.3) describes: what a stated degree of equality
costs in errors, from \\\delta = 0\\ (equal rates) to the unconstrained
rules. It also compares, with the same costs, the five policies of
Barocas, Hardt and Narayanan (2023, sec. 3, "Case study: Credit
scoring"): each group's own best cut, a single cut, demographic parity,
equal opportunity and equalised odds.

## Usage

``` r
fairfr(
  score,
  y = NULL,
  grp = NULL,
  crit = c("fpr", "tpr", "use"),
  ratio = 1,
  grid = NULL
)

# S3 method for class 'fairfr'
print(x, digits = 4, ...)
```

## Arguments

- score:

  The score of each case: finite numbers, higher meaning higher risk.

- y:

  The outcomes: 0 or 1 (or `FALSE`/`TRUE`), one per case.

- grp:

  The group of each case: labels, no missing values.

- crit:

  The rate whose gap between groups is constrained: `"fpr"` (the
  default), `"tpr"` or `"use"` (the share flagged).

- ratio:

  The cost of a false negative relative to a false positive: a positive
  number. Default 1.

- grid:

  `NULL` (11 gaps from 0 to that of the unconstrained rules), or the
  tolerated gaps: numbers in \[0, 1\].

- x:

  A result of `fairfr()`.

- digits:

  The number of significant digits printed. Default 4.

- ...:

  Not used here.

## Value

A list of class `"fairfr"`:

- front:

  A data frame with one row per gap: `delta`, `gap` (the largest
  difference of rates of the rule found), `loss` (expected cost per
  case), `acc`, `unc` (`TRUE` for the unconstrained row).

- rule:

  A data frame with one row per gap and group: `delta`, `group`, `cut`,
  `q`, `rate`, `use`, `tpr`, `fpr`, `ppv`.

- pol:

  A data frame with one row per policy and group: `policy`, `group`,
  `use`, `tpr`, `fpr`, `ppv`.

- tot:

  A data frame with one row per policy: `policy`, `loss` (expected cost
  per case), `diff`.

- crit, ratio:

  As given.

## Setting and notation

Cases \\i = 1, \dots, n\\ have a score \\s_i\\, an outcome \\y_i \in
\\0, 1\\\\ and a group \\g_i \in \\1, \dots, G\\\\. A rule gives each
group a cut \\t_g\\ and a probability \\q_g \in \[0, 1)\\ and flags case
\\i\\ with probability \\\pi_i = \mathbf{1}\\s_i \> t\_{g_i}\\ +
q\_{g_i} \mathbf{1}\\s_i = t\_{g_i}\\\\, as in
[`eqthr()`](https://rootcoder007.github.io/crimlab/reference/eqthr.md).
Its expected counts are \\FP = \sum_i \pi_i (1 - y_i)\\ and \\FN =
\sum_i (1 - \pi_i) y_i\\, and the rate \\r_g\\ of group \\g\\ is its
false positive rate, true positive rate or share flagged (`crit`).

## The frontier

With \\\lambda\\ the cost of a false negative relative to a false
positive (`ratio`), for each \\\delta\\ in the grid \$\$L(\delta) =
\min\_{(t_g, q_g)\_g} \frac{FP + \lambda FN}{n} \quad \text{subject to}
\quad \max_g r_g - \min_g r_g \le \delta.\$\$ The constraint holds
exactly when every \\r_g\\ lies in a common window \\\[a, a +
\delta\]\\; for fixed \\a\\ the problem separates by group. In each
group the rules form a path in order of decreasing cut along which the
counts are piecewise linear (linear in \\q\\ between two distinct
scores), so the least cost of a group over a window is reached at a
vertex of the path inside it or at the first point of rate \\a\\ or the
last of rate \\a + \delta\\. Between two consecutive values of \\a\\ at
which some group's vertex rate equals \\a\\ or \\a + \delta\\, each
group's least cost is the minimum of constants and of functions linear
in \\a\\, hence concave, and so is their sum: the minimum over \\a\\ is
attained at one of those values (or at 0 or \\1 - \delta\\), which are
all searched. The result is the exact minimum over this class of rules,
not an approximation. `acc` is \\1 - (FP + FN) / n\\ of the rule found;
with \\\lambda = 1\\, \\L(\delta) = 1 - \mathrm{acc}\\.

The grid defaults to 11 equally spaced values from 0 to \\\delta_0\\,
the gap of the unconstrained rules (each group's least-cost rule on its
own); \\\delta_0\\ is added to a grid given, and its row is marked
`unc`. Ties: the smallest \\a\\, and in a group the rule earliest on the
path (fewest flagged).

## The five policies

`pol` and `tot` compare, with cost \\FP + \lambda FN\\: `maxutil`, each
group's own least-cost cut (a vertex of its path, the first on ties);
`single`, the one cut on all cases of least total cost (the cut that
flags fewest on ties); `parity`, equal shares flagged at least cost
among rules with one cut per group and a probability at the cut (the
frontier above at \\\delta = 0\\ with `crit = "use"`); `opp` and `odds`,
the least-cost randomised rules over the groups' ROC hulls of
[`eqthr()`](https://rootcoder007.github.io/crimlab/reference/eqthr.md).
`diff` is each policy's cost minus that of `maxutil`. When a group lacks
an outcome, `pol` and `tot` are `NULL`.

## Algorithm

For \\V\\ distinct scores in all, the search evaluates \\O(V)\\ windows,
each in \\O(V)\\ time: \\O(V^2)\\ per value of \\\delta\\: about a
second in R for a few hundred distinct scores and eleven gaps, growing
with the square (the command line and Python run the same search
compiled); round the scores to coarsen it.

## Assumptions and what the curve means

The score is fixed; only the cuts move. The costs and rates are those of
the cases given, so the curve is optimistic on the cases used to choose
the rules: compute it on evaluation cases, and expect the chosen rules
to do somewhat worse on new ones. The curve shows a price, not which
point to choose; Berk (2019, sec. 6.4) cautions that equalising one rate
moves the others (see `rule`) and that different cuts by group are
unequal treatment by group.

## Conventions

Missing values are refused. A group with no negative case (for `"fpr"`)
or no positive case (for `"tpr"`) is refused by name. Rates with an
empty denominator are `NaN`.

## What it does not do

It searches one cut per group, with a probability at that cut. Mixing
two cuts per group reaches the convex hull of the group's ROC curve and
can do better where the curve is not concave; that, and constraints on
two rates at once (equalised odds, Hardt, Price and Srebro 2016), are
not searched for the frontier; only the policies `opp` and `odds` use
the ROC hulls (see
[`eqthr()`](https://rootcoder007.github.io/crimlab/reference/eqthr.md)
for equalised odds at least cost). It does not refit the score: remedies
before or within fitting
([`eqbase()`](https://rootcoder007.github.io/crimlab/reference/eqbase.md))
can move the frontier itself; training under a fairness constraint is
not provided.

## References

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org/>, ch. 3 (credit scoring, pp. 67-71).

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

Hardt, M., Price, E. and Srebro, N. (2016). Equality of opportunity in
supervised learning. *Advances in Neural Information Processing
Systems*, 29. Curran Associates.
<https://proceedings.neurips.cc/paper_files/paper/2016/hash/6a9659feb1216f14f7384ba499518b38-Abstract.html>

## See also

[`eqthr()`](https://rootcoder007.github.io/crimlab/reference/eqthr.md)
for the rule at one stated rate;
[`eqbase()`](https://rootcoder007.github.io/crimlab/reference/eqbase.md);
[`cnftab()`](https://rootcoder007.github.io/crimlab/reference/cnftab.md),
[`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md),
[`impfpr()`](https://rootcoder007.github.io/crimlab/reference/impfpr.md).

## Examples

``` r
set.seed(1)
g <- rep(c("a", "b"), each = 150)
y <- rbinom(300, 1, ifelse(g == "a", 0.4, 0.2))
s <- round(plogis(-1 + 2 * y + rnorm(300)), 2)
r <- fairfr(s, y, g, crit = "fpr")
r$front
#>          delta         gap      loss       acc   unc
#> 1  0.000000000 0.000000000 0.1247566 0.8752434 FALSE
#> 2  0.009635955 0.009635955 0.1214880 0.8785120 FALSE
#> 3  0.019271910 0.019271910 0.1190375 0.8809625 FALSE
#> 4  0.028907865 0.028907865 0.1170300 0.8829700 FALSE
#> 5  0.038543820 0.038543820 0.1163708 0.8836292 FALSE
#> 6  0.048179775 0.048179775 0.1134082 0.8865918 FALSE
#> 7  0.057815730 0.057815730 0.1113633 0.8886367 FALSE
#> 8  0.067451685 0.067451685 0.1100000 0.8900000 FALSE
#> 9  0.077087640 0.072359551 0.1100000 0.8900000 FALSE
#> 10 0.086723596 0.072359551 0.1100000 0.8900000 FALSE
#> 11 0.096359551 0.096359551 0.1100000 0.8900000  TRUE
plot(r$front$gap, r$front$acc, type = "b", xlab = "gap in fpr",
     ylab = "accuracy")
```
