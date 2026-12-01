# A release rule that reranks everyone, with imputation and a bound

A rule that releases by predicted risk alone releases some cases the
decision-makers detained, whose outcomes were never seen. `rernkr()`
scores such a rule as Kleinberg et al. (2018, IV.C, Table IV) do: the
outcomes of released cases are used as seen; a detained case the rule
releases gets its imputed risk up to the release rate of the most
lenient decision-makers in its bin of imputed risk, and \\\min(1, \alpha
v)\\ beyond it, for a grid of \\\alpha\\ from 1 (selection on
observables) to `Inf` (every such case fails). The rule releases the
cases of lowest `risk` up to the decision-makers' release rate (its
outcome rate is reported) and up to their outcome rate (its release rate
is reported), or is given as `rule`.

## Usage

``` r
rernkr(
  y,
  rel,
  risk,
  imp = NULL,
  rule = NULL,
  alpha = c(1, 1.25, 1.5, 2, 3, Inf),
  rmax = NULL,
  bins = 100,
  len = NULL,
  dm = NULL,
  strata = NULL,
  q = 5,
  minj = NULL,
  by = NULL,
  w = NULL,
  nboot = 0,
  seed = NULL,
  level = 0.95,
  narm = FALSE
)
```

## Arguments

- y:

  The outcome: 0 or 1, one per case, or several outcomes as named
  columns (a matrix or data frame); read only where `rel` is `TRUE`.

- rel:

  Released: `TRUE`/`FALSE` (or 1/0), one per case.

- risk:

  The rule's score: numbers, one per case; the lowest is released first.

- imp:

  `NULL` (`risk`), or the imputed risk of each case: numbers from 0 to
  1, one column per outcome.

- rule:

  `NULL`, or the rule's release set: `TRUE`/`FALSE` per case.

- alpha:

  The bound's factors: numbers from 1, `Inf` allowed. Default
  `c(1, 1.25, 1.5, 2, 3, Inf)`.

- rmax:

  `NULL`, or the most lenient release rate in each bin: `bins` numbers
  from 0 to 1.

- bins:

  The bins of imputed risk: a whole number from 1. Default 100.

- len:

  `NULL`, or the leniency group of each case: labels (`NA` for none).

- dm:

  `NULL`, or the decision-maker of each case: labels. Needed to form the
  groups when `len` is `NULL`, and for intervals.

- strata:

  `NULL` (one cell), or the cell of each case within which cases are
  assigned as if at random: labels.

- q:

  The number of leniency groups formed in each cell: a whole number
  from 2. Default `5`.

- minj:

  The fewest decision-makers a cell needs for groups: `NULL` (`q`) or a
  whole number from 2.

- by:

  `NULL`, or labels: the evaluation is repeated on each subset.

- w:

  `NULL` for equal weights, or one non-negative weight per case.

- nboot:

  The bootstrap replicates: a whole number from 0. Default `0`.

- seed:

  `NULL` (drawn from R's generator) or a whole number from 0: the seed
  of the bootstrap.

- level:

  The level of the intervals: one number in (0, 1). Default `0.95`.

- narm:

  `FALSE` refuses missing values; `TRUE` drops those cases. Default
  `FALSE`.

## Value

A list of class `rernkr`: `tab`, a data frame with a row per subset,
outcome and \\\alpha\\ (`by` with `by`, `y`, `alpha`, `rj` \\R_j\\, `cj`
\\C_j\\; without `rule` `crel`, `unobs`, `rcrime`; with `rule` `rrule`,
`crule`, `unobs`; with `nboot` `lo`, `hi`, and without `rule` `rlo`,
`rhi`); `n`, `ndrop`, `nboot`, `level`, `seed`.

## Setting and notation

Cases \\i = 1, \dots, n\\ with weights \\w_i \ge 0\\, \\W = \sum_i
w_i\\, the decision \\r_i\\ (1 for released, `rel`), the outcome \\y_i
\in \\0, 1\\\\ seen when \\r_i = 1\\, the rule's score \\m_i\\ (`risk`;
the rule releases the lowest first) and an imputed risk \\v_i \in \[0,
1\]\\ (`imp`), the prediction of \\E\[y \mid x, r = 1\]\\ from a model
fitted on other cases (Kleinberg et al. fit it on a separate imputation
set; `risk` itself is used when `imp` is `NULL`, which they report gives
similar results). The decision-makers release \\R_j = W^{-1} \sum_i w_i
r_i\\ with outcome rate per case heard \\C_j = W^{-1} \sum_i w_i r_i
y_i\\. The estimand is the outcome rate per case heard that the rule
would produce on these cases, \\W^{-1} \sum\_{i \in M} w_i y_i(1)\\,
with \\M\\ its released set.

## Estimator

Cut the cases into `bins` bins of equal weight of \\v\\ (bin \\b\\
holding weight \\N_b\\, of which \\Q_b\\ released), let \\\rho_b\\ be
the most lenient release rate in the bin (`rmax`: given per bin, or the
weighted release rate of the reference leniency group (`len`, or groups
formed from `dm` as in
[`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md))
in the bin, or, with neither, \\Q_b / N_b\\), and give each bin the
budget \\B_b = \max(0, \rho_b N_b - Q_b)\\ of detained weight that may
be proxied by \\v\\. The rule's detained cases are taken in ascending
order of \\(m_i, v_i)\\; a case receives the budget left in its bin,
\\t_i = \min(w_i, \max(0, B_b - D_i))\\ with \\D_i\\ the detained weight
of the bin taken before it, and contributes \$\$c_i = \begin{cases} w_i
y_i & r_i = 1, \\ t_i v_i + (w_i - t_i) \min(1, \alpha v_i) & r_i = 0,
\end{cases}\$\$ with \\\min(1, \infty \cdot v) = 1\\ for every \\v\\,
the worst case. The rule's outcome rate is \\C(M) = W^{-1} \sum\_{i \in
M} c_i\\. Releasing by \\m\\ from the lowest, cases with equal \\m\\
form a block released in equal proportion, so \\C\\ as a function of the
release rate \\s\\ is piecewise linear with knots at the block ends;
`crel` \\= C(R_j)\\, `unobs` the detained weight released at \\R_j\\
over \\W\\, and `rcrime` \\= \max\\s : C(s) \le C_j\\\\, the most the
rule can release at the decision-makers' outcome rate. With `rule`,
\\M\\ is that set: `rrule` \\= W^{-1} \sum\_{i \in M} w_i\\, `crule` \\=
C(M)\\.

With `rmax = NULL` and no groups, \\\alpha = \infty\\ gives the upper
end of the assumption-free interval of
[`sellab()`](https://rootcoder007.github.io/crimlab/reference/sellab.md),
per case heard: `crule` equals `sellab(y, rel, rule)["upper"]` times
`rrule`.

## Variance and intervals

The paper gives none. With `nboot` above 0 (an addition, not in the
paper) the decision-makers (`dm`) are resampled within cells as in
[`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md),
bins, budgets and the rule recomputed, and `lo` and `hi` are percentile
limits of `crel` (or `crule`); `rlo` and `rhi` of `rcrime`. The
imputation model is held fixed: its own error is not counted.

## Algorithm

One sort by \\(m, v)\\, \\O(n \log n)\\ per outcome, subset and
replicate; the budgets are cumulative sums within bins.

## Assumptions

At \\\alpha = 1\\ the imputation assumes that within a bin the detained
cases a rule releases fail at the rate of comparable released ones
(selection on observables, up to the lenient rate). The budget
\\\rho_b\\ rests on the leniency groups hearing comparable cases, the
evidence for which Kleinberg et al. take from the calibration of a model
trained on the most lenient group's released within the stricter groups.
Larger \\\alpha\\ lets the unseen fail more often; nothing in the data
bounds them below 1. The outcome of a detained case is 0.

## Edge cases and conventions

The result does not depend on the order of the rows. A rule that
releases no detained case is scored exactly (every \\\alpha\\ gives the
same). `alpha` below 1 is refused. Missing values are refused unless
`narm = TRUE` (`y` is read only for released cases). With `by`
(decision-maker, say) the computation is repeated on each subset: its
own \\R_j\\, \\C_j\\, bins and budgets.

## Relation to other functions

[`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md)
compares without imputation by only detaining more of the lenient
group's released;
[`sellab()`](https://rootcoder007.github.io/crimlab/reference/sellab.md)
gives the assumption-free interval;
[`jdgdm()`](https://rootcoder007.github.io/crimlab/reference/jdgdm.md)
decomposes the gap between decision-makers and the rule with this
evaluation.

## References

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

## See also

[`cntrct()`](https://rootcoder007.github.io/crimlab/reference/cntrct.md),
[`sellab()`](https://rootcoder007.github.io/crimlab/reference/sellab.md),
[`jdgdm()`](https://rootcoder007.github.io/crimlab/reference/jdgdm.md).

## Examples

``` r
set.seed(5)
n <- 2000
risk <- runif(n)
rel <- runif(n) < 1 - 0.6 * risk
y <- ifelse(rel, rbinom(n, 1, risk / 2), NA)
rernkr(y, rel, risk, imp = risk / 2, alpha = c(1, 2, Inf))$tab
#>   y alpha    rj    cj      crel unobs    rcrime
#> 1 y     1 0.695 0.148 0.1250368 0.147 0.7632860
#> 2 y     2 0.695 0.148 0.1590735 0.147 0.6741579
#> 3 y   Inf 0.695 0.148 0.2380000 0.147 0.5390000
```
