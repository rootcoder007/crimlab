# Repair of features so that groups share one distribution

Moves each numeric feature, within each group, onto a common target
distribution (the median of the groups' quantile functions) while
keeping each person's rank within their group: the repair of Feldman et
al. (2015), full or partial, a pre-processing step that removes what a
feature says about group membership through its distribution.

## Usage

``` r
fdrep(x, grp, lambda = 1, narm = FALSE)
```

## Arguments

- x:

  The features: a numeric vector, matrix or data frame.

- grp:

  The groups: labels, or a list of label vectors.

- lambda:

  The amount of repair, from 0 (none) to 1 (full). Default `1`.

- narm:

  `TRUE` to leave rows with a missing group unchanged. Default `FALSE`.

## Value

A list of class `fdrep`: `x`, the repaired features in the form of the
input; `cols`, the names of the repaired columns; `lambda`.

## Setting and notation

People \\i = 1, \dots, n\\ in groups \\g = 1, \dots, K\\; for one
numeric feature \\x\\, \\n_g\\ the non-missing values of group \\g\\ and
\\Q_g(u) = \min\\x_i : g_i = g,\\ F_g(x_i) \ge u\\\\ its type-1 quantile
function (\\F_g\\ the empirical distribution function).

## Estimator

Each person's within-group quantile level is \\u_i =
\mathrm{rank}\_g(x_i) / n_g\\ (ties get their average rank), and
\$\$\tilde x_i = \mathrm{median}\_{g = 1, \dots, K}\\ Q_g(u_i), \qquad
x_i^{(\lambda)} = (1 - \lambda)\\ x_i + \lambda\\ \tilde x_i,\$\$ the
median over groups being R's
[`median()`](https://rdrr.io/r/stats/median.html) (the mean of the two
middle values for an even number of groups). With \\\lambda = 1\\ (full
repair) and no ties every group's repaired values have the same
distribution when the groups are of equal size; with \\\lambda \< 1\\
each value moves the fraction \\\lambda\\ of the way (the geometric
partial repair of Feldman et al.). Ranks within groups are kept, so a
model that uses only within-group order is unaffected.

## Algorithm

For each numeric column: the within-group ranks (average ranks on ties);
for every value its level \\u_i\\; \\Q_g(u_i) = x\_{g,(\lceil u_i n_g
\rceil)}\\, the \\\lceil u_i n_g \rceil\\-th smallest value of group
\\g\\ (a fuzz of \\10^{-9}\\ so that a level that is a multiple of \\1 /
n_g\\ up to rounding is not pushed up); the median across groups; the
mixture. A closed form, \\O(n K)\\ per column after the sorts.

## Assumptions

None for the computation. Reading the repaired feature as free of group
information assumes the group carries its information through the
marginal distribution of that feature alone, and full equality of the
repaired distributions needs groups of equal size without ties.

## What is not done

Features are repaired one at a time: dependence between features that
carries group information is left. The balanced error rate of predicting
the group from the features, Feldman et al.'s certificate of disparate
impact, is not computed here (see
[`prxaud()`](https://rootcoder007.github.io/crimlab/reference/prxaud.md)
for predicting the group from features). Repairing features changes what
a model is trained on; it does not by itself make its decisions fair
under any of the criteria of
[`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md).

## Edge cases

Non-numeric columns are returned unchanged and not listed in `cols`.
Missing values in a feature stay missing and are left out of that
feature's ranks; a missing group label is refused unless `narm = TRUE`,
which leaves that person's row unchanged. A group with one value maps it
to the median of the groups' maxima.

## References

Feldman, M., Friedler, S. A., Moeller, J., Scheidegger, C. and
Venkatasubramanian, S. (2015). Certifying and removing disparate impact.
*Proceedings of the 21st ACM SIGKDD International Conference on
Knowledge Discovery and Data Mining*, 259-268.
[doi:10.1145/2783258.2783311](https://doi.org/10.1145/2783258.2783311)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`roemer()`](https://rootcoder007.github.io/crimlab/reference/roemer.md),
[`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md).

## Examples

``` r
x <- c(1, 2, 3, 4, 3, 4, 5, 6)
g <- rep(c("a", "b"), each = 4)
fdrep(x, g)$x
#> [1] 2 3 4 5 2 3 4 5
fdrep(x, g, lambda = 0.5)$x
#> [1] 1.5 2.5 3.5 4.5 2.5 3.5 4.5 5.5
```
