# Impute missing predictors with a classification forest's proximities

Breiman's forest imputation: missing values of the predictors are first
filled with the column's median (numbers) or most frequent category,
then, `iter` times, a forest
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
is grown on the filled data and each missing value is replaced by the
proximity-weighted mean of the observed values of its column (numbers)
or the category of largest proximity-weighted count (categories).

## Usage

``` r
rfimp(x, y, iter = 5, ntree = 300, seed = 1, ...)
```

## Arguments

- x:

  The predictors with missing values: a numeric matrix or a data frame
  (numeric, factor, text or logical columns), at least two rows.

- y:

  The class of each row, no missing values.

- iter:

  The rounds of growing and imputing: one whole number, at least 1.
  Default 5.

- ntree:

  The trees of each forest. Default 300.

- seed:

  The seed of the first forest; round \\r\\ uses \`seed + r

  - 1\`. Default 1.

- ...:

  Further arguments of
  [`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
  (not `prox`, `keep`, `newx`).

## Value

A list: `x`, the predictors with the missing values imputed (the type of
the input); `err`, the out-of-bag error of the forest of each round;
`miss`, the number of missing values of each column.

## Notation and algorithm

Column \\j\\ has observed rows \\O_j\\ and missing rows \\M_j\\. Start:
\\x\_{ij}\\, \\i \in M_j\\, is the median of \\\\x\_{kj} : k \in O_j\\\\
(numbers; type 7, as
[`stats::median()`](https://rdrr.io/r/stats/median.html)) or its most
frequent category (the first in level order among ties). Round \\r\\:
grow
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
on the filled data, with proximities \\P\_{ik}\\ (see
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md));
then for \\i \in M_j\\ \$\$x\_{ij} \leftarrow \frac{\sum\_{k \in O_j}
P\_{ik} x\_{kj}}{\sum\_{k \in O_j} P\_{ik}}\$\$ for numbers, and
\\x\_{ij} \leftarrow \arg\max_c \sum\_{k \in O_j, x\_{kj} = c} P\_{ik}\\
for categories (the first level among ties). A row with no proximity to
any observed row keeps its value. All columns are updated from the same
forest (Breiman 2003; Liaw and Wiener 2002, `rfImpute()`).

## Assumptions and what is not done

The imputation uses the outcome `y` (through the forest), so imputed
values are fit for growing forests on `x` and `y`, not for other
analyses; and forecasts for new rows, whose outcome is unknown, cannot
be imputed this way. It assumes the values are missing at random given
the other columns and the class. Imputed values are single values: no
account is taken of their uncertainty. The proximities are those of all
rows, not only out of bag (as
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
computes them). The result depends on `seed`.

## References

Breiman, L. (2003). *Manual on setting up, using, and understanding
random forests V4.0*. University of California, Berkeley, Department of
Statistics.
<https://www.stat.berkeley.edu/~breiman/Using_random_forests_v4.0.pdf>

Liaw, A. and Wiener, M. (2002). Classification and regression by
randomForest. *R News*, 2(3), 18-22.

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 5, pp. 205-258.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

## See also

[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
with `prox = TRUE`;
[`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md)
for one tree.

## Examples

``` r
set.seed(1)
x <- data.frame(a = rnorm(150), b = rnorm(150))
y <- factor(ifelse(x$a + x$b > 0, "yes", "no"))
x$a[sample(150, 20)] <- NA
r <- rfimp(x, y, iter = 2, ntree = 50)
r$err
#> [1] 0.07333333 0.08666667
anyNA(r$x)
#> [1] FALSE
```
