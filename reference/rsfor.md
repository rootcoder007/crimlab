# Random survival forests

A forest of survival trees for censored times, such as time to rearrest:
each tree is grown on a bootstrap sample with log-rank splits, each leaf
holds the Nelson-Aalen cumulative hazard of its rows, and the forest's
cumulative hazard is the mean over the trees (Ishwaran et al. 2008).
Returns out-of-bag cumulative hazards, survival curves and mortality,
Harrell's concordance, permutation importance and forecasts at new rows.

## Usage

``` r
rsfor(
  time,
  event,
  x,
  ntree = 200,
  mtry = NULL,
  minnode = 15,
  nsplit = 10,
  imp = FALSE,
  newx = NULL,
  seed = 1
)

# S3 method for class 'rsfor'
predict(object, newx, ...)

# S3 method for class 'rsfor'
print(x, digits = 4L, ...)

# S3 method for class 'rsfor'
plot(x, rows = 1:3, main = NULL, col = NULL, pal = NULL, ...)
```

## Arguments

- time:

  The follow-up times: positive numbers.

- event:

  1 (or `TRUE`) for an event at `time`, 0 for censoring.

- x:

  The predictors: a numeric matrix (or data frame of numeric columns),
  one row per time, no missing values.

- ntree:

  The trees. Default 200.

- mtry:

  The columns tried at each split; `NULL` for \\\lceil \sqrt p \rceil\\.

- minnode:

  The fewest rows of a node that may be split is `2 * minnode`, and each
  child keeps at least `minnode` rows. Default 15.

- nsplit:

  The cut points tried per column at a node, drawn at random among its
  distinct values (0: every distinct value). Default 10.

- imp:

  `TRUE` for the permutation importance of each column.

- newx:

  `NULL`, or rows to forecast, with the columns of `x`.

- seed:

  The seed of the bootstrap samples, the columns and the cuts: the
  core's generator draws them as R's
  [`sample.int()`](https://rdrr.io/r/base/sample.html) draws after
  `set.seed(seed)`, so R, the command line and Python grow the same
  forest (R's own stream is not touched). Default 1.

- object:

  A `rsfor` object (for
  [`predict()`](https://rdrr.io/r/stats/predict.html); `x` of
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) is one too).

- ...:

  Not used.

- digits:

  Significant digits printed. Default `4`.

- rows:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the rows
  of `newx` (or, without `newx`, of `x`, out of bag) whose survival
  curves are drawn. Default `1:3`.

- main, col, pal:

  Title, colours and palette of the plot, for `rsfor()`.

## Value

An object of class `rsfor`, a list: `times`, the event-time grid; `chf`
and `surv`, the out-of-bag cumulative hazard and survival of the rows of
`x` (rows by times; `NA` for a row in every bag); `mort`, their
out-of-bag mortality; `cindex` and `err`; with `imp = TRUE`, `imp`; with
`newx`, `pchf`, `psurv` and `pmort`; `ntree`, `nm` and `port` (the kept
model, "crimlab model" kind `"rsfor"`: trees, leaf hazards, times) for
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`lrmdl()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
and
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md).
[`predict()`](https://rdrr.io/r/stats/predict.html) returns a list of
`chf`, `surv` and `mort` at `newx`.
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (survival
curves of chosen rows) return the object invisibly.

## Splits and leaves

At a node, for a column \\j\\ and cut \\c\\, the rows with \\x_j \le c\\
go left. With distinct event times \\t\\ of the node, \\Y_t\\, \\d_t\\
the rows at risk and the events, and \\Y\_{Lt}, d\_{Lt}\\ those of the
left child, the log-rank statistic is \$\$L = \frac{\sum_t (d\_{Lt} -
Y\_{Lt} d_t / Y_t)}{\sqrt{\sum_t \frac{Y\_{Lt}}{Y_t} (1 -
\frac{Y\_{Lt}}{Y_t}) \frac{Y_t - d_t}{Y_t - 1} d_t}}\$\$ (terms with
\\Y_t = 1\\ contribute 0 to the variance), and the split of largest
\\\|L\|\\ is taken (Segal 1988; LeBlanc and Crowley 1993). A node is a
leaf when it has fewer than `2 * minnode` rows, no event, or no split
with two children of `minnode` rows. Leaf \\h\\ holds the Nelson-Aalen
estimate \\\hat H_h(t) = \sum\_{s \le t} d\_{hs} / Y\_{hs}\\ of its
bootstrap rows, on the grid of all distinct event times of the data.

## Ensemble, out-of-bag error and importance

The forest's cumulative hazard at \\x\\ is \\\hat H(t \mid x) = B^{-1}
\sum_b \hat H\_{h_b(x)}(t)\\, its survival \\\exp\\-\hat H(t \mid
x)\\\\, and the mortality \\M(x) = \sum\_{t} \hat H(t \mid x)\\ over the
event-time grid (Ishwaran et al. 2008, sec. 4.1). For a row of `x` the
out-of-bag values average only the trees whose bootstrap sample left it
out. Harrell's concordance is the share, among usable pairs (the shorter
time is an event), of pairs in which the row with the shorter time has
the larger mortality, ties in mortality counting one half; the
out-of-bag error is one minus it. The importance of column \\j\\ is the
out-of-bag concordance less that with column \\j\\ permuted among the
out-of-bag rows of each tree (Breiman 2001; Ishwaran et al. 2008, sec.
6).

## Algorithm, assumptions and what is not done

In the compiled core: bootstrap samples of \\n\\ rows with replacement,
at each node `mtry` columns and `nsplit` cuts per column, each log-rank
statistic in \\O(m \log m)\\ for a node of \\m\\ rows. Censoring must be
independent of the time given the predictors (non-informative). Survival
from the ensemble hazard (\\e^{-H}\\) is used, not the ensemble of
Kaplan-Meier curves; it is a little higher than the latter. Not done:
competing risks, other split rules, case weights, missing values,
categorical predictors. Forests from `randomForestSRC::rfsrc()` and
`ranger()` differ in their random draws and so agree only in
distribution.

## References

Ishwaran, H., Kogalur, U. B., Blackstone, E. H. and Lauer, M. S. (2008).
Random survival forests. *The Annals of Applied Statistics*, 2(3),
841-860. [doi:10.1214/08-AOAS169](https://doi.org/10.1214/08-AOAS169)

Segal, M. R. (1988). Regression trees for censored data. *Biometrics*,
44(1), 35-47. [doi:10.2307/2531894](https://doi.org/10.2307/2531894)

LeBlanc, M. and Crowley, J. (1993). Survival trees by goodness of split.
*Journal of the American Statistical Association*, 88(422), 457-467.
[doi:10.1080/01621459.1993.10476296](https://doi.org/10.1080/01621459.1993.10476296)

Harrell, F. E., Califf, R. M., Pryor, D. B., Lee, K. L. and Rosati, R.
A. (1982). Evaluating the yield of medical tests. *JAMA*, 247(18),
2543-2546.
[doi:10.1001/jama.1982.03320430047030](https://doi.org/10.1001/jama.1982.03320430047030)

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 5, pp. 205-258.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

## See also

[`kmrec()`](https://rootcoder007.github.io/crimlab/reference/kmrec.md),
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md).

## Examples

``` r
set.seed(1)
x <- cbind(age = runif(150, 18, 60), prior = rpois(150, 2))
t0 <- rexp(150, exp(-4 + 0.4 * x[, 2] - 0.02 * x[, 1]))
cn <- runif(150, 0, 150)
f <- rsfor(pmin(t0, cn), as.numeric(t0 <= cn), x, ntree = 30)
f
#> Random survival forest: 30 trees, 94 event times
#> Out-of-bag concordance: 0.6706 (error 0.3294 )
```
