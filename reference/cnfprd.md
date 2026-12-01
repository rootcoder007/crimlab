# Conformal prediction intervals and sets for risk forecasts

Turns the forecasts of any learner into intervals (a numeric outcome) or
sets of classes (a categorical outcome) that hold the true value with
probability at least `level` in finite samples, whatever the learner and
the distribution of the data, so long as the calibration rows and the
new rows are exchangeable. Three forms: split conformal (forecasts of
held-out calibration rows), CV+ (out-of-fold forecasts and the forecasts
of each fold's model at the new rows) and Mondrian conformal (the same
within groups, so that coverage holds in each group, for example each
district, and not only on average).

## Usage

``` r
cnfprd(
  pcal,
  ycal,
  pnew,
  level = 0.9,
  grp = NULL,
  newgrp = NULL,
  fold = NULL,
  bycls = FALSE,
  ynew = NULL
)

# S3 method for class 'cnfprd'
print(x, digits = 4L, ...)

# S3 method for class 'cnfprd'
plot(x, main = NULL, col = NULL, pal = NULL, ...)
```

## Arguments

- pcal:

  The forecasts at the calibration rows: a numeric vector (numeric
  outcome), or a numeric matrix of class probabilities with one column
  per class named by its class (categorical outcome). With `fold`, the
  out-of-fold forecasts (each row's forecast by the model fitted without
  its fold).

- ycal:

  The outcomes at the calibration rows: numbers, or classes (factor,
  text or numbers) among the column names of `pcal`.

- pnew:

  The forecasts at the new rows: a numeric vector, or a matrix with the
  columns of `pcal`. With `fold`, a matrix with one column per fold,
  column `k` the forecasts of the model fitted without fold `k`.

- level:

  The coverage asked for, \\1 - \alpha\\: one number strictly between 0
  and 1. Default `0.9`.

- grp:

  `NULL` (one group, `all`), or the group of each calibration row
  (Mondrian conformal): a vector without missing values.

- newgrp:

  The group of each new row, among those of `grp`; needed with `grp`.

- fold:

  `NULL` for split conformal, or the fold of each calibration row, whole
  numbers 1 to K (CV+, numeric outcome only).

- bycls:

  For a categorical outcome, `TRUE` to calibrate each class on its own
  rows (class-conditional coverage); `FALSE`, one threshold. Default
  `FALSE`.

- ynew:

  `NULL`, or the outcomes of the new rows, to report the coverage
  achieved (overall and by group).

- x:

  A `cnfprd` object.

- digits:

  Significant digits printed. Default `4`.

- ...:

  Not used.

- main, col, pal:

  Title, colours and palette of the plot, as in the package's other
  plots.

## Value

An object of class `cnfprd`, a list: `type` (`"split"` or `"cvplus"`);
`task` (`"numeric"` or `"class"`); for a numeric outcome `lo`, `hi` and
`fit` (the interval and the forecast at each new row); for classes
`set`, a logical matrix (new rows by classes), and `size`, the number of
classes in each set; `q`, the score threshold \\R\_{(k)}\\ by group
(split; by group and class with `bycls`, a matrix); `ncal`, the
calibration rows by group; `grp`, the group of each new row; `level`;
and with `ynew`, `cover`, a data frame of the share of new rows covered,
overall and by group (`group`, `n`, `cover`), and `hit`, whether each
new row was covered, and for a numeric outcome `ynew`.
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) return the
object invisibly;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
intervals of the new rows ordered by forecast (the true values marked
when `ynew` is given), or the bar chart of set sizes.

## Notation

Calibration rows \\i = 1, \dots, n\\ with outcome \\Y_i\\ and forecast
\\\hat\mu(X_i)\\ (numeric) or class probabilities \\\hat\pi_c(X_i)\\;
new rows \\j\\. The nonconformity score is \$\$R_i = \|Y_i -
\hat\mu(X_i)\|\$\$ for a numeric outcome and \$\$R_i = 1 -
\hat\pi\_{Y_i}(X_i)\$\$ for classes (the least-ambiguous set-valued
score of Sadinle, Lei and Wasserman 2019). With groups, every quantity
below is computed within the group \\g\\ of the new row from the \\n_g\\
calibration rows of that group (with `bycls = TRUE`, within each
candidate class).

## Split conformal

With \\k = \lceil (n + 1)(1 - \alpha) \rceil\\ and \\R\_{(k)}\\ the
\\k\\-th smallest score (\\+\infty\\ when \\k \> n\\), \$\$C(x) =
\[\hat\mu(x) - R\_{(k)}, \hat\mu(x) + R\_{(k)}\]\$\$ for a numeric
outcome and \$\$C(x) = \\c : 1 - \hat\pi_c(x) \le R\_{(k)}\\\$\$ for
classes. If the scores of the calibration rows and of the new row are
exchangeable, \\P(Y \in C(X)) \ge 1 - \alpha\\, and, without ties among
the scores, below \\1 - \alpha + 1/(n + 1)\\ (Vovk, Gammerman and Shafer
2005; Lei et al. 2018, Theorem 2.2). The ceiling is taken of \\(n +
1)(1 - \alpha) - 10^{-9}\\, so that a product such as \\10 \times 0.7\\,
which floating point makes slightly larger than 7, is not rounded up to
8. The guarantee as computed is therefore \\k/(n + 1) \ge 1 - \alpha -
10^{-9}/(n + 1)\\: it equals \\1 - \alpha\\ unless \\(n + 1)(1 -
\alpha)\\ lies within \\10^{-9}\\ above a whole number.

## CV+

With folds \\k(i)\\, \\\hat\mu\_{-k}\\ the model fitted without fold
\\k\\ and \\R_i = \|Y_i - \hat\mu\_{-k(i)}(X_i)\|\\, the interval at
\\x\\ is \$\$\left\[ q^-\\\hat\mu\_{-k(i)}(x) - R_i\\,\\
q^+\\\hat\mu\_{-k(i)}(x) + R_i\\ \right\]\$\$ where \\q^-\\ is the
\\\lfloor \alpha (n + 1) \rfloor\\-th smallest of the \\n\\ values
(\\-\infty\\ when that is 0) and \\q^+\\ the \\\lceil (1 -
\alpha)(n + 1) \rceil\\-th smallest (\\+\infty\\ past \\n\\), with the
same guard of \\10^{-9}\\. Its coverage is at least \\1 - 2\alpha -
\sqrt{2/n}\\ for any learner (Barber et al. 2021, Theorem 4); in
practice it is close to \\1 - \alpha\\. `fit` is the mean of the fold
forecasts at each new row.

## Algorithm

A sort of the scores of each group, \\O(n \log n)\\; for CV+, two sorts
of \\n_g\\ values per new row, \\O(m n \log n)\\. Nothing is refitted
here: the learner is fitted by the caller (see the examples).

## Assumptions and failure cases

Exchangeability of calibration and new rows (within each group for
Mondrian conformal). The guarantee is marginal over the draw of the
data: it says nothing about coverage at one given \\x\\, and it fails
when the new rows come from a different population or period (drift)
than the calibration rows. A group with fewer than \\1/\alpha - 1\\
calibration rows gets an infinite interval (every class, for sets). A
group of `newgrp` absent from `grp` is refused. Ties among scores keep
the lower bound. An empty set of classes can occur (no class probable
enough) and is returned as such. Adaptive (APS/RAPS) scores,
conformalised quantile regression and CV+ for classes are not done.

## Relation to other software

For the same forecasts and scores, the split and CV+ intervals are those
of MAPIE (`method = "base"` and `"plus"`) and the split ones those of
`conformalInference::conformal.pred.split()`.

## References

Vovk, V., Gammerman, A. and Shafer, G. (2005). *Algorithmic Learning in
a Random World*. Springer, New York.

Lei, J., G'Sell, M., Rinaldo, A., Tibshirani, R. J. and Wasserman, L.
(2018). Distribution-free predictive inference for regression. *Journal
of the American Statistical Association*, 113(523), 1094-1111.
[doi:10.1080/01621459.2017.1307116](https://doi.org/10.1080/01621459.2017.1307116)

Barber, R. F., Candes, E. J., Ramdas, A. and Tibshirani, R. J. (2021).
Predictive inference with the jackknife+. *The Annals of Statistics*,
49(1), 486-507.
[doi:10.1214/20-AOS1965](https://doi.org/10.1214/20-AOS1965)

Sadinle, M., Lei, J. and Wasserman, L. (2019). Least ambiguous
set-valued classifiers with bounded error levels. *Journal of the
American Statistical Association*, 114(525), 223-234.
[doi:10.1080/01621459.2017.1395341](https://doi.org/10.1080/01621459.2017.1395341)

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 1 and 9.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

## See also

[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md),
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md),
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
for learners whose forecasts it calibrates;
[`rcalib()`](https://rootcoder007.github.io/crimlab/reference/rcalib.md)
to recalibrate probabilities;
[`qrfor()`](https://rootcoder007.github.io/crimlab/reference/qrfor.md)
for quantile forests.

## Examples

``` r
set.seed(1)
x <- matrix(runif(600 * 2), 600)
y <- 10 * x[, 1] + rexp(600) * (1 + 3 * x[, 2])
tr <- 1:300
ca <- 301:500
te <- 501:600
f <- rfor(x[tr, ], y[tr], ntree = 100, keep = TRUE)
r <- cnfprd(predict(f, x[ca, ]), y[ca], predict(f, x[te, ]),
            level = 0.9, ynew = y[te])
r
#> Split conformal intervals at level 0.9; 100 new rows
#> Calibration rows by group:
#> all 
#> 200 
#> Score thresholds:
#>  all 
#> 4.55 
#> Median width: 9.1 
#> Coverage of the new rows:
#>  group   n cover
#>    all 100  0.89
# Mondrian: coverage within each half of x2
g <- ifelse(x[, 2] > 0.5, "high", "low")
cnfprd(predict(f, x[ca, ]), y[ca], predict(f, x[te, ]), grp = g[ca],
       newgrp = g[te], ynew = y[te])$cover
#>      group   n     cover
#> all    all 100 0.8700000
#> high  high  41 0.9024390
#> low    low  59 0.8474576
```
