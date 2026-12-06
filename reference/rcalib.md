# Recalibrate a risk score: logistic (Platt), isotonic or beta

Maps a risk score to probabilities that agree with the outcome rates of
a calibration sample, by one of three maps fitted to the calibration
rows: logistic (Platt) scaling, isotonic regression (pool adjacent
violators) or beta calibration. The calibration of the score before and
after (Brier score, log loss, calibration intercept and slope) is
returned, on the calibration rows and, with `ynew`, on new rows.

## Usage

``` r
rcalib(
  score,
  y,
  newscore = NULL,
  method = c("platt", "isotonic", "beta"),
  link = c("logit", "identity"),
  w = NULL,
  ynew = NULL
)

# S3 method for class 'rcalib'
predict(object, newscore, ...)

# S3 method for class 'rcalib'
print(x, digits = 4L, ...)

# S3 method for class 'rcalib'
plot(x, bins = 10, main = NULL, col = NULL, pal = NULL, ...)
```

## Arguments

- score:

  The scores of the calibration rows: finite numbers; probabilities
  strictly between 0 and 1 for `method = "beta"` and for
  `link = "logit"`.

- y:

  The outcomes of the calibration rows: 0 or 1 (or `FALSE` and `TRUE`),
  both present.

- newscore:

  `NULL`, or scores of new rows to recalibrate.

- method:

  `"platt"`, `"isotonic"` or `"beta"`.

- link:

  For `"platt"`: `"logit"` to regress on the logit of the score (a
  probability), `"identity"` on the score itself (any numbers, such as a
  points total).

- w:

  `NULL`, or case weights of the calibration rows, none negative.

- ynew:

  `NULL`, or the outcomes of the new rows, for the calibration before
  and after on them.

- object:

  A `rcalib` object.

- ...:

  Not used.

- x:

  A `rcalib` object.

- digits:

  Significant digits printed. Default `4`.

- bins:

  The number of equal-count bins of the reliability diagram.

- main, col, pal:

  Title, colours and palette of the plot, for `rcalib()`.

## Value

An object of class `rcalib`, a list: `method`, `link`; `coef` (`a`, `b`
for Platt; `c`, `a`, `b` for beta; for isotonic `NULL`); `knots`, for
isotonic a data frame of the blocks (`lo`, the smallest score of the
block, `prob`, its value, `n`, its rows); `prob`, the recalibrated
probabilities of the calibration rows; `pnew`, those of `newscore`;
`fit`, a data frame of the measures (`rows`, `when`, `brier`, `logloss`,
`cint`, `cslope`) before and after, on the calibration rows and with
`ynew` on the new rows; `score`, `y` and `w` of the calibration rows.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns the
recalibrated probabilities of new scores;
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (the
reliability diagram before and after, observed rate against mean
forecast in equal-count bins, with the diagonal) return the object
invisibly.

## Notation

Calibration rows \\i = 1, \dots, n\\ with score \\s_i\\, outcome \\y_i
\in \\0, 1\\\\ and weight \\w_i\\ (1 by default). The map \\\hat g\\
gives the recalibrated probability \\\hat g(s)\\; it estimates \\g(s) =
P(Y = 1 \mid S = s)\\.

## Logistic (Platt) scaling

\$\$\hat g(s) = \frac{1}{1 + \exp\\-(a + b\\ h(s))\\}\$\$ with \\h(s) =
\log\\s/(1 - s)\\\\ (`link = "logit"`) or \\h(s) = s\\, and \\(a, b)\\
the weighted maximum likelihood estimates of the logistic regression of
\\y\\ on \\h(s)\\ (Platt 2000). Platt's adjustment of the 0/1 targets is
not applied.

## Beta calibration

\$\$\hat g(s) = \frac{1}{1 + \exp\\-(c + a \log s - b \log(1 -
s))\\}\$\$ fitted by weighted maximum likelihood (Kull, Silva Filho and
Flach 2017). The map is monotone when \\a, b \ge 0\\: as in their
software, when the fit gives \\a \< 0\\, the model is refitted without
\\\log s\\ (\\a = 0\\); then, when \\b \< 0\\, without \\\log(1 - s)\\
(\\b = 0\\). With \\a = b\\ it is logistic scaling on the logit.

## Isotonic regression

\\\hat g\\ is the non-decreasing step function minimising \\\sum_i w_i
\\y_i - g(s_i)\\^2\\ (Zadrozny and Elkan 2002), computed by pool
adjacent violators over the distinct scores in increasing order (rows
with equal scores form one block, of their weighted mean): adjacent
blocks whose means do not increase are merged into one of their weighted
mean until every block's mean is above the one before (Ayer et al.
1955). A new score takes the value of the block of the largest
calibration score at or below it, and that of the first block below the
smallest (a step function, not an interpolation; scikit-learn
interpolates linearly between blocks).

## Measures of calibration

With forecast \\p_i\\: Brier score \\\sum_i w_i (y_i - p_i)^2 / \sum_i
w_i\\; log loss \\-\sum_i w_i \\y_i \log p_i + (1 - y_i) \log(1 - p_i)\\
/ \sum_i w_i\\, with \\p_i\\ clipped to \\\[10^{-15}, 1 - 10^{-15}\]\\;
calibration intercept and slope, the coefficients of the weighted
logistic regression of \\y\\ on \\\mathrm{logit}(p_i)\\ (Cox 1958; slope
1 and intercept 0 for a calibrated forecast). These are computed for the
score itself only when it lies from 0 to 1 (else `NA`), with the same
clipping for the logit. On the calibration rows the values after
recalibration are optimistic (the map was fitted to them); those on new
rows (`ynew`) are not.

## Algorithm

Logistic and beta: iteratively reweighted least squares
([`stats::glm.fit()`](https://rdrr.io/r/stats/glm.html), tolerance
\\10^{-10}\\, at most 100 steps); a fit that does not converge, or
separated outcomes (for Platt: every 0 at or below every 1 in h(s), or
above; for beta: a linear predictor beyond 30 in absolute value), is
refused. Isotonic: one pass with a stack of blocks, \\O(n \log n)\\ for
the sort.

## Assumptions and failure cases

The calibration rows come from the population where the probabilities
will be used; a map fitted in one period or place need not hold in
another. Logistic scaling assumes the logit of the true probability is
linear in \\h(s)\\; beta calibration that it is linear in \\\log s\\ and
\\\log(1 - s)\\; isotonic regression only that it is non-decreasing in
the score, but it needs more rows and gives ties (steps). Recalibration
does not change how well the score ranks cases (the AUC) except through
ties made by isotonic steps. It is not done by group: fit one map per
group to calibrate within groups.

## References

Platt, J. C. (2000). Probabilistic outputs for support vector machines
and comparisons to regularized likelihood methods. In Smola, A. J.,
Bartlett, P., Schoelkopf, B. and Schuurmans, D. (eds.), *Advances in
Large Margin Classifiers*, 61-74. MIT Press, Cambridge, MA.

Zadrozny, B. and Elkan, C. (2002). Transforming classifier scores into
accurate multiclass probability estimates. *Proceedings of the Eighth
ACM SIGKDD International Conference on Knowledge Discovery and Data
Mining*, 694-699.
[doi:10.1145/775047.775151](https://doi.org/10.1145/775047.775151)

Kull, M., Silva Filho, T. and Flach, P. (2017). Beta calibration: a
well-founded and easily implemented improvement on logistic calibration
for binary classifiers. *Proceedings of the 20th International
Conference on Artificial Intelligence and Statistics*, PMLR 54, 623-631.

Ayer, M., Brunk, H. D., Ewing, G. M., Reid, W. T. and Silverman, E.
(1955). An empirical distribution function for sampling with incomplete
information. *The Annals of Mathematical Statistics*, 26(4), 641-647.
[doi:10.1214/aoms/1177728423](https://doi.org/10.1214/aoms/1177728423)

Cox, D. R. (1958). Two further applications of a model for binary
regression. *Biometrika*, 45(3/4), 562-565.
[doi:10.2307/2333203](https://doi.org/10.2307/2333203)

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 9, pp. 325-332.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

## See also

[`rskval()`](https://rootcoder007.github.io/crimlab/reference/rskval.md)
for the full validation of a risk score,
[`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md)
for the pool-adjacent-violators calibration of likelihood ratios,
[`cnfprd()`](https://rootcoder007.github.io/crimlab/reference/cnfprd.md)
for conformal sets.

## Examples

``` r
set.seed(2)
s <- runif(500)
# a score that is too extreme: the true probability is milder
y <- rbinom(500, 1, plogis(0.5 * qlogis(s)))
r <- rcalib(s[1:300], y[1:300], s[301:500], ynew = y[301:500])
r
#> Recalibration by logistic (Platt) scaling of 300 rows
#>        a        b 
#> -0.04512  0.40631 
#>         rows   when  brier logloss       cint cslope
#>  calibration before 0.2442  0.7137 -4.512e-02 0.4063
#>  calibration  after 0.2222  0.6342 -6.802e-18 1.0000
#>          new before 0.2299  0.6909  1.683e-01 0.4422
#>          new  after 0.2176  0.6246  2.174e-01 1.0883
predict(r, c(0.05, 0.5, 0.95))
#> [1] 0.2241810 0.4887219 0.7597348
rcalib(s, y, method = "isotonic")$knots[1:3, ]
#>             lo      prob  n
#> 1 0.0006632213 0.0000000  1
#> 2 0.0071090381 0.2272727 66
#> 3 0.1272207014 0.3333333  6
```
