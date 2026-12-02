# Learners, presets and data larger than memory

Penalised regression and forests written in the package, checks before a
model is fitted, and summaries of data read in one pass.

Each section is one help page: what the function is for, the example of
its help page as it runs, and the plot of its result where the package
draws one. [`?name`](https://rdrr.io/r/base/name.html) gives the
arguments and the value in full.

## Learning

### Elastic net by coordinate descent, with cross-validation

[`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md):
Fits a regression that shrinks coefficients towards zero, and sets some
exactly to zero, so that a model with many candidate predictors stays
stable and keeps only those that help prediction. It fits the lasso,
ridge and elastic net path by cyclical coordinate descent, for a numeric
(gaussian) or a 0/1 (binomial) outcome, and cross-validates it over
folds the caller supplies.

``` r

set.seed(1)
x <- matrix(rnorm(200 * 5), 200)
y <- x[, 1] - 0.5 * x[, 2] + rnorm(200)
f <- enpath(x, y, nlam = 20, fold = rep(1:5, 40))
f$lmin
#> [1] 0.04707722
f$beta[, f$lambda == f$lmin]
#> [1]  0.8700394 -0.4704137  0.0000000  0.0000000 -0.0208658
```

``` r

plot(f)
```

![](learning-and-presets_files/figure-html/enpath-plot-1.png)

### Logistic regression

[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md):
How the chance of a 0/1 outcome (rearrest, say) moves with the
predictors, on the log-odds scale.

``` r

set.seed(1)
x <- matrix(rnorm(300 * 2), 300)
y <- rbinom(300, 1, plogis(0.5 + x[, 1] - x[, 2]))
lgtreg(x, y)$coef
#> (Intercept)          x1          x2 
#>   0.4864763   1.0070780  -0.8877568
```

### Random forest for regression and probabilities

[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md):
Grows a random forest (Breiman 2001) on `x` and `y` and returns its mean
prediction at the rows of `newx` and its out-of-bag prediction at each
row of `x`. Each tree is grown on a bag of rows drawn from `x`, as deep
as `minnode` allows, choosing at each node the best of `mtry` columns
drawn at random by the reduction in the sum of squares; for a 0/1
outcome this is the Gini split, and the forest’s mean is a probability,
as in a probability forest of ‘ranger’.

``` r

set.seed(1)
x <- matrix(rnorm(400 * 4), 400)
y <- sin(2 * x[, 1]) + x[, 2] + rnorm(400, sd = 0.3)
f <- rfor(x, y, ntree = 100)
mean((f$oob - y)^2)
#> [1] 0.184494
# a kept forest forecasts new rows without growing it again
k <- rfor(x, y, ntree = 100, keep = TRUE)
predict(k, x[1:3, ])
#> [1]  0.1330782  2.1420844 -1.7904042
```

### Stacking: the super learner

[`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md):
Combines the learners of the package (least squares or logistic
regression, the elastic net of
[`enpath()`](https://rootcoder007.github.io/crimlab/reference/enpath.md),
the random forest of
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md))
into one predictor by stacking (van der Laan, Polley and Hubbard 2007):
a prediction of the outcome from the predictors that, in large samples,
predicts new rows about as well as the best weighted combination of its
learners.

``` r

set.seed(1)
x <- matrix(rnorm(300 * 4), 300)
y <- sin(2 * x[, 1]) + x[, 2] + rnorm(300, sd = 0.3)
s <- suplrn(x, y, lrns = c("glm", "lasso", "forest"), ntree = 50)
s$wt
#>       glm     lasso    forest 
#> 0.0000000 0.0234579 0.9765421
s$risk
#>       glm     lasso    forest 
#> 0.5327638 0.5345319 0.2611013
```

### Classification and regression tree

[`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md):
Grows a binary tree on the columns of `x` by recursive partitioning
(Breiman, Friedman, Olshen and Stone 1984): for classes, splits that
most reduce the Gini index or the entropy, with priors and a loss
matrix; for a numeric outcome, splits that most reduce the sum of
squares. The tree is then pruned by cost-complexity, the penalty chosen
by `cp` or, with `fold`, by cross-validation. The result is a stored
model: [`predict()`](https://rdrr.io/r/stats/predict.html) forecasts new
rows without refitting. Berk (2019, sec. 3.3 to 3.7 and 5.2) uses such
trees to introduce the forests of
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md);
one tree alone is easy to read and unstable, so a small change of the
data can change its splits.

``` r

set.seed(1)
x <- cbind(age = round(runif(300, 18, 60)), prior = rpois(300, 2))
y <- factor(ifelse(runif(300) < plogis(1 - 0.06 * x[, 1] + 0.5 * x[, 2]),
                   "fail", "none"))
# a missed failure five times as costly as a false alarm
L <- matrix(c(0, 1, 5, 0), 2, dimnames = list(levels(y), levels(y)))
f <- cartr(x, y, loss = L, fold = 5)
f
#> Classification tree: 8 leaves, cp 0.01 
#> node) split, n, risk, forecast (class shares) 
#> 1) root, 300, 175, fail (0.417 0.583)
#>   2) age <= 29.5, 83, 22, fail (0.735 0.265) *
#>   3) age > 29.5, 217, 153, fail (0.295 0.705)
#>     6) prior <= 1.5, 86, 35, none (0.0814 0.9186)
#>       12) age <= 47.5, 54, 35, none (0.13 0.87)
#>         24) age <= 34.5, 21, 5, none (0.0476 0.9524) *
#>         25) age > 34.5, 33, 27, fail (0.182 0.818)
#>           50) age <= 41.5, 20, 15, fail (0.25 0.75) *
#>           51) age > 41.5, 13, 5, none (0.0769 0.9231) *
#>       13) age > 47.5, 32, 0, none (0 1) *
#>     7) prior > 1.5, 131, 74, fail (0.435 0.565)
#>       14) age <= 51.5, 98, 49, fail (0.5 0.5) *
#>       15) age > 51.5, 33, 25, fail (0.242 0.758)
#>         30) age <= 55.5, 13, 5, none (0.0769 0.9231) *
#>         31) age > 55.5, 20, 13, fail (0.35 0.65) *
f$cptab
#>           cp nsplit    relerr      xerr       xstd
#> 1 0.12571429      0 1.0000000 1.0000000 0.04879500
#> 2 0.02000000      2 0.7485714 0.8571429 0.08759834
#> 3 0.01904762      4 0.7085714 0.8400000 0.08759275
#> 4 0.01000000      7 0.6514286 0.8342857 0.08758840
table(y, predict(f, x))
#>       
#> y      fail none
#>   fail  122    3
#>   none   99   76
```

``` r

plot(f)
```

![](learning-and-presets_files/figure-html/cartr-plot-1.png)

### Classification forest with bags stratified by class

[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md):
Grows a random forest of classification trees (Breiman 2001) for an
outcome of two or more classes and returns, for each training row, the
votes of the trees that did not use it (its out-of-bag votes), the class
forecast from them, the vote margin and the confusion table of those
forecasts; on request the importance of each column for each class and
the forest itself, from which
[`predict()`](https://rdrr.io/r/stats/predict.html) forecasts new rows
without refitting. The rows of each tree can be drawn from each class
separately (`nbag`), which is how Berk (2019, sec. 5.5 and 7.1) builds
the relative costs of false negatives and false positives into the
forest.

``` r

set.seed(1)
x <- cbind(age = round(runif(400, 18, 60)), prior = rpois(400, 2))
y <- factor(ifelse(runif(400) < plogis(-0.06 * x[, 1] + 0.5 * x[, 2]),
                   "fail", "none"))
table(y)
#> y
#> fail none 
#>  110  290
# more failures in each bag: fewer missed failures, more false alarms
f <- rfcls(x, y, nbag = c(fail = 80, none = 60), ntree = 100, imp = TRUE,
           keep = TRUE)
f
#> Classification forest: 100 trees, 1 columns tried at a split; bags of 80, 60 rows by class
#> Out of bag (400 of 400 rows): error 0.392
#>       forecast
#> actual fail none
#>   fail   78   32
#>   none  125  165
#>  class  cerr  ferr
#>   fail 0.291 0.616
#>   none 0.431 0.162
f$imp
#>             fail       none        all
#> age   0.10727758 0.03048466 0.04473137
#> prior 0.01474875 0.01014586 0.01095383
predict(f, cbind(age = c(20, 50), prior = c(4, 0)), "vote")
#>      fail none
#> [1,] 0.98 0.02
#> [2,] 0.17 0.83
```

``` r

plot(f)
```

![](learning-and-presets_files/figure-html/rfcls-plot-1.png)

### Forecasts from a kept forest, in R and outside it

[`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md),
[`frmdl()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md):
[`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)
forecasts new rows from a forest kept by
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md) or
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
with `keep = TRUE`: the result itself, its `mdl`, or that model as JSON
text or a JSON file. The command line, Python and the other bindings
have the same function on the same model (crimlab rfprd), and the
forecasts are the same to the last bit.
[`frmdl()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md)
writes the model as JSON (to `file`, when given) and reads JSON back
into a result that [`predict()`](https://rdrr.io/r/stats/predict.html)
takes.

``` r

set.seed(1)
x <- matrix(rnorm(200), 100)
y <- x[, 1] + rnorm(100, sd = 0.3)
k <- rfor(x, y, ntree = 20, keep = TRUE)
j <- frmdl(k)
identical(rfprd(j, x[1:3, ])$pred, predict(k, x[1:3, ]))
#> [1] TRUE
```

### Forecasts from a kept learner, in R and outside it

[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md),
[`lrmdl()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md):
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
forecasts new rows from the model a learner keeps: the `mdl` of a
[`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md),
[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md),
[`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md),
[`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md),
[`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md)
or
[`ctrhon()`](https://rootcoder007.github.io/crimlab/reference/ctrhon.md)
result (or the result itself), or that model as JSON text or a JSON
file. The command line, Python and the other bindings have the same
function on the same model (crimlab lrprd), and the forecasts are those
of [`predict()`](https://rdrr.io/r/stats/predict.html) on the fitted
object, to the last bit. A kept forest of
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md) or
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
is passed on to
[`rfprd()`](https://rootcoder007.github.io/crimlab/reference/rfprd.md).
The `port` of an
[`rsfor()`](https://rootcoder007.github.io/crimlab/reference/rsfor.md),
[`xgbst()`](https://rootcoder007.github.io/crimlab/reference/xgbst.md),
[`dnnfit()`](https://rootcoder007.github.io/crimlab/reference/dnnfit.md)
or
[`svmkr()`](https://rootcoder007.github.io/crimlab/reference/svmkr.md)
result (kinds of the same name) is read and forecast by the compiled
core alone, the path their
[`predict()`](https://rdrr.io/r/stats/predict.html) methods take.
[`lrmdl()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
writes the model as JSON (to `file`, when given) and reads JSON back
into a result that [`predict()`](https://rdrr.io/r/stats/predict.html)
and
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
take.

``` r

set.seed(1)
x <- matrix(rnorm(300), 100)
y <- ifelse(x[, 1] + rnorm(100) > 0, "yes", "no")
f <- cartr(x, y)
j <- lrmdl(f)
identical(lrprd(j, x[1:3, ])$pred, predict(f, x[1:3, ]))
#> [1] TRUE
```

``` r

plot(f)
```

![](learning-and-presets_files/figure-html/lrprd-plot-1.png)

### Stochastic gradient boosting of regression trees

[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md):
Fits an additive model of small regression trees by stochastic gradient
boosting (Friedman 2001, 2002) for a numeric outcome, a count or two
classes, under one of six losses; with `fold`, chooses the number of
trees, the shrinkage and the size of the trees by K-fold
cross-validation and refits on all rows, as Kleinberg et al. (2018,
sec. III.A) chose them. The result is a stored model:
[`predict()`](https://rdrr.io/r/stats/predict.html) forecasts new rows
without refitting. Berk (2019, sec. 5.6) describes the method and how
case weights carry unequal costs of errors.

``` r

set.seed(1)
x <- cbind(age = round(runif(400, 18, 60)), prior = rpois(400, 2))
y <- factor(ifelse(runif(400) < plogis(1 - 0.06 * x[, 1] + 0.5 * x[, 2]),
                   "fail", "none"), levels = c("none", "fail"))
# a missed failure five times as costly as a false alarm
w <- ifelse(y == "fail", 5, 1)
f <- sgbst(x, y, w = w, ntree = 100, nsplit = 2, fold = 5)
f
#> Stochastic gradient boosting, binomial: 23 trees of 2 splits, shrinkage 0.1
#> Mean training loss: 0.8193 
#> Cross-validated loss by setting (least over the trees):
#>  nsplit shr ntree    err
#>       2 0.1    23 0.8711
#> Relative influence (%):
#>   age prior 
#> 68.19 31.81
table(y, predict(f, x, "class"))
#>       
#> y      none fail
#>   none   39  170
#>   fail    5  186
predict(f, cbind(age = c(20, 50), prior = c(4, 0)))
#> [1] 0.9230535 0.4344347
```

``` r

plot(f)
```

![](learning-and-presets_files/figure-html/sgbst-plot-1.png)

### Support vector machine with the radial kernel

[`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md):
Fits a support vector machine for two classes with the radial (Gaussian)
kernel by C-classification (Cortes and Vapnik 1995), with a bound for
each class (`cw`) or row (`w`) so that the two kinds of error can cost
differently, as Zeng, Ustun and Rudin (2017) fit it among their
learners. The result keeps its support vectors:
[`predict()`](https://rdrr.io/r/stats/predict.html) forecasts new rows.

``` r

set.seed(1)
x <- cbind(a = rnorm(200), b = rnorm(200))
y <- factor(ifelse(x[, 1]^2 + x[, 2]^2 > 1.4, "fail", "none"),
            levels = c("none", "fail"))
f <- svmfit(x, y, cost = 2, cw = c(none = 1, fail = 3))
f
#> Support vector machine, radial kernel: cost 2, gamma 0.5, 41 support vectors
#>       forecast
#> actual none fail
#>   none   98    8
#>   fail    0   94
predict(f, cbind(a = c(0, 2), b = c(0, 0)))
#> [1] none fail
#> Levels: none fail
```

### Perceptron of one hidden layer

[`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md):
Fits a feed-forward neural network with one hidden layer of logistic
units (Ripley 1996), for a numeric outcome (linear output, squared
error) or two classes (logistic output, entropy), with weight decay and
case weights, by the BFGS method of R’s
[`optim()`](https://rdrr.io/r/stats/optim.html). Berk (2019, sec. 5.7)
finds no advantage of such networks over forests for risk forecasts;
they are here for comparison.
[`predict()`](https://rdrr.io/r/stats/predict.html) forecasts new rows.

``` r

set.seed(1)
x <- cbind(a = rnorm(200), b = rnorm(200))
y <- rbinom(200, 1, plogis(x[, 1] - x[, 2]^2))
f <- mlpfit(x, y, size = 3, fam = "binomial", decay = 0.01)
f
#> Perceptron, one hidden layer of 3 units, binomial, decay 0.01: objective 107.5 after 95 iterations
predict(f, cbind(a = c(-1, 1), b = c(0, 0)))
#> [1] 0.2374586 0.9284480
```

### Bayesian additive regression trees

[`bartfx()`](https://rootcoder007.github.io/crimlab/reference/bartfx.md):
Fits a sum-of-trees model by Bayesian backfitting MCMC (Chipman, George
and McCulloch 2010) for a numeric outcome or, through a probit link, two
classes (`fam = "multinom"`: two or more classes, through K - 1 binary
fits), and returns posterior means, standard deviations and intervals of
the regression function (or of the probability of the second class) at
the rows of `x` and `newx`. Berk (2019, sec. 5.7) finds no advantage of
BART over forests for risk forecasts; it is here for comparison.

``` r

set.seed(1)
x <- cbind(a = runif(200), b = runif(200))
y <- 2 * (x[, 1] > 0.5) + rnorm(200, sd = 0.3)
f <- bartfx(x, y, ntree = 50, ndpost = 200, nskip = 100,
            newx = cbind(a = c(0.2, 0.8), b = 0.5))
f
#> Bayesian additive regression trees, gaussian: 50 trees, 200 draws kept; acceptance 0.386
#> Posterior mean of sigma: 0.3038
f$pred
#>         est        sd          lo        hi
#> 1 0.2348907 0.1343642 -0.03689766 0.4884142
#> 2 2.2638900 0.1218599  2.07446185 2.5356203
```

### Comparison of learners by held-out cases and nested cross-validation

[`lrncmp()`](https://rootcoder007.github.io/crimlab/reference/lrncmp.md):
The protocol of Zeng, Ustun and Rudin (2017) for comparing classifiers
of a 0/1 outcome: a share of the cases is held out as a test set; on the
rest, each learner is tuned by K-fold cross-validation for each weight
given to the positive class, refitted on all training cases with the
chosen value, and judged by its true and false positive rates, AUC,
error and size on the training cases, by nested cross-validation and on
the test cases. Tuning never sees the cases on which a reported figure
is computed.

``` r

set.seed(1)
x <- matrix(rnorm(300 * 3), 300)
y <- rbinom(300, 1, plogis(-1 + x[, 1]))
stump <- list(
  fit = function(x, y, w, par) par,
  pred = function(m, newx) as.numeric(newx[, 1] > m),
  grid = list(-1, 0, 1)
)
r <- lrncmp(x, y, list(glm = "glm", stump = stump), cw = c(1, 2),
            nfold = 3)
r$tab
#>      lrn cw   set       tpr        fpr       auc   err size par
#> 1    glm  1 train 0.2542373 0.10638298 0.7743719 0.295    3   1
#> 2    glm  1    cv 0.3220339 0.10638298 0.7568217 0.275    3   1
#> 3    glm  1  test 0.1923077 0.06756757 0.7905405 0.260    3   1
#> 4    glm  2 train 0.6610169 0.23404255 0.7752134 0.265    3   1
#> 5    glm  2    cv 0.6271186 0.26950355 0.7577834 0.300    3   1
#> 6    glm  2  test 0.5000000 0.20270270 0.7895010 0.280    3   1
#> 7  stump  1 train 0.2881356 0.13475177 0.5766919 0.305   NA   3
#> 8  stump  1    cv 0.4406780 0.23404255 0.6033177 0.330   NA   3
#> 9  stump  1  test 0.1923077 0.08108108 0.5556133 0.270   NA   3
#> 10 stump  2 train 0.7966102 0.38297872 0.7068157 0.330   NA   2
#> 11 stump  2    cv 0.7966102 0.38297872 0.7068157 0.330   NA   2
#> 12 stump  2  test 0.8076923 0.29729730 0.7551975 0.270   NA   2
```

### Bootstrap internal validation: optimism-corrected performance

[`optbs()`](https://rootcoder007.github.io/crimlab/reference/optbs.md):
Estimates how much the performance of a fitted model on the cases it was
fitted to overstates its performance on new cases from the same
population, by the bootstrap optimism of Efron (1983) as used by
Harrell, Lee and Mark (1996): the whole fitting procedure is repeated on
resamples of the cases, and the average drop in performance from the
resample to the original cases is subtracted from the apparent
performance. Any fitting procedure and any performance measures can be
given as functions; this is the internal validation Fazel et al. (2016)
report for a risk tool.

``` r

set.seed(1)
d <- data.frame(x = rnorm(60))
d$y <- rbinom(60, 1, plogis(d$x))
fit <- function(d) stats::glm(y ~ x, binomial, d)
brier <- function(m, d) {
  mean((d$y - stats::predict(m, d, type = "response"))^2)
}
optbs(fit, brier, d, nboot = 50, seed = 2)$perf
#>   measure       app         opt      corr          se
#> 1    perf 0.2115135 -0.01581628 0.2273298 0.003497383
```

### Adaptive lasso and lasso with penalty factors

[`adlas()`](https://rootcoder007.github.io/crimlab/reference/adlas.md):
The lasso path of a numeric response with a weight on the penalty of
each coefficient: the adaptive lasso of Zou (2006), whose weights come
from initial estimates so that large effects are shrunk less, or any
penalty factors (0 to keep a predictor unpenalised, for instance prior
record in a model that must keep it). Berk (2016, ch. 2 and its
penalised fits) treats the lasso as a selection device whose
coefficients are not to be read as effects; the weights make its
selection consistent under conditions Zou gives.

``` r

set.seed(5)
x <- matrix(rnorm(400), 100, dimnames = list(NULL, paste0("v", 1:4)))
y <- 1 + 2 * x[, 1] - x[, 3] + rnorm(100)
f <- adlas(x, y, fold = 5)
coef(f, "1se")
#> (Intercept)          v1          v2          v3          v4 
#>   0.9722050   1.6957092   0.0000000  -0.6676066   0.0000000
plot(f)
```

![](learning-and-presets_files/figure-html/adlas-1.png)

``` r

plot(f)
```

![](learning-and-presets_files/figure-html/adlas-plot-1.png)

### Conformal prediction intervals and sets for risk forecasts

[`cnfprd()`](https://rootcoder007.github.io/crimlab/reference/cnfprd.md):
Turns the forecasts of any learner into intervals (a numeric outcome) or
sets of classes (a categorical outcome) that hold the true value with
probability at least `level` in finite samples, whatever the learner and
the distribution of the data, so long as the calibration rows and the
new rows are exchangeable. Three forms: split conformal (forecasts of
held-out calibration rows), CV+ (out-of-fold forecasts and the forecasts
of each fold’s model at the new rows) and Mondrian conformal (the same
within groups, so that coverage holds in each group, for example each
district, and not only on average).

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

``` r

plot(r)
```

![](learning-and-presets_files/figure-html/cnfprd-plot-1.png)

### Feed-forward neural network with several hidden layers

[`dnnfit()`](https://rootcoder007.github.io/crimlab/reference/dnnfit.md):
A perceptron with any number of hidden layers (sizes in `size`), for a
numeric outcome, two classes or several classes (softmax output), fitted
by minimising the penalised loss with the BFGS method and gradients by
back-propagation. It extends
[`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md)
(one hidden layer, compiled) for comparison with deeper networks (Berk
2016, ch. 8; James et al. 2021, ch. 10).

``` r

set.seed(1)
x <- scale(cbind(a = runif(200), b = runif(200)))
y <- sin(3 * x[, 1]) + x[, 2]^2 + rnorm(200, sd = 0.1)
f <- dnnfit(x, y, size = c(6, 4), decay = 0.01, maxit = 200)
#> Warning: dnnfit: no convergence in 200 iterations
f
#> Neural network, hidden layers of 6, 4 units (logistic), gaussian, decay 0.01: objective 5.909 after 200 gradients (no convergence)
```

### Generalised additive model with a penalised spline for every column

[`gamfit()`](https://rootcoder007.github.io/crimlab/reference/gamfit.md):
Fits g(E\[Y\]) = alpha + sum_j f_j(x_j): one smooth function per column
of `x`, each a cubic P-spline (B-splines with a difference penalty), the
smoothness of each chosen by generalised cross-validation, for a
numeric, binary or count outcome. Returns the effective degrees of
freedom of each smooth and their standard errors, and plots the smooths
with their bands (Berk 2016, ch. 2; Hastie et al. 2009, ch. 9; James et
al. 2021, ch. 7).

``` r

set.seed(1)
x <- cbind(age = runif(300, 18, 60), prior = runif(300, 0, 10))
y <- rbinom(300, 1, plogis(-1 + sin(x[, 1] / 8) + 0.2 * x[, 2]))
f <- gamfit(x, y, "binomial", nseg = 10)
f
#> Additive model (binomial), P-splines; GCV 1.307, deviance 378.3
#>         edf lambda
#> age   2.971  10.11
#> prior 1.366 317.69
plot(f)
```

![](learning-and-presets_files/figure-html/gamfit-1.png)

``` r

plot(f)
```

![](learning-and-presets_files/figure-html/gamfit-plot-1.png)

### Genetic algorithm: a general maximiser and predictor selection

[`gaopt()`](https://rootcoder007.github.io/crimlab/reference/gaopt.md),
[`gasel()`](https://rootcoder007.github.io/crimlab/reference/gaopt.md):
A generational genetic algorithm (Holland 1975; Goldberg 1989), which
Berk (2016, ch. 8, pp. 311-323) describes as a search over a large
discrete space.
[`gasel()`](https://rootcoder007.github.io/crimlab/reference/gaopt.md)
uses it for its criminal-justice use there: choosing the predictors of a
forecasting model by cross-validated loss, the whole search in the
compiled code.
[`gaopt()`](https://rootcoder007.github.io/crimlab/reference/gaopt.md)
maximises any function `f` of a binary or real-coded chromosome, `f`
evaluated in R between the compiled steps.

``` r

set.seed(8)
x <- matrix(rnorm(360), 60, dimnames = list(NULL, paste0("v", 1:6)))
y <- 1 + x[, 2] - 0.7 * x[, 5] + rnorm(60)
s <- gasel(x, y, popsize = 20, maxgen = 20, seed = 4)
s
#> Genetic selection: 2 predictors (v2, v5), cross-validated loss 1.063 after 20 generations, 55 subsets fitted
g <- gaopt(function(c) -sum((c - 0.3)^2), 2, "real", lo = c(0, 0),
           hi = c(1, 1), maxgen = 30, seed = 1)
g$par
#> [1] 0.2992148 0.2999181
```

### k-nearest-neighbour classification and regression

[`knnfit()`](https://rootcoder007.github.io/crimlab/reference/knnfit.md):
Forecasts each row from the `k` rows of `x` nearest to it: the vote
shares of the classes among them, or their mean outcome. The rows of `x`
themselves are forecast leaving each row out of its own neighbourhood. A
baseline for forests and boosting (James et al. 2021, chs. 2 and 4).

``` r

set.seed(1)
x <- cbind(a = runif(200), b = runif(200))
y <- factor(ifelse(x[, 1] > x[, 2], "yes", "no"))
f <- knnfit(x, y, k = 7)
f
#> Nearest neighbours: k = 7 of 200 rows
#> Leave-one-out error: 0.02 
#>       forecast
#> actual  no yes
#>    no   87   3
#>    yes   1 109
predict(f, cbind(a = c(0.9, 0.1), b = 0.5))$prob
#>      no yes
#> [1,]  0   1
#> [2,]  1   0
```

### Nearest-neighbour smoother

[`knnsm()`](https://rootcoder007.github.io/crimlab/reference/knnsm.md):
Smooths y on one or more predictors by the mean of y over the k nearest
rows (Berk 2016, ch. 2): a running mean whose window holds a fixed
number of neighbours rather than a fixed width, so that it widens where
the data are sparse.

``` r

set.seed(2)
age <- sort(runif(80, 15, 60))
y <- 10 * exp(-(age - 22)^2 / 60) + rnorm(80)
s <- knnsm(age, y, k = 9, newx = c(20, 40))
s$pred
#> [1]  9.5730353 -0.4005595
plot(s)
```

![](learning-and-presets_files/figure-html/knnsm-1.png)

``` r

plot(s)
```

![](learning-and-presets_files/figure-html/knnsm-plot-1.png)

### Kernelised regression with radial and ANOVA kernels

[`krrfit()`](https://rootcoder007.github.io/crimlab/reference/krrfit.md):
Fits y as a smooth function of several predictors by kernel ridge
regression (Berk 2016, ch. 2): the predictors are mapped by a kernel
into a space of many (for the radial kernel, infinitely many) functions,
and a ridge penalty keeps the fit from interpolating. The ANOVA kernel
favours sums of low-order interactions, the radial kernel allows any
smooth surface; the linear kernel gives ridge regression.

``` r

set.seed(3)
x <- cbind(age = runif(120, 15, 60), prior = rpois(120, 3))
y <- sin(x[, 1] / 8) + 0.3 * x[, 2] + rnorm(120, sd = 0.3)
z <- scale(x)
f <- krrfit(z, y, "anova", degree = 2)
f
#> Kernel ridge regression, anova kernel: df 16, lambda 1.145, sigma 0.3207
predict(f, z[1:3, ])
#> [1] 1.447337 1.463140 1.004139
```

### Linear and quadratic discriminant analysis

[`ldafit()`](https://rootcoder007.github.io/crimlab/reference/ldafit.md):
Classifies rows by the Gaussian model of each class: linear discriminant
analysis (one covariance matrix shared by the classes) or quadratic (one
per class), with posterior class probabilities, the canonical (Fisher)
discriminant variates for LDA, and forecasts at new rows. A baseline to
compare forests and boosting with (James et al. 2021, ch. 4).

``` r

set.seed(1)
x <- cbind(a = rnorm(150), b = rnorm(150))
y <- factor(ifelse(x[, 1] + x[, 2] + rnorm(150) > 0, "yes", "no"))
f <- ldafit(x, y)
f
#> Linear discriminant analysis: 2 classes, 2 columns
#> Priors:
#>     no    yes 
#> 0.4867 0.5133 
#> Class means:
#>           a       b
#> no  -0.3405 -0.4034
#> yes  0.3653  0.4709
#> Resubstitution error: 0.2533 
#>       forecast
#> actual no yes
#>    no  51  22
#>    yes 16  61
predict(f, cbind(a = c(-1, 1), b = 0))$post
#>             no       yes
#> [1,] 0.7977129 0.2022871
#> [2,] 0.2048262 0.7951738
ldafit(x, y, "qda")$conf
#>       forecast
#> actual no yes
#>    no  50  23
#>    yes 16  61
```

``` r

plot(f)
```

![](learning-and-presets_files/figure-html/ldafit-plot-1.png)

### Multivariate adaptive regression splines (MARS)

[`marsfit()`](https://rootcoder007.github.io/crimlab/reference/marsfit.md):
Fits a numeric response by a sum of products of hinge functions chosen
from the data (Friedman 1991; Berk 2016, ch. 3): a piecewise-linear
regression whose knots, variables and (with `degree > 1`) interactions
are found by a forward search and pruned by generalised
cross-validation. A smooth relative of the regression tree.

``` r

set.seed(2)
x <- cbind(age = runif(150, 15, 60), prior = rpois(150, 3))
y <- 2 * pmax(30 - x[, 1], 0) / 10 + 0.5 * x[, 2] + rnorm(150, sd = 0.5)
f <- marsfit(x, y)
f
#> MARS: 5 of 21 terms kept; GCV 0.2844, R-squared 0.8763
#>    (Intercept)     h(prior-5)     h(5-prior) h(age-29.0246) h(age-18.3741) 
#>         5.0793         0.4449        -0.5606         0.2159        -0.2186
predict(f, cbind(c(20, 40), c(1, 5)))
#> [1] 2.481275 2.721204
```

### Naive Bayes classifier

[`nbfit()`](https://rootcoder007.github.io/crimlab/reference/nbfit.md):
Classifies rows by Bayes’ rule under the assumption that the predictors
are independent within each class: a normal density per class for a
numeric column, class-conditional shares (with optional Laplace
smoothing) for a categorical one. A baseline for forests and boosting
(James et al. 2021, ch. 4).

``` r

set.seed(1)
x <- data.frame(age = rnorm(200, 30, 8),
                prior = factor(sample(c("none", "some"), 200, TRUE)))
y <- factor(ifelse(x$age < 28 & x$prior == "some", "fail", "none"))
f <- nbfit(x, y, laplace = 1)
f
#> Naive Bayes: 2 classes, 2 columns
#> Priors:
#>  fail  none 
#> 0.165 0.835 
#> In-sample error: 0.055 
#>       forecast
#> actual fail none
#>   fail   22   11
#>   none    0  167
predict(f, data.frame(age = 22, prior = factor("some")))$post
#>           fail      none
#> [1,] 0.7009276 0.2990724
```

### Quantile regression forests

[`qrfor()`](https://rootcoder007.github.io/crimlab/reference/qrfor.md):
Conditional quantiles of a numeric outcome (counts, response times,
sentence lengths) from a regression forest
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md):
the forest’s leaves weight the training outcomes, and the weighted
distribution of those outcomes estimates the conditional distribution at
each new row (Meinshausen 2006). Gives forecast intervals and medians,
not only the conditional mean.

``` r

set.seed(1)
x <- matrix(runif(300 * 2), 300)
y <- rpois(300, exp(1 + 2 * x[, 1]))
f <- qrfor(x, y, newx = cbind(c(0.1, 0.9), 0.5), ntree = 100)
f$q
#>      0.1 0.5 0.9
#> [1,]   2   3   7
#> [2,]  12  19  20
```

``` r

plot(f)
```

![](learning-and-presets_files/figure-html/qrfor-plot-1.png)

### Recalibrate a risk score: logistic (Platt), isotonic or beta

[`rcalib()`](https://rootcoder007.github.io/crimlab/reference/rcalib.md):
Maps a risk score to probabilities that agree with the outcome rates of
a calibration sample, by one of three maps fitted to the calibration
rows: logistic (Platt) scaling, isotonic regression (pool adjacent
violators) or beta calibration. The calibration of the score before and
after (Brier score, log loss, calibration intercept and slope) is
returned, on the calibration rows and, with `ynew`, on new rows.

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
#>  calibration  after 0.2222  0.6342 -7.482e-17 1.0000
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

``` r

plot(r)
```

![](learning-and-presets_files/figure-html/rcalib-plot-1.png)

### Impute missing predictors with a classification forest’s proximities

[`rfimp()`](https://rootcoder007.github.io/crimlab/reference/rfimp.md):
Breiman’s forest imputation: missing values of the predictors are first
filled with the column’s median (numbers) or most frequent category,
then, `iter` times, a forest
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
is grown on the filled data and each missing value is replaced by the
proximity-weighted mean of the observed values of its column (numbers)
or the category of largest proximity-weighted count (categories).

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

### Random survival forests

[`rsfor()`](https://rootcoder007.github.io/crimlab/reference/rsfor.md):
A forest of survival trees for censored times, such as time to rearrest:
each tree is grown on a bootstrap sample with log-rank splits, each leaf
holds the Nelson-Aalen cumulative hazard of its rows, and the forest’s
cumulative hazard is the mean over the trees (Ishwaran et al. 2008).
Returns out-of-bag cumulative hazards, survival curves and mortality,
Harrell’s concordance, permutation importance and forecasts at new rows.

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

``` r

plot(f)
```

![](learning-and-presets_files/figure-html/rsfor-plot-1.png)

### Regression splines of several predictors

[`rspfit()`](https://rootcoder007.github.io/crimlab/reference/rspfit.md):
Fits y by least squares on an additive regression spline of one or more
predictors: piecewise linear (`deg = 1`) or cubic (`deg = 3`) in each
column, with knots at given values or at quantiles (Berk 2016, ch. 2).
The curve of each predictor bends only at its knots; the fitted values
come with their classical standard errors and intervals.

``` r

set.seed(1)
age <- runif(200, 15, 60)
prior <- rpois(200, 3)
y <- pmax(30 - age, 0) / 5 + 0.4 * prior + rnorm(200)
f <- rspfit(cbind(age, prior), y, deg = 1, knots = list(c(25, 35), 3))
f
#> Regression spline, degree 1, knots per column: 2, 1; sigma 1.015 on 194 df
g <- rspfit(age, y, deg = 3, k = 3)
plot(g)
```

![](learning-and-presets_files/figure-html/rspfit-1.png)

``` r

plot(g)
```

![](learning-and-presets_files/figure-html/rspfit-plot-1.png)

### Inference after model selection by sample splitting

[`ssinf()`](https://rootcoder007.github.io/crimlab/reference/ssinf.md):
Chooses predictors by forward stepwise least squares on one random part
of the data and tests and estimates the chosen model on the other part
(Berk 2016, ch. 2). Intervals and tests computed on the same data that
chose the model are not valid: they ignore the search, and are too
narrow and too often significant. On held-out rows they keep their
stated level for the coefficients of the chosen model, because those
rows took no part in choosing it. The naive intervals (the chosen model
refitted on all rows) are returned beside them for comparison.

``` r

set.seed(11)
x <- matrix(rnorm(300), 60, dimnames = list(NULL, paste0("v", 1:5)))
y <- 1 + 2 * x[, 2] - x[, 4] + rnorm(60)
s <- ssinf(x, y, seed = 3)
s
#> Chosen on 30 rows: v2, v4, v5
#> Inference on the other rows (26 df):
#>                 est     se       t         p      lo      hi
#> (Intercept)  0.7590 0.1879  4.0403 4.209e-04  0.3728  1.1451
#> v2           1.9637 0.1943 10.1052 1.704e-10  1.5642  2.3631
#> v4          -1.1368 0.2244 -5.0658 2.825e-05 -1.5981 -0.6755
#> v5          -0.1455 0.1674 -0.8689 3.929e-01 -0.4896  0.1987
#> Naive, on all rows (ignores the selection):
#>                  est     se       t         p      lo      hi
#> (Intercept)  0.88579 0.1304  6.7940 7.575e-09  0.6246  1.1470
#> v2           2.02477 0.1320 15.3402 1.041e-21  1.7604  2.2892
#> v4          -1.03814 0.1384 -7.5017 5.128e-10 -1.3154 -0.7609
#> v5           0.04519 0.1325  0.3409 7.344e-01 -0.2203  0.3107
```

### Support vector machines with a choice of kernel and several classes

[`svmkr()`](https://rootcoder007.github.io/crimlab/reference/svmkr.md):
C-classification (Cortes and Vapnik 1995) with the linear, polynomial,
radial or sigmoid kernel, for two or more classes (one machine per pair
of classes and a vote, as LIBSVM does). It extends
[`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md),
which is compiled but has the radial kernel and two classes only (James
et al. 2021, ch. 9; Hastie et al. 2009, ch. 12).

``` r

set.seed(1)
x <- cbind(a = rnorm(120), b = rnorm(120))
y <- ifelse(x[, 1] > 0, "east", "west")
y[x[, 1]^2 + x[, 2]^2 > 1.5] <- "far"
y <- factor(y)
f <- svmkr(x, y, "polynomial", degree = 2, cost = 5)
f$conf
#>       forecast
#> actual east far west
#>   east    0   2   28
#>   far     0  53    1
#>   west    0   2   34
```

### Support vector regression

[`svrfit()`](https://rootcoder007.github.io/crimlab/reference/svrfit.md):
Fits a numeric response by epsilon-insensitive support vector regression
(Berk 2016, ch. 7): errors smaller than epsilon cost nothing, larger
ones cost linearly, and the fit is a kernel expansion over the rows
whose residuals reach the edge of the tube (the support vectors). A
robust alternative to least squares for counts of calls, days in
custody, response times.

``` r

set.seed(1)
x <- cbind(a = runif(80), b = runif(80))
y <- sin(4 * x[, 1]) + x[, 2] + rnorm(80, sd = 0.1)
f <- svrfit(x, y, cost = 2, gamma = 0.5)
f
#> Support vector regression, radial kernel: cost 2, epsilon 0.1, 51 support vectors
predict(f, rbind(c(0.2, 0.5), c(0.8, 0.5)))
#> [1] 1.3662599 0.5330852
```

### Thin-plate spline regression surface of two predictors

[`tpsreg()`](https://rootcoder007.github.io/crimlab/reference/tpsreg.md):
Smooths a response over two predictors at once (Berk 2016, ch. 2): a
surface, not a sum of two curves, so the effect of one predictor may
change with the other (offending over age and prior record; calls for
service over the coordinates of a beat). The thin-plate smoothing spline
is the two-dimensional analogue of the cubic smoothing spline of
[`splfit()`](https://rootcoder007.github.io/crimlab/reference/splfit.md)
(`type = "ss"`).

``` r

set.seed(4)
x <- cbind(age = runif(150, 15, 60), prior = runif(150, 0, 10))
y <- exp(-(x[, 1] - 20)^2 / 200) * x[, 2] / 3 + rnorm(150, sd = 0.3)
s <- tpsreg(x, y)
s
#> Thin-plate spline: 150 points, df 23.11, lambda 2.773, sigma 0.2815
plot(s)
```

![](learning-and-presets_files/figure-html/tpsreg-1.png)

``` r

plot(s)
```

![](learning-and-presets_files/figure-html/tpsreg-plot-1.png)

### Training, evaluation and test sets

[`tvtspl()`](https://rootcoder007.github.io/crimlab/reference/tvtspl.md):
Deals n rows at random into three disjoint sets: training data to fit a
learner, evaluation data to tune it (choose its complexity), and test
data, used once, to estimate the error of the forecasts of the tuned
learner (Berk 2016, ch. 1). Within strata when `strata` is given, so
that each stratum (for example the outcome class, or the court) is split
in the same shares.

``` r

s <- tvtspl(20, c(0.5, 0.25, 0.25), seed = 3)
s$count
#> train  eval  test 
#>    10     5     5
table(s$set, rep(c("a", "b"), 10))
#>        
#>         a b
#>   train 5 5
#>   eval  2 3
#>   test  3 2
tvtspl(20, strata = rep(c("a", "b"), 10), seed = 3)$count
#> train  eval  test 
#>    10     6     4
```

### Second-order (XGBoost-style) gradient boosting, two or more classes

[`xgbst()`](https://rootcoder007.github.io/crimlab/reference/xgbst.md):
Boosts regression trees by Newton steps on the loss, with the penalties
of XGBoost (Chen and Guestrin 2016): an L2 penalty `lambda` and an L1
penalty `alpha` on the leaf values, a cost `gamma` per leaf, a least
hessian weight per child, row and column subsampling. Losses: squared
error, logistic, Poisson and the multinomial (softmax) loss for several
classes, one tree per class and round (Friedman 2001, Algorithm 6;
Boehmke and Greenwell 2019, ch. 12).

``` r

set.seed(1)
x <- cbind(a = runif(300), b = runif(300))
y <- factor(cut(x[, 1] + 0.3 * rnorm(300), c(-Inf, 0.3, 0.7, Inf),
                labels = c("low", "mid", "high")))
f <- xgbst(x, y, "multinom", ntree = 30, depth = 3)
f
#> Second-order boosting (multinom): 30 rounds, shrinkage 0.3
#> Training loss: 1.098 at the start, 0.4122 at the end
predict(f, cbind(a = c(0.1, 0.9), b = 0.5))
#>              low         mid       high
#> [1,] 0.920633188 0.057160172 0.02220664
#> [2,] 0.004517632 0.004593326 0.99088904
```

``` r

plot(f)
```

![](learning-and-presets_files/figure-html/xgbst-plot-1.png)

## Presets

### Presets: a published dataset’s columns onto a generic function’s arguments

[`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md):
A preset says how the columns of one published dataset (an Ontario
segregation table, the Special Investigations Unit’s cases, a
use-of-force file) feed the arguments of one of crimlab’s generic
functions, so that `generic(clprep(data, preset))` gives the published
analysis while the same generic runs on anyone’s data given as plain
vectors. A preset describes a layout and ships no data: the user
supplies the table. The columns a preset reads (directly, in a filter or
in a recipe) are the layout a table needs (what a zero-row template
would hold);
[`prechk()`](https://rootcoder007.github.io/crimlab/reference/prechk.md)
checks a table against them.

``` r

head(clprep())
#>         preset generic               args
#> 1 otis-b03-cnt  cntreg y grp adj clus gee
#> 2 otis-b04-cnt  cntreg          y grp adj
#> 3 otis-b06-cnt  cntreg y grp adj clus gee
#> 4 otis-b07-cnt  cntreg   recipe y grp adj
#> 5 otis-b08-cnt  cntreg y grp adj clus gee
#> 6 otis-b09-cnt  cntreg          y grp adj
#>                                                                                                                        source
#> 1 Ontario Ministry of the Solicitor General, segregation and restrictive confinement data (Ontario Data Catalogue), table b03
#> 2 Ontario Ministry of the Solicitor General, segregation and restrictive confinement data (Ontario Data Catalogue), table b04
#> 3 Ontario Ministry of the Solicitor General, segregation and restrictive confinement data (Ontario Data Catalogue), table b06
#> 4 Ontario Ministry of the Solicitor General, segregation and restrictive confinement data (Ontario Data Catalogue), table b07
#> 5 Ontario Ministry of the Solicitor General, segregation and restrictive confinement data (Ontario Data Catalogue), table b08
#> 6 Ontario Ministry of the Solicitor General, segregation and restrictive confinement data (Ontario Data Catalogue), table b09
# a table laid out as the published OTIS c01 table (numbers made up)
d <- data.frame(EndFiscalYear = rep(2020:2022, each = 2),
                Gender = rep(c("Female", "Male"), 3),
                NumberIndividuals_RestrictiveConfinement =
                  c(40, 310, 52, 335, 47, 360))
p <- clprep(d, "otis-c01-cnt")
cntreg(p)
#> cntreg: 6 counts; reference 0
#> rate ratios (95% intervals):
#>   fit term       irr        lo        hi             p   sep
#>  pois    1 0.1383085 0.1158296 0.1651497 6.153279e-106 FALSE
#>    nb    1 0.1383085 0.1158295 0.1651499 6.174130e-106 FALSE
#> negative binomial theta 7656287; AIC Poisson 48.8636, negative binomial 50.86374
# the same model on plain vectors
cntreg(d$NumberIndividuals_RestrictiveConfinement, d$Gender == "Female",
       adj = factor(d$EndFiscalYear))
#> cntreg: 6 counts; reference FALSE
#> rate ratios (95% intervals):
#>   fit term       irr        lo        hi             p   sep
#>  pois TRUE 0.1383085 0.1158296 0.1651497 6.153279e-106 FALSE
#>    nb TRUE 0.1383085 0.1158295 0.1651499 6.174130e-106 FALSE
#> negative binomial theta 7656287; AIC Poisson 48.8636, negative binomial 50.86374
# a preset of one's own, for another agency's columns
mine <- data.frame(preset = "my-cnt", generic = "cntreg",
                   arg = c("y", "grp", "adj"),
                   column = c("count", "sex", "year"),
                   recode = c("", "f=1;*=0", "fac"))
e <- data.frame(count = c(4, 30, 6, 41), sex = c("f", "m", "f", "m"),
                year = c(1, 1, 2, 2))
cntreg(clprep(e, mine))
#> cntreg: 4 counts; reference 0
#> rate ratios (95% intervals):
#>   fit term       irr         lo        hi            p   sep
#>  pois    1 0.1408451 0.07265014 0.2730529 6.508047e-09 FALSE
#>    nb    1 0.1408451 0.07265012 0.2730530 6.508133e-09 FALSE
#> negative binomial theta 19839856; AIC Poisson 23.74163, negative binomial 25.74164
```

``` r

res <- cntreg(clprep(e, mine))
plot(res)
```

![](learning-and-presets_files/figure-html/clprep-plot-1.png)

### Check a table against a preset before use

[`prechk()`](https://rootcoder007.github.io/crimlab/reference/prechk.md):
[`prechk()`](https://rootcoder007.github.io/crimlab/reference/prechk.md)
reads a table the way
[`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md)
would under a preset and reports, in one error, every problem that would
stop it or quietly change its result: the columns the preset reads
(directly, in a filter or in a recipe) that the table lacks, the labels
of a column outside the codes the publisher lists for it, and the labels
a mapping recode with no `*` rule does not cover. A table that passes is
returned unchanged, so the check can sit in front of the call:
`clprep(prechk(d, p), p)`.

``` r

# a table laid out as the published OTIS b03 table, simulated
d <- data.frame(
  EndFiscalYear = rep(2021:2022, each = 4),
  Region_AtTimeOfPlacement = rep(c("Central", "Toronto"), 4),
  Institution_AtTimeOfPlacement = rep(c("Quinte Detention Centre",
                                        "Toronto South Detention Centre"),
                                      4),
  Alert_Type = "Mental Health Alert",
  Alert_Presence = rep(c("Yes", "Yes", "No", "No"), 2),
  Number_SegregationPlacements = c(31, 52, 140, 260, 28, 61, 133, 248)
)
prechk(d, "otis-b03-cnt")
# a region the publisher does not list, and a column missing
bad <- d[-6]
bad$Region_AtTimeOfPlacement[1] <- "Southern"
try(prechk(bad, "otis-b03-cnt"))
#> Error : prechk: the table does not fit preset otis-b03-cnt:
#> * `data` has no column Number_SegregationPlacements.
#> * column Region_AtTimeOfPlacement has labels not among its codes: Southern.
# a preset of one's own, and a label its recode does not cover
mine <- data.frame(preset = "my-cnt", generic = "cntreg",
                   arg = c("y", "grp"), column = c("count", "sex"),
                   recode = c("", "f=1;m=0"))
e <- data.frame(count = c(4, 30, 6, 41), sex = c("f", "m", "f", "x"))
try(prechk(e, mine))
#> Error : prechk: the table does not fit preset my-cnt:
#> * column sex has labels with no recode: x.
```

### Synthetic example data in the shape of published tables

[`synfix()`](https://rootcoder007.github.io/crimlab/reference/synfix.md):
Draws a data frame with the columns of a published administrative table
and values of the kinds it holds, for examples, tests and teaching where
the real table cannot be shipped or fetched. Each column is drawn on its
own, uniformly from its values: nothing in the result is a record of
anyone, and no relation between columns is kept.

``` r

head(synfix("otis-b02", n = 20, seed = 3))
#>   EndFiscalYear UniqueIndividual_ID Gender Region_MostRecentPlacement Age_Category
#> 1          2022           syn-00002 Female                    Toronto          50+
#> 2          2019           syn-00001 Female                    Central     18 to 24
#> 3          2021           syn-00004 Female                    Western     18 to 24
#> 4          2024           syn-00004 Female                    Eastern     25 to 49
#> 5          2021           syn-00003   Male                    Western          50+
#> 6          2019           syn-00002   Male                    Eastern     18 to 24
#>   TotalAggregatedDays_Segregation
#> 1                              57
#> 2                              76
#> 3                               8
#> 4                              49
#> 5                              54
#> 6                              44
x <- synfix("cuof", n = 5)
names(x)
#>  [1] "incidents"               "incident_type"           "indigenous"             
#>  [4] "inmate_incident"         "inmate_participant"      "institution_summary"    
#>  [7] "location_summary"        "race"                    "ethnic_origin"          
#> [10] "religion"                "select_incident_summary" "staff_incident"
synfix(list(year = 2019:2023, sex = c("F", "M")), n = 4, seed = 9)
#>   year sex
#> 1 2021   F
#> 2 2023   M
#> 3 2021   M
#> 4 2021   F
head(synfix())
#>       kind                     column   type                                   values
#> 1 otis-a01              EndFiscalYear  range                                2018|2024
#> 2 otis-a01        UniqueIndividual_ID     id                                         
#> 3 otis-a01   Region_AtTimeOfPlacement labels Central|Eastern|Northern|Toronto|Western
#> 4 otis-a01 Region_MostRecentPlacement labels Central|Eastern|Northern|Toronto|Western
#> 5 otis-a01                     Gender labels                              Female|Male
#> 6 otis-a01               Age_Category labels                    18 to 24|25 to 49|50+
```

## Data larger than memory

### Summary statistics accumulated in blocks

[`onlsmry()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md),
[`smryupd()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md),
[`smrymrg()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md),
[`smrystat()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md):
An accumulator for the count, mean, variance, skewness and kurtosis of a
numeric column that does not fit in memory, or that arrives in pieces (a
file read in chunks, results from several machines). Start one with
[`onlsmry()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md),
feed it blocks with
[`smryupd()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md),
combine two with
[`smrymrg()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md)
and read the result with
[`smrystat()`](https://rootcoder007.github.io/crimlab/reference/onlsmry.md).

``` r

set.seed(1)
x <- stats::rnorm(1000) # simulated
# accumulate in blocks of 100
acc <- onlsmry()
for (i in seq(1, 1000, by = 100)) acc <- smryupd(acc, x[i:(i + 99)])
smrystat(acc)
#>             n          mean      variance            sd      skewness      kurtosis 
#>  1.000000e+03 -1.164814e-02  1.071051e+00  1.034916e+00 -1.916710e-02 -1.775465e-03
all.equal(smrystat(acc)[["variance"]], stats::var(x))
#> [1] TRUE
# two accumulators built independently can be merged
a <- smryupd(onlsmry(), x[1:400])
b <- smryupd(onlsmry(), x[401:1000])
all.equal(smrystat(smrymrg(a, b)), smrystat(acc))
#> [1] TRUE
# an empty accumulator reports nothing rather than zero
smrystat(onlsmry())
#>        n     mean variance       sd skewness kurtosis 
#>        0      NaN      NaN      NaN      NaN      NaN
try(onlsmry(c("a", "b")))
#> Error : onlsmry: `x` must be numeric, not text such as "a".
```

### Uniform sample of a stream in one pass

[`rsvidx()`](https://rootcoder007.github.io/crimlab/reference/rsvidx.md),
[`rsvsmp()`](https://rootcoder007.github.io/crimlab/reference/rsvidx.md):
Vitter’s Algorithm R: draws `k` items from a stream, each item equally
likely to be retained, in a single pass and using memory proportional to
`k` rather than to the stream’s length.
[`rsvidx()`](https://rootcoder007.github.io/crimlab/reference/rsvidx.md)
returns the retained positions, so the same sample can be applied to a
file read line by line;
[`rsvsmp()`](https://rootcoder007.github.io/crimlab/reference/rsvidx.md)
applies it to a vector in memory.

``` r

rsvidx(1000, 5, seed = 1)
#> [1]  33  67 304 630 638
rsvsmp(letters, 4, seed = 2)
#> [1] "m" "r" "s" "z"
rsvidx(3, 10)
#> [1] 1 2 3
# sample rows of a data frame
df <- data.frame(id = 1:20, v = (1:20)^2)
df[rsvidx(nrow(df), 3, seed = 7), ]
#>   id  v
#> 3  3  9
#> 8  8 64
#> 9  9 81
try(rsvidx(10, -1))
#> Error : rsvidx: `k` must be a single non-negative whole number.
```

### Distinct-value count in fixed memory

[`dstnskch()`](https://rootcoder007.github.io/crimlab/reference/dstnskch.md),
[`dstncnt()`](https://rootcoder007.github.io/crimlab/reference/dstnskch.md),
[`skchmrg()`](https://rootcoder007.github.io/crimlab/reference/dstnskch.md):
HyperLogLog: estimates how many distinct values a column holds using a
fixed register per bucket, regardless of the column’s length or
cardinality.
[`dstnskch()`](https://rootcoder007.github.io/crimlab/reference/dstnskch.md)
builds or extends the registers,
[`dstncnt()`](https://rootcoder007.github.io/crimlab/reference/dstnskch.md)
turns them into an estimate, and
[`skchmrg()`](https://rootcoder007.github.io/crimlab/reference/dstnskch.md)
combines two sketches.

``` r

set.seed(1)
x <- sample(1:5000, 200000, replace = TRUE) # simulated
dstncnt(dstnskch(x))
#> [1] 5039.269
length(unique(x))
#> [1] 5000
dstncnt(dstnskch(c("a", "b", "c", "a", "b")))
#> [1] 3.000275
a <- dstnskch(x[1:100000])
b <- dstnskch(x[100001:200000])
dstncnt(skchmrg(a, b))
#> [1] 5039.269
try(skchmrg(dstnskch(1:10, p = 4), dstnskch(1:10, p = 5)))
#> Error : skchmrg: both sketches must have the same number of registers.
```
