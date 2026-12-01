# Risk forecasts with statistical learning

Forecasting a binary outcome (failure on release) from criminal-history
predictors with the procedures of Berk (2016, *Statistical Learning from
a Regression Perspective*, 2nd ed., Springer): classification trees with
asymmetric costs (chapter 3), random forests with stratified bags
(chapters 4-5), stochastic gradient boosting (chapter 6), confusion
tables read by row and by column, importance and partial dependence, and
the calibration of the forecasts. The data are simulated; failure is the
rare and costly class.

``` r

set.seed(1)
n <- 1000
x <- cbind(age = round(runif(n, 18, 60)), prior = rpois(n, 2),
           noise = rnorm(n))
y <- factor(ifelse(runif(n) < plogis(0.5 - 0.07 * x[, "age"] +
                                       0.6 * x[, "prior"]), "fail", "none"),
            levels = c("none", "fail"))
table(y)
#> y
#> none fail 
#>  697  303
tr <- seq_len(700)
te <- setdiff(seq_len(n), tr)
```

## A classification tree with a cost ratio (Berk chapter 3)

[`cartr()`](https://rootcoder007.github.io/crimlab/reference/cartr.md):
CART with the Gini criterion; a loss matrix L makes a false negative
five times as costly as a false positive, which moves the classification
threshold from 1/2 to 1/(1 + 5); cost-complexity pruning by
cross-validation.

``` r

L <- matrix(0, 2, 2, dimnames = list(levels(y), levels(y)))
L["fail", "none"] <- 5   # a failure forecast as "none" (rows: truth)
L["none", "fail"] <- 1
ct <- cartr(x[tr, ], y[tr], loss = L, fold = 5)
plot(ct)
```

![](risk-forecasts_files/figure-html/cart-1.png)

## A forest with stratified bags (Berk chapter 5)

[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md):
each tree is grown on a bag with the stated number of cases of each
class (Berk’s way of building in the cost ratio), votes over the trees,
out-of-bag errors and permutation importance by class.

``` r

rf <- rfcls(x[tr, ], y[tr], nbag = c(none = 120, fail = 100), ntree = 200,
            imp = TRUE, keep = TRUE)
rf
#> Classification forest: 200 trees, 1 columns tried at a split; bags of 120, 100 rows by class
#> Out of bag (700 of 700 rows): error 0.254
#>       forecast
#> actual none fail
#>   none  391   95
#>   fail   83  131
#>  class  cerr  ferr
#>   none 0.195 0.175
#>   fail 0.388 0.420
plot(rf)
```

![](risk-forecasts_files/figure-html/forest-1.png)

## Confusion tables read by row and by column (Berk chapter 3.2.3)

[`cnftab()`](https://rootcoder007.github.io/crimlab/reference/cnftab.md):
with the forecasts of the held-out cases, the table of truth by
forecast, the classification errors (by row: given the truth) and the
forecasting errors (by column: given the forecast), and the realised
cost ratio.

``` r

pr <- predict(rf, x[te, ])
cnftab(y[te], if (is.list(pr)) pr$class else pr)
#> Actual class by row, forecast by column
#>          none     fail   n   cacc
#> none 157.0000  54.0000 211 0.7441
#> fail  31.0000  58.0000  89 0.6517
#> nf   188.0000 112.0000 300       
#> facc   0.8351   0.5179           
#> errors none as fail : fail as none = 1.7419
#> accuracy 0.7167, loss 0.2833, skill 0.0449
#> Intervals: wilson, level 0.95
```

## Stochastic gradient boosting (Berk chapter 6)

[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md):
boosting of small regression trees on the binomial deviance with
shrinkage and subsampling (Friedman 2002); case weights give the cost
ratio; the number of trees is chosen by cross-validation.

``` r

w <- ifelse(y[tr] == "fail", 5, 1)
gb <- sgbst(x[tr, ], y[tr], w = w, ntree = 150, nsplit = 2, fold = 5)
plot(gb)
```

![](risk-forecasts_files/figure-html/boost-1.png)

## Importance and partial dependence (Berk sections 5.6 and 5.7)

[`xpimp()`](https://rootcoder007.github.io/crimlab/reference/xpimp.md):
the increase in loss when one input is permuted;
[`xppdp()`](https://rootcoder007.github.io/crimlab/reference/xppdp.md):
the average forecast as one input is set to each grid value, f_bar(v) =
(1/n) sum_i f(v, x_i,-j).

``` r

fp <- function(m) {
  m <- cbind(m)
  as.numeric(predict(gb, m))
}
xpimp(x[te, ], fp, as.numeric(y[te] == "fail"), nrep = 5)
#> xpimp: permutation importance, 5 shuffles per column; loss se (increase), 0.2724 before shuffling
#>   term          imp          sd
#>    age  0.045790482 0.013715370
#>  prior  0.027536523 0.006108209
#>  noise -0.000881655 0.001154766
pd <- xppdp(x[te, ], fp, "age", grid = 10)
plot(pd)
```

![](risk-forecasts_files/figure-html/xp-1.png)

## Are the forecasts calibrated?

[`rskval()`](https://rootcoder007.github.io/crimlab/reference/rskval.md):
discrimination (AUC), the Brier score and its decomposition, the
calibration intercept and slope, and the calibration curve by bins.
Forecasts from case-weighted boosting are deliberately too high for the
rare class: the calibration plot shows it.
[`rcalib()`](https://rootcoder007.github.io/crimlab/reference/rcalib.md)
recalibrates them.

``` r

ph <- fp(x[te, ])
rv <- rskval(ph, as.numeric(y[te] == "fail"))
plot(rv)
```

![](risk-forecasts_files/figure-html/rskval-1.png)
