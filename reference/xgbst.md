# Second-order (XGBoost-style) gradient boosting, two or more classes

Boosts regression trees by Newton steps on the loss, with the penalties
of XGBoost (Chen and Guestrin 2016): an L2 penalty `lambda` and an L1
penalty `alpha` on the leaf values, a cost `gamma` per leaf, a least
hessian weight per child, row and column subsampling. Losses: squared
error, logistic, Poisson and the multinomial (softmax) loss for several
classes, one tree per class and round (Friedman 2001, Algorithm 6;
Boehmke and Greenwell 2019, ch. 12).

## Usage

``` r
xgbst(
  x,
  y,
  fam = c("gaussian", "binomial", "poisson", "multinom"),
  ntree = 100,
  eta = 0.3,
  depth = 6,
  lambda = 1,
  alpha = 0,
  gamma = 0,
  minchild = 1,
  subsample = 1,
  colsample = 1,
  newx = NULL,
  seed = 1
)

# S3 method for class 'xgbst'
predict(object, newx, type = c("response", "link"), ...)

# S3 method for class 'xgbst'
print(x, digits = 4L, ...)

# S3 method for class 'xgbst'
plot(x, main = NULL, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix (or data frame of numeric columns),
  no missing values.

- y:

  The outcome: numbers (`"gaussian"`), 0/1 (`"binomial"`), counts
  (`"poisson"`) or classes (`"multinom"`: a factor, text or values).

- fam:

  The loss: `"gaussian"`, `"binomial"`, `"poisson"` or `"multinom"`
  (default `"gaussian"`).

- ntree:

  The rounds of boosting (default 100).

- eta:

  The shrinkage of each tree: in (0, 1\] (default 0.3).

- depth:

  The largest depth of a tree: from 1 to 20 (default 6).

- lambda, alpha:

  The L2 and L1 penalties on the leaf values: from 0 (defaults 1 and 0).

- gamma:

  The least gain of a split (the cost of a leaf): from 0 (default 0).

- minchild:

  The least sum of hessians in a child: from 0 (default 1).

- subsample, colsample:

  The shares of rows (drawn without replacement for each tree) and of
  columns (for each tree): in (0, 1\] (default 1 each).

- newx:

  `NULL` (default for `xgbst()`; no `pred`), or rows to forecast, with
  the columns of `x`.

- seed:

  The seed of the subsamples: the core's generator draws them as R's
  [`sample.int()`](https://rdrr.io/r/base/sample.html) draws after
  `set.seed(seed)`, so R, the command line and Python give the same
  trees (R's own stream is not touched). Default 1.

- object:

  A `xgbst` object (for
  [`predict()`](https://rdrr.io/r/stats/predict.html); `x` of
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) is one too).

- type:

  For [`predict()`](https://rdrr.io/r/stats/predict.html): `"response"`
  (means, probabilities; for classes a matrix) or `"link"` (default
  `"response"`).

- ...:

  Not used by `xgbst()`.

- digits:

  Significant digits printed. Default `4`.

- main:

  Title of the plot; `NULL` (default) gives `"Training loss by round"`.

## Value

An object of class `xgbst`, a list: `fit` (fitted response: a vector, or
for classes a matrix of probabilities), `class` for classes, `loss`
(training loss per round, starting at round 0), `f0`, `ntree`, `fam`,
`lev`, `eta`, `nm`, `port` (the kept model, "crimlab model" kind
`"xgbst"`, for
[`lrmdl()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
and
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md):
the trees, their leaf values times `eta`), and with `newx`, `pred`.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns forecasts at
`newx`; [`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) (the training
loss by round) return the object invisibly.

## Estimator

The score \\F(x)\\ (one per class for `"multinom"`) starts at the
constant minimising the loss (the mean, the logit of the share, the log
of the mean, the log class shares) and after round \\m\\ is \\F_m =
F\_{m-1} + \eta f_m\\. With gradients \\g_i\\ and hessians \\h_i\\ of
the loss at \\F\_{m-1}(x_i)\\: squared error \\g = F - y\\, \\h = 1\\;
logistic \\g = p - y\\, \\h = p(1 - p)\\; Poisson (log link) \\g = e^F -
y\\, \\h = e^F\\; softmax, for class \\k\\, \\g = p_k - 1\\y = k\\\\,
\\h = p_k (1 - p_k)\\ (XGBoost doubles this hessian; here it is the
diagonal of the true one). With \\G, H\\ the sums over the rows of a
node and \\T\_\alpha(G) = \mathrm{sign}(G) \max(\|G\| - \alpha, 0)\\, a
leaf's value is \\w = -T\_\alpha(G) / (H + \lambda)\\, and the gain of a
split into \\L\\ and \\R\\ is \$\$\frac12
\left\[\frac{T\_\alpha(G_L)^2}{H_L + \lambda} +
\frac{T\_\alpha(G_R)^2}{H_R + \lambda} - \frac{T\_\alpha(G)^2}{H +
\lambda}\right\] - \gamma\$\$ (Chen and Guestrin 2016, eq. 7). A node is
split at the cut of largest positive gain whose children both have \\H
\ge\\ `minchild`, trying every midpoint between distinct values of the
sampled columns (the exact greedy algorithm); rows with \\x_j \le c\\ go
left.

## Algorithm, assumptions and what is not done

In the compiled core; a tree costs \\O(\mathrm{depth} \cdot p\\ n \log
n)\\. The training loss of each round is kept (`loss`), there is no
early stopping on held-out rows: choose `ntree` by cross-validation or a
test set. Not done: missing values (XGBoost's default directions),
histogram or approximate splits, monotone constraints, case weights,
`max_delta_step`. With the same settings,
`xgboost(tree_method = "exact")` grows the same kind of trees; its
doubled softmax hessian, its default `base_score` and its handling of
`colsample` differ, so forecasts agree closely, not exactly.

## References

Chen, T. and Guestrin, C. (2016). XGBoost: a scalable tree boosting
system. *Proceedings of the 22nd ACM SIGKDD International Conference on
Knowledge Discovery and Data Mining*, 785-794.
[doi:10.1145/2939672.2939785](https://doi.org/10.1145/2939672.2939785)

Friedman, J. H. (2001). Greedy function approximation: a gradient
boosting machine. *The Annals of Statistics*, 29(5), 1189-1232.
[doi:10.1214/aos/1013203451](https://doi.org/10.1214/aos/1013203451)

Boehmke, B. and Greenwell, B. M. (2019). *Hands-On Machine Learning with
R*. Chapman and Hall/CRC (Taylor and Francis), Boca Raton, ch. 12.
[doi:10.1201/9780367816377](https://doi.org/10.1201/9780367816377)

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 6, pp. 259-289.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

## See also

[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md)
for gradient boosting as `gbm` does it.

## Examples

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
