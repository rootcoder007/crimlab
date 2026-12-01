# Feed-forward neural network with several hidden layers

A perceptron with any number of hidden layers (sizes in `size`), for a
numeric outcome, two classes or several classes (softmax output), fitted
by minimising the penalised loss with the BFGS method and gradients by
back-propagation. It extends
[`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md)
(one hidden layer, compiled) for comparison with deeper networks (Berk
2016, ch. 8; James et al. 2021, ch. 10).

## Usage

``` r
dnnfit(
  x,
  y,
  size = c(5, 5),
  fam = c("gaussian", "binomial", "multinom"),
  act = c("logistic", "relu"),
  decay = 0,
  w = NULL,
  wts = NULL,
  rang = 0.7,
  maxit = 200,
  reltol = 1e-08,
  newx = NULL,
  seed = 1
)

# S3 method for class 'dnnfit'
predict(object, newx, ...)

# S3 method for class 'dnnfit'
print(x, digits = 4L, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix (or data frame of numeric columns),
  no missing values. Standardise them first: the network is not
  scale-invariant. For the methods, a `dnnfit` object.

- y:

  The outcome: numbers (`"gaussian"`), two classes (`"binomial"`) or
  classes (`"multinom"`).

- size:

  The units of each hidden layer: whole numbers from 1 to 1000. Default
  `c(5, 5)`, two layers of five.

- fam:

  `"gaussian"` (the default), `"binomial"` or `"multinom"`.

- act:

  The hidden activation: `"logistic"` (the default) or `"relu"`.

- decay:

  The weight decay \\\lambda\\: from 0. Default `0`.

- w:

  `NULL` (the default: every case weight 1), or case weights, none
  negative.

- wts:

  `NULL` for starting weights drawn uniformly on \\\[-rang, rang\]\\ by
  the core's generator from `seed` (R's
  [`runif()`](https://rdrr.io/r/stats/Uniform.html) after
  `set.seed(seed)`), or the starting weights (layer by layer, each a
  matrix with the bias in the first row, by columns).

- rang, seed:

  The range and seed of the starting weights. Defaults `rang = 0.7`,
  `seed = 1`.

- maxit, reltol:

  The iterations and relative tolerance of the BFGS of
  [`stats::optim()`](https://rdrr.io/r/stats/optim.html) (the core's
  copy of it). Defaults `maxit = 200`, `reltol = 1e-8`.

- newx:

  `NULL` (the default: no `pred`), or rows to forecast, for `dnnfit()`.

- object:

  A `dnnfit` object (for
  [`predict()`](https://rdrr.io/r/stats/predict.html)).

- ...:

  Not used.

- digits:

  Significant digits printed. Default `4`.

## Value

An object of class `dnnfit`, a list: `fit` (forecasts at the rows of
`x`: a vector, or for `"multinom"` a matrix of probabilities), `class`
for classes, `wts` (a list of weight matrices), `value`, `iter`, `conv`,
`size`, `fam`, `act`, `decay`, `lev`, `dims`, `grad` (the gradient at
`wts`), `port` (the kept model, "crimlab model" kind `"dnnfit"`, for
[`lrmdl()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
and
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)),
and with `newx`, `pred`.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns the
forecasts at `newx`; [`print()`](https://rdrr.io/r/base/print.html)
returns the object invisibly.

## Model and estimator

With \\a^{(0)} = x\\, hidden layers \\a^{(l)} = \sigma(W_l^\top \[1,
a^{(l-1)}\])\\ for \\l = 1, \dots, L\\ (\\\sigma\\ the logistic function
or \\\max(0, u)\\), and the output \\\eta = W\_{L+1}^\top \[1,
a^{(L)}\]\\: the forecast is \\\eta\\ (`"gaussian"`), \\1/(1 +
e^{-\eta})\\ (`"binomial"`), or the softmax of the \\K\\ outputs
(`"multinom"`). The weights \\\theta\\ minimise \$\$E(\theta) = \sum_i
w_i \ell(y_i, \hat f(x_i)) + \lambda \lVert\theta\rVert^2\$\$ with
\\\ell\\ the squared error, the binary or the multinomial cross-entropy,
and the decay on every weight, biases included (as
[`nnet::nnet()`](https://rdrr.io/pkg/nnet/man/nnet.html)). The gradient
is computed by back-propagation (Rumelhart, Hinton and Williams 1986)
and the minimum searched by the BFGS of `optim(method = "BFGS")` (vmmin,
in the compiled core, shared with
[`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md))
from the starting weights; `conv` is `FALSE` when it stops at `maxit`.

## Assumptions and what is not done

The objective has many local minima: the result depends on `wts`
(`seed`); fit several seeds and compare. No dropout, no stochastic
gradient or minibatches, no early stopping, no convolutional or
recurrent layers: a small dense network for tabular risk data. With one
hidden layer and logistic activation the model is that of
[`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md);
the weights are laid out by layers here.

## References

Rumelhart, D. E., Hinton, G. E. and Williams, R. J. (1986). Learning
representations by back-propagating errors. *Nature*, 323(6088),
533-536. [doi:10.1038/323533a0](https://doi.org/10.1038/323533a0)

Ripley, B. D. (1996). *Pattern Recognition and Neural Networks*.
Cambridge University Press, Cambridge.
[doi:10.1017/CBO9780511812651](https://doi.org/10.1017/CBO9780511812651)

James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An
Introduction to Statistical Learning with Applications in R*, 2nd ed.
Springer, New York, ch. 10.
[doi:10.1007/978-1-0716-1418-1](https://doi.org/10.1007/978-1-0716-1418-1)

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 8, pp. 311-323.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

## See also

[`mlpfit()`](https://rootcoder007.github.io/crimlab/reference/mlpfit.md).

## Examples

``` r
set.seed(1)
x <- scale(cbind(a = runif(200), b = runif(200)))
y <- sin(3 * x[, 1]) + x[, 2]^2 + rnorm(200, sd = 0.1)
f <- dnnfit(x, y, size = c(6, 4), decay = 0.01, maxit = 200)
#> Warning: dnnfit: no convergence in 200 iterations
f
#> Neural network, hidden layers of 6, 4 units (logistic), gaussian, decay 0.01: objective 5.909 after 200 gradients (no convergence)
```
