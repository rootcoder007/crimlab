# Perceptron of one hidden layer

Fits a feed-forward neural network with one hidden layer of logistic
units (Ripley 1996), for a numeric outcome (linear output, squared
error) or two classes (logistic output, entropy), with weight decay and
case weights, by the BFGS method of R's
[`optim()`](https://rdrr.io/r/stats/optim.html), optionally finished by
Newton steps. Berk (2019, sec. 5.7) finds no advantage of such networks
over forests for risk forecasts; they are here for comparison.
[`predict()`](https://rdrr.io/r/stats/predict.html) forecasts new rows.

## Usage

``` r
mlpfit(
  x,
  y,
  size = 2,
  fam = c("gaussian", "binomial"),
  decay = 0,
  w = NULL,
  wts = NULL,
  rang = 0.7,
  maxit = 100,
  abstol = 1e-04,
  reltol = 1e-08,
  newx = NULL,
  seed = 1,
  finish = c("bfgs", "newton")
)

# S3 method for class 'mlpfit'
predict(object, newx, type = c("response", "class"), ...)

# S3 method for class 'mlpfit'
print(x, digits = 4L, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix (or a data frame of numeric columns),
  no missing values.

- y:

  The outcome: numbers for `"gaussian"`; two classes for `"binomial"` (a
  factor, its second level the class 1; or values, sorted).

- size:

  The hidden units \\h\\: one whole number from 1 to 1000. Default `2`.

- fam:

  `"gaussian"` or `"binomial"`. Default `"gaussian"`.

- decay:

  The decay \\\lambda \ge 0\\. Default `0`.

- w:

  `NULL` for 1, or one weight per row, none negative.

- wts:

  `NULL` (the default) for uniform starting weights drawn with `rang`
  and `seed`, or the \\h(p + 2) + 1\\ starting weights.

- rang:

  The half-width of the uniform starting weights. Default `0.7`.

- maxit:

  The most iterations of BFGS: one whole number (0: none). Default
  `100`.

- abstol, reltol:

  The stopping tolerances, as in
  [`optim()`](https://rdrr.io/r/stats/optim.html). Defaults
  `abstol = 1e-04`, `reltol = 1e-08`.

- newx:

  The rows to forecast in `pred`: `NULL` for the rows of `x`, or a
  matrix with the columns of `x`.

- seed:

  The seed of the starting weights: one whole number from 0
  to 4294967295. Default `1`.

- finish:

  `"bfgs"` (the default): the weights where BFGS stops, as 'nnet' gives
  them; or `"newton"`: Newton steps after BFGS to the minimum, the same
  on every platform to rounding (see The finish).

- object:

  An `mlpfit` object.

- type:

  For [`predict()`](https://rdrr.io/r/stats/predict.html): `"response"`
  (\\\hat f\\) or `"class"` (two classes: the second when \\\hat f \>
  1/2\\).

- ...:

  Not used here.

- digits:

  The significant digits printed. Default `4`.

## Value

An object of class `mlpfit`, a list: `fit`, \\\hat f(x_i)\\; `pred`,
\\\hat f\\ at `newx`; `wts`, the weights; `value`, \\E(\hat\theta)\\;
`iter` (of BFGS); `conv`; `finish`, the finish of the weights returned
(`"bfgs"` when the Newton finish was asked and not applied); `notes`,
why it was not (`character(0)` otherwise); `size`, `fam`, `decay`, `lev`
(the two classes or `NULL`), `xi` and `mdl`, the network in the portable
form of
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md)
(which forecasts from it here and outside R).
[`predict()`](https://rdrr.io/r/stats/predict.html) returns the
forecasts at `newx`; [`print()`](https://rdrr.io/r/base/print.html)
returns the object invisibly.

## Notation and model

Rows \\i = 1, \dots, n\\ have predictors \\x_i \in R^p\\, an outcome
\\y_i\\ (0/1 for two classes: 1 the second class) and a weight \\w_i \ge
0\\. With \\h\\ hidden units (`size`) and \\\sigma(a) = 1 / (1 +
e^{-a})\\, \$\$z_u(x) = \sigma\Big(b_u + \sum\_{j=1}^p a\_{uj} x_j\Big),
\qquad \eta(x) = c_0 + \sum\_{u=1}^h c_u z_u(x),\$\$ and the output is
\\\hat f(x) = \eta(x)\\ (`"gaussian"`) or \\\sigma(\eta(x))\\
(`"binomial"`, an estimate of \\P(y = 1 \mid x)\\). The weights
\\\theta\\, \\h(p + 2) + 1\\ of them, are stored as 'nnet' stores them:
\\b_1, a\_{11}, \dots, a\_{1p}, b_2, \dots, a\_{hp}, c_0, c_1, \dots,
c_h\\.

## Estimator and algorithm

\\\hat\theta\\ is a local minimum, reached from the starting weights, of
\$\$\begin{aligned} E(\theta) &= \sum_i w_i \\y_i - \hat f(x_i)\\^2 +
\lambda \lVert \theta \rVert^2 \quad \text{or} \\ E(\theta) &= -\sum_i
w_i \\y_i \log \hat f(x_i) + (1 - y_i) \log(1 - \hat f(x_i))\\ + \lambda
\lVert \theta \rVert^2, \end{aligned}\$\$ \\\lambda\\ the `decay` (every
weight, biases included). The gradient is computed exactly by
back-propagation and \\E\\ minimised by the variable-metric method of
`optim(method = "BFGS")` (Nash 1990, the `vmmin` routine, ported line by
line): line searches by step halving to a fifth with acceptance at
\\10^{-4}\\ of the predicted decrease, the inverse Hessian reset to the
identity when an update fails. It stops when \\E \le\\ `abstol`, when
the change of \\E\\ is at most `reltol` \\(\|E\| + \\`reltol`\\)\\, or
after `maxit` iterations (`conv = FALSE`, with a warning). The starting
weights are `wts`, or uniform on \\\[-rang, rang\]\\ from the package's
generator seeded by `seed`.

## The finish

BFGS stops where \\E\\ stops falling by `reltol`, not at the minimum:
the weights it returns are those of its path, and the path turns on the
last digits of \\\exp\\ and \\\log\\, which differ between C libraries
(FreeBSD's moved a fitted value of the test case by \\1.5 \times
10^{-4}\\ relative). `finish = "bfgs"` (the default) returns them as
they are, which reproduces 'nnet'. `finish = "newton"` then takes Newton
steps to the stationary point \\\nabla E(\theta) = 0\\ nearest the BFGS
weights:

1.  at \\\theta\\, the gradient \\g = \nabla E(\theta)\\ by
    back-propagation and the Hessian \\H\\ from central differences of
    it, \\H\_{\cdot j} = \\g(\theta + \delta_j e_j) - g(\theta -
    \delta_j e_j)\\ / (2 \delta_j)\\, \\\delta_j = \epsilon^{1/3}
    \max(\|\theta_j\|, 1)\\, \\\epsilon\\ the machine epsilon, made
    symmetric;

2.  the Cholesky factor of \\H\\; if there is none (\\H\\ not positive
    definite: \\E\\ has no minimum there), the BFGS weights are kept;

3.  the step \\d = -H^{-1} g\\, taken unless \\E(\theta + d) \>
    E(\theta)(1 + 8\epsilon)\\;

4.  stop when no weight moved by more than \\4\epsilon \|\theta_j\|\\,
    when the step is at least half as long (largest \\\|d_j\|\\) as the
    one before (what is left is rounding), or after 50 steps.

The result is kept when its \\E\\ is at most that of BFGS or, where BFGS
stopped within rounding of the minimum, equal to it within \\8\epsilon
\|E\|\\ with a smaller largest \\\|g_j\|\\; otherwise, or when BFGS did
not converge, or above 2000 weights, the BFGS weights are returned with
the reason in `notes`. Since the end point solves \\\nabla E = 0\\ and
does not depend on the path, the weights agree across platforms to
rounding (to \\10^{-13}\\ relative, fitted values to \\10^{-12}\\, over
the builds measured for the tests) and differ from those of 'nnet' by
what BFGS left (\\3 \times 10^{-4}\\ in the weights of the test case).
Each step costs \\2 h(p + 2) + 3\\ gradients.

## Assumptions and what is not done

\\E\\ has many local minima: different starts give different networks,
and the result is the minimum reached, not the global one; try several
seeds and compare `value`. The columns are not scaled: put them on
comparable scales first. No standard errors (the weights are not
identified: hidden units can be permuted), no softmax for more than two
classes, no skip-layer connections, no multiple layers.

## Relation to nnet

`nnet::nnet(x, y, size, Wts = wts, decay, linout = TRUE)` (or
`entropy = TRUE` for 0/1 `y`), `weights = w`, `maxit`, `abstol`,
`reltol` gives the same weights and objective to about \\10^{-11}\\
(tested): the same objective, gradient and minimiser. The default starts
differ ('nnet' draws them with R's generator and `rang = 0.7`).

## References

Ripley, B. D. (1996). *Pattern Recognition and Neural Networks*.
Cambridge University Press, Cambridge.
[doi:10.1017/cbo9780511812651](https://doi.org/10.1017/cbo9780511812651)

Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics
with S*, 4th ed. Springer, New York.
[doi:10.1007/978-0-387-21706-2](https://doi.org/10.1007/978-0-387-21706-2)

Nash, J. C. (1990). *Compact Numerical Methods for Computers*, 2nd ed.
Adam Hilger, Bristol.

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer, Cham.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

## See also

[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md),
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md),
[`svmfit()`](https://rootcoder007.github.io/crimlab/reference/svmfit.md).

## Examples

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
