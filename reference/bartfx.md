# Bayesian additive regression trees

Fits a sum-of-trees model by Bayesian backfitting MCMC (Chipman, George
and McCulloch 2010) for a numeric outcome or, through a probit link, two
classes (`fam = "multinom"`: two or more classes, through \\K - 1\\
binary fits), and returns posterior means, standard deviations and
intervals of the regression function (or of the probability of the
second class) at the rows of `x` and `newx`. Berk (2019, sec. 5.7) finds
no advantage of BART over forests for risk forecasts; it is here for
comparison.

## Usage

``` r
# S3 method for class 'bartfx'
predict(object, newx, draws = FALSE, ...)

bartfx(
  x,
  y,
  fam = c("gaussian", "binomial", "multinom"),
  w = NULL,
  ntree = 200,
  ndpost = 1000,
  nskip = 100,
  base = 0.95,
  power = 2,
  k = 2,
  nu = 3,
  q = 0.9,
  sigest = NULL,
  numcut = 100,
  level = 0.95,
  newx = NULL,
  seed = 1,
  keep = FALSE,
  moves = c("bd", "all")
)

# S3 method for class 'bartfx'
print(x, digits = 4L, ...)
```

## Arguments

- object:

  A `bartfx` object fitted with `keep = TRUE`.

- newx:

  `NULL` (the default) for no forecasts, or rows to forecast: a matrix
  with the columns of `x`, for `bartfx()`.

- draws:

  For [`predict()`](https://rdrr.io/r/stats/predict.html): `TRUE` for
  the kept draws at `newx` (a matrix, one row per draw; for several
  classes a list of them by class), `FALSE` for their summaries. Default
  `FALSE`.

- ...:

  Not used here.

- x:

  The predictors: a numeric matrix (or a data frame of numeric columns),
  at least two rows, no missing values, for `bartfx()`.

- y:

  The outcome: numbers (`"gaussian"`), two classes (`"binomial"`: a
  factor, its second level the class 1; or values, sorted) or two or
  more classes (`"multinom"`, levels in the order of a factor's levels,
  else sorted).

- fam:

  `"gaussian"` or `"binomial"`. Default `"gaussian"`.

- w:

  `NULL` for 1, or one weight per row, none negative.

- ntree:

  The trees \\m\\. Default `200`.

- ndpost, nskip:

  The iterations kept and dropped first. Defaults `ndpost = 1000`,
  `nskip = 100`.

- base, power:

  The split probability \\base (1 + d)^{-power}\\: `base` strictly
  between 0 and 1, `power` at least 0. Defaults `base = 0.95`,
  `power = 2`.

- k:

  The prior scale of the leaf values: one positive number. Default `2`.

- nu, q:

  The prior of \\\sigma^2\\: degrees of freedom and the quantile at
  `sigest` (numeric outcome only). Defaults `nu = 3`, `q = 0.9`.

- sigest:

  \\\hat\sigma\\: `NULL` (the default) for the standard deviation of
  `y`, or one positive number (numeric outcome only; ignored for
  classes).

- numcut:

  The most cut points of a column. Default `100`.

- level:

  The probability of the intervals. Default `0.95`.

- seed:

  The seed of the chain: one whole number from 0 to 4294967295. Default
  `1`.

- keep:

  `TRUE` to keep the data and settings, for
  [`predict()`](https://rdrr.io/r/stats/predict.html). Default `FALSE`.

- moves:

  `"bd"` (birth and death proposals only) or `"all"`: also change
  (probability 0.4) and swap (0.1) proposals, birth or death otherwise
  (Chipman, George and McCulloch 1998). Default `"bd"`.

- digits:

  The significant digits printed. Default `4`.

## Value

An object of class `bartfx`, a list: `fit` and (with `newx`) `pred`,
data frames (`est`, `sd`, `lo`, `hi`) for the rows of `x` and `newx`;
`dtr`, `dte`, the kept draws (one row per draw); `sigma`, the draws of
\\\sigma\\ (numeric outcome); `acc`, the share of accepted proposals;
`off`, \\c\\; `fam`, `lev`, `ntree`, `ndpost`, `level`, `moves`;
`varcount`, the splits on each column in each kept draw, and `vip`, the
variable inclusion proportions (each column's share of the splits,
averaged over the draws; Bleich, Kapelner, George and Jensen 2014); with
`keep = TRUE`, `keep`, the data and settings. With `fam = "multinom"`:
`fit`, `pred`, `dtr` and `dte` are lists by class (of the class
probabilities); `prob`, the posterior mean probabilities of the rows of
`x`; `class`, the class of the largest; `off` and `acc` of the \\K - 1\\
binary fits (`acc` their mean); with `keep = TRUE`, `sub`, those fits.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns the
summaries (a data frame, or a list by class) or the draws at `newx`.
[`print()`](https://rdrr.io/r/base/print.html) returns the object
invisibly.

## Several classes

With `fam = "multinom"` and classes \\1, \dots, K\\ (in the order of
`y`'s levels) the model is the continuation-ratio probit model \\P(y = k
\mid y \ge k, x) = \Phi(f_k(x))\\, \\k \< K\\, with independent BART
priors on \\f_1, \dots, f\_{K-1}\\. Its likelihood is the product of
\\K - 1\\ binary likelihoods, the \\k\\-th over the rows with \\y \ge
k\\, so the posterior is that of \\K - 1\\ independent binary BART fits
(as `BART::mbart()` does), run with seeds `seed`, `seed + 1`, .... Draw
\\d\\ of the class probabilities is \$\$p_k = q_k \prod\_{j \< k} (1 -
q_j), \quad p_K = \prod\_{j \< K} (1 - q_j)\$\$ with \\q_j\\ draw \\d\\
of \\\Phi(f_j(x))\\; the summaries are those of these draws, and `class`
the class of largest posterior mean probability. The order of the
classes matters (it is part of the model); a different order is a
different prior.

## Setting, notation, model and prior

Rows \\i = 1, \dots, n\\ have predictors \\x_i\\, an outcome \\y_i\\ and
a weight \\w_i \> 0\\. Numeric outcome: \\y_i = f(x_i) + \epsilon_i\\,
\\\epsilon_i \sim N(0, \sigma^2 / w_i)\\; classes: \\P(y_i = 1) =
\Phi(f(x_i))\\, through latent \\z_i \sim N(f(x_i), 1 / w_i)\\ with
\\y_i = 1\\z_i \> 0\\\\ (Albert and Chib 1993). Here \\f(x) = c +
\sum\_{t=1}^m g(x; T_t, M_t)\\, \\m\\ = `ntree` trees \\T_t\\ with leaf
values \\M_t\\. Numeric outcomes are first mapped to \\\[-1/2, 1/2\]\\
by \\y^\* = (y - y\_{min}) / (y\_{max} - y\_{min}) - 1/2\\ and \\c =
0\\; for classes \\c = \Phi^{-1}(\bar y)\\, \\\bar y\\ the weighted
share of class 1. Prior: a node at depth \\d\\ splits with probability
\\base (1 + d)^{-power}\\ when some cut is open to it (else none); the
column is uniform among those with an open cut and the cut uniform among
its open cuts (a cut is open when it lies inside the range the ancestors
leave); leaf values \\\mu \sim N(0, \tau^2)\\ with \\\tau = 0.5 / (k
\sqrt m)\\ (numeric, scaled) or \\3 / (k \sqrt m)\\ (classes);
\\\sigma^2 \sim \nu \lambda / \chi^2\_\nu\\ with \\\lambda\\ such that
\\P(\sigma \< \hat\sigma) = q\\, \\\hat\sigma\\ = `sigest` (default: the
standard deviation of \\y\\). The cuts of a column are the midpoints of
its distinct values when there are at most `numcut` + 1 of them, else
`numcut` points evenly spaced over its range; rows with \\x \le\\ cut go
left.

## Algorithm

Each iteration visits the trees in turn: with \\r_i\\ the residual of
\\y^\*\_i\\ (or \\z_i - c\\) on the other trees, a birth (probability 1
for a tree of one leaf, else 1/2, when some leaf can split) or a death
at a node whose children are both leaves is proposed and accepted by
Metropolis-Hastings with the leaf values integrated out: a leaf with \\W
= \sum w_i\\ and \\S = \sum w_i r_i\\ contributes \$\$\frac12 \log
\frac{\sigma^2}{\sigma^2 + \tau^2 W} + \frac{\tau^2 S^2}{2 \sigma^2
(\sigma^2 + \tau^2 W)}\$\$ to the log likelihood (a birth whose child
would hold no row is rejected); then every leaf value is drawn from
\\N(\frac{S / \sigma^2}{W / \sigma^2 + 1 / \tau^2}, \frac{1}{W /
\sigma^2 + 1 / \tau^2})\\. Then \\\sigma^2\\ is drawn from its inverse
gamma full conditional, shape \\(\nu + n) / 2\\, rate \\(\nu \lambda +
\sum w_i (y^\*\_i - f_i)^2) / 2\\ (numeric), or the \\z_i\\ from their
truncated normal full conditionals (classes; by rejection, Robert 1995).
The first `nskip` iterations are dropped and the next `ndpost` kept;
draws come from the package's generator, so the same `seed` gives the
same chain everywhere. Work: of order \\n\\ m\\ per iteration times the
depth of the trees; memory for the kept draws, `ndpost` by \\n\\ and by
the rows of `newx`.

## Summaries, assumptions and what is not done

`est`, `sd`, `lo` and `hi` are the mean, standard deviation and the
equal-tailed quantiles (type 7) at `level` of the kept draws of \\f(x)\\
(numeric, original scale) or \\\Phi(f(x))\\ (classes). They are Monte
Carlo estimates of posterior quantities: run longer chains, or several
seeds, to judge their error; no convergence diagnostic is computed. The
intervals are credible intervals under the prior above; with few trees,
or `power` small, the prior matters. Prediction at new rows after the
fit: with `keep = TRUE` the data and settings are kept, and
[`predict()`](https://rdrr.io/r/stats/predict.html) runs the same chain
again (same seed) with the new rows; the chain does not depend on `newx`
(cut points come from `x`, and forecasting draws nothing), so the draws
at the new rows are exactly those that stored trees would give, at the
cost of a second run. Tested: with one tree that cannot split the chain
reproduces the exact posterior mean of the conjugate model (numeric and
probit); with no information in the data the trees follow the prior.
With `moves = "all"` a change proposal draws an internal node uniformly
and a new rule from the columns and cuts open to it; a swap exchanges
the rules of an internal node and an internal child; each is accepted by
Metropolis-Hastings with the integrated likelihood of the leaves and the
prior of the rules below the node (a rule out of its range, or an empty
leaf, rejects), so the chain keeps the same posterior and mixes better
among the split variables. Not done: no stored trees
([`predict()`](https://rdrr.io/r/stats/predict.html) reruns the chain),
no variable selection prior, no missing values, numeric columns only.
The defaults are those of Chipman et al. (2010) except `sigest`, whose
default in 'BART' and 'dbarts' is the residual standard deviation of a
linear regression; the results have not been compared with those
packages.

## References

Chipman, H. A., George, E. I. and McCulloch, R. E. (1998). Bayesian CART
model search. *Journal of the American Statistical Association*,
93(443), 935-948.
[doi:10.1080/01621459.1998.10473750](https://doi.org/10.1080/01621459.1998.10473750)

Bleich, J., Kapelner, A., George, E. I. and Jensen, S. T. (2014).
Variable selection for BART: an application to gene regulation. *The
Annals of Applied Statistics*, 8(3), 1750-1781.
[doi:10.1214/14-AOAS755](https://doi.org/10.1214/14-AOAS755)

Chipman, H. A., George, E. I. and McCulloch, R. E. (2010). BART:
Bayesian additive regression trees. *The Annals of Applied Statistics*,
4(1), 266-298.
[doi:10.1214/09-AOAS285](https://doi.org/10.1214/09-AOAS285)

Albert, J. H. and Chib, S. (1993). Bayesian analysis of binary and
polychotomous response data. *Journal of the American Statistical
Association*, 88(422), 669-679.
[doi:10.1080/01621459.1993.10476321](https://doi.org/10.1080/01621459.1993.10476321)

Robert, C. P. (1995). Simulation of truncated normal variables.
*Statistics and Computing*, 5(2), 121-125.
[doi:10.1007/BF00143942](https://doi.org/10.1007/BF00143942)

Berk, R. (2019). *Machine Learning Risk Assessments in Criminal Justice
Settings*. Springer, Cham.
[doi:10.1007/978-3-030-02272-3](https://doi.org/10.1007/978-3-030-02272-3)

## See also

[`sgbst()`](https://rootcoder007.github.io/crimlab/reference/sgbst.md),
[`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md).

## Examples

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
