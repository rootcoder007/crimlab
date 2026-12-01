# Multinomial logit

An outcome with unordered categories (the result of a stop: warning,
citation, arrest; the release decision; the disposition; the type of
sentence) regressed on covariates by the baseline-category logit, fitted
by maximum likelihood: each category but the reference has its own
intercept and slopes, the log odds of that category against the
reference.
[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
and
[`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md)
need an ordered outcome; here the order of the categories does not
matter, and changing the reference only re-expresses the same fit.
Reported are the coefficients with relative-risk ratios,
likelihood-ratio and Wald tests of each covariate, average marginal
effects on each category's probability and predicted probabilities at
given profiles.

## Usage

``` r
mnlogt(
  data,
  y,
  x,
  ref = NULL,
  clus = NULL,
  w = NULL,
  at = NULL,
  level = 0.95,
  maxit = 100
)

# S3 method for class 'mnlogt'
print(x, ...)
```

## Arguments

- data:

  A data frame, one row per decision.

- y:

  The name of the outcome column: a factor, text, or numbers; each
  distinct value is a category.

- x:

  The names of the covariate columns: numbers or logicals (one column
  each), or factors and text (an indicator of each level but the first).

- ref:

  `NULL` for the first category (the first level of a factor, else the
  smallest value), or the category the others are compared with.

- clus:

  `NULL`, or the name of the column of clusters (officers, judges,
  courts) for the cluster-robust covariance.

- w:

  `NULL`, or the name of the column of case weights, from 0.

- at:

  `NULL`, or a data frame of covariate profiles, one per row, with a
  column for every covariate in `x`, for predicted probabilities.

- level:

  The confidence level of each interval. Default 0.95.

- maxit:

  The most Newton steps. Default `100`.

- ...:

  Not used here.

## Value

An object of class `mnlogt`, a list: `coef`, one row per category but
the reference and term (`out`, `term`, `est`, `se`, `z`, `p`, `rrr`, and
`lo`, `hi`, the interval of `rrr`); `test`, one row per covariate
(`term`, `lr`, `df`, `p`, `wald`, `pw`); `lr`, the test of the model
(`stat`, `df`, `p`); `fit` (`loglik`, `null`, `r2`, `aic`, `bic`,
`iter`, `conv`, 1 when converged); `ame`, one row per column of the
design and category (`term`, `lev`, `est`, `se`, `z`, `p`, `lo`, `hi`);
`prob`, `NULL` or one row per profile of `at` and category (`prof`,
`lev`, `p`, `se`, `lo`, `hi`); `vcov`, named `out:term`; `lev`, the
categories, the reference first; `ref`; `n`, the rows used; `ncl`, the
clusters (`NA` without `clus`); `level`; `notes`.

## Details

It does not fit covariates that vary by category (the conditional
logit), does not test the independence of irrelevant alternatives, and
does not penalise the likelihood: under separation it reports that there
is no finite estimate.

## Setting and notation

Rows \\i = 1, \dots, n\\ with outcome \\y_i \in \\1, \dots, K\\\\
(category 1 the reference `ref`), the row \\x_i \in \mathbb{R}^p\\ of
the design (a 1, then the covariates; a factor or text column
contributes an indicator of each of its levels but the first), a fixed
case weight \\w_i \ge 0\\ (1 without `w`) and, with `clus`, a cluster
\\g(i) \in \\1, \dots, G\\\\. \\W = \sum_i w_i\\. The outcomes are
random, the covariates and weights fixed. The model is \$\$\pi\_{ik} =
P(y_i = k \mid x_i) = \frac{\exp(x_i^\top\beta_k)}{ \sum\_{l = 1}^{K}
\exp(x_i^\top\beta_l)}, \qquad \beta_1 = 0,\$\$ with parameter \\\theta
= (\beta_2^\top, \dots, \beta_K^\top)^\top\\ of length \\q = (K - 1)p\\,
category by category: the order of `coef` and `vcov`. Then
\\\log(\pi\_{ik} / \pi\_{i1}) = x_i^\top\beta_k\\, and
\\\exp(\beta\_{kj})\\ (`rrr`, the relative-risk ratio) multiplies the
odds of category \\k\\ against the reference per unit of covariate
\\j\\. With another reference \\r\\ the coefficients are \\\beta_k -
\beta_r\\. A positive \\\beta\_{kj}\\ does not by itself say that
\\\pi\_{ik}\\ rises with the covariate: that depends on the other
categories' slopes, and is what `ame` reports.

## Estimator

\\\hat\theta\\ maximises the weighted log-likelihood \$\$\ell(\theta) =
\sum\_{i = 1}^{n} w_i \log \pi\_{i y_i},\$\$ which is concave. Its score
and information (minus its Hessian, which does not depend on \\y\\) are,
in blocks for categories \\k, l \ge 2\\, \$\$U_k = \sum_i w_i \\1(y_i =
k) - \pi\_{ik}\\\\ x_i, \qquad A\_{kl} = \sum_i w_i\\ \pi\_{ik}\\1(k =
l) - \pi\_{il}\\\\ x_i x_i^\top.\$\$

## Variance and intervals

Without `clus`, \\\hat V = A(\hat\theta)^{-1}\\, the inverse of the
observed (here also expected) information. With `clus`, the cluster
sandwich \$\$\hat V = \frac{G}{G - 1}\\ A^{-1} \Big(\sum\_{g = 1}^{G}
s_g s_g^\top\Big) A^{-1}, \qquad s_g = \sum\_{i:\\ g(i) = g} w_i\\
\\1(y_i = k) - \pi\_{ik}\\\_{k = 2}^{K} \otimes x_i,\$\$ at
\\\hat\theta\\, with no further correction for the number of parameters.
`se` is the square root of the diagonal; `z` \\= \hat\beta / se\\ and
`p` \\= 2\Phi(-\|z\|)\\ test \\\beta\_{kj} = 0\\ (two-sided, asymptotic
normal); the interval of `rrr` is \\\exp(\hat\beta \pm z\_{(1 + c)/2}\\
se)\\ at `level` \\c\\.

## Tests and fit statistics

For covariate \\j\\ with columns \\C_j\\ of the design (one, or a
factor's indicators) and \\d_j = (K - 1)\|C_j\|\\, `test` gives, for the
hypothesis that all its coefficients are 0, the likelihood-ratio
statistic and the Wald statistic, \$\$LR_j = 2\\\ell(\hat\theta) -
\ell(\hat\theta\_{-j})\\, \qquad W_j = \hat\theta_j^\top \hat
V\_{jj}^{-1} \hat\theta_j,\$\$ \\\hat\theta\_{-j}\\ the maximum without
the columns \\C_j\\ (a second fit) and \\\hat\theta_j\\, \\\hat
V\_{jj}\\ the coefficients of \\C_j\\ and their block of \\\hat V\\;
both are referred to \\\chi^2\_{d_j}\\ (asymptotic; `p` and `pw`). `lr`
is the test of all slopes, \\2(\ell - \ell_0)\\ on \\q - (K - 1)\\
degrees of freedom, with the log-likelihood of the model with intercepts
only in closed form, \$\$\ell_0 = \sum\_{k = 1}^{K} W_k \log(W_k / W),
\qquad W_k = \sum\_{i:\\ y_i = k} w_i.\$\$ The likelihood-ratio tests
take the rows as independent: with `clus` read the Wald columns, which
use the sandwich. In `fit`, McFadden's \\R^2 = 1 - \ell / \ell_0\\,
\\AIC = -2\ell + 2q\\ and \\BIC = -2\ell + q \log W\\ (\\W = n\\ without
weights).

## Marginal effects and predicted probabilities

`ame` is the average effect of each column \\j\\ of the design on each
\\\pi_k\\, every other covariate as observed. For a column that is not
0/1 it is the average derivative, \$\$AME\_{jk} = \frac{1}{W}\sum_i
w_i\\ \pi\_{ik}\Big(\beta\_{kj} - \sum\_{l = 1}^{K} \pi\_{il}
\beta\_{lj}\Big);\$\$ for a 0/1 column, or the indicator of a factor's
level, the average discrete change \$\$AME\_{jk} = \frac{1}{W}\sum_i
w_i\\ \\\pi_k(x_i^{(1)}) - \pi_k(x_i^{(0)})\\,\$\$ \\x_i^{(1)}\\ and
\\x_i^{(0)}\\ the row with the column at 1 and at 0 (the factor's other
indicators at 0 in both: the level against the first level). The effects
of a column sum to 0 over \\k\\. With `at`, `prob` holds \\\pi_k(x)\\ at
each profile. Standard errors are by the delta method, \\\sqrt{g^\top
\hat V g}\\, with the analytic gradient \\g\\ in \\\theta\\ built from
\$\$\frac{\partial \pi_k(x)}{\partial \beta_l} = \pi_k(x)\\1(k = l) -
\pi_l(x)\\\\ x,\$\$ the covariates held fixed (their sampling is not
accounted for). Intervals are estimate \\\pm z\\ se\\, for `prob` cut at
0 and 1; `z` and `p` of `ame` are as for the coefficients.

## Algorithm

Newton-Raphson on the full \\q \times q\\ block system, \\\theta
\leftarrow \theta + t A^{-1} U\\ (by the Cholesky factor of \\A\\), from
\\\theta = 0\\, with \\t = 1\\ halved (at most 30 times) while the step
lowers \\\ell\\. It stops, converged (`conv` 1), when no coefficient
moves by more than \\10^{-10}(1 + \|\theta_j\|)\\; at `maxit` steps,
with a warning (`conv` 0); or on separation (below). The probabilities
are computed by the log-sum-exp, so large linear predictors do not
overflow. A step costs \\O(n p^2 K^2 + q^3)\\; the tests of the
covariates add one fit each.

## Assumptions

The rows are independent given the covariates (or, with `clus`,
independent between clusters, any dependence within; the sandwich needs
many clusters), the log odds of each category against the reference are
linear in \\x\\, and the weights are frequencies (a row of weight 2
counts as two rows, in the estimates and the model covariance alike; for
sampling weights use the sandwich with `clus`). The model implies that
the odds between two categories do not depend on which other categories
exist (independence of irrelevant alternatives); this is not tested.
Tests and intervals are asymptotic. With a misspecified mean the
coefficients describe the closest model in Kullback-Leibler divergence
and only the sandwich covariance remains valid.

## Edge cases

Missing values are refused, not dropped. Rows of weight 0 are left out
(`n` counts the rows used). A category with no row is dropped with a
note; with two categories the fit is the logistic regression. The
categories are the levels of a factor in their order, else the sorted
distinct values (text in the order of its bytes, as
`sort(method = "radix")`, the same in every locale); a factor
covariate's first level is its reference, a text covariate's its first
value in that order. A column of the design that is constant or a
combination of the others is refused by name. When a covariate separates
a category from the reference (completely, or but for ties) the
likelihood has no maximum and the coefficients concerned run off: the
steps stop when, twice running, \\\ell\\ rose by no more than
\\10^{-10}(1 + \|\ell\|)\\ while a coefficient still moved by more than
\\10^{-3}(1 + \|\theta_j\|)\\ (a heuristic sign of separation, not a
proof), or when \\A\\ is no longer positive definite; `conv` is 0 and a
warning and `notes` name the coefficients still moving, whose estimates
and standard errors are not to be used.

## Other software

The estimates are those of
[`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html) (which
stops earlier by default: tighten its `reltol`) and of Stata's `mlogit`
with `baseoutcome()` set to `ref` (Stata's default base is the most
frequent category; here the first), `rrr` its `rrr` option, `clus` its
`vce(cluster)` with the same \\G / (G - 1)\\ factor, and `ame` and
`prob` what `margins, dydx(*)` and `margins, at()` report after it for
each outcome.

Errors: `data` not a data frame with rows; `y`, `x`, `clus` or `w` not
columns of it, or with missing values; fewer than two categories with
rows; `ref` not a category; a column of the design that is constant or a
combination of the others (named); weights that are negative or all 0;
fewer than two clusters; `at` without a column for a covariate or with a
level the fit has not seen; `level` outside (0, 1); `maxit` not a whole
number from 1 to 10000.

## References

McFadden, D. (1974). Conditional logit analysis of qualitative choice
behavior. In P. Zarembka (ed.), *Frontiers in Econometrics*, 105-142.
Academic Press. (The model and its likelihood.)

Agresti, A. (2013). *Categorical Data Analysis* (3rd ed.), chapter 8.
Wiley. (The baseline-category logit, its score and information.)

## See also

[`gologt()`](https://rootcoder007.github.io/crimlab/reference/gologt.md)
and
[`acatlg()`](https://rootcoder007.github.io/crimlab/reference/acatlg.md)
for ordered outcomes,
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
for two categories,
[`mlvlgt()`](https://rootcoder007.github.io/crimlab/reference/mlvlgt.md)
for decisions nested in decision makers.

## Examples

``` r
set.seed(4)
n <- 400
d <- data.frame(night = rbinom(n, 1, 0.4), age = rnorm(n))
e2 <- -0.3 + 0.8 * d$night - 0.4 * d$age
e3 <- -1 + 1.2 * d$night + 0.3 * d$age
u <- runif(n) * (1 + exp(e2) + exp(e3))
d$out <- c("warning", "citation", "arrest")[1 + (u > 1) +
                                              (u > 1 + exp(e2))]
r <- mnlogt(d, "out", c("night", "age"), ref = "warning",
            at = data.frame(night = 0:1, age = 0))
r
#> mnlogt: multinomial logit, 400 rows, 3 categories (reference warning); log-likelihood -394.028
#>       out        term     est     se       z         p    rrr     lo     hi
#>    arrest (Intercept) -0.9892 0.1926 -5.1372 2.789e-07 0.3719 0.2550 0.5424
#>    arrest       night  1.0843 0.2854  3.7996 1.449e-04 2.9575 1.6905 5.1742
#>    arrest         age  0.3476 0.1563  2.2237 2.617e-02 1.4157 1.0421 1.9233
#>  citation (Intercept) -0.1012 0.1476 -0.6857 4.929e-01 0.9037 0.6767 1.2070
#>  citation       night  0.5648 0.2505  2.2546 2.416e-02 1.7591 1.0766 2.8744
#>  citation         age -0.6313 0.1345 -4.6951 2.665e-06 0.5319 0.4087 0.6923
#> against intercepts only: LR 64.42 on 4 df, p 3.42e-13; McFadden R2 0.0756
r$ame
#>    term      lev         est         se          z            p          lo
#> 1 night  warning -0.16439287 0.04654251 -3.5321011 4.122717e-04 -0.25561452
#> 2 night   arrest  0.13202939 0.04218731  3.1295993 1.750449e-03  0.04934377
#> 3 night citation  0.03236348 0.04776530  0.6775522 4.980557e-01 -0.06125478
#> 4   age  warning  0.06064297 0.02331125  2.6014464 9.283158e-03  0.01495376
#> 5   age   arrest  0.10486647 0.02025067  5.1784190 2.237742e-07  0.06517588
#> 6   age citation -0.16550943 0.02194199 -7.5430451 4.591222e-14 -0.20851494
#>            hi
#> 1 -0.07317121
#> 2  0.21471500
#> 3  0.12598174
#> 4  0.10633217
#> 5  0.14455706
#> 6 -0.12250392
r$prob
#>   prof      lev         p         se        lo        hi
#> 1    1  warning 0.4394427 0.03310305 0.3745619 0.5043235
#> 2    1   arrest 0.1634218 0.02478487 0.1148444 0.2119993
#> 3    1 citation 0.3971355 0.03326941 0.3319286 0.4623423
#> 4    2  warning 0.2710304 0.03679215 0.1989192 0.3431417
#> 5    2   arrest 0.2980913 0.03842764 0.2227745 0.3734081
#> 6    2 citation 0.4308783 0.04195935 0.3486395 0.5131171
try(mnlogt(d, "out", "night", ref = "release"))
#> Error : mnlogt: `ref` must be one of the categories: arrest, citation, warning.
```
