# Logistic regression with a random intercept per group

A 0/1 outcome of decisions nested in decision makers or places (searches
in officers, detention in courts, prison in judges, force in police
services) regressed on covariates with a normal random intercept for
each group, by maximum likelihood with adaptive Gauss-Hermite
quadrature. Reported are the coefficients as odds ratios within a group,
the standard deviation of the intercepts with the intraclass correlation
and the median odds ratio, the likelihood-ratio test of no group
differences, the empirical-Bayes effect of each group (with a
caterpillar [`plot()`](https://rdrr.io/r/graphics/plot.default.html)),
and population-averaged probabilities at given profiles.
[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
is the same model for counts;
[`jdgdsp()`](https://rootcoder007.github.io/crimlab/reference/jdgdsp.md)
describes the spread between decision makers without covariates.

## Usage

``` r
mlvlgt(y, x, grp, w = NULL, nq = 12, at = NULL, level = 0.95)

# S3 method for class 'mlvlgt'
print(x, ...)

# S3 method for class 'mlvlgt'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- y:

  The outcomes: 0 or 1, one per row.

- x:

  The covariates: a data frame (numbers and logicals as they are,
  factors and text as indicators of each level but the first) or a
  numeric matrix, one row per outcome; an intercept is added.

- grp:

  The group of each row: labels, at least two groups, one of them with
  two rows or more.

- w:

  `NULL` or a case weight from 0 for each row.

- nq:

  The number of quadrature nodes, 1 (Laplace) to 100. Default 12.

- at:

  `NULL`, or a data frame of covariate profiles, one per row, with a
  column for every covariate, for predicted probabilities.

- level:

  The confidence level of each interval. Default 0.95.

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html); passed to
  the plot by [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- main:

  The title, or `NULL` for the default.

- col, pal:

  The colour, or a palette of the package to take it from.

## Value

An object of class `mlvlgt`, a list: `coef`, a data frame (`term`,
`est`, `se`, `z`, `p`, `or`, `lo`, `hi`, the last two the interval of
`or`); `sigma` (`est`, `se`, `lo`, `hi`); `icc` and `mor` (`est`, `lo`,
`hi`); `lr`, the test of `sigma = 0` (`stat`, `df`, `p`); `re`, one row
per group (`grp`, `n`, `mode`, `mean`, `sd`, `lo`, `hi`); `fit`
(`loglik`, `ll0` the log-likelihood without random intercepts, `aic` \\=
-2\tilde\ell + 2(p + 1)\\, `bic` \\= -2\tilde\ell + (p + 1)\log W\\,
`iter`, `conv`, 1 when converged); `stab` (`nq`, twice the nodes;
`loglik`; `dll`; `dmax`); `prob`, `NULL` or one row per profile (`prof`,
`cond`, `p`, `se`, `lo`, `hi`); `vcov` of the coefficients and
`log(sigma)`; `n`, `ngrp`, `nq`, `level`, `notes`.

## Details

It does not fit random slopes, more than two levels, or crossed groups,
and gives no robust (sandwich) covariance.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns,
invisibly, the rows drawn: the groups in order of their posterior mean,
with `label`, `est`, `lo` and `hi`.

## Setting and notation

Groups \\j = 1, \dots, J\\ with rows \\i = 1, \dots, n_j\\, \\n = \sum_j
n_j\\; outcome \\y\_{ij} \in \\0, 1\\\\, the row \\x\_{ij} \in
\mathbb{R}^p\\ of the design (a 1, then the covariates; a factor
contributes an indicator of each level but the first), a fixed case
weight \\w\_{ij} \ge 0\\ (1 without `w`), \\W = \sum w\_{ij}\\. With
\\F(t) = 1 / (1 + e^{-t})\\, \$\$\begin{aligned} P(y\_{ij} = 1 \mid u_j)
&= F(x\_{ij}^\top\beta + u_j), \\ & u_j \sim N(0, \sigma^2) \\
\mathrm{independent}, \end{aligned}\$\$ the \\y\_{ij}\\ independent
given \\u_j\\. The parameters are \\\theta = (\beta, \tau)\\ with \\\tau
= \log \sigma\\: the scale on which the fit and `vcov` work. `sigma` is
the standard deviation \\\sigma\\ (as 'lme4' prints it); Stata's
`melogit` reports the variance \\\sigma^2\\. \\\exp(\beta_k)\\ (`or`) is
an odds ratio within a group (at \\u_j\\ fixed), larger in absolute
value than the population-averaged one.

## Estimator

With \\v = u / \sigma\\, the likelihood of group \\j\\ is
\$\$\begin{aligned} L_j(\theta) &= \int\_{-\infty}^{\infty}
\exp\\h_j(v)\\\\ dv, \\ h_j(v) &= \sum\_{i} w\_{ij} \big\[y\_{ij}
\eta\_{ij} - \log(1 + e^{\eta\_{ij}})\big\] - \frac{v^2}{2} -
\frac{1}{2}\log(2\pi), \end{aligned}\$\$ \\\eta\_{ij} =
x\_{ij}^\top\beta + \sigma v\\. It is approximated by adaptive
Gauss-Hermite quadrature (Pinheiro and Bates 1995) with the `nq` nodes
\\z_k\\ and weights \\\omega_k\\ of the rule for \\\int e^{-z^2} f(z)\\
dz\\, centred and scaled at the mode of \\h_j\\: \$\$\begin{aligned}
\tilde L_j &= \sqrt{2}\\ \hat s_j \sum\_{k = 1}^{nq} \omega_k\\
e^{z_k^2} \exp\\h_j(\hat v_j + \sqrt{2}\\ \hat s_j z_k)\\, \\ \hat v_j
&= \arg\max_v h_j(v), \\ \hat s_j &= \\-h_j''(\hat v_j)\\^{-1/2},
\end{aligned}\$\$ where \\h_j'(v) = \sigma \sum_i w\_{ij}(y\_{ij} -
\pi\_{ij}) - v\\ and \\h_j''(v) = -\sigma^2 \sum_i w\_{ij} \pi\_{ij}(1 -
\pi\_{ij}) - 1\\, \\\pi\_{ij} = F(\eta\_{ij})\\. `nq = 1` (\\z_1 = 0\\,
\\\omega_1 = \sqrt\pi\\) is the Laplace approximation \\\tilde L_j =
\sqrt{2\pi}\\ \hat s_j \exp\\h_j(\hat v_j)\\\\ that
[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
uses (Breslow and Clayton 1993). \\\hat\theta\\ maximises
\\\tilde\ell(\theta) = \sum_j \log \tilde L_j\\, reported as `loglik`;
it is a full log-likelihood, comparable with that of the logistic
regression (`ll0`).

## Variance and intervals

\\\hat V = \\-\nabla^2 \tilde\ell(\hat\theta)\\^{-1}\\, the inverse
observed information of \\(\beta, \tau)\\ (`vcov`). For the
coefficients, `z` \\= \hat\beta / se\\, `p` \\= 2\Phi(-\|z\|)\\, and the
interval of `or` is \\\exp(\hat\beta \pm z\_{(1 + c)/2}\\ se)\\ at
`level` \\c\\. For the spread, the interval is formed on the log scale
and transformed: with \\se\_\tau\\ the standard error of \\\hat\tau\\,
\$\$\begin{aligned} & \sigma: \\ \hat\sigma \exp(\pm z\\ se\_\tau), \\
se(\hat\sigma) &= \hat\sigma\\ se\_\tau, \end{aligned}\$\$ and the two
measures below, increasing in \\\sigma\\, take their interval from its
ends. The intraclass correlation on the latent scale (the share of the
variance of the latent propensity \\x^\top\beta + u + \varepsilon\\,
\\\varepsilon\\ standard logistic with variance \\\pi^2 / 3\\, that lies
between groups) and the median odds ratio of Larsen and Merlo (2005) are
\$\$\begin{aligned} \rho &= \frac{\sigma^2}{\sigma^2 + \pi^2 / 3}, \\
MOR &= \exp\\\sqrt{2\sigma^2}\\ \Phi^{-1}(0.75)\\: \end{aligned}\$\$ the
MOR is the median, over pairs of groups drawn at random, of the odds
ratio between the same person in the group of higher and of lower
propensity (the difference of two intercepts is \\N(0, 2\sigma^2)\\; the
median of its absolute value is \\\sqrt{2\sigma^2}\\ \Phi^{-1}(0.75)\\).

## Test of no group differences

`lr` tests \\H_0: \sigma = 0\\ against \\\sigma \> 0\\ with \\LR =
2\\\tilde\ell(\hat\theta) - \ell_0\\\\, \\\ell_0\\ the maximised
log-likelihood of the logistic regression without random intercepts. As
0 is on the boundary of the parameter space, the asymptotic null
distribution is the mixture \\\frac{1}{2}\chi^2_0 +
\frac{1}{2}\chi^2_1\\ (Self and Liang 1987), so \$\$\begin{aligned} p &=
\frac{1}{2} P(\chi^2_1 \> LR) \\ \\ (LR \> 0), \\ p &= 1 \\ \\ (LR = 0).
\end{aligned}\$\$

## Group effects and predicted probabilities

`re` holds, for each group, summaries of the posterior of \\u_j = \sigma
v\\ given its data at \\\hat\theta\\, whose density in \\v\\ is
\\\exp\\h_j(v)\\ / L_j\\: the mode \\\hat\sigma \hat v_j\\ (the
conditional mode 'lme4' reports), and the mean and standard deviation by
the same quadrature, \$\$\begin{aligned} E(v \mid y_j) &\approx \sum_k
q\_{jk} v\_{jk}, \\ Var(v \mid y_j) &\approx \sum_k q\_{jk} v\_{jk}^2 -
\Big(\sum_k q\_{jk} v\_{jk}\Big)^2, \\ q\_{jk} &\propto \omega_k
e^{z_k^2} \exp\\h_j( v\_{jk})\\, \end{aligned}\$\$ \\v\_{jk} = \hat
v_j + \sqrt{2}\\ \hat s_j z_k\\, \\\sum_k q\_{jk} = 1\\, times
\\\hat\sigma\\ (for `nq = 1`: the mode and \\\hat\sigma \hat s_j\\),
with the interval mean \\\pm z\\ sd. They take \\\hat\theta\\ as known
(no allowance for its error) and are shrunk towards 0, the more so the
smaller the group.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws them in
order with their intervals.

With `at`, `prob` gives for each profile \\x\\ the probability in the
median group, `cond` \\= F(x^\top\hat\beta)\\, and the
population-averaged probability \$\$p(x) = \int F(x^\top\hat\beta +
\hat\sigma v)\\ \phi(v)\\ dv,\$\$ by the trapezoid rule on the 2001
points \\v = -9, -8.991, \dots, 9\\ (the integrand is analytic, so the
rule converges geometrically: exact to rounding for \\\sigma\\ below
50). Its standard error is by the delta method, \\\sqrt{g^\top \hat V
g}\\, with \$\$\begin{aligned} \frac{\partial p}{\partial \beta} &= x
\int F'(\cdot)\\ \phi(v)\\ dv, \\ \frac{\partial p}{\partial \tau} &=
\sigma \int v\\ F'(\cdot)\\ \phi(v)\\ dv, \\ F' &= F(1 - F),
\end{aligned}\$\$ and the interval \\p \pm z\\ se\\ cut at 0 and 1. `p`
is nearer 1/2 than `cond`.

## Algorithm

The nodes \\z_k\\ are the eigenvalues of the symmetric tridiagonal
Jacobi matrix with off-diagonal \\\sqrt{k / 2}\\ (Golub and Welsch
1969), made symmetric, and \\\omega_k e^{z_k^2} = 1 / \sum\_{m =
0}^{nq - 1} \psi_m(z_k)^2\\ from the orthonormal Hermite functions
\\\psi_m\\ by their three-term recurrence, which keeps the small weights
accurate. Each \\\hat v_j\\ is found by Newton's method from 0 (\\h_j\\
is strictly concave; steps capped at 2, to \\10^{-13}\\). \\\tilde\ell\\
is maximised by Newton's method on \\(\beta, \tau)\\ from the logistic
regression without random intercepts and \\\tau = 0\\ (\\\sigma = 1\\),
with the exact gradient of \\\tilde\ell\\ (the derivative of the formula
above, including \\\partial \hat v_j / \partial\theta = -h\_{j, v\theta}
/ h_j''\\ and \\\partial \hat s_j / \partial\theta = \frac{1}{2} \hat
s_j^3\\ d h_j''(\hat v_j) / d\theta\\) and its Hessian by central
differences of that gradient (steps \\10^{-5}(1 + \|\theta_k\|)\\); the
diagonal of the system is inflated when it is not positive definite, and
a step is halved (at most 30 times) while it lowers \\\tilde\ell\\. It
stops, converged, when no parameter moves by more than \\10^{-9}(1 +
\|\theta_k\|)\\, or after 200 steps (`conv` 0, with a note). The Hessian
for \\\hat V\\ is by Richardson extrapolation of the differences at
steps \\10^{-3}\\ and \\5 \times 10^{-4}\\ times \\(1 + \|\theta_k\|)\\.
One evaluation costs \\O(nq \cdot n p)\\.

`stab` reports the stability of the quadrature: the model is fitted
again with \\2\\ nq\\ nodes from \\\hat\theta\\; `dll` is the change of
the log-likelihood and `dmax` the largest change of an estimate
(\\\beta\\ and \\\tau\\) in units of its standard error. A note is added
when `dmax` exceeds 0.01: raise `nq`. Large groups and large \\\sigma\\
need more nodes; Laplace is biased towards 0 for small groups.

## Assumptions

The random intercepts are normal, independent between groups and
independent of the covariates (a covariate correlated with the group
effects biases its coefficient: add its group mean, or use group
indicators); the outcomes are independent within a group given its
intercept; the logit is linear in \\x\\; the weights are frequencies of
rows. Inference is asymptotic in the number of groups \\J\\: with few
groups \\\hat\sigma\\ is biased downwards and its interval, though
formed on the log scale, is rough.

## Edge cases

Missing values are refused. Rows of weight 0 are left out. Groups of one
row and groups whose outcomes are all 0 or all 1 are used as they are
(their effects are finite and shrunk towards 0), but one group must have
two rows and there must be two groups. When the steps take \\\sigma\\
below 0.001 the maximum is taken to be at \\\sigma = 0\\: the logistic
regression is reported, with `sigma` 0 and no interval, `lr` 0 with `p`
1, group effects 0, and a note. A covariate that separates the outcome
in the logistic regression is refused by name, as is a column of the
design that is constant or a combination of the others. Groups are
reported in the sorted order of their labels (text, and the labels of a
factor, in the order of their bytes, as `sort(method = "radix")`); the
levels of a text covariate are in that order too, the first its
reference.

## Other software

`lme4::glmer(y ~ x + (1 | grp), family = binomial, nAGQ = nq)` maximises
the same approximation (estimates, log-likelihood and conditional modes
agree to its optimiser's tolerance). Stata's `melogit, intpoints(nq)`
centres and scales the nodes at the posterior mean and variance instead
of the mode and curvature (its default), so it agrees closely but not
exactly, and reports \\\sigma^2\\; `estat icc` is \\\rho\\.

Errors: `y` not 0 and 1, or all 0 or all 1; `x` not a data frame or
numeric matrix of as many rows, or with a column that is constant or a
combination of the others (named); `grp` with a missing label, fewer
than two groups, or no group of two rows; weights negative or all 0;
`nq` not a whole number from 1 to 100; a covariate that separates the
outcome (named); `at` without a column for a covariate; `level` outside
(0, 1).

## References

Pinheiro, J. C. and Bates, D. M. (1995). Approximations to the
log-likelihood function in the nonlinear mixed-effects model. *Journal
of Computational and Graphical Statistics*, 4(1), 12-35.
[doi:10.1080/10618600.1995.10474663](https://doi.org/10.1080/10618600.1995.10474663)
(Adaptive Gauss-Hermite quadrature.)

Breslow, N. E. and Clayton, D. G. (1993). Approximate inference in
generalized linear mixed models. *Journal of the American Statistical
Association*, 88(421), 9-25.
[doi:10.1080/01621459.1993.10594284](https://doi.org/10.1080/01621459.1993.10594284)

Golub, G. H. and Welsch, J. H. (1969). Calculation of Gauss quadrature
rules. *Mathematics of Computation*, 23(106), 221-230.
[doi:10.1090/S0025-5718-69-99647-1](https://doi.org/10.1090/S0025-5718-69-99647-1)

Larsen, K. and Merlo, J. (2005). Appropriate assessment of neighborhood
effects on individual health: integrating random and fixed effects in
multilevel logistic regression. *American Journal of Epidemiology*,
161(1), 81-88.
[doi:10.1093/aje/kwi017](https://doi.org/10.1093/aje/kwi017) (The median
odds ratio.)

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*, 82(398),
605-610.
[doi:10.1080/01621459.1987.10478472](https://doi.org/10.1080/01621459.1987.10478472)
(The boundary test.)

## See also

[`cntmix()`](https://rootcoder007.github.io/crimlab/reference/cntmix.md)
for counts,
[`jdgdsp()`](https://rootcoder007.github.io/crimlab/reference/jdgdsp.md)
for the spread between decision makers,
[`mnlogt()`](https://rootcoder007.github.io/crimlab/reference/mnlogt.md)
for more than two outcomes.

## Examples

``` r
set.seed(6)
g <- rep(1:20, each = 25)
d <- data.frame(night = rbinom(500, 1, 0.4))
y <- rbinom(500, 1, plogis(-0.5 + 0.8 * d$night + rnorm(20, 0, 0.7)[g]))
r <- mlvlgt(y, d, g, nq = 7, at = data.frame(night = 0:1))
r
#> mlvlgt: logistic regression with a random intercept per group
#> 500 rows in 20 groups; 7 quadrature nodes; log-likelihood -309.0216
#>         term     est     se      z        p     or     lo    hi
#>  (Intercept) -0.4710 0.2737 -1.721 0.085274 0.6244 0.3652 1.068
#>        night  0.6525 0.2089  3.123 0.001792 1.9203 1.2750 2.892
#> sigma 1.062 (0.7113 to 1.587); intraclass correlation 0.2555; median odds ratio 2.755
#> against sigma = 0: LR 61.29, p 2.47e-15 (half chi-square on 1 df)
r$prob
#>   prof      cond         p         se        lo        hi
#> 1    1 0.3843799 0.4055226 0.05373742 0.3001992 0.5108460
#> 2    2 0.5452506 0.5367369 0.05797580 0.4231064 0.6503674
head(r$re)
#>   grp  n        mode        mean        sd          lo         hi
#> 1   1 25 -0.27028247 -0.28137438 0.3897839 -1.04533685  0.4825881
#> 2   2 25 -1.69514074 -1.76483950 0.5211460 -2.78626679 -0.7434122
#> 3   3 25  0.35357349  0.35929335 0.3857309 -0.39672530  1.1153120
#> 4   4 25 -0.69637152 -0.73074243 0.4277102 -1.56903906  0.1075542
#> 5   5 25  0.69303024  0.70743191 0.3933466 -0.06351318  1.4783770
#> 6   6 25  0.06167219  0.05386192 0.3858413 -0.70237321  0.8100971
plot(r)

try(mlvlgt(y, d, rep(1, 500)))
#> Error : mlvlgt: `grp` needs two groups or more, one with two rows or more.
```
