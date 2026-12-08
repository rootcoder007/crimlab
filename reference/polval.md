# Value of a treatment policy

Estimates the mean outcome a treatment policy would give, and the
difference between the values of two policies: by sample means in a
randomised trial, or by doubly robust (augmented inverse-probability
weighted, AIPW) scores from the outcome regressions and the propensity
(Athey and Wager 2021). A policy gives each row a probability of
treatment (0 or 1 for a rule, a share for a lottery); with a score
matrix of more than two columns it gives each row one of several
actions.

## Usage

``` r
polval(
  y = NULL,
  d = NULL,
  pol,
  pol2 = NULL,
  m1 = NULL,
  m0 = NULL,
  ps = NULL,
  score = NULL,
  cost = 0,
  level = 0.95
)

# S3 method for class 'polval'
print(x, ...)
```

## Arguments

- y:

  The outcome: one finite number per row. Not needed with `score`.

- d:

  The treatment received: 0 or 1 per row. Not needed with `score`.

- pol:

  The policy: the probability of treatment of each row (0 or 1 or `TRUE`
  and `FALSE` for a rule), one number for every row, or a matrix of
  action probabilities with one column per action; with a `score` of
  more than two columns a vector is the action of each row, from 1.

- pol2:

  `NULL`, or a second policy, as `pol`: the difference `pol` minus
  `pol2` is then reported.

- m1:

  `NULL` (only with `score`), or the predicted outcome of each row if
  treated.

- m0:

  `NULL` (only with `score`), or the predicted outcome of each row if
  untreated.

- ps:

  `NULL` (only with `score`), or the probability of treatment of each
  row (one number for a trial), above 0 and below 1.

- score:

  `NULL`, or the matrix of doubly robust scores, one row per observation
  and one column per action (untreated then treated for two), or the
  result of
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  with `arm = TRUE` (its `score`); `y`, `d` and the nuisances are then
  not used.

- cost:

  The cost of treatment in units of the outcome: one number or one per
  row; with more than two actions one per action or a matrix as `score`.
  Default 0.

- level:

  The level of the intervals: above 0, below 1. Default 0.95.

- x:

  A result of `polval()`.

- ...:

  Not used here.

## Value

An object of class `polval`, a list: `est`, a data frame with a row per
estimate (`term`: `"value"`, and with `pol2` `"value2"` and `"diff"`)
and columns `est`, `se`, `lo`, `hi`, and `z` and `p` (the difference
only, `NA` elsewhere); `mthd`, `"means"` or `"scores"`; `n`, the rows;
`level`; `cells` (sample means only), a data frame of the cells with
`share`, `n1`, `n0`, `mean1`, `mean0`, `pol` and `pol2`.

## Details

It does not learn a policy
([`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md)
does) and does not fit the outcome regressions or the propensity: pass
them as `m1`, `m0` and `ps`, predicted for each row by learners fitted
without that row's fold (the `pred` of
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)),
or pass the scores. A policy chosen on the rows it is evaluated on has
an optimistic value: evaluate on held-out rows.

## Setting, notation and estimand

Row \\i = 1, \dots, n\\ has covariates \\X_i\\, a treatment \\D_i \in
\\0, 1\\\\, potential outcomes \\Y_i(0), Y_i(1)\\ and the outcome \\Y_i
= Y_i(D_i)\\ (no interference between rows and one version of each
treatment: SUTVA). A policy is \\\pi_i \in \[0, 1\]\\, the probability
that row \\i\\ is treated, fixed given \\X_i\\. Its value net of the
cost \\c_i\\ of treating row \\i\\ is \$\$V(\pi) = E\[\pi_i \\Y_i(1) -
c_i\\ + (1 - \pi_i) Y_i(0)\].\$\$ With \\A\\ actions, potential outcomes
\\Y_i(a)\\ and a policy matrix \\\pi\_{ia}\\ with rows summing to 1,
\\V(\pi) = E\[\sum_a \pi\_{ia} \\Y_i(a) - c\_{ia}\\\]\\.

## Sample means in a trial

Used when `m1`, `m0`, `ps` and `score` are all `NULL`. The rows are
grouped into cells \\g\\ of equal \\(\pi_i, \pi'\_i)\\ (the second
policy when given), cell \\g\\ holding the share \\P_g = n_g / n\\ of
the rows, \\n\_{dg}\\ rows of arm \\d\\ with mean \\\bar Y\_{dg}\\ and
variance \\s^2\_{dg}\\ (divisor \\n\_{dg} - 1\\): \$\$\hat V(\pi) =
\sum_g P_g \\\pi_g \bar Y\_{1g} + (1 - \pi_g) \bar Y\_{0g}\\ - n^{-1}
\sum_i \pi_i c_i,\$\$ \$\$\widehat{se}^2 = \sum_g P_g^2 \left\\\pi_g^2
\frac{s^2\_{1g}}{n\_{1g}} + (1 - \pi_g)^2 \frac{s^2\_{0g}}{n\_{0g}}
\right\\,\$\$ \$\$\begin{aligned} \hat V(\pi) - \hat V(\pi') &= \sum_g
P_g (\pi_g - \pi'\_g) (\bar Y\_{1g} - \bar Y\_{0g}) - n^{-1} \sum_i
(\pi_i - \pi'\_i) c_i, \\ \widehat{se}^2 &= \sum_g P_g^2 (\pi_g -
\pi'\_g)^2 \left( \frac{s^2\_{1g}}{n\_{1g}} +
\frac{s^2\_{0g}}{n\_{0g}}\right). \end{aligned}\$\$ A term with weight 0
is left out, so a rule needs treated rows only where it treats. The
shares \\P_g\\ and the costs are taken as fixed: the standard errors are
conditional on the covariates. For a 0/1 rule this is the estimator of
the tutorial of the Golub Capital Social Impact Lab (2023, ch. 5). It is
unbiased when the treatment was assigned at random with one probability
for every row; with a probability that varies with \\X_i\\, or
observational data, use the scores.

## Doubly robust scores

With \\\hat m_d(x)\\ estimating \\E\[Y_i \mid X_i = x, D_i = d\]\\ and
\\\hat e(x)\\ estimating \\P(D_i = 1 \mid X_i = x)\\,
\$\$\begin{aligned} \Gamma\_{i1} &= \hat m_1(X_i) + \frac{D_i \\Y_i -
\hat m_1(X_i)\\}{ \hat e(X_i)}, \\ \Gamma\_{i0} &= \hat m_0(X_i) +
\frac{(1 - D_i) \\Y_i - \hat m_0(X_i)\\}{1 - \hat e(X_i)},
\end{aligned}\$\$ or the columns of `score` (one per action). With \\v_i
= \sum_a \pi\_{ia} (\Gamma\_{ia} - c\_{ia})\\, \$\$\begin{aligned} \hat
V(\pi) &= \frac{1}{n} \sum_i v_i, \\ \widehat{se} &= \left\\\frac{1}{n
(n - 1)} \sum_i (v_i - \hat V)^2\right\\^{1/2}, \end{aligned}\$\$ and
the difference of two policies is the same with \\v_i - v'\_i\\. The
estimate is consistent and asymptotically normal when the treatment is
unconfounded given \\X_i\\ (\\\\Y_i(0), Y_i(1)\\\\ independent of
\\D_i\\ given \\X_i\\), the propensity is bounded away from 0 and 1
(overlap), the nuisances are cross-fitted and the product of their
errors is of smaller order than \\n^{-1/2}\\, and the policy was not
chosen on these rows (Athey and Wager 2021). The propensities are used
as given: none is trimmed.

## Assumptions

SUTVA throughout; the sample-mean estimator assumes randomisation with
one probability of treatment for every row; the score estimator assumes
unconfoundedness, overlap, cross-fitted nuisances whose errors multiply
to \\o_p(n^{-1/2})\\, and a policy fixed before these rows were seen.
When the policy was learned on the same rows the value is biased upward
and the interval too narrow.

## Intervals and test

Each interval is \\\hat V \pm z\_{1 - (1 - level)/2}\\ \widehat{se}\\.
For the difference, `z` is the estimate over its standard error and `p`
the two-sided normal p-value of the hypothesis of equal values; both are
asymptotic.

## References

Athey, S. and Wager, S. (2021). Policy learning with observational data.
*Econometrica*, 89(1), 133-161.
[doi:10.3982/ECTA15732](https://doi.org/10.3982/ECTA15732)

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## See also

[`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md)
to learn a policy,
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md) for
the nuisances,
[`ratetc()`](https://rootcoder007.github.io/crimlab/reference/ratetc.md)
and
[`cstcrv()`](https://rootcoder007.github.io/crimlab/reference/cstcrv.md)
for rules that rank.

## Examples

``` r
set.seed(1)
n <- 400
x <- runif(n)
d <- rbinom(n, 1, 0.5)
y <- (x - 0.5) * d + rnorm(n, sd = 0.2)
polval(y, d, pol = x > 0.5, pol2 = 0.5)
#> polval: value of a policy by sample means, 400 rows
#>    term      est      se       lo       hi     z         p
#>   value  0.10473 0.01680  0.07180 0.137666    NA        NA
#>  value2 -0.01575 0.01177 -0.03881 0.007313    NA        NA
#>    diff  0.12048 0.01177  0.09742 0.143544 10.24 1.328e-24
polval(y, d, pol = x > 0.5, m1 = x - 0.5, m0 = 0, ps = 0.5)
#> polval: value of a policy by doubly robust scores, 400 rows
#>   term    est      se      lo     hi
#>  value 0.1028 0.01671 0.07005 0.1355
```
