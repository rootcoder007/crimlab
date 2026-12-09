# Nested logit for an unordered outcome (crash severity)

Full-information maximum likelihood fit of the nested logit model with
unit covariates and category-specific coefficients: the categories (the
severity levels of a crash, say) are grouped into nests whose members
share unobserved factors, which relaxes, between nests, the independence
of irrelevant alternatives of the multinomial logit
([`mnlogt()`](https://rootcoder007.github.io/crimlab/reference/mnlogt.md))
(Lord, Qin and Geedipally 2021, section 4.4.2). Reported are the
coefficients, each nest's parameter with its test against 1 and the
check \\0 \< \lambda \le 1\\, the likelihood-ratio test against the
multinomial logit, and the fitted probabilities.

## Usage

``` r
nstlgt(
  y,
  x = NULL,
  nest,
  ref = NULL,
  common = FALSE,
  level = 0.95,
  maxit = 1000
)
```

## Arguments

- y:

  The outcome: a factor, or text or numbers taken as categories
  (sorted), no missing values, 3 categories or more.

- x:

  `NULL` (intercepts only) or the unit covariates: a numeric vector,
  matrix or data frame, one row per unit; an intercept is added.

- nest:

  The nests: a list of category labels (names are the nest names), e.g.
  `list(noinj = c("PDO", "C"), inj = c("B", "A", "K"))`.

- ref:

  The reference category: a label or a position; the first level by
  default.

- common:

  `TRUE` for one \\\lambda\\ shared by all nests of two or more
  categories.

- level:

  The level of the intervals. Default `0.95`.

- maxit:

  The most BFGS steps of each fit: a whole number from 1. Default 1000.

## Value

A list of class `nstlgt`: `coef` (`cat`, `term`, `est`, `se`, `z`, `p`,
`lo`, `hi`), `lambda` (`nest`, `est`, `se`, `lo`, `hi`, `t`, `p`,
`rum`), `lr`, `df`, `plr`, `llmnl`, `loglik`, `aic`, `npar`, `prob` (an
n by J matrix of \\P\_{ij}\\, columns the categories), `nests` (the nest
of each category), `cov`, `n`, `conv`, `iter`, `level`.

## Notation and model

Units \\i = 1, \dots, n\\, outcome \\y_i\\ among categories \\1, \dots,
J\\ (the levels of `y`; the reference `ref` has \\\beta\_{ref} = 0\\),
covariates \\x_i\\ with an intercept, \\V\_{ij} = x_i^\top\beta_j\\,
nests \\B_1, \dots, B_M\\ partitioning the categories (`nest`; a
category named in no nest is a nest of its own, with \\\lambda = 1\\,
where \\\lambda\\ is not identified), nest parameters \\\lambda_m \>
0\\. With \\S\_{im} = \sum\_{l \in B_m} e^{V\_{il}/\lambda_m}\\ and the
inclusive value (logsum) \\I\_{im} = \log S\_{im}\\, \$\$P\_{ij} =
P_i(B_m)\\P_i(j \mid B_m),\quad P_i(j \mid B_m) =
\frac{e^{V\_{ij}/\lambda_m}}{S\_{im}},\quad P_i(B_m) =
\frac{e^{\lambda_m I\_{im}}}{\sum\_{h=1}^M e^{\lambda_h I\_{ih}}},\\ j
\in B_m.\$\$ This is Lord et al. (2021, eq. 4.8a-4.8c) with the
lower-level coefficients written as \\\beta\_{j \mid m} =
\beta_j/\lambda_m\\ and the nest terms absorbed in the \\\beta_j\\ (the
same model and likelihood; it is the form `mlogit::mlogit(nests =)`
fits, which Lord et al. use in their exercise 4.2). All \\\lambda_m =
1\\ is the multinomial logit; \\\lambda_m \< 1\\ means correlated
unobserved factors within nest \\m\\. Consistency with utility
maximisation needs \\0 \< \lambda_m \le 1\\ (Lord et al. 2021, section
4.4.2, after McFadden 1981): the estimate is not constrained, and
`lambda$rum` is `FALSE` for an estimate above 1. With `common = TRUE`
one \\\lambda\\ is shared by every nest of two or more categories.

## Estimator and variance

\\\vartheta = (\beta_j\\ (j \ne ref), \log\lambda_m)\\ maximises \\\ell
= \sum_i\log P\_{iy_i}\\ (full information; the sequential estimator
understates the standard errors, Lord et al. 2021). For \\y_i = k \in
B_m\\ and \\j \in B_l\\, with \\\bar V\_{ih} = \sum\_{l \in B_h} P_i(l
\mid B_h)V\_{il}\\, \$\$\frac{\partial\log P\_{ik}}{\partial V\_{ij}} =
\frac{1(j = k)}{\lambda_m} + 1(l = m)\frac{\lambda_m -
1}{\lambda_m}P_i(j \mid B_m) - P\_{ij},\$\$ \$\$\frac{\partial\log
P\_{ik}}{\partial\lambda_h} = 1(h = m)\Big\[I\_{im} - \frac{V\_{ik} +
(\lambda_m - 1)\bar V\_{im}}{ \lambda_m^2}\Big\] -
P_i(B_h)\Big(I\_{ih} - \frac{\bar V\_{ih}}{ \lambda_h}\Big)\$\$ (derived
from the formulas above), and \\\partial/\partial\log \lambda =
\lambda\\\partial/\partial\lambda\\. The covariance is the inverse of a
central-difference Hessian of this score (steps \\10^{-5}\max(1,
\|\vartheta_j\|)\\); \\\mathrm{se}(\hat\lambda) =
\hat\lambda\\\mathrm{se}(\log\hat\lambda)\\; Wald intervals (for
\\\lambda\\ on the log scale). `lambda$t` \\= (\hat\lambda -
1)/\mathrm{se}(\hat\lambda)\\ and `lambda$p` \\= \Phi(t)\\, the
one-sided test of \\\lambda = 1\\ against \\\lambda \< 1\\ (Lord et al.
2021, section 4.4.2). `lr` \\= 2(\ell\_{NL} - \ell\_{MNL})\\ with the
multinomial logit fitted by the same code (every \\\lambda = 1\\),
referred to \\\chi^2\\ on `df` = the number of \\\lambda\\s.

## Algorithm

The quasi-Newton minimiser of the C++ core (BFGS on the inverse Hessian
with a backtracking line search; R and the command line run the same
compiled fit, so they agree to rounding), until the largest score
element is below \\10^{-8}(1 + \|\ell\|)\\ or `maxit` steps: the
multinomial logit from \\\beta = 0\\, then the nested model from its
estimate and \\\lambda = 1\\. Inclusive values and \\\log\sum_h
e^{\lambda_h I\_{ih}}\\ as log-sum-exp. `conv` is `FALSE` when the steps
ran out; `iter` counts the steps of the second fit (of the first when
there is no free \\\lambda\\).

## Assumptions

Independent units; the nesting structure fixed in advance (it is not
searched); the independence of irrelevant alternatives still holds
within each nest. A nest of all categories does not identify its
\\\lambda\\ and is refused; with only one-category nests the fit is the
multinomial logit (`lr` is then `NA`). A \\\lambda\\ running to 0 or a
category with no units makes the information singular: refused.

Errors: `y` with missing values, fewer than 3 categories or a category
with no units; `nest` not a list of category labels, each named at most
once; `ref` not a category; `x` not finite numeric columns, one row per
unit; `level` outside (0, 1); an information matrix that is not positive
definite at the fit.

## References

Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
Section 4.4.2, eq. 4.8a-4.8c, pp. 111-114.

McFadden, D. (1981). Econometric models of probabilistic choice. In
Manski, C. and McFadden, D. (eds.), *Structural Analysis of Discrete
Data with Econometric Applications*. MIT Press, Cambridge, MA, pp.
198-272.

Train, K. E. (2003). *Discrete Choice Methods with Simulation*.
Cambridge University Press, Cambridge. ISBN 0-521-81696-3. Section 4.2
(nested logit), pp. 81-90.

## See also

[`mnlogt()`](https://rootcoder007.github.io/crimlab/reference/mnlogt.md),
[`mxlgt()`](https://rootcoder007.github.io/crimlab/reference/mxlgt.md).

## Examples

``` r
set.seed(1)
x <- runif(500)
y <- sample(c("PDO", "C", "B", "AK"), 500, TRUE)
r <- nstlgt(y, x, nest = list(minor = c("PDO", "C")), ref = "PDO")
r$lambda
#>    nest      est       se          lo       hi         t         p   rum
#> 1 minor 43.82465 219.0845 0.002434798 788812.7 0.1954709 0.5774878 FALSE
```
