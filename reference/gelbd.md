# Gelbach decomposition of a group coefficient

How much of the change in a group coefficient between a regression
without and with a set of covariates each block of covariates accounts
for (Gelbach 2016): the race coefficient of a detention or sentencing
regression "before and after controls", split exactly among prior
record, charge, neighbourhood and any other blocks, in a way that does
not depend on the order in which the blocks enter.

## Usage

``` r
gelbd(
  y,
  grp,
  x,
  keep = NULL,
  blocks = NULL,
  base = NULL,
  w = NULL,
  clus = NULL,
  level = 0.95,
  nboot = 0,
  seed = NULL,
  narm = FALSE
)
```

## Arguments

- y:

  The outcomes: numbers, one per case.

- grp:

  The group of each case: labels (text, numbers or a factor), or a list
  of such vectors (their intersections).

- x:

  The covariates whose contribution is split: a numeric vector, a matrix
  or a data frame (factor and text columns become indicators of every
  level but the first), one row per case.

- keep:

  `NULL`, or covariates in both fits: in the forms of `x`.

- blocks:

  `NULL` (each column of `x` its own block), or a named list of
  character vectors of column names of `x`, every column in exactly one
  block.

- base:

  The base group: `NULL` for the first, its label, or its position.

- w:

  `NULL` (every weight 1), or weights of the least squares fits: numbers
  from 0.

- clus:

  `NULL`, or cluster labels for the cluster-robust variance and the
  cluster bootstrap.

- level:

  The confidence level of the intervals, between 0 and 1. Default
  `0.95`.

- nboot:

  0 for the delta-method standard errors, or the number of bootstrap
  replicates. Default `0`.

- seed:

  `NULL` to use R's generator as it stands, or one whole number for the
  bootstrap (the caller's stream is restored).

- narm:

  `TRUE` to drop cases with a missing value in any input. Default
  `FALSE`.

## Value

An object of class `gelbd`, a list: `gap`, one row per non-base group:
`group`, `base` and `basese` (the base fit's coefficient and se), `full`
and `fullse`, `diff` (base minus full) with `se`, `lo`, `hi`, `p`;
`parts`, one row per group and block: `group`, `block`, `delta`, `se`,
`lo`, `hi`, `p`, `share`; `aux`, the matrix \\\hat\Gamma\\ (groups by
columns of `x`); `coef`, \\\hat\gamma\\; `n`, `ndrop`, `base` (its
label), `vce` (`"hc1"`, `"cluster"` or `"boot"`), `nboot` and `nfail`.

## Setting and notation

Cases \\i = 1, \dots, n\\ with outcome \\y_i\\, group \\g_i\\ among
\\K\\ groups (the levels of `grp`), weights \\w_i \ge 0\\ (`w`, 1 by
default). \\D\\ is the \\n \times (K - 1)\\ matrix of indicators of the
groups other than the base group `base`; \\X_1\\ holds the constant and
the columns of `keep` (always included); \\X_2\\ (\\n \times p\\) the
columns of `x`, a factor or text column expanded into indicators of
every level but its first, each column in one block \\k = 1, \dots, B\\
(`blocks`; by default each input column is its own block). \\Z = \[D,
X_1\]\\ and \\X = \[Z, X_2\]\\. All fits are weighted least squares with
weights \\w_i\\; the regressors are fixed, the outcomes random.

## Estimator

The base and full fits \$\$y = D\beta^{b} + X_1 a + e^{b}, \qquad y =
D\beta^{f} + X_1 c + X_2\gamma + e\$\$ and the auxiliary fits of each
column of \\X_2\\ on \\Z\\, \\X\_{2j} = D\Gamma\_{\cdot j} + X_1 h_j +
u_j\\, give the omitted-variable identity, exact in every sample:
\$\$\hat\beta^{b} - \hat\beta^{f} = \hat\Gamma\hat\gamma =
\sum\_{k=1}^{B} \hat\delta_k, \qquad \hat\delta_k = \sum\_{j \in k}
\hat\Gamma\_{\cdot j}\\\hat\gamma_j .\$\$ It holds because the full-fit
residual is orthogonal (in the weighted inner product) to every column
of \\X\\. \\\hat\delta_k\\ (one value per non-base group) is the part of
the change in the group coefficients that block \\k\\ accounts for;
`share` is \\\hat\delta_k / (\hat\beta^b - \hat\beta^f)\\. Adding the
blocks one after another instead gives parts that depend on the order;
this split does not.

## Variance

With \\A = (X'WX)^{-1}\\ and \\A_Z = (Z'WZ)^{-1}\\, the influence rows
of the full fit are \\\psi_i = A x_i w_i e_i\\ and those of the
auxiliary coefficients \\\psi^{\Gamma_j}\_i = \[A_Z z_i
w_i\]\_D\\u\_{ij}\\. By the delta method on the bilinear form,
\$\$\psi^{\delta_k}\_i = \sum\_{j \in k} \big(\psi^{\Gamma_j}\_i
\hat\gamma_j + \hat\Gamma\_{\cdot j}\\\psi^{\gamma_j}\_i\big), \qquad
\widehat{\mathrm{Var}}(\hat\delta_k) = c \sum_i
\big(\psi^{\delta_k}\_i\big)^2,\$\$ which takes the covariance of
\\\hat\Gamma\\ and \\\hat\gamma\\ (estimated on the same cases) into
account and leaves out the product of two influence terms (of smaller
order). The change `diff` takes the sum over blocks of these rows (it
equals the difference of the base and full rows of the group
coefficient), the base and full coefficients their own rows. \\c = n /
(n - q)\\ (HC1, \\q\\ the coefficients of the full fit); with clusters
`clus`, the rows are first summed within each of the \\G\\ clusters and
\\c = G/(G-1) \cdot (n-1)/(n-q)\\, the factor Stata's `vce(cluster)`
uses. Intervals are \\\hat\theta \pm
z\_{(1+\mathrm{level})/2}\\\mathrm{se}\\; `p` is the two-sided normal
p-value of \\\hat\theta / \mathrm{se}\\ for the hypothesis that the part
is 0 (asymptotic). With `nboot` \\\> 0\\ the standard errors are those
of `nboot` pairs bootstrap replicates (cases, or whole clusters, drawn
with replacement) and the intervals their percentile intervals; `p` then
uses the bootstrap standard error.

## Algorithm

Each fit is a QR decomposition (tolerance \\10^{-9}\\) of \\W^{1/2}X\\:
\\O(n q^2)\\. A column that is a linear combination of the others is
refused by name. A bootstrap replicate in which that happens (a group
drawn empty, say) is dropped and counted in `nfail`.

## Assumptions and what is not done

The identity is algebra and holds whatever the truth; the parts are
interpretable as the contribution of each block to the omitted-variable
bias of \\\beta^b\\ only when the full model is the one of interest. A
part is not a causal effect of the block, and a group coefficient that
survives the controls is not by itself discrimination (included-variable
bias: a control can carry earlier unequal treatment). The outcome model
is linear: a 0/1 outcome is fitted as a linear probability model,
because the identity fails for logit and probit (their coefficients are
not collapsible). The variance formula is derived here by the delta
method on the joint influence functions; that it reproduces each detail
of Gelbach's (2016) section 3 was not checked against the article.

## Edge cases

Missing or non-finite values in any input: refused unless `narm = TRUE`,
which drops those cases (`ndrop`). A column whose group means are equal
(given `keep`) has \\\hat\Gamma = 0\\ and adds nothing to its block's
part; a column constant within every group is a combination of the group
indicators and is refused as collinear. Groups are sorted as
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md)
sorts them (a factor's levels, otherwise sorted values); a list of label
vectors gives their intersections.

## Relation to other functions

[`oaxbd()`](https://rootcoder007.github.io/crimlab/reference/oaxbd.md)
decomposes a gap in mean outcome between two groups by group means of
the covariates; `gelbd()` decomposes the change in a conditional group
coefficient. With one block the part equals the change in the
coefficient, as [`lm()`](https://rdrr.io/r/stats/lm.html) with and
without the block gives it.

## References

Gelbach, J. B. (2016). When do covariates matter? And which ones, and
how much? *Journal of Labor Economics*, 34(2), 509-543.
[doi:10.1086/683668](https://doi.org/10.1086/683668)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## See also

[`oaxbd()`](https://rootcoder007.github.io/crimlab/reference/oaxbd.md)
for the Oaxaca-Blinder split of a gap in means,
[`medpth()`](https://rootcoder007.github.io/crimlab/reference/medpth.md)
for direct and indirect effects.

## Examples

``` r
set.seed(1)
n <- 400
g <- rep(c("a", "b"), each = n / 2)
pri <- rpois(n, ifelse(g == "b", 2, 1))
chg <- rnorm(n, ifelse(g == "b", 0.5, 0))
det <- 0.2 + 0.1 * pri + 0.2 * chg + 0.05 * (g == "b") + rnorm(n, 0, 0.3)
r <- gelbd(det, g, data.frame(pri, chg))
r$gap
#>   group      base    basese      full     fullse     diff         se        lo
#> 1     b 0.2540272 0.0395898 0.1021222 0.03526655 0.151905 0.02631108 0.1003362
#>          hi            p
#> 1 0.2034738 7.767656e-09
r$parts
#>   group block      delta         se         lo         hi            p
#> 1     b   pri 0.06787262 0.01475984 0.03894385 0.09680138 4.256169e-06
#> 2     b   chg 0.08403239 0.02250869 0.03991616 0.12814862 1.889647e-04
#>       share
#> 1 0.4468096
#> 2 0.5531904
```
