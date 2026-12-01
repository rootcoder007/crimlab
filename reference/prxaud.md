# Proxy audit: how far the predictors stand in for a protected attribute

Leaving race out of a risk model does not keep it out of the predictions
when other predictors carry it (Berk and Hyatt 2015, V; Kleinberg et al.
2018, V.A.2). `prxaud()` measures (a) how well the predictors recover
the attribute, as the cross-fitted area under the ROC curve of a model
of `grp` on `x`, and (b) what dropping each predictor, or each set of
predictors, costs in out-of-fold accuracy for `y` and changes in the
gaps between the groups at a cut. It reports the trade; it does not
choose, and it does not say whether a predictor may lawfully be used.
With `nperm` it tests whether the predictors recover the attribute
better than chance: the adversarial (information flow) test of Barocas,
Hardt and Narayanan (2023, ch. 7), by the permutation test of Ojala and
Garriga (2010).

## Usage

``` r
prxaud(
  x,
  y,
  grp,
  drop = NULL,
  lrn = "forest",
  nfold = 5,
  cut = NULL,
  ntree = 500,
  seed = 1,
  nperm = 0,
  strata = NULL,
  narm = FALSE
)
```

## Arguments

- x:

  The predictors: a numeric matrix or a data frame of numbers, one row
  per case; column names are used for `drop`.

- y:

  The outcome: 0 or 1, one per case.

- grp:

  The protected attribute: labels, exactly two groups.

- drop:

  `NULL` (each column in turn), or the columns to drop: names or
  numbers, each dropped in turn, or a list of such sets.

- lrn:

  The learner: `"forest"` (the default) or `"logit"`.

- nfold:

  The folds: a whole number from 2 to `n`. Default 5.

- cut:

  `NULL` (the share of `y` equal to 1), or the cut: one number.

- ntree:

  The trees of the forest: a whole number from 1. Default 500.

- seed:

  The seed of the folds, the forest and the permutations: a whole number
  from 0. Default 1.

- nperm:

  The permutations of the test of recovery: a whole number from 0 (no
  test, the default).

- strata:

  `NULL`, or the strata within which `grp` is permuted (precinct, say):
  labels.

- narm:

  `FALSE` refuses missing values; `TRUE` drops those cases. Default
  `FALSE`.

## Value

A list of class `prxaud`: `auc`, the recovery of `grp`; `pperm`, its
permutation p-value (`NA` without `nperm`); `nperm`; `tab`, a data frame
with a row for the full model (`drop` `""`) and one per set dropped
(`drop` the names joined by `+`, `brier`, `auc`, `gflag`, `gfpr`,
`gfnr`, `dbrier`, `dauc`, `dflag`, `dfpr`, `dfnr`); `cut`, `lrn`,
`nfold`, `seed`, `n`, `ndrop`.

## Setting and notation

Cases \\i = 1, \dots, n\\ with predictors \\x_i \in \mathbb{R}^p\\, an
outcome \\y_i \in \\0, 1\\\\ and a group \\a_i \in \\0, 1\\\\ (`grp`:
the second label in sorted order is 1). The cases are cut into \\K\\
folds (`nfold`) of sizes differing by at most one; \\\hat f^{(-k)}\\ is
the learner fitted without fold \\k\\, and \\\hat p_i = \hat
f^{(-k(i))}(x_i)\\ the out-of-fold prediction. Learners: `"logit"`, the
logistic regression of
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
(with an intercept), \\\hat p = 1 / (1 + e^{-x^\top \hat\beta})\\;
`"forest"`, the regression forest of
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md) on
the 0/1 outcome with `ntree` trees and its other defaults, seed `seed`.

## Quantities

\(a\) `auc`: \\\mathrm{AUC}(\hat q, a)\\ with \\\hat q\\ the out-of-fold
prediction of \\a\\ from all of \\x\\; 0.5 is no recovery, 1 perfect.
(b) For the full model and each set \\S\\ dropped, from \\\hat p\\
fitted on the other columns: \$\$\mathrm{brier} = \frac1n \sum_i (\hat
p_i - y_i)^2, \qquad \mathrm{auc} = \frac{\sum\_{y_i = 1}
\mathrm{rk}\_i - n_1 (n_1 + 1) / 2}{n_1 n_0},\$\$ with \\\mathrm{rk}\\
the midranks of \\\hat p\\ (ties count one half), and at the cut \\t\\
(`cut`; by default the share of \\y = 1\\), with \\f_i = 1(\hat p_i \ge
t)\\, the gaps group 1 less group 0 in the flagged share, the false
positive rate \\P(f = 1 \mid y = 0)\\ and the false negative rate \\P(f
= 0 \mid y = 1)\\ (`gflag`, `gfpr`, `gfnr`; the measures of
[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md) and
[`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md));
the `d` columns are each row less the full model's.

## Test of recovery

The null hypothesis is that \\x\\ and \\a\\ are independent (within
strata, with `strata`). The statistic is the cross-fitted `auc` of (a).
With `nperm` above 0, the labels \\a\\ are permuted at random among the
cases of each stratum `nperm` times, the model of \\a\\ on \\x\\
refitted on the same folds, and \$\$p = \frac{1 + \\\\b :
\mathrm{AUC}^{(b)} \ge \mathrm{AUC}\\}{1 + \mathrm{nperm}}\$\$ (Ojala
and Garriga's test 1; ties within \\10^{-9}\\), one-sided and exact in
size as a randomisation test. Replicate \\b\\ draws `cunif(n, s_b)`,
\\s_b\\ from `cunif(nperm, seed)` as in
[`jdgbal()`](https://rootcoder007.github.io/crimlab/reference/jdgbal.md),
and gives the labels of each stratum, in row order, to its cases in
ascending order of their uniforms. Only two groups and the AUC are
handled (no multiclass accuracy). Cost: `nperm` times \\K\\ fits.

## Variance and algorithm

No standard errors: a change smaller than the fold-to-fold noise (try
another `seed`) is not a finding. The folds come from `cunif(n, seed)`:
the cases in ascending order of their uniforms are dealt to folds 1, 2,
..., K, 1, 2, ... in turn, so the command line and Python use the same
folds. Cost: \\K (2 + \\\mathrm{sets})\\ fits.

## Assumptions

Cross-fitting estimates the accuracy of the learner trained on \\(K - 1)
/ K\\ of the data. A low `auc` in (a) means these predictors, with this
learner, do not recover the attribute well; it does not mean another
learner could not.

## Edge cases

Columns that are linear combinations of others (with the intercept) are
refused for `"logit"`, naming the column; a fold whose logistic fit does
not converge (separated outcomes) is refused, naming the model and the
fold (`"forest"` has no such failure). Missing values are refused unless
`narm = TRUE`. No case weights.

## References

Berk, R. A. and Hyatt, J. (2015). Machine learning forecasts of risk to
inform sentencing decisions. *Federal Sentencing Reporter*, 27(4),
222-228.
[doi:10.1525/fsr.2015.27.4.222](https://doi.org/10.1525/fsr.2015.27.4.222)

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

Ojala, M. and Garriga, G. C. (2010). Permutation tests for studying
classifier performance. *Journal of Machine Learning Research*, 11,
1833-1863.

Datta, A., Tschantz, M. C. and Datta, A. (2015). Automated experiments
on ad privacy settings. *Proceedings on Privacy Enhancing Technologies*,
2015(1), 92-112.
[doi:10.1515/popets-2015-0007](https://doi.org/10.1515/popets-2015-0007)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org/>

## See also

[`fair()`](https://rootcoder007.github.io/crimlab/reference/fair.md),
[`fairdf()`](https://rootcoder007.github.io/crimlab/reference/fairdf.md),
[`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md),
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md),
[`rfor()`](https://rootcoder007.github.io/crimlab/reference/rfor.md).

## Examples

``` r
set.seed(4)
n <- 400
a <- rbinom(n, 1, 0.5)
x <- cbind(prior = rpois(n, 1 + a), age = rnorm(n, 30, 8),
           noise = rnorm(n))
y <- rbinom(n, 1, plogis(-1 + 0.5 * x[, "prior"] - 0.03 * x[, "age"]))
prxaud(x, y, a, lrn = "logit")
#> prxaud: 400 cases; the predictors recover `grp` with AUC 0.7428
#>   drop     brier       auc      gflag       gfpr        gfnr        dbrier
#>        0.1752183 0.6834001 0.26682692 0.23491124 -0.23200993  0.000000e+00
#>  prior 0.1878131 0.5597536 0.04807692 0.07573964  0.05459057  1.259478e-02
#>    age 0.1768318 0.6458823 0.35817308 0.33136095 -0.35070306  1.613522e-03
#>  noise 0.1751403 0.6859168 0.26121795 0.22544379 -0.23200993 -7.799724e-05
#>         dauc        dflag         dfpr       dfnr
#>   0.00000000  0.000000000  0.000000000  0.0000000
#>  -0.12364648 -0.218750000 -0.159171598  0.2866005
#>  -0.03751780  0.091346154  0.096449704 -0.1186931
#>   0.00251664 -0.005608974 -0.009467456  0.0000000
```
