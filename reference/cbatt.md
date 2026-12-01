# Design-based causal effects of a 0/1 treatment

The battery of estimators of the effect of a 0/1 treatment `d` on an
outcome `y` given covariates `x` that do not learn the nuisances by
cross-fitting: Hajek-normalised inverse probability weighting,
g-computation, subclassification on the propensity, nearest-neighbour
matching on the propensity with a caliper, and entropy balancing,
covariate-balancing weights for the effect on the treated.
[`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
gives the cross-fitted ones (augmented inverse probability weighting,
targeted maximum likelihood, the interactive model).

## Usage

``` r
cbatt(
  y,
  d,
  x = NULL,
  est = "ipw",
  tgt = "ate",
  ps = NULL,
  k = 1,
  calip = NULL,
  nsub = 5,
  reps = 499,
  seed = NULL,
  level = 0.95,
  norm = TRUE,
  se = "boot",
  w = NULL,
  repl = FALSE,
  calsc = "ps"
)
```

## Arguments

- y:

  The outcome: finite numbers, one per unit.

- d:

  The treatment: 0 or 1 (or `FALSE` or `TRUE`), two units in each arm at
  least.

- x:

  The covariates: a numeric matrix, a data frame or list of numeric
  columns, or one numeric vector, one row per unit; or `NULL` for
  `"ipw"`, `"sub"` and `"psm"` with `ps` or `w`.

- est:

  `"ipw"`, `"gcomp"`, `"sub"`, `"psm"` or `"ebal"`. Default `"ipw"`.

- tgt:

  `"ate"`, `"att"` or `"atc"`. Default `"ate"`.

- ps:

  `NULL` (the logistic regression of `d` on `x`) or the propensity of
  each unit, strictly between 0 and 1.

- k:

  The controls matched to each unit: a whole number from 1. Default `1`.

- calip:

  `NULL` (no caliper) or the caliper in standard deviations of the
  propensity.

- nsub:

  The subclasses: a whole number from 2. Default `5`.

- reps:

  The bootstrap samples: a whole number from 0 (none). Default `499`.

- seed:

  The seed of the bootstrap: `NULL` to draw it from R's generator, or a
  whole number from 0.

- level:

  The confidence level of the normal interval. Default `0.95`.

- norm:

  `TRUE` for the Hajek form of `"ipw"`, `FALSE` for Horvitz-Thompson.
  Default `TRUE`.

- se:

  `"boot"` or, for `"ipw"`, `"if"`: the influence-function standard
  error. Default `"boot"`.

- w:

  `NULL` or inverse probability weights of the average effect, each
  above 1, in place of `ps`.

- repl:

  `TRUE` to match with replacement (`"psm"`), with the Abadie-Imbens
  standard error. Default `FALSE`.

- calsc:

  `"ps"` or `"logit"`: the scale of the matching distance and of the
  caliper. Default `"ps"`.

## Value

An object of class `cbatt`, a list: `res`, one row (`est`, `se`, `lo`,
`hi`, `med`, `n1`, `n0`); `ps`, the propensities (`NA` for `"gcomp"` and
`"ebal"`); `w`, the weights (`"ipw"`, `"ebal"`; else `NULL`; with
`repl`, the match weights); `match` (`"psm"`: the rows of each `focal`
unit and its `match`; else `NULL`); `est`; `tgt`; and `level`.

## Details

The propensity is the logistic regression of `d` on an intercept and `x`
(the learner of
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md))
unless `ps` gives it. `tgt` picks the average effect (`"ate"`), the
effect on the treated (`"att"`) or on the controls (`"atc"`).

- `"ipw"`: the weighted mean of the treated less that of the controls,
  each normalised to sum to one (Hajek), with weights `1 / e` and
  `1 / (1 - e)` (ATE), `1` and `e / (1 - e)` (ATT), `(1 - e) / e` and
  `1` (ATC).

- `"gcomp"`: least squares of `y` on `x` in each arm; the mean
  difference of the two predictions over the target units.

- `"sub"`: `nsub` subclasses cut at the quantiles of the propensity
  among the target units; the subclasses' differences of means weighted
  by their target units.

- `"psm"`: greedy `k`:1 matching without replacement on the propensity,
  the treated (ATT) or the controls (ATC) in decreasing propensity
  ('MatchIt”s default order), within `calip` standard deviations of the
  propensity. The estimate is the mean over the matched units of the
  treated outcome less its controls' mean; `med` is their median, the
  median causal effect of the matched pairs; the standard error is that
  of a mean of independent matched sets.

- `"ebal"`: entropy balancing (Hainmueller 2012): control weights
  proportional to `exp(l'x)`, the nearest to uniform in entropy whose
  weighted means equal the treated means exactly; the ATT is the treated
  mean less the weighted control mean.

For the ATE, with propensity \\e_i = P(d_i = 1 \mid x_i)\\, the IPW
estimate is \$\$\hat\tau = \frac{\sum_i d_i y_i / e_i}{\sum_i d_i /
e_i} - \frac{\sum_i (1 - d_i) y_i / (1 - e_i)}{\sum_i (1 - d_i) / (1 -
e_i)},\$\$ the other targets changing the weights as listed. Entropy
balancing chooses control weights \\w_i \propto \exp(\lambda^\top x_i)\\
with \\\sum\_{d_i = 0} w_i x_i = \bar x_1\\, \\\sum w_i = 1\\.

Every estimator here assumes no unmeasured confounding given `x` and
overlap (each unit could have been in either arm); check the second with
[`smdbal()`](https://rootcoder007.github.io/crimlab/reference/smdbal.md).
Neither assumption is tested by the estimate.

Standard errors (but `"psm"`) are the standard deviations over `reps`
bootstrap samples of the units, with the propensity fitted again in
each; intervals are normal.

Options (each off by default):

- `norm = FALSE` gives the Horvitz-Thompson form of `"ipw"`: each arm's
  weighted sum of outcomes divided by the number of target units (\\n\\,
  \\n_1\\ or \\n_0\\ for the ATE, ATT, ATC) instead of by the sum of its
  weights, \\\hat\mu_1 = \sum_i a_i y_i / n\\ rather than \\\sum_i a_i
  y_i / \sum_i a_i\\ (Horvitz and Thompson 1952). It is unbiased for
  known propensities but varies more; the Hajek form is the usual
  choice.

- `se = "if"` (with `"ipw"`) replaces the bootstrap by the
  influence-function standard error with the propensities taken as known
  (Lunceford and Davidian 2004), \\\sqrt{\sum_i \phi_i^2} / n\\ with
  \\\phi_i = \phi\_{1i} - \phi\_{0i}\\, each arm's \\\phi_i = a_i (y_i -
  \hat\mu) / p\\ (Hajek) or \\(a_i y_i - b_i \hat\mu) / p\\
  (Horvitz-Thompson), \\a_i\\ the arm's weight, \\b_i\\ 1 for a target
  unit and \\p\\ the share of target units (1 for the ATE). For the ATE
  with propensities fitted by a correct model it is conservative; given
  `ps` from elsewhere, it is the error of the design. `reps` is then not
  used.

- `w` gives inverse probability weights of the average effect (`1 / e`
  for the treated, `1 / (1 - e)` for the controls, each above 1) in
  place of `ps`; the propensities are recovered from them. A weight of
  exactly 1 is a propensity of 1 or 0, which `ps` refuses as well: the
  logit of such a unit is infinite (`calsc = "logit"`), and it has no
  counterpart in the other arm.
  [`hjkipw()`](https://rootcoder007.github.io/crimlab/reference/hjkipw.md)
  uses its weights as they are and so accepts 1.

- `x` may be `NULL` for `"ipw"`, `"sub"` and `"psm"` when `ps` or `w` is
  given: the covariates are then not needed.

- `repl = TRUE` matches with replacement (`"psm"`): every focal unit
  takes its `k` nearest units whatever the others took. The standard
  error is then that of Abadie and Imbens (2006) for the population
  effect, \\\sqrt{\sum_i (\hat\tau_i - \hat\tau)^2 + \sum_j (K_j^2 -
  K'\_j) \hat\sigma_j^2} / m\\ over the \\m\\ matched focal units and
  the units \\j\\ of the other arm, \\K_j\\ the sum of \\1 / k_i\\ over
  the focal units that \\j\\ matches (\\k_i\\ their number of matches),
  \\K'\_j\\ the sum of \\1 / k_i^2\\, and \\\hat\sigma_j^2 = (y_j -
  y_l)^2 / 2\\, \\l\\ the nearest other unit of \\j\\'s arm (as
  `Matching::Match(replace = TRUE, Var.calc = 1, sample = FALSE)`); `w`
  returns the match weights, 1 for a matched focal unit and \\K_j\\ for
  the others. The scores are taken as known.

- `calsc = "logit"` measures the matching distance and the caliper's
  standard deviation on the logit of the propensity, as Austin (2011)
  advises (a caliper of 0.2 standard deviations of the logit).

A `clpre` list from
[`clprep()`](https://rootcoder007.github.io/crimlab/reference/clprep.md)
may be given as `y`: its elements fill the arguments by name (the
`otis-*-cbatt` presets).

Errors, besides those of each argument: `"ebal"` with a target other
than the ATT; `"psm"` for the ATE; both `ps` and `w`; `se = "if"` with
an estimator other than `"ipw"`; no `x` where it is needed; `w` not
above 1; fewer than two units matched.

## Setting and notation

Units \\i = 1, \dots, n\\, \\n_1\\ treated and \\n_0\\ controls; outcome
\\y_i\\, treatment \\d_i\\ (the \\D_i\\ of the shared notation),
covariates \\x_i\\, propensity \\e_i = e(x_i)\\. Estimands: \\\tau =
E\[Y(1) - Y(0)\]\\ (ATE), \\\tau\_{ATT} = E\[Y(1) - Y(0) \mid D = 1\]\\
and the same on the controls (ATC). \\B\\ = `reps` bootstrap samples.

## Algorithm

\(1\) The propensity by the logistic regression of
[`lgtreg()`](https://rootcoder007.github.io/crimlab/reference/lgtreg.md)
(iteratively reweighted least squares), unless `ps` or `w` gives it. (2)
The estimate: closed forms for `"ipw"`, `"gcomp"` (least squares per
arm) and `"sub"` (cut points the type-7 quantiles of the propensity over
the target units at \\k / \\ `nsub`, a unit at a cut point in the lower
subclass; a subclass with target units but an empty arm makes the
estimate `NaN`); greedy matching for `"psm"`; for `"ebal"` the dual of
the entropy problem minimised by Newton's method with step halving (at
most 60 halvings), from \\\lambda = 0\\, until the largest gradient
element (weighted mean less treated mean) is below \\10^{-10}\\, at most
200 steps (an error if not reached). (3) For the standard error, \\B\\
resamples of the units with replacement at `seed` with the propensity
refitted and step (2) rerun; the standard deviation of the \\B\\
estimates (divisor \\B - 1\\) and the interval \\\hat\tau \pm
z\_{1-\alpha/2} \mathrm{se}\\. Cost \\O(B)\\ fits.

## References

Hainmueller, J. (2012). Entropy balancing for causal effects: a
multivariate reweighting method to produce balanced samples in
observational studies. *Political Analysis*, 20(1), 25-46.
[doi:10.1093/pan/mpr025](https://doi.org/10.1093/pan/mpr025)

Imbens, G. W. and Rubin, D. B. (2015). *Causal Inference for Statistics,
Social, and Biomedical Sciences*. Cambridge: Cambridge University Press.
[doi:10.1017/CBO9781139025751](https://doi.org/10.1017/CBO9781139025751)

Austin, P. C. (2011). An introduction to propensity score methods for
reducing the effects of confounding in observational studies.
*Multivariate Behavioral Research*, 46(3), 399-424.
[doi:10.1080/00273171.2011.568786](https://doi.org/10.1080/00273171.2011.568786)

Horvitz, D. G. and Thompson, D. J. (1952). A generalization of sampling
without replacement from a finite universe. *Journal of the American
Statistical Association*, 47(260), 663-685.
[doi:10.1080/01621459.1952.10483446](https://doi.org/10.1080/01621459.1952.10483446)

Lunceford, J. K. and Davidian, M. (2004). Stratification and weighting
via the propensity score in estimation of causal treatment effects: a
comparative study. *Statistics in Medicine*, 23(19), 2937-2960.
[doi:10.1002/sim.1903](https://doi.org/10.1002/sim.1903)

Abadie, A. and Imbens, G. W. (2006). Large sample properties of matching
estimators for average treatment effects. *Econometrica*, 74(1),
235-267.
[doi:10.1111/j.1468-0262.2006.00655.x](https://doi.org/10.1111/j.1468-0262.2006.00655.x)

## Examples

``` r
set.seed(1)
x <- matrix(rnorm(400), 200)
d <- rbinom(200, 1, plogis(x[, 1]))
y <- 2 * d + x[, 1] - x[, 2] + rnorm(200)
cbatt(y, d, x, reps = 99, seed = 1)$res
#>        est        se       lo      hi med n1  n0
#> 1 2.077253 0.1680322 1.747917 2.40659  NA 99 101
cbatt(y, d, x, est = "ebal", tgt = "att", reps = 99, seed = 1)$res
#>        est        se       lo       hi med n1  n0
#> 1 2.067763 0.1830696 1.708953 2.426573  NA 99 101
cbatt(y, d, x, est = "psm", tgt = "att", calip = 0.2)$res
#>        est        se       lo       hi      med n1  n0
#> 1 2.011912 0.2508233 1.520307 2.503517 2.228522 99 101
# given scores: Horvitz-Thompson with the influence-function error, and
# matching with replacement on the logit
e <- plogis(x[, 1])
cbatt(y, d, ps = e, norm = FALSE, se = "if")$res
#>        est        se       lo       hi med n1  n0
#> 1 2.044591 0.2857868 1.484459 2.604722  NA 99 101
cbatt(y, d, ps = e, est = "psm", tgt = "att", repl = TRUE,
      calsc = "logit", calip = 0.2)$res
#>        est       se       lo       hi     med n1  n0
#> 1 2.000993 0.254055 1.503054 2.498931 1.77645 99 101
try(cbatt(y, d, ps = e, est = "gcomp"))
#> Error : cbatt: `x` must give the covariates ("ipw", "sub" and "psm" do without them given `ps` or `w`).
```
