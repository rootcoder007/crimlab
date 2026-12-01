# Horvitz-Thompson and Hajek weighting estimators side by side

The inverse-probability-weighted means of the two arms and the effect of
a 0/1 treatment, from propensity scores (or weights) the user supplies,
by the two weighting estimators at once: Horvitz-Thompson, each weighted
sum divided by the number of units, and Hajek, each divided by the sum
of its weights, with standard errors from the influence function.
[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
(`est = "ipw"`) gives either estimate on its own, with the same numbers
from the same `ps`: Hajek by default, Horvitz-Thompson with
`norm = FALSE`, and this standard error with `se = "if"` (a bootstrap
one by default); it also fits the scores from covariates when `ps` is
not given. This function gives both estimates and the two arm means side
by side from given scores.

## Usage

``` r
hjkipw(
  y,
  d,
  ps = NULL,
  w = NULL,
  tgt = c("ate", "att"),
  trim = 0.01,
  level = 0.95
)
```

## Arguments

- y:

  The outcome: finite numbers, one per unit.

- d:

  The treatment: 0 or 1 (or `FALSE`, `TRUE`), one per unit, two units in
  each arm at least.

- ps:

  The propensity score of each unit, from 0 to 1; or `NULL` with `w`.

- w:

  The inverse probability weights of the average effect, `1 / e` for the
  treated and `1 / (1 - e)` for the controls (as
  [`cipw()`](https://rootcoder007.github.io/crimlab/reference/cipw.md)
  gives them), each at least 1; or `NULL` with `ps`. Used as they are,
  without `trim`.

- tgt:

  `"ate"` (the default), the average effect, or `"att"`, the effect on
  the treated.

- trim:

  The scores are kept within `trim` of 0 and 1 (as
  [`cipw()`](https://rootcoder007.github.io/crimlab/reference/cipw.md)
  does): one number in (0, 0.5). Default `0.01`.

- level:

  The confidence level: one number strictly between 0 and

  1.  Default `0.95`.

## Value

A data frame of six rows, `method` (`"ht"`, `"hajek"`) by `term`
(`"mu1"`, `"mu0"`, and `"ate"` or `"att"`): `est`, `se`, `lo`, `hi`.

## Details

**Setting and notation.** Units \\i = 1, \dots, n\\, the treatment \\d_i
\in \\0, 1\\\\, \\n_1 = \sum_i d_i\\, the potential outcomes \\Y_i(1)\\,
\\Y_i(0)\\ and the score \\e_i = P(D_i = 1 \mid X_i)\\, taken as known.
The estimands are \\\mu_a = E\[Y(a)\]\\ and \\\tau = \mu_1 - \mu_0\\
(`"ate"`), or \\\mu_a = E\[Y(a) \mid D = 1\]\\ and their difference
(`"att"`); the rows are named `mu1`, `mu0` and `ate` or `att`.

With \\n\\ units, the treatment \\d_i\\, the outcome \\y_i\\ and the
score \\e_i\\ kept within `trim` of 0 and 1, the weights are those of
[`cipw()`](https://rootcoder007.github.io/crimlab/reference/cipw.md),
\\w_i = 1 / e_i\\ for the treated and \\1 / (1 - e_i)\\ for the
controls. For the average effect (`"ate"`), with \\a_i = d_i w_i\\ for
the treated arm and \\(1 - d_i) w_i\\ for the controls, Horvitz-Thompson
(Horvitz and Thompson 1952) is \\\hat\mu = \sum a_i y_i / n\\ and Hajek
(1971) \\\hat\mu = \sum a_i y_i / \sum a_i\\. For the effect on the
treated (`"att"`), the treated mean is \\\sum d_i y_i / n_1\\ and the
controls are weighted by \\e_i / (1 - e_i)\\, the weight less 1: divided
by \\n_1\\ (Horvitz-Thompson) or by the sum of those weights (Hajek).
The effect is the treated mean less the control mean.

The standard errors are \\\sqrt{\sum_i \phi_i^2} / n\\, with the
influence function \\\phi_i = a_i y_i - \hat\mu\\ (Horvitz-Thompson) or
\\a_i (y_i - \hat\mu)\\ (Hajek), divided by the share treated for the
effect on the treated, where Horvitz-Thompson's is \\(a_i y_i - d_i
\hat\mu) / (n_1 / n)\\; the effect's \\\phi\\ is the treated arm's less
the controls' (Lunceford and Davidian 2004). The scores are treated as
known. For the average effect, scores estimated by a correct parametric
model make the weighting estimators more precise than known ones would
(Hirano, Imbens and Ridder 2003; Lunceford and Davidian 2004), so these
errors are then conservative; for the effect on the treated there is no
such guarantee. Intervals are normal.

**Algorithm.** Closed form, no iteration: the scores are kept within
\\\[t, 1 - t\]\\, \\t\\ = `trim`, by
[`cipw()`](https://rootcoder007.github.io/crimlab/reference/cipw.md)
(given weights `w` are used as they are); the six estimates and their
influence functions are computed as above; each interval is \\\hat\mu
\pm z\\\mathrm{se}\\, \\z\\ the normal quantile at \\1 - \alpha/2\\.

**Assumptions.** Consistency and no interference between units (SUTVA);
unconfoundedness, \\Y(a) \perp D \mid X\\; overlap, \\0 \< e_i \< 1\\
(for `"att"`, \\e_i \< 1\\ suffices); and correct scores. Scores near 0
or 1 give weights that make the estimate rest on a few units; `trim`
caps that and, by changing the weights, the estimand too.

The estimate is that of a causal effect only if the scores hold every
common cause of treatment and outcome; it is a weighted comparison, not
a finding about any one person.

Errors: `y` not finite numbers; `d` not 0 or 1, one per unit; fewer than
two units in an arm; neither or both of `ps` and `w`; `ps` outside 0 to
1 or missing, or with every score 0 or 1 (no unit with any overlap: the
clamping by `trim` would answer from weights that rest on none); `w`
below 1; `trim` not one number in (0, 0.5); `tgt` not `"ate"` or
`"att"`; `level` outside (0, 1).

## Worked example

See the Golub Capital Social Impact Lab (2023, secs. 3.5 and 3.7) for a
worked example of inverse probability weighting and its diagnostics.

## References

Horvitz, D. G. and Thompson, D. J. (1952). A generalization of sampling
without replacement from a finite universe. *Journal of the American
Statistical Association*, 47(260), 663-685.
[doi:10.1080/01621459.1952.10483446](https://doi.org/10.1080/01621459.1952.10483446)

Hájek, J. (1971). Comment on a paper by D. Basu. In V. P. Godambe and D.
A. Sprott (eds.), *Foundations of Statistical Inference*, p. 236. Holt,
Rinehart and Winston, Toronto.

Lunceford, J. K. and Davidian, M. (2004). Stratification and weighting
via the propensity score in estimation of causal treatment effects: a
comparative study. *Statistics in Medicine*, 23(19), 2937-2960.
[doi:10.1002/sim.1903](https://doi.org/10.1002/sim.1903)

Hirano, K., Imbens, G. W. and Ridder, G. (2003). Efficient estimation of
average treatment effects using the estimated propensity score.
*Econometrica*, 71(4), 1161-1189.
[doi:10.1111/1468-0262.00442](https://doi.org/10.1111/1468-0262.00442)

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## See also

[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
for the Hajek estimate with the scores fitted and a bootstrap;
[`cipw()`](https://rootcoder007.github.io/crimlab/reference/cipw.md) for
the weights;
[`aipwx()`](https://rootcoder007.github.io/crimlab/reference/aipwx.md)
for the augmented estimator;
[`smdbal()`](https://rootcoder007.github.io/crimlab/reference/smdbal.md)
for the balance the weights give.

## Examples

``` r
set.seed(3)
n <- 400
x <- rnorm(n)
ps <- plogis(0.5 * x)
d <- rbinom(n, 1, ps)
y <- 1 + 2 * d + x + rnorm(n)
hjkipw(y, d, ps)
#>   method term       est         se        lo       hi
#> 1     ht  mu1 2.9469782 0.16715763 2.6193552 3.274601
#> 2     ht  mu0 0.9837217 0.12699652 0.7348131 1.232630
#> 3     ht  ate 1.9632565 0.24200170 1.4889419 2.437571
#> 4  hajek  mu1 3.0734573 0.09715096 2.8830449 3.263870
#> 5  hajek  mu0 0.9588787 0.10518620 0.7527176 1.165040
#> 6  hajek  ate 2.1145785 0.14318675 1.8339377 2.395219
hjkipw(y, d, ps, tgt = "att")
#>   method term      est         se        lo       hi
#> 1     ht  mu1 3.305273 0.09747485 3.1142254 3.496320
#> 2     ht  mu0 1.234134 0.19559083 0.8507833 1.617485
#> 3     ht  att 2.071138 0.21853403 1.6428195 2.499457
#> 4  hajek  mu1 3.305273 0.09747485 3.1142254 3.496320
#> 5  hajek  mu0 1.171551 0.11934665 0.9376358 1.405466
#> 6  hajek  att 2.133722 0.15409403 1.8317029 2.435740
# the same from the weights
hjkipw(y, d, w = cipw(d, ps))[1:3, ]
#>   method term       est        se        lo       hi
#> 1     ht  mu1 2.9469782 0.1671576 2.6193552 3.274601
#> 2     ht  mu0 0.9837217 0.1269965 0.7348131 1.232630
#> 3     ht  ate 1.9632565 0.2420017 1.4889419 2.437571
try(hjkipw(y, d))
#> Error : hjkipw: give `ps` or `w`, one of the two.
```
