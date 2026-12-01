# Likelihood ratios from comparison scores

Converts the scores of a comparison system (a fingerprint, bullet, voice
or glass comparison algorithm) into likelihood ratios, using the scores
of same-source and different-source pairs of a calibration set: by
logistic regression with equal priors, by two normal distributions with
a common variance (linear discriminant analysis), or by the ratio of two
kernel density estimates. A score alone has no evidential meaning; the
calibration set gives it one, and only for cases like those in the set.

## Usage

``` r
scrlr(
  x,
  same,
  diff,
  mthd = c("logit", "gauss", "kde"),
  bw = NULL,
  level = 0.95
)
```

## Arguments

- x:

  The case scores: finite numbers, for `scrlr()`.

- same, diff:

  Calibration scores of same-source and different-source pairs: finite
  numbers, at least two each.

- mthd:

  `"logit"`, `"gauss"` or `"kde"` (default `"logit"`).

- bw:

  For `"kde"`: `NULL` (the default) for
  [`stats::bw.nrd0()`](https://rdrr.io/r/stats/bandwidth.html) of each
  class, or one or two positive bandwidths (same, different).

- level:

  The confidence level of the interval. Default 0.95.

## Value

A list: `tab`, a data frame with one row per case score: `x`, `llr`
(natural log ratio), `log10lr`, `lr`, `lo`, `hi` and `extrap`; `par`,
the named parameters (`a`, `b`, or `bws`, `bwd`); `mthd`.

## Setting and notation

Calibration scores \\s_1, \dots, s\_{N_s}\\ of same-source pairs and
\\d_1, \dots, d\_{N_d}\\ of different-source pairs, \\N = N_s + N_d\\; a
case score \\x\\. The ratio is \\\mathrm{LR}(x) = f_s(x) / f_d(x)\\, the
densities of the score among same-source and different-source pairs;
`llr` is its natural logarithm.

## Estimators

`"gauss"` (equations 20.19 to 20.22 of Morrison et al. 2020): the class
means \\\hat\mu_s, \hat\mu_d\\ and the pooled variance \\\hat\sigma^2 =
\\\sum_i (s_i - \hat\mu_s)^2 + \sum_j (d_j - \hat\mu_d)^2\\ / (N - 2)\\
give \$\$\log \mathrm{LR}(x) = a + b x, \quad b = \frac{\hat\mu_s -
\hat\mu_d}{\hat\sigma^2}, \quad a = -b\\\frac{\hat\mu_s +
\hat\mu_d}{2}.\$\$

`"logit"` (section 20.7 there): \\(a, b)\\ maximise the weighted
log-likelihood of a logistic regression of the class (1 same, 0
different) on the score, \$\$\ell(a, b) = \sum_k w_k \\y_k \eta_k -
\log(1 + e^{\eta_k})\\, \quad \eta_k = a + b z_k,\$\$ with weights \\w =
N / (2 N_s)\\ for same-source and \\N / (2 N_d)\\ for different-source
pairs, so that the two classes weigh equally (prior odds 1) and the
fitted log odds \\a + b x\\ is the log ratio.

`"kde"` (section 16.6 of VanderPlas et al. 2020): \\\hat f_s(x) =
N_s^{-1} \sum_i h_s^{-1} \phi((x - s_i)/h_s)\\, likewise \\\hat f_d\\,
with \\\phi\\ the standard normal density and bandwidths `bw` (by
default [`stats::bw.nrd0()`](https://rdrr.io/r/stats/bandwidth.html) of
each class), and \\\mathrm{LR} = \hat f_s / \hat f_d\\. It need not be
monotone in the score and is unstable in the tails, where one density is
estimated from few points.

## Variance and intervals

The interval is \\\exp(\widehat{\log\mathrm{LR}} \pm z\_{(1 +
\mathrm{level})/2} \widehat{\mathrm{se}})\\, normal on the log scale.
For `"gauss"` the delta method with \\\mathrm{Var}(\hat\mu_s) =
\sigma^2/N_s\\, \\\mathrm{Var}(\hat\mu_d) = \sigma^2/N_d\\ and
\\\mathrm{Var}(\hat\sigma^2) = 2\sigma^4/(N - 2)\\, independent, gives
\$\$\widehat{\mathrm{se}}^2 = \frac{(x - \hat\mu_s)^2}{\hat\sigma^2
N_s} + \frac{(x - \hat\mu_d)^2}{\hat\sigma^2 N_d} + \frac{2 (a + b
x)^2}{N - 2}.\$\$ For `"logit"`, \\\widehat{\mathrm{se}}^2 = (1, x) V
(1, x)^\top\\ with the sandwich covariance \\V = A^{-1} B A^{-1}\\, \\A
= \sum_k w_k p_k (1 - p_k) z_k z_k^\top\\, \\B = \sum_k w_k^2 (y_k -
p_k)^2 z_k z_k^\top\\, \\z_k = (1, s_k)^\top\\ (the weights are not
frequencies, so the model-based covariance does not apply). `"kde"`
gives no interval (`lo`, `hi` are `NA`).

## Algorithm

`"logit"`: Newton-Raphson from \\(0, 0)\\, stopped when the largest
change of a coefficient is below \\10^{-10}\\ (1 + its size), at most
100 steps (a warning if not reached). Complete or quasi-complete
separation (every same-source score above every different-source score,
or the reverse, ties allowed) leaves no finite maximum and is refused.

## Assumptions

The calibration pairs are independent and represent the conditions and
population of the case; `"gauss"` assumes normal scores with one
variance. Pairs sharing items are not independent and the intervals then
understate the uncertainty. `extrap` flags case scores outside the range
of the calibration scores, where every method extrapolates.

## Common-source and specific-source scores

The function estimates the score densities from whatever calibration
pairs it is given, so the propositions it addresses are set by how
`same` and `diff` were sampled (Neumann et al. 2020, sec. 13.4.2).
Common source: `same` from one trace and one control of each of many
random individuals, `diff` from traces and controls of random pairs of
individuals; the result is \\f(\delta \mid H_0^{CS}) / f(\delta \mid
H_1^{CS})\\ (their equation 13.6). It does not depend on the donor of
the control and takes no account of the rarity of the trace's features.
Specific source (suspect-centred, conditioned on the control \\e_s\\,
equation 13.7): `same` from repeated traces of the suspect compared with
the suspect's control, `diff` from traces of individuals of the relevant
population compared with that same control. The second is not coherent
when two suspects are compared in turn (equation 13.10). Neither is the
likelihood ratio of the features themselves. There is no option for the
scenario: the estimator is the same, and an option would only label the
data.

Errors: non-finite scores; fewer than two scores in a class; scores that
do not vary; separated classes with `"logit"`.

## References

Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
Lozano-Diez, A. (2020). Statistical models in forensic voice comparison.
In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook
of Forensic Statistics*, chapter 20, section 20.7. Chapman and Hall/CRC,
Boca Raton.
[doi:10.1201/9780367527709-20](https://doi.org/10.1201/9780367527709-20)

VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H.
(2020). An introduction to firearms examination for researchers in
statistics. In the same handbook, chapter 16, section 16.6.
[doi:10.1201/9780367527709-16](https://doi.org/10.1201/9780367527709-16)

Neumann, C., Hendricks, J. and Ausdemore, M. (2020). Statistical support
for conclusions in fingerprint examinations. In the same handbook,
chapter 13, section 13.4.2.
[doi:10.1201/9780367527709-13](https://doi.org/10.1201/9780367527709-13)

## See also

[`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md),
[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md),
[`lrperf()`](https://rootcoder007.github.io/crimlab/reference/lrperf.md),
[`frstat()`](https://rootcoder007.github.io/crimlab/reference/frstat.md),
[`detcrv()`](https://rootcoder007.github.io/crimlab/reference/detcrv.md).

## Examples

``` r
set.seed(1)
s <- rnorm(40, 1)
d <- rnorm(60, -1)
scrlr(c(-1, 0, 1.5), s, d)$tab
#>      x        llr    log10lr          lr         lo         hi extrap
#> 1 -1.0 -2.3528030 -1.0218093  0.09510222 0.02822254  0.3204684  FALSE
#> 2  0.0 -0.2657058 -0.1153946  0.76666466 0.39784364  1.4774013  FALSE
#> 3  1.5  2.8649400  1.2442276 17.54799971 5.69854895 54.0369656  FALSE
scrlr(c(-1, 0, 1.5), s, d, "gauss")$tab
#>      x        llr    log10lr          lr         lo         hi extrap
#> 1 -1.0 -2.6768150 -1.1625260  0.06878188 0.02434498  0.1943295  FALSE
#> 2  0.0 -0.2567171 -0.1114908  0.77358701 0.49105434  1.2186775  FALSE
#> 3  1.5  3.3734296  1.4650619 29.17842639 9.10299218 93.5275511  FALSE
```
