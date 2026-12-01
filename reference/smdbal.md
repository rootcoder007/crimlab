# Covariate balance and overlap

The standardised mean difference and variance ratio of each covariate
between the treated and the controls, before and after weighting, with a
verdict by a threshold; and the overlap of the propensity between the
arms.

## Usage

``` r
smdbal(x, d, w = NULL, ps = NULL, thr = 0.1)
```

## Arguments

- x:

  The covariates: a numeric matrix, a data frame or list of numeric
  columns, or one numeric vector, one row per unit.

- d:

  The treatment: 0 or 1 (or `FALSE` or `TRUE`), two units in each arm at
  least.

- w:

  `NULL` (no weighted columns) or weights from 0, one per unit (from
  [`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md),
  say).

- ps:

  `NULL` (the logistic regression of `d` on `x`) or the propensity of
  each unit, strictly between 0 and 1.

- thr:

  The threshold of the verdict: one positive number. Default `0.1`.

## Value

An object of class `smdbal`, a list: `tab`, one row per covariate
(`var`, `m1`, `m0`, `smd`, `vr`, and with `w` also `m1w`, `m0w`, `smdw`,
`vrw`); `overlap`, one row (`min1`, `max1`, `min0`, `max0`, `out`,
`wmax`); `bal`; `ovl`; and `thr`.

## Details

The standardised mean difference is \\(m_1 - m_0) / \sqrt{(s_1^2 +
s_0^2) / 2}\\ (Imbens and Rubin 2015): means weighted by `w` when given,
the standard deviations always those of the unweighted arms, as 'cobalt'
computes it by default, so that weighting moves only the numerator.
Exactly, with \\n_a\\ units in arm \\a\\, \\m_a = \sum\_{i \in a} w_i
x_i / \sum\_{i \in a} w_i\\ and \\s_a^2 = \sum\_{i \in a} (x_i - \bar
x_a)^2 / (n_a - 1)\\, \\\bar x_a\\ the unweighted mean. Some texts and
tutorials (the Golub Capital Social Impact Lab 2023, sec. 3.7.1, among
them) divide by \\\sqrt{s_1^2 + s_0^2}\\ instead: their values are these
divided by \\\sqrt 2\\, so a threshold of 0.1 here is one of about 0.071
there. `plot(b, type = "hist", data = list(x =, d =, w =, ps =))` draws
each covariate's density in each arm (weighted by `w` when given) and
that of the propensity (`ps`, or the logistic regression of `d` on `x`
fitted by [`stats::glm.fit()`](https://rdrr.io/r/stats/glm.html)): the
covariates and weights are not kept in the result, so they are given
again. The variance ratio is `s1^2 / s0^2`, weighted when `w` is given
(with the unbiased correction for weights). `bal` is `TRUE` when every
difference (weighted, with `w`) is below `thr` in absolute value; 0.1 is
the usual rule.

Overlap (Cole and Hernan 2008): the propensity's range in each arm, the
share of units outside the range both arms share (`out`), and the
largest inverse probability weight (`wmax`); `ovl` is `TRUE` when no
unit lies outside the common range. The propensity is the logistic
regression of `d` on `x` unless `ps` gives it.

## Setting and notation

Covariates \\x\_{ij}\\, \\j = 1, \dots, p\\; arms \\a \in \\0, 1\\\\;
weights \\w_i\\; \\m_a, s_a^2\\ as above; propensity \\e_i\\. The common
range is \\\[\max(\min_1 e, \min_0 e), \min(\max_1 e, \max_0 e)\]\\;
`out` the share of units outside it; `wmax` \\\max_i \\d_i / e_i + (1 -
d_i) / (1 - e_i)\\\\.

## Algorithm

Per covariate and arm: unweighted means and variances, weighted means,
the differences and ratios; the propensity by the logistic regression of
[`cbatt()`](https://rootcoder007.github.io/crimlab/reference/cbatt.md)
unless given; then the ranges. Closed forms, \\O(n p)\\.

## Assumptions

Balance of the means and variances of the covariates given is necessary,
not sufficient, for balance of their joint distribution; interactions
and other functions of the covariates should be checked too. The 0.1
rule is a convention, not a test; no p-values are given (they depend on
the sample size, balance does not).

## Worked example

See the Golub Capital Social Impact Lab (2023, secs. 3.5 and 3.7) for a
worked example of balance and overlap diagnostics.

## References

Imbens, G. W. and Rubin, D. B. (2015). *Causal Inference for Statistics,
Social, and Biomedical Sciences*. Cambridge: Cambridge University Press.
[doi:10.1017/CBO9781139025751](https://doi.org/10.1017/CBO9781139025751)

Cole, S. R. and Hernan, M. A. (2008). Constructing inverse probability
weights for marginal structural models. *American Journal of
Epidemiology*, 168(6), 656-664.
[doi:10.1093/aje/kwn164](https://doi.org/10.1093/aje/kwn164)

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## Examples

``` r
set.seed(1)
x <- data.frame(age = rnorm(200, 40, 10), prior = rpois(200, 2))
d <- rbinom(200, 1, plogis((x$age - 40) / 10))
smdbal(x, d)
#> smdbal: balanced at 0.1: FALSE; overlap: FALSE
#>    var        m1        m0         smd        vr
#>    age 44.748673 36.687615  0.95167893 1.4812747
#>  prior  2.010989  2.119266 -0.07443683 0.7480863
#>        min1      max1       min0      max0  out     wmax
#>  0.07702527 0.9358613 0.04919905 0.7742637 0.09 12.98275
w <- cbatt(rnorm(200), d, x, est = "ebal", tgt = "att", reps = 0)$w
smdbal(x, d, w = w)$tab
#>     var        m1        m0         smd        vr       m1w       m0w
#> 1   age 44.748673 36.687615  0.95167893 1.4812747 44.748673 44.748673
#> 2 prior  2.010989  2.119266 -0.07443683 0.7480863  2.010989  2.010989
#>            smdw       vrw
#> 1 -8.388583e-16 1.9940894
#> 2 -3.052964e-16 0.6845163
```
