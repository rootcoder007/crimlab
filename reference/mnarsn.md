# Sensitivity of a mean to outcomes missing not at random

How far the outcomes that are missing would have to differ from those
observed before the conclusion about a mean, or about the difference in
means between two arms, changes. A follow-up that loses the people who
reoffended, or a survey that loses the victims who were hurt worst, is
missing not at random: the observed mean is then biased, and no test on
the observed data can tell by how much. The analysis here assumes a
difference and shows what it does.

## Usage

``` r
mnarsn(
  y,
  d = NULL,
  delta = NULL,
  arm = c("treated", "control", "both"),
  lim = NULL,
  null = 0,
  level = 0.95
)
```

## Arguments

- y:

  The outcomes, `NA` where missing.

- d:

  `NULL` for one mean, or the arm of each unit: 0 or 1 (or `FALSE`,
  `TRUE`), none missing.

- delta:

  The shifts of the missing outcomes' mean, on the scale of `y`: finite
  numbers; `NULL` for nine shifts from minus to plus the standard
  deviation of the observed outcomes, by quarters (a choice of display,
  not a recommendation).

- arm:

  With `d`, the arm whose missing outcomes are shifted: `"treated"` (the
  default), `"control"` or `"both"`.

- lim:

  `NULL`, or the least and the greatest possible outcome, for the
  worst-case bounds.

- null:

  The value of the mean or the difference against which the conclusion
  is drawn: one number. Default `0`.

- level:

  The confidence level: one number strictly between 0 and

  1.  Default `0.95`.

## Value

A list: `tab`, a data frame with a row per shift (`delta`, `est`, `se`,
`lo`, `hi`); `tip`, the tipping points (`down`, `up`); `bounds`, the
worst-case bounds (`lower`, `upper`; `NA` without `lim`); and `pobs`,
the share observed (`all`, or `treated` and `control`).

## Details

**Setting and notation.** Units \\i = 1, \dots, n\\ of an arm (or of the
one sample), the outcome \\Y_i\\ and \\R_i = 1\\ when it is observed;
the estimand is the arm's mean \\\mu = E\[Y\]\\ over all its units,
observed or not, and with `d` the difference \\\mu_1 - \mu_0\\ of the
treated and the control arm. The pattern-mixture assumption indexed by
the fixed, chosen \\\delta\\ is \$\$E\[Y \mid R = 0\] = E\[Y \mid R =
1\] + \delta.\$\$

The delta adjustment of a pattern-mixture model (Rubin 1977; Little
1993; National Research Council 2010; Cro et al. 2020): the missing
outcomes of an arm are taken to have the mean of its observed outcomes
shifted by \\\delta\\; \\\delta = 0\\ is missing at random. With \\n\\
units, \\r\\ of them observed, \\\pi = r / n\\, observed mean \\\bar y\\
and variance \\s^2\\, the mean of the arm is \$\$\mu(\delta) = \bar y +
(1 - \pi)\\\delta,\$\$ with the variance \\s^2 / r + \delta^2 \pi (1 -
\pi) / n\\ by the delta method (\\\delta\\ fixed, the share observed
estimated). It is the estimate that delta-adjusted imputation without
covariates approaches as the imputations grow. With `d`, the estimate is
the difference of the two arms' means, \\\delta\\ shifting the treated
arm, the control arm, or both by the same amount (`arm`), and the
variances add. The interval is normal.

**Algorithm.** Closed form, no iteration. For the difference, \\e = \bar
y_1 - \bar y_0\\, \\V = s_1^2 / r_1 + s_0^2 / r_0\\, \\C = w_1 (1 -
\pi_1) - w_0 (1 - \pi_0)\\ and \\Q = w_1 \pi_1 (1 - \pi_1) / n_1 + w_0
\pi_0 (1 - \pi_0) / n_0\\, with \\(w_1, w_0)\\ = (1, 0), (0, 1) or
(1, 1) for `arm` = `"treated"`, `"control"`, `"both"`; for one mean \\e
= \bar y\\, \\V = s^2 / r\\, \\C = 1 - \pi\\, \\Q = \pi (1 - \pi) / n\\.
Each row is \\e + C\delta \pm z \sqrt{V + Q\delta^2}\\. The default
`delta` uses the standard deviation of all observed outcomes, both arms
pooled.

The tipping points are the shifts nearest 0, below (`down`) and above
(`up`), at which an end of the interval reaches `null`: where the
interval starts or stops excluding it. With the estimate \\e + C\delta\\
and the variance \\V + Q\delta^2\\ they are the roots of \\(e - m +
C\delta)^2 = z^2 (V + Q\delta^2)\\, \\m\\ the null and \\z\\ the normal
quantile; `NA` where there is none (no missing outcomes, say). The
quadratic \\A\delta^2 + B\delta + K = 0\\, \\A = C^2 - z^2 Q\\, \\B =
2C(e - m)\\, \\K = (e - m)^2 - z^2 V\\, is solved directly (as a line
when \\A = 0\\); `down` is the largest negative root and `up` the
smallest positive one, so a root at exactly 0 is not reported.

With `lim`, the known least and greatest outcome (0 and 1 for a
reoffence), the worst-case bounds of Manski (1990): each arm's mean lies
between \\\pi \bar y + (1 - \pi) L\\ and \\\pi \bar y + (1 - \pi) U\\,
whatever the missing outcomes are, computed by
[`mtrbnd()`](https://rootcoder007.github.io/crimlab/reference/mtrbnd.md)
with no assumption on the observed and the missing as its two groups;
the difference lies between the lower bound of the treated less the
upper of the controls and the upper less the lower. The bounds are
estimates, without sampling error.

How it relates to the other functions:
[`mcartst()`](https://rootcoder007.github.io/crimlab/reference/mcartst.md)
tests whether the values are missing completely at random, which, when
rejected, says the complete cases mislead, but not by how much;
[`mipmm()`](https://rootcoder007.github.io/crimlab/reference/mipmm.md)
imputes under missing at random given covariates, the \\\delta = 0\\
case of an analysis with covariates; this function asks how wrong
missing at random may be before it matters, without covariates.
[`misrd()`](https://rootcoder007.github.io/crimlab/reference/misrd.md)
is about a group recorded wrongly, not about a value missing.

The result is a sensitivity analysis: it shows which assumptions about
the missing outcomes support a conclusion, not which assumption holds.

Errors: `y` not numeric, or infinite where observed; `d` not 0 or 1, one
per value of `y`; fewer than two observed outcomes (in each arm, with
`d`); `delta` not finite numbers; `lim` not two numbers, the lower below
the upper, or an observed outcome outside it; `null` not one number;
`level` outside (0, 1); `arm` not one of the three.

Such an analysis assumes a range for what is not observed; as Kleinberg
et al. (2018, sec. I, note 11) point out, the true size of an unmeasured
influence is not known, so a conclusion that holds over the range
considered may fail outside it.

## References

Rubin, D. B. (1977). Formalizing subjective notions about the effect of
nonrespondents in sample surveys. *Journal of the American Statistical
Association*, 72(359), 538-543.
[doi:10.1080/01621459.1977.10480610](https://doi.org/10.1080/01621459.1977.10480610)

Little, R. J. A. (1993). Pattern-mixture models for multivariate
incomplete data. *Journal of the American Statistical Association*,
88(421), 125-134.
[doi:10.1080/01621459.1993.10594302](https://doi.org/10.1080/01621459.1993.10594302)

Manski, C. F. (1990). Nonparametric bounds on treatment effects.
*American Economic Review*, 80(2), 319-323.

National Research Council (2010). *The Prevention and Treatment of
Missing Data in Clinical Trials*. National Academies Press. ISBN
978-0-309-15814-5. [doi:10.17226/12955](https://doi.org/10.17226/12955)

Cro, S., Morris, T. P., Kenward, M. G. and Carpenter, J. R. (2020).
Sensitivity analysis for clinical trials with missing continuous outcome
data using controlled multiple imputation: a practical guide.
*Statistics in Medicine*, 39(21), 2815-2842.
[doi:10.1002/sim.8569](https://doi.org/10.1002/sim.8569)

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

## See also

[`mcartst()`](https://rootcoder007.github.io/crimlab/reference/mcartst.md)
to test missing completely at random;
[`mipmm()`](https://rootcoder007.github.io/crimlab/reference/mipmm.md)
to impute under missing at random;
[`mtrbnd()`](https://rootcoder007.github.io/crimlab/reference/mtrbnd.md)
for bounds on treatment effects.

## Examples

``` r
# days to rearrest in two arms, some lost to follow-up
y <- c(40, 55, NA, 62, 38, NA, 70, 51, 45, NA,
       30, 35, 41, NA, 28, 33, NA, 39, 36, 31)
d <- rep(c(1, 0), each = 10)
r <- mnarsn(y, d)
r$tab
#>        delta      est       se        lo       hi
#> 1 -12.244338 13.77313 5.022813  3.928595 23.61766
#> 2  -9.183253 14.69145 4.883772  5.119436 24.26347
#> 3  -6.122169 15.60978 4.781982  6.237266 24.98229
#> 4  -3.061084 16.52810 4.719854  7.277359 25.77885
#> 5   0.000000 17.44643 4.698963  8.236631 26.65623
#> 6   3.061084 18.36475 4.719854  9.114009 27.61550
#> 7   6.122169 19.28308 4.781982  9.910567 28.65559
#> 8   9.183253 20.20140 4.883772 10.629388 29.77342
#> 9  12.244338 21.11973 5.022813 11.275197 30.96426
r$tip
#>      down        up 
#> -21.38191        NA 
# the shift of both arms at which the difference loses significance
mnarsn(y, d, delta = c(-10, 0, 10), arm = "both")$tip
#>      down        up 
#> -29.64454  56.05172 
# a reoffence, 0 or 1: the worst-case bounds as well
mnarsn(c(1, 0, 0, NA, 1, NA, 0, 0), lim = c(0, 1))$bounds
#> lower upper 
#>  0.25  0.50 
try(mnarsn(c(1, NA, NA)))
#> Error : mnarsn: `y` needs two observed values at least.
```
