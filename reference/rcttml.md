# Targeted maximum likelihood for a randomised trial

The average treatment effect of a randomised trial with adjustment for
baseline covariates by targeted maximum likelihood (Moore and van der
Laan 2009): more precise than the difference in means when the
covariates predict the outcome, and consistent whatever the outcome
model, since the chance of treatment is known by design.

## Usage

``` r
rcttml(
  data,
  y,
  d,
  x = NULL,
  fam = c("gaussian", "binomial"),
  inter = FALSE,
  g = NULL,
  gx = FALSE,
  gbound = 0.01,
  bounds = NULL,
  qbound = 0.005,
  level = 0.95,
  se = c("none", "hc2", "if")
)

# S3 method for class 'rcttml'
print(x, ...)
```

## Arguments

- data:

  A data frame, one row per participant of the trial.

- y:

  The name of the outcome column (numbers; 0 or 1 for `"binomial"`).

- d:

  The name of the treatment column: 0 or 1 (or `FALSE`, `TRUE`), each
  arm with two participants or more.

- x:

  `NULL` or the names of the baseline covariate columns (numbers); for
  [`print()`](https://rdrr.io/r/base/print.html), an object of class
  `rcttml`.

- fam:

  `"gaussian"` or `"binomial"`. Default `"gaussian"`.

- inter:

  `TRUE` to let the effect vary with the covariates in `Q`.

- g:

  `NULL` (the share treated) or the known chance of treatment: one
  number strictly between 0 and 1.

- gx:

  `TRUE` to fit the chance of treatment on `x`.

- gbound:

  The bound of `g`, from 0 to below 0.5. Default 0.01.

- bounds:

  `NULL` (the range of `y`) or two numbers, below and above every
  outcome, that put a continuous outcome on `[0, 1]`.

- qbound:

  The bound of the scaled `Q`, above 0 and below 0.5. Default 0.005.

- level:

  The level of the intervals: one number strictly between 0 and 1.
  Default 0.95.

- se:

  The standard error of the `gcomp` row: `"none"`, `"hc2"`
  (`fam = "gaussian"` only) or `"if"`.

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html).

## Value

An object of class `rcttml`, a list: `tab`, a data frame with rows
`tmle`, `gcomp` and `unadj` (`method`, `est`, `se`, `lo`, `hi`, `p`);
`eps`, the fluctuation; `g`, the smallest and largest chance of
treatment used; and `fam`, `bounds`, `n`, `level`.

## Details

The outcome regression `Q(d, x)` is fitted on an intercept, `d` and `x`
(and `d` times each covariate with `inter = TRUE`): least squares for
`fam = "gaussian"`, logistic regression for `"binomial"` (an outcome of
0 and 1). The chance of treatment `g` is the trial's share treated
(`g = NULL`), a known value (`g`), or a logistic regression on `x`
(`gx = TRUE`), bounded to `[gbound, 1 - gbound]`. `Q` is then fluctuated
along the clever covariate `H = d / g - (1 - d) / (1 - g)` by a logistic
regression with offset `logit(Q)`; a continuous outcome is first put on
`[0, 1]` by `bounds` (its range by default) and `Q` kept in
`[qbound, 1 - qbound]` (Gruber and van der Laan 2010). The effect is the
mean of `Q*(1, x) - Q*(0, x)`, its standard error that of the influence
curve, `sd(IC) / sqrt(n)`. The table also gives the plug-in of the
unfluctuated `Q` (`gcomp`, without a standard error) and the difference
in means (`unadj`, with the unpooled standard error); intervals and
p-values are normal.

`se` gives the `gcomp` row a standard error. `"hc2"` (continuous
outcome) is the HC2 sandwich of the least-squares fit (MacKinnon and
White 1985): with \\\hat e_i\\ the residuals, \\h_i\\ the hat values and
\\a_i\\ the weight of participant \\i\\ in the estimate (a combination
of the coefficients: that of `d`, plus those of `d` times each covariate
at the covariate's mean with `inter = TRUE`), \$\$\widehat{V} = \sum_i
a_i^2 \hat e_i^2 / (1 - h_i);\$\$ with `inter = TRUE` this is Lin's
(2013) estimate and error. `"if"` (either outcome) is the influence
function of the g-computation (Tsiatis, Davidian, Zhang and Lu 2008),
with \\Q_1\\, \\Q_0\\ the unfluctuated predictions and \\g\\ the chance
of treatment used, \$\$\phi_i = \frac{d_i}{g_i} (y_i - Q\_{1i}) +
Q\_{1i} - \frac{1 - d_i}{1 - g_i} (y_i - Q\_{0i}) - Q\_{0i} -
\hat\Delta,\$\$ standard error \\\sqrt{\sum \phi_i^2} / n\\. Prefer
`"hc2"` for a continuous outcome analysed by regression, as regulators
describe it (FDA 2023), and `"if"` for the standardised risk difference
of a 0/1 outcome. The default `"none"` leaves the row without one.

**Setting and notation.** Participants \\i = 1, \dots, n\\ with outcome
\\y_i\\, treatment \\d_i \in \\0, 1\\\\ and covariates \\x_i\\; the
estimand is \\\tau = E\[Y(1) - Y(0)\]\\. A continuous outcome is scaled
to \\\tilde y_i = (y_i - l) / (u - l)\\, \\(l, u)\\ = `bounds`, and
\\\tilde Q\_{di}\\ the scaled predictions clamped to \\\[b, 1 - b\]\\,
\\b\\ = `qbound`; \\H_i = d_i / g_i - (1 - d_i) / (1 - g_i)\\. The
fluctuation \\\hat\epsilon\\ maximises \$\$\sum_i \tilde y_i \log p_i +
(1 - \tilde y_i) \log(1 - p_i), \quad p_i =
\operatorname{expit}\\\operatorname{logit}(\tilde Q\_{d_i i}) + \epsilon
H_i\\,\$\$ then \\Q^\*\_{1i} =
\operatorname{expit}(\operatorname{logit}\tilde Q\_{1i} + \hat\epsilon /
g_i)\\, \\Q^\*\_{0i} = \operatorname{expit}(\operatorname{logit}\tilde
Q\_{0i} - \hat\epsilon / (1 - g_i))\\, \\\hat\psi = n^{-1} \sum_i
(Q^\*\_{1i} - Q^\*\_{0i})\\, the influence curve \\IC_i = H_i (\tilde
y_i - Q^\*\_{d_i i}) + Q^\*\_{1i} - Q^\*\_{0i} - \hat\psi\\, and `tmle`
is \\(u - l) \hat\psi\\ with standard error \\(u - l)\\ \mathrm{sd}(IC)
/ \sqrt n\\ (divisor \\n - 1\\). `unadj` is \\\bar y_1 - \bar y_0\\ with
\\\sqrt{s_1^2 / n_1 + s_0^2 / n_0}\\.

**Algorithm.** \\Q\\ by least squares or the package's logistic
regression; \\\hat\epsilon\\ by Newton's method from 0, a step halved
(up to 60 times) while it lowers the log-likelihood, at most 200 steps,
converged when the step is at most \\10^{-12} (1 + \|\epsilon\|)\\; no
convergence is refused, not returned.

**Assumptions.** Randomisation (so \\g\\ is known or consistently
estimated and the estimate is consistent whatever \\Q\\), SUTVA,
independent participants, outcomes inside `bounds`. The standard errors
treat \\g\\ and the scaling bounds as fixed; with a fitted \\g\\ (`gx`)
that is conservative in a trial. Intervals are asymptotic normal.

## References

Moore, K. L. and van der Laan, M. J. (2009). Covariate adjustment in
randomized trials with binary outcomes: targeted maximum likelihood
estimation. *Statistics in Medicine*, 28(1), 39-64.
[doi:10.1002/sim.3445](https://doi.org/10.1002/sim.3445)

Gruber, S. and van der Laan, M. J. (2010). A targeted maximum likelihood
estimator of a causal effect on a bounded continuous outcome. *The
International Journal of Biostatistics*, 6(1), 26.
[doi:10.2202/1557-4679.1260](https://doi.org/10.2202/1557-4679.1260)

van der Laan, M. J. and Rubin, D. (2006). Targeted maximum likelihood
learning. *The International Journal of Biostatistics*, 2(1), 11.
[doi:10.2202/1557-4679.1043](https://doi.org/10.2202/1557-4679.1043)

Lin, W. (2013). Agnostic notes on regression adjustments to experimental
data: reexamining Freedman's critique. *The Annals of Applied
Statistics*, 7(1), 295-318.
[doi:10.1214/12-AOAS583](https://doi.org/10.1214/12-AOAS583)

MacKinnon, J. G. and White, H. (1985). Some
heteroskedasticity-consistent covariance matrix estimators with improved
finite sample properties. *Journal of Econometrics*, 29(3), 305-325.
[doi:10.1016/0304-4076(85)90158-7](https://doi.org/10.1016/0304-4076%2885%2990158-7)

Tsiatis, A. A., Davidian, M., Zhang, M. and Lu, X. (2008). Covariate
adjustment for two-sample treatment comparisons in randomized clinical
trials: a principled yet flexible approach. *Statistics in Medicine*,
27(23), 4658-4677.
[doi:10.1002/sim.3113](https://doi.org/10.1002/sim.3113)

U.S. Food and Drug Administration (2023). *Adjusting for Covariates in
Randomized Clinical Trials for Drugs and Biological Products*. Guidance
for Industry, May 2023 (docket FDA-2019-D-0934).

## Examples

``` r
set.seed(10)
n <- 300
d <- data.frame(prior = rpois(n, 2), age = runif(n, 18, 50),
                t = rbinom(n, 1, 0.5))
d$days <- 30 - 6 * d$t + 3 * d$prior - 0.1 * d$age + rnorm(n, sd = 4)
rcttml(d, "days", "t", c("prior", "age"))
#> rcttml: gaussian outcome, 300 participants; targeted maximum likelihood, g-computation and the difference in means
#>  method    est     se     lo     hi         p
#>    tmle -6.454 0.4857 -7.406 -5.502 2.775e-40
#>   gcomp -6.454     NA     NA     NA        NA
#>   unadj -6.760 0.6640 -8.061 -5.459 2.424e-24
d$rearrest <- rbinom(n, 1, plogis(-1 - 0.6 * d$t + 0.4 * d$prior))
rcttml(d, "rearrest", "t", "prior", fam = "binomial")$tab
#>   method        est         se         lo          hi           p
#> 1   tmle -0.1443982 0.05330437 -0.2488729 -0.03992356 0.006749907
#> 2  gcomp -0.1443982         NA         NA          NA          NA
#> 3  unadj -0.1570057 0.05574479 -0.2662635 -0.04774791 0.004854871
# standard errors for the g-computation row
rcttml(d, "days", "t", c("prior", "age"), inter = TRUE, se = "hc2")$tab
#>   method       est        se        lo        hi            p
#> 1   tmle -6.453086 0.4857370 -7.405113 -5.501059 2.823152e-40
#> 2  gcomp -6.453086 0.4880016 -7.409551 -5.496620 6.421167e-40
#> 3  unadj -6.759998 0.6640163 -8.061446 -5.458550 2.423856e-24
rcttml(d, "rearrest", "t", "prior", fam = "binomial", se = "if")$tab
#>   method        est         se         lo          hi           p
#> 1   tmle -0.1443982 0.05330437 -0.2488729 -0.03992356 0.006749907
#> 2  gcomp -0.1443982 0.05321546 -0.2486986 -0.04009783 0.006658388
#> 3  unadj -0.1570057 0.05574479 -0.2662635 -0.04774791 0.004854871
try(rcttml(d, "rearrest", "t", "prior", fam = "binomial", se = "hc2"))
#> Error : rcttml: `se = "hc2"` is for `fam = "gaussian"`.
```
