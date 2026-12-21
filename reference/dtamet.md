# Meta-analysis of sensitivity and specificity

Pools the sensitivity and specificity of a diagnostic or identification
procedure over several studies: by the logit-normal bivariate
random-effects model (Reitsma et al. 2005; Chu and Cole 2006), fitted by
maximum likelihood with adaptive Gauss-Hermite quadrature, or by the
fixed-effect nonparametric estimator of Zapf et al. (2015) with its
study-level sandwich covariance (Liu, Kafadar, Garrett and Yaffe 2020,
sec. 21.4). In eyewitness research sensitivity is the hit rate and
specificity one minus the false-alarm rate.

## Usage

``` r
dtamet(tp, fn, tn, fp, method = c("ml", "np"), level = 0.95, nq = 11)
```

## Arguments

- tp, fn, tn, fp:

  Counts per study of true positives, false negatives, true negatives
  and false positives: whole numbers at least 0, one per study, every
  study with some positive and some negative cases.

- method:

  `"ml"` (the default) or `"np"`.

- level:

  Level of the intervals: strictly between 0 and 1. Default `0.95`.

- nq:

  Quadrature nodes per dimension (`"ml"`): a whole number from 1 to 50.
  Default `11`.

## Value

A list: `se` and `sp`, each a named vector `est`, `lo`, `hi`, `sterr`
(the standard error of the logit for `"ml"`, of the proportion for
`"np"`); `lrpos`, `lrneg` and their bounds `lrposlo`, `lrposhi`,
`lrneglo`, `lrneghi` (`NA` where there is no finite interval); `m`. For
`"ml"` also `coef` (named `muA`, `muB`, `sA2`, `sB2`, `rho`), `vcov` (of
`muA`, `muB`), `loglik`, `conv` (`TRUE` when BFGS reported convergence);
for `"np"` `vcov`, \\\hat V / m\\.

Errors: counts that are not whole numbers at least 0 or of different
lengths; a study with no positive or no negative cases; fewer than 3
studies (`"ml"`) or 2 (`"np"`).

## Setting and notation

Studies \\i = 1, \dots, m\\ with \\n\_{1i} = \mathrm{TP}\_i +
\mathrm{FN}\_i\\ positive (target present) and \\n\_{0i} =
\mathrm{TN}\_i + \mathrm{FP}\_i\\ negative cases.
`logit(p) = log(p / (1 - p))`, `expit` its inverse.

## Bivariate random-effects model (method = "ml")

\$\$\mathrm{TP}\_i \mid \theta\_{Ai} \sim \mathrm{Bin}(n\_{1i},
\mathrm{expit}(\mu_A + \theta\_{Ai})), \quad \mathrm{TN}\_i \mid
\theta\_{Bi} \sim \mathrm{Bin}(n\_{0i}, \mathrm{expit}(\mu_B +
\theta\_{Bi})),\$\$ \$\$(\theta\_{Ai}, \theta\_{Bi})^\top \sim
N_2\Big(0, \Sigma = \begin{pmatrix} \sigma_A^2 & \rho \sigma_A \sigma_B
\\ \rho \sigma_A \sigma_B & \sigma_B^2 \end{pmatrix}\Big)\$\$ (eq.
21.7-21.8 without covariates), independent over studies. The marginal
log-likelihood \$\$\ell = \sum_i \log \int\\\\\int f(\mathrm{TP}\_i \mid
a) f(\mathrm{TN}\_i \mid b) \\ \phi_2(a, b; \Sigma) \\ da \\ db\$\$ is
maximised over \\(\mu_A, \mu_B, \log\sigma_A, \log\sigma_B,
\operatorname{atanh}\rho)\\ by BFGS (`optim`, relative tolerance 1e-12,
at most 500 iterations). Each integral is computed by adaptive
Gauss-Hermite quadrature: the integrand's log is maximised in \\(a, b)\\
by Newton's method, and the `nq` by `nq` product rule is centred at that
mode and scaled by the Cholesky factor of the inverse negative Hessian
there (Pinheiro and Bates 1995); `nq = 1` is the Laplace approximation.
Standard errors come from the inverse of the numerically differentiated
Hessian (`optimHess`) on the transformed scale; `NA` when it is not
positive definite (for example a variance at its boundary 0). The
summary sensitivity and specificity are \\\mathrm{expit}(\hat\mu_A)\\
and \\\mathrm{expit}(\hat\mu_B)\\, the medians of the study-level values
(not their means), with Wald intervals \\\mathrm{expit}(\hat\mu \pm
z\_{(1 + \mathrm{level})/2} \\ \mathrm{se})\\. The likelihood ratios are
\\\mathrm{LR}^+ = \mathrm{Se} / (1 - \mathrm{Sp})\\ and \\\mathrm{LR}^-
= (1 - \mathrm{Se}) / \mathrm{Sp}\\ at the summary point, each with an
interval by the delta method on the log scale: the bounds are the ratio
times and divided by `exp(z * v)`, where `v` is the standard error of
the ratio's logarithm, computed from the gradient `g` of the logarithm
and the covariance `V` as `sqrt(g' V g)`. The gradient is taken on the
scale the covariance is held in, which differs between the two fits
here: the logit scale for `"ml"`, the probability scale for `"np"`. A
ratio whose sensitivity or specificity sits at the edge of the unit
interval has no finite interval, and its bounds are `NA`. With few
studies these intervals are too short: where sensitivity and specificity
differed between studies (standard deviation 0.4 on the logit scale),
intervals at 0.95 held the true ratio in 0.89 to 0.93 of simulated
analyses of 5 studies and 0.91 to 0.93 of 10 for `"ml"`, and in 0.86 and
0.88 for `"np"`, which assumes that studies do not differ (dev/dtcov.R).
The composite likelihood of Chen et al. (eq. 21.9-21.10), covariates,
prediction regions and summary ROC curves are not provided.

## Nonparametric estimator (method = "np")

Pooled proportions (eq. 21.12) \\\widehat{\mathrm{Se}} = \mathrm{TP} /
n_1\\ and \\\widehat{\mathrm{Sp}} = \mathrm{TN} / n_0\\ (totals over
studies), and (eq. 21.13-21.15) \$\$\hat V = \frac{m^2}{m - 1} \sum_i
(Y_i - S_i)(Y_i - S_i)^\top, \quad Y_i =
\Big(\frac{\mathrm{TP}\_i}{n_1}, \frac{\mathrm{TN}\_i}{n_0}\Big), \quad
S_i = \Big(\frac{n\_{1i}}{n_1^2} \mathrm{TP}, \frac{n\_{0i}}{n_0^2}
\mathrm{TN}\Big),\$\$ the estimated covariance of
\\\sqrt{m}(\widehat{\mathrm{Se}} - \mathrm{Se}, \widehat{\mathrm{Sp}} -
\mathrm{Sp})\\. Standard errors are \\\sqrt{\hat V\_{jj} / m}\\, the
intervals Wald intervals on the probability scale cut to \\\[0, 1\]\\,
asymptotic in the number of studies. The estimator assumes one
sensitivity and one specificity common to all studies (no
heterogeneity); the covariance allows for correlation within studies.

## References

Liu, A. J., Kafadar, K., Garrett, B. L. and Yaffe, J. (2020). Bringing
new statistical approaches to eyewitness evidence. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, 499-539. Chapman and Hall/CRC, Boca Raton. Section 21.4.
[doi:10.1201/9780367527709-21](https://doi.org/10.1201/9780367527709-21)

Reitsma, J. B., Glas, A. S., Rutjes, A. W. S., Scholten, R. J. P. M.,
Bossuyt, P. M. and Zwinderman, A. H. (2005). Bivariate analysis of
sensitivity and specificity produces informative summary measures in
diagnostic reviews. *Journal of Clinical Epidemiology*, 58(10), 982-990.
[doi:10.1016/j.jclinepi.2005.02.022](https://doi.org/10.1016/j.jclinepi.2005.02.022)

Chu, H. and Cole, S. R. (2006). Bivariate meta-analysis of sensitivity
and specificity with sparse data: a generalized linear mixed model
approach. *Journal of Clinical Epidemiology*, 59(12), 1331-1332.
[doi:10.1016/j.jclinepi.2006.06.011](https://doi.org/10.1016/j.jclinepi.2006.06.011)

Zapf, A., Hoyer, A., Kramer, K. and Kuss, O. (2015). Nonparametric
meta-analysis for diagnostic accuracy studies. *Statistics in Medicine*,
34(29), 3831-3841.
[doi:10.1002/sim.6583](https://doi.org/10.1002/sim.6583)

Pinheiro, J. C. and Bates, D. M. (1995). Approximations to the
log-likelihood function in the nonlinear mixed-effects model. *Journal
of Computational and Graphical Statistics*, 4(1), 12-35.
[doi:10.1080/10618600.1995.10474663](https://doi.org/10.1080/10618600.1995.10474663)

## See also

[`lnroc()`](https://rootcoder007.github.io/crimlab/reference/lnroc.md),
[`smlci()`](https://rootcoder007.github.io/crimlab/reference/smlci.md),
[`ewacc()`](https://rootcoder007.github.io/crimlab/reference/ewacc.md)

## Examples

``` r
tp <- c(46, 23, 73, 59, 67, 29, 30, 58)
fn <- c(16, 9, 13, 12, 9, 16, 20, 14)
tn <- c(79, 66, 82, 85, 79, 49, 48, 31)
fp <- c(32, 11, 19, 20, 27, 19, 5, 18)
dtamet(tp, fn, tn, fp, nq = 5)$se
#>       est        lo        hi     sterr 
#> 0.7741396 0.7030109 0.8322968 0.1888598 
dtamet(tp, fn, tn, fp, method = "np")$sp
#>        est         lo         hi      sterr 
#> 0.77462687 0.72653070 0.82272303 0.02453931 
```
