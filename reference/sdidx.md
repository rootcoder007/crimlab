# Synthetic difference in differences

The estimator of Arkhangelsky et al. (2021) for units adopting a policy
in one period: comparison units weighted so that their path before
adoption parallels the treated units', periods before adoption weighted
so that they predict the comparison units' level after, and the
difference in differences taken with both weights.

## Usage

``` r
sdidx(y, unit, time, first, reps = 200, seed = NULL, level = 0.95)
```

## Arguments

- y:

  The outcome: finite numbers, one per row (counts from 0 for
  `fam = "pois"` or `"nb"`).

- unit:

  The unit of each row: labels.

- time:

  The period of each row: numbers; a balanced panel.

- first:

  The period each row's unit is first treated, one period for every
  treated unit; `NA`, 0 or `Inf` for the comparison units.

- reps:

  The placebo draws: a whole number, at least 2 (default 200).

- seed:

  The seed of the placebo draws: `NULL` to draw it from R's generator,
  or a whole number from 0.

- level:

  The confidence level of the normal interval. Default `0.95`.

## Value

An object of class `sdidx`, a list: `est` (`est`, `se`, `lo`, `hi`);
`mthd` (`"placebo"` or `"jackknife"`); `unitw` (`unit`, `w`); `timew`
(`time`, `w`); `path` (`time`, `treated`, the treated mean, and `synth`,
the weighted comparison units); `level`.

## Details

With \\N_0\\ comparison units, \\N_1\\ treated, \\T_0\\ periods before
adoption and \\T_1\\ after, \\\bar y\_{1t}\\ the treated units' mean in
period \\t\\ and \\y\_{jt}\\ comparison unit \\j\\'s outcome, the unit
weights solve \$\$(\hat\omega_0, \hat\omega) = \arg\min \frac{1}{T_0}
\sum\_{t \le T_0} \Big(\omega_0 + \sum_j \omega_j y\_{jt} - \bar
y\_{1t}\Big)^2 + \zeta^2 \\\omega\\^2, \qquad \zeta = (N_1 T_1)^{1/4}
\hat\sigma,\$\$ over \\\omega\\ on the simplex (\\\omega_j \ge 0\\,
\\\sum_j \omega_j = 1\\) with a free intercept \\\omega_0\\, and
\\\hat\sigma\\ the standard deviation (on \\N_0 (T_0 - 1) - 1\\) of the
comparison units' first differences before adoption. The time weights
solve the same problem across comparison units, predicting each unit's
mean after adoption \\\bar y\_{j,post}\\ from its periods before:
\$\$\min \frac{1}{N_0} \sum_j \Big(\lambda_0 + \sum\_{t \le T_0}
\lambda_t y\_{jt} - \bar y\_{j,post}\Big)^2 + \zeta\_\lambda^2
\\\lambda\\^2, \qquad \zeta\_\lambda = 10^{-6} \hat\sigma,\$\$ over
\\\lambda\\ on the simplex. The estimate is \$\$\hat\tau = \Big(\bar
y\_{1,post} - \sum_t \hat\lambda_t \bar y\_{1t}\Big) - \sum_j
\hat\omega_j \Big(\bar y\_{j,post} - \sum_t \hat\lambda_t
y\_{jt}\Big).\$\$ The weights are the exact solutions of these convex
problems (Wolfe's minimum-norm point); the 'synthdid' package runs
Frank-Wolfe steps and then sparsifies, so its estimate differs slightly.

The standard error is the placebo one when one unit is treated
(Arkhangelsky et al. 2021, algorithm 4): a comparison unit drawn at
random is treated as if adopting, the rest its comparison, the weights
solved again, \\B\\ = `reps` times, and \\\mathrm{se} = \\(B -
1)/B\\^{1/2} s_B\\, with \\s_B\\ the standard deviation of the placebo
estimates (draws whose weights fail are dropped). Otherwise it is the
jackknife over the \\N = N_0 + N_1\\ units with the weights held
(algorithm 3): dropping unit \\i\\, renormalising the remaining
\\\hat\omega\\, gives \\\hat\tau\_{(i)}\\, and \\\mathrm{se}^2 =
\frac{N - 1}{N} \sum_i (\hat\tau\_{(i)} - \bar\tau)^2\\; `NA` when one
comparison unit carries all the weight. The interval is \\\hat\tau \pm
z\_{1 - \alpha/2} \mathrm{se}\\, with \\1 - \alpha\\ the `level`. The
placebo standard error assumes the comparison units are exchangeable
with the treated one; with few comparison units it is rough.

Errors: an unbalanced panel; no treated unit; treated units with
different adoption periods; fewer than two comparison units; an adoption
period that is not a period of `time` after the first; weights that
cannot be solved; `reps` not a whole number from 2; `level` outside 0 to
1.

**Notation.** As in the displays above: \\N_0\\, \\N_1\\, \\T_0\\,
\\T_1\\, unit weights \\\omega\\, time weights \\\lambda\\.

**Algorithm.** Both weight problems are penalised least squares over a
simplex with a free intercept, solved exactly by Wolfe's minimum-norm
point as stated above. The placebo replicates use the package's
generator from `seed`.

**Assumptions.** Arkhangelsky et al. (2021): a latent factor structure
for the untreated outcomes, adoption at one period, no spillover; the
standard errors are asymptotic, and the placebo one needs exchangeable
units.

## Worked example

The Golub Capital Social Impact Lab (2023, ch. 7) compares difference in
differences, synthetic control and synthetic difference in differences
on the California tobacco panel; its synthetic difference-in-differences
estimate (sec. 7.2.4.1) is -15.604, and `sdidx()` gives -15.605 on the
same panel (placebo standard errors from 50 replicates, seed 1).

## References

Arkhangelsky, D., Athey, S., Hirshberg, D. A., Imbens, G. W. and Wager,
S. (2021). Synthetic difference-in-differences. *American Economic
Review*, 111(12), 4088-4118.
[doi:10.1257/aer.20190159](https://doi.org/10.1257/aer.20190159)

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## See also

[`synthc()`](https://rootcoder007.github.io/crimlab/reference/synthc.md)
for one treated unit with a placebo test,
[`stgdid()`](https://rootcoder007.github.io/crimlab/reference/stgdid.md)
for adoption at different times.

## Examples

``` r
d <- expand.grid(year = 2010:2024, town = LETTERS[1:10])
i <- match(d$town, LETTERS)
d$first <- ifelse(i <= 3, 2019, NA)
d$rate <- 20 + i + (d$year - 2010) * (0.2 + i / 20) +
  sin(seq_len(150)) - 3 * (i <= 3 & d$year >= 2019)
sdidx(d$rate, d$town, d$year, d$first)
#> sdidx: standard error by jackknife
#>        est        se        lo        hi
#>  -4.019258 0.2406598 -4.490942 -3.547573
```
