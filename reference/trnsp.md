# Transport a trial's effect to a target population

The average treatment effect of a randomised trial carried over to a
target population whose covariates differ from the trial's, by the
outcome model and by inverse odds weighting (Dahabreh et al. 2020;
Westreich et al. 2017). The data hold the trial's units (`s = 1`), with
outcome and treatment, and a sample of the target (`s = 0`), with the
covariates only; `y` and `d` are not read outside the trial and may be
`NA` there.

## Usage

``` r
trnsp(
  data,
  y,
  d,
  s,
  x,
  target = c("transport", "generalize"),
  trim = 0,
  nboot = 200,
  level = 0.95,
  seed = NULL
)

# S3 method for class 'trnsp'
print(x, ...)
```

## Arguments

- data:

  A data frame, one row per unit of the trial or the target.

- y:

  The name of the outcome column (numbers; read in the trial).

- d:

  The name of the treatment column: 0 or 1 in the trial, both present.

- s:

  The name of the column marking the trial's units: 1 in the trial, 0
  outside it (or `TRUE`, `FALSE`), both present.

- x:

  The names of the covariate columns (numbers), complete in every row;
  for [`print()`](https://rdrr.io/r/base/print.html), an object of class
  `trnsp`.

- target:

  `"transport"` or `"generalize"` (default `"transport"`).

- trim:

  The bound of the sampling scores, from 0 to below 0.5 (default 0).

- nboot:

  The bootstrap draws: a whole number from 0 (no standard errors) to
  100000 (default 200).

- level:

  The level of the intervals: one number strictly between 0 and 1.
  Default 0.95.

- seed:

  `NULL` (drawn from R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it) or a
  whole number from 0 to 2147483647; not used without draws.

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html).

## Value

An object of class `trnsp`, a list: `tab`, a data frame with rows `om`
and `iow` (`method`, `est`, `se`, `lo`, `hi`); `ps` and `w`, the
sampling scores and weights of every row; `draws` (a matrix, `NA` for a
draw left out); `nfail`; and `target`, `nboot`, `level`, `seed`.

## Details

The target \\\mathcal{T}\\ is the rows outside the trial
(`target = "transport"`) or all rows, trial included (`"generalize"`).
With \\\hat\mu_a(x)\\ the least-squares fit of the outcome on an
intercept and `x` in arm \\a\\ of the trial, the outcome-model estimate
is \$\$\hat\tau\_{om} = \frac{1}{\|\mathcal{T}\|} \sum\_{i \in
\mathcal{T}} \\\hat\mu_1(x_i) - \hat\mu_0(x_i)\\.\$\$ Inverse odds
weighting gives each trial unit the weight of
[`gensw()`](https://rootcoder007.github.io/crimlab/reference/gensw.md),
\\w_i = (1 - p_i) / p_i\\ to transport and \\1 / p_i\\ to generalise,
with \\p_i\\ the logistic sampling score (the probability of being in
the trial given `x`) trimmed to \\\[\mathrm{trim}, 1 -
\mathrm{trim}\]\\, and takes the difference of the arms' weighted means
(Tipton and Hartman 2023, eq. 3.10): \$\$\hat\tau\_{iow} =
\frac{\sum\_{s_i = 1, d_i = 1} w_i y_i}{\sum\_{s_i = 1, d_i = 1} w_i} -
\frac{\sum\_{s_i = 1, d_i = 0} w_i y_i}{\sum\_{s_i = 1, d_i = 0}
w_i}.\$\$ The first is right when the outcome model is (here linear in
`x` within each arm), the second when the sampling model is. Both need
every target unit to resemble some trial units (positivity: no \\p_i\\
near 0) and the effect to depend on no covariate missing from `x`.
Standard errors are the standard deviations (on \\B - 1\\) of the
estimates over \\B\\ = `nboot` bootstrap draws of the rows within the
trial and within the rest, a draw whose fit fails left out (`nfail`);
intervals are \\\hat\tau \pm z\_{1 - \alpha/2}\\ \mathrm{se}\\, with
\\1 - \alpha\\ the `level`. The estimate is an average effect for the
target population, not the effect for any one person in it.

Errors: columns that do not exist, are not numbers, or repeat; `s` not 0
or 1, or not marking units both in and out of the trial; `y` or `d`
missing in the trial; `d` not 0 or 1 in the trial, or with one arm only;
covariates missing; `trim` not from 0 to below 0.5; `nboot` or `seed`
out of range; a fit that fails on the data.

**Notation.** Rows \\i\\ with \\s_i \in \\0, 1\\\\ (in the trial),
covariates \\x_i\\, and in the trial treatment \\d_i\\ and outcome
\\y_i\\; the estimand is \\\tau = E\[Y(1) - Y(0) \mid i \in
\mathcal{T}\]\\.

**Algorithm.** Closed-form least squares per arm; the sampling score by
logistic regression as in
[`gensw()`](https://rootcoder007.github.io/crimlab/reference/gensw.md);
the stratified bootstrap draws from `seed`.

**Assumptions.** As stated above: randomisation within the trial,
exchangeability of trial and target given \\x\\ (no effect modifier left
out), positivity, and the working model of each estimator.

## References

Dahabreh, I. J., Robertson, S. E., Steingrimsson, J. A., Stuart, E. A.
and Hernan, M. A. (2020). Extending inferences from a randomized trial
to a new target population. *Statistics in Medicine*, 39(14), 1999-2014.
[doi:10.1002/sim.8426](https://doi.org/10.1002/sim.8426)

Westreich, D., Edwards, J. K., Lesko, C. R., Stuart, E. and Cole, S. R.
(2017). Transportability of trial results using inverse odds of sampling
weights. *American Journal of Epidemiology*, 186(8), 1010-1014.
[doi:10.1093/aje/kwx164](https://doi.org/10.1093/aje/kwx164)

Tipton, E. and Hartman, E. (2023). Generalizability and
transportability. In Zubizarreta, J. R., Stuart, E. A., Small, D. S. and
Rosenbaum, P. R. (eds), *Handbook of Matching and Weighting Adjustments
for Causal Inference*, ch. 3. Chapman and Hall/CRC.
[doi:10.1201/9781003102670](https://doi.org/10.1201/9781003102670)

## Examples

``` r
set.seed(9)
n <- 600
d <- data.frame(age = rnorm(n, 35, 10))
d$s <- rbinom(n, 1, plogis(-0.05 * (d$age - 35)))
d$t <- ifelse(d$s == 1, rbinom(n, 1, 0.5), NA)
d$y <- ifelse(d$s == 1, 0.5 * d$t + 0.02 * d$t * d$age + rnorm(n), NA)
trnsp(d, "y", "t", "s", "age", nboot = 100, seed = 1)
#> trnsp: the trial's effect transported to the rows outside it, 100 bootstrap draws (0 failed)
#>  method   est     se     lo    hi
#>      om 1.182 0.1282 0.9308 1.433
#>     iow 1.197 0.1288 0.9442 1.449
```
