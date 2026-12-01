# Rank-weighted average treatment effects: TOC, AUTOC and Qini

Measures how well a prioritisation rule ranks the rows by their
treatment effect (Yadlowsky et al. 2025): the targeting operator
characteristic (TOC) curve gives the average effect among the top share
of rows by priority less the average effect of all; its area (AUTOC) and
its area weighted by the share (the Qini coefficient) are rank-weighted
average treatment effects (RATE). Effects come from doubly robust (AIPW)
scores, standard errors from half-sample bootstraps. A RATE above 0 says
the rule ranks rows with larger effects first; a RATE of 0 that it does
no better than chance.

## Usage

``` r
ratetc(
  pri,
  y = NULL,
  d = NULL,
  m1 = NULL,
  m0 = NULL,
  ps = NULL,
  score = NULL,
  q = seq(0.1, 1, 0.1),
  nboot = 200,
  seed = 1,
  level = 0.95
)

# S3 method for class 'ratetc'
print(x, ...)

# S3 method for class 'ratetc'
plot(x, ...)
```

## Arguments

- pri:

  The priority of each row: larger is treated first.

- y:

  The outcome: one finite number per row. Not needed with `score`.

- d:

  The treatment received: 0 or 1 per row. Not needed with `score`.

- m1:

  The predicted outcome of each row if treated.

- m0:

  The predicted outcome of each row if untreated.

- ps:

  The probability of treatment of each row (one number for a trial),
  above 0 and below 1.

- score:

  `NULL` (the scores are formed from `y`, `d`, `m1`, `m0` and `ps`), or
  the doubly robust scores: a matrix of two columns (untreated,
  treated), the vector of their differences, or the result of
  [`dmlx()`](https://rootcoder007.github.io/crimlab/reference/dmlx.md)
  with `arm = TRUE` (its `score`).

- q:

  The shares at which the TOC is reported: above 0, at most 1. Default
  `seq(0.1, 1, 0.1)`.

- nboot:

  The half-sample replicates: a whole number, 0 or 1 for no standard
  errors. Default `200`.

- seed:

  The seed of the replicates; the random number state is restored
  afterwards. Default `1`.

- level:

  The level of the intervals: above 0, below 1. Default 0.95.

- x:

  A result of `ratetc()`.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  graphical parameters passed on.

## Value

An object of class `ratetc`, a list: `est`, a data frame with rows
`autoc` and `qini` and columns `term`, `est`, `se`, `lo`, `hi`, `z`,
`p`; `toc`, a data frame with a row per share: `q`, `est`, `se`, `lo`,
`hi`; `ate`, the mean score; `n`; `nboot`; `level`.

## Details

The priorities must come from rows other than those the scores are on (a
rule fitted on a training half and applied to the held-out half, or a
fixed covariate): the function cannot check this, and a rule evaluated
on the rows it was fitted on has an optimistic RATE. It does not fit the
rule or the nuisances.

## Note

The tutorial of the Golub Capital Social Impact Lab (2023, sec. 4.3.5)
prints a RATE of 0.1296 with standard error 0.1262 for its welfare
example (priorities from a causal forest on a random half, evaluated
with a second forest on the other half, default AUTOC). On the same file
and design, this function and `grf::rank_average_treatment_effect.fit()`
both give about 0.065 with a standard error of 0.006, twenty times
smaller than printed: the printed line does not come from that design at
the file's size with a current 'grf'; its cause could not be
established.

## Setting, notation and estimand

Row \\i\\ has covariates \\X_i\\, potential outcomes \\Y_i(0), Y_i(1)\\
(SUTVA) and a priority \\S_i = S(X_i)\\, larger for rows to treat first,
with distribution function \\F_S\\. For a share \\u \in (0, 1\]\\,
\$\$TOC(u) = E\[Y_i(1) - Y_i(0) \mid F_S(S_i) \ge 1 - u\] - E\[Y_i(1) -
Y_i(0)\],\$\$ \$\$AUTOC = \int_0^1 TOC(u)\\ du, \quad QINI = \int_0^1
u\\ TOC(u)\\ du.\$\$ AUTOC weights the rows of highest priority most;
the Qini coefficient weights the shares evenly and is the area between
the Qini curve \\u\\ TOC(u)\\ and 0.

## Estimator

With effect scores \\\hat\Gamma_i\\ (see
[`blproj()`](https://rootcoder007.github.io/crimlab/reference/blproj.md))
sorted by decreasing priority, \\\hat\Gamma\_{(1)}, \dots,
\hat\Gamma\_{(n)}\\, rows of equal priority each given the mean score of
their tie, and \\\bar\Gamma\\ the mean of all, \$\$\widehat{TOC}(j / n)
= \frac{1}{j} \sum\_{i \le j} \hat\Gamma\_{(i)} - \bar\Gamma, \quad
\widehat{AUTOC} = \frac{1}{n} \sum\_{j = 1}^n \widehat{TOC}(j / n),
\quad \widehat{QINI} = \frac{1}{n} \sum\_{j = 1}^n \frac{j}{n}\\
\widehat{TOC}(j / n).\$\$ At a share \\u\\ of `q` with \\k = \lfloor n u
\rfloor\\, the curve interpolates within the next row:
\$\$\widehat{TOC}(u) = \frac{1}{n u} \left\\\sum\_{i \le k}
\hat\Gamma\_{(i)} + (n u - k)\\ \hat\Gamma\_{(k + 1)}\right\\ -
\bar\Gamma.\$\$ These are the estimates of
`grf::rank_average_treatment_effect.fit()` without sample weights or
clusters, which this function does not take.

## Standard errors, intervals and test

Each of `nboot` replicates draws \\\lfloor n / 2 \rfloor\\ rows without
replacement and recomputes every estimate on them; the standard error is
the standard deviation (divisor `nboot` - 1) of the replicates, the
half-sample bootstrap of 'grf' (the spread of estimates on half the rows
around the full-sample estimate approximates the sampling spread of the
full-sample estimate). Intervals are the estimate \\\pm z\_{1 - (1 -
level)/2}\\ \widehat{se}\\; `z` is the estimate over its standard error
and `p` the two-sided normal p-value of \\H_0: RATE = 0\\, asymptotic
(Yadlowsky et al. 2025, for priorities fixed in advance or fitted on
other rows, with cross-fitted nuisances, unconfoundedness and overlap).
With `nboot = 0` no standard errors are given. The bootstrap does not
account for the fitting of the rule.

## Assumptions

The scores estimate \\E\[Y_i(1) - Y_i(0) \mid X_i\]\\ without bias only
under SUTVA, unconfoundedness given \\X_i\\, overlap and cross-fitted
nuisances; the priorities are fixed given the rows evaluated (fitted
elsewhere). The half-sample bootstrap treats the rows as independent
draws; clustered rows need a cluster bootstrap, which is not done.

## Edge cases

Missing values are refused. Constant priorities give a TOC of 0
everywhere (every row is one tie). The estimates do not depend on the
order of the rows. At least four rows are needed for the bootstrap.

## References

Yadlowsky, S., Fleming, S., Shah, N., Brunskill, E. and Wager, S.
(2025). Evaluating treatment prioritization rules via rank-weighted
average treatment effects. *Journal of the American Statistical
Association*, 120(549), 38-51.
[doi:10.1080/01621459.2024.2393466](https://doi.org/10.1080/01621459.2024.2393466)

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## See also

[`cstcrv()`](https://rootcoder007.github.io/crimlab/reference/cstcrv.md)
when costs differ,
[`cateq()`](https://rootcoder007.github.io/crimlab/reference/cateq.md),
[`catcal()`](https://rootcoder007.github.io/crimlab/reference/catcal.md),
[`cfrst()`](https://rootcoder007.github.io/crimlab/reference/cfrst.md)
for a rule,
[`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md).

## Examples

``` r
set.seed(5)
n <- 500
x <- runif(n)
d <- rbinom(n, 1, 0.5)
y <- d * 2 * x + rnorm(n)
r <- ratetc(pri = x, y, d, m1 = 1, m0 = 0, ps = 0.5, nboot = 50)
r
#> ratetc: rank-weighted average treatment effects, 500 rows, 50 half-sample replicates
#>   term    est      se     lo     hi     z         p
#>  autoc 0.3887 0.09973 0.1932 0.5842 3.897 9.721e-05
#>   qini 0.1694 0.03340 0.1039 0.2349 5.071 3.960e-07
plot(r)
```
