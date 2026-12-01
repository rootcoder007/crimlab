# Inverse-variance meta-analysis and weighted analysis of variance

Pools study estimates (log pAUC of lineup procedures, log diagnostic
ratios, log error rates) by inverse-variance weights, fixed or random
effects (DerSimonian-Laird), with the heterogeneity statistics, and,
with moderators, the sequential weighted analysis of variance of Liu et
al. (2020, sec. 21.8, Table 21.5); a forest plot.

## Usage

``` r
pmeta(
  y,
  se = NULL,
  w = NULL,
  mod = NULL,
  ord = 1,
  method = c("fixed", "dl"),
  level = 0.95,
  lab = NULL
)

# S3 method for class 'pmeta'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- y:

  The study estimates: finite numbers, at least two.

- se:

  `NULL`, or the standard errors of `y`: positive numbers.

- w:

  `NULL`, or relative weights (give `se` or `w`, not both): positive
  numbers.

- mod:

  `NULL`, or a data frame of moderators, one row per study: factors,
  character or numeric columns.

- ord:

  With `mod`: 1 (main effects, the default) or 2 (and two-way
  interactions).

- method:

  `"fixed"` (the default) or `"dl"` (random effects; needs `se`).

- level:

  The level of the intervals. Default `0.95`.

- lab:

  `NULL`, or a label per study for the plot.

- x:

  A `pmeta` result.

- ...:

  Further graphical arguments, for `plot.pmeta()`.

- main, col, pal:

  The title, colours and palette, as for the package's other plots, for
  `plot.pmeta()`.

## Value

A list of class `pmeta`: `pool`, a data frame of one row: `est`, `se`,
`lo`, `hi`, `stat`, `p` (the pooled mean without moderators); `het`, a
data frame: `q`, `df`, `p`, `i2`, `tau2` (`NA` with `w`); `coef`, a data
frame `term`, `est`, `se`, `lo`, `hi`; `anova`, a data frame `term`,
`df`, `ss`, `ms`, `stat`, `p` (`NULL` without `mod`), with a residual
row for `test = "F"`; `test`; `method`; `y`, `se`, `w` (the weights
used), `lab`, `level`.

Errors: fewer than two studies; both or neither of `se` and `w`; `"dl"`
with `w`; `mod` not one row per study; a design with no residual degree
of freedom for `test = "F"`.

## Setting and notation

Study estimates \\y_1, \dots, y_k\\. With `se`, \\y_i \sim N(\mu_i,
s_i^2)\\ with known \\s_i\\; the random-effects model adds \\\mu_i \sim
N(x_i^\top \beta, \tau^2)\\. With `w` (relative weights, as the
reciprocal interval lengths of Table 21.4) the variances are \\\sigma^2
/ w_i\\ with \\\sigma^2\\ unknown and estimated from the residuals: a
weighted linear model. \\X\\ is the design of `mod`: an intercept, the
columns of `mod` (factors coded by treatment contrasts, first level the
reference) and, with `ord = 2`, every two-way interaction, in the order
main effects in column order, then pairs (1, 2), (1, 3), ..., (2, 3),
....

## Estimators

Weights \\w_i = 1/(s_i^2 + \hat\tau^2)\\ (\\\hat\tau^2 = 0\\ for
`"fixed"`) or the given `w`; \\\hat\beta = (X^\top W X)^{-1} X^\top W
y\\; without `mod`, \\\hat\mu = \sum w_i y_i / \sum w_i\\.
Heterogeneity, with the fixed-effect weights \\v_i = 1/s_i^2\\: \\Q =
\sum v_i (y_i - \hat y_i)^2\\ on \\k - p\\ degrees of freedom, \\I^2 =
\max\\0, (Q - (k - p))/Q\\\\, and the method-of-moments (DerSimonian and
Laird 1986; Raudenbush 2009 with moderators) \$\$\hat\tau^2 =
\max\left\\0, \frac{Q - (k - p)}{\mathrm{tr}(V) - \mathrm{tr}\\(X^\top V
X)^{-1} X^\top V^2 X\\}\right\\,\$\$ \\V = \mathrm{diag}(v_i)\\, \\p\\
the rank of \\X\\.

## Variances, intervals and tests

With `se`: \\\mathrm{Var}(\hat\beta) = (X^\top W X)^{-1}\\, normal
intervals, and for each term the sequential (type I) sum of squares
\\SS_j = R\_{j-1} - R_j\\, \\R_j = \sum w_i (y_i - \hat y_i^{(j)})^2\\
of the model with the first \\j\\ terms, referred to
\\\chi^2\_{\mathrm{df}\_j}\\ (`test = "chisq"`). With `w`:
\\\hat\sigma^2 = R / (k - p)\\ from the full model,
\\\mathrm{Var}(\hat\beta) = \hat\sigma^2 (X^\top W X)^{-1}\\, t
intervals on \\k - p\\ degrees of freedom, and \\F_j =
(SS_j/\mathrm{df}\_j)/\hat\sigma^2\\ referred to \\F\_{\mathrm{df}\_j,
k - p}\\ (`test = "F"`): the weighted analysis of variance of
[`stats::anova()`](https://rdrr.io/r/stats/anova.html) on
[`stats::lm()`](https://rdrr.io/r/stats/lm.html) with `weights`.
Sequential sums of squares depend on the order of the terms.

Reproduces Liu et al. (2020) Table 21.5 from Table 21.4 (sums of squares
8.03, 2.94, 14.74, 0.60, 10.42, 34.81, residual 7.12 against the printed
8.04, 2.94, 14.72, 0.59, 10.41, 34.80, 7.12, and the same p-values to
rounding: the printed inputs are rounded).

## Algorithm and assumptions

Weighted least squares by the QR decomposition
([`stats::lm.wfit()`](https://rdrr.io/r/stats/lmfit.html)), once per
term for the sequential sums of squares. Independent studies; known
within-study variances with `se` (their estimation error is ignored, as
in all inverse-variance methods); normal random effects for `"dl"`. No
restricted maximum likelihood, no Knapp-Hartung adjustment, no
small-sample correction of \\\tau^2\\.

## References

Liu, A. J., Kafadar, K., Garrett, B. L. and Yaffe, J. (2020). Bringing
new statistical approaches to eyewitness evidence. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, chapter 21, section 21.8, Tables 21.4 and 21.5. Chapman and
Hall/CRC, Boca Raton. ISBN 978-1-138-29540-7.
[doi:10.1201/9780367527709-21](https://doi.org/10.1201/9780367527709-21)

DerSimonian, R. and Laird, N. (1986). Meta-analysis in clinical trials.
*Controlled Clinical Trials*, 7(3), 177-188.
[doi:10.1016/0197-2456(86)90046-2](https://doi.org/10.1016/0197-2456%2886%2990046-2)

Raudenbush, S. W. (2009). Analyzing effect sizes: random-effects models.
In Cooper, H., Hedges, L. V. and Valentine, J. C. (eds.), *The Handbook
of Research Synthesis and Meta-Analysis*, 2nd ed., chapter 16. Russell
Sage Foundation, New York.

## See also

[`dtamet()`](https://rootcoder007.github.io/crimlab/reference/dtamet.md),
[`lnroc()`](https://rootcoder007.github.io/crimlab/reference/lnroc.md).

## Examples

``` r
# Table 21.4: 5 + log(pAUC) of 12 conditions, weights 1 / CI length
y <- c(1.31112, 1.72983, 0.92546, 1.87643, 1.49344, 1.22774, 1.08798,
       1.58875, 1.70316, 0.98262, 0.65719, 1.49344)
w <- c(47.6, 33.3, 55.6, 45.5, 47.6, 47.6, 52.6, 41.7, 38.5, 58.8, 66.7,
       55.6)
m <- data.frame(proc = rep(c("SIM", "Seq2", "Seq5"), each = 4),
                weapon = rep(rep(c("Yes", "No"), each = 2), 3),
                feature = rep(c("Yes", "No"), 6))
pmeta(y, w = w, mod = m, ord = 2)$anova
#>             term df         ss         ms       stat          p
#> 1           proc  2  8.0294728  4.0147364 1.12799139 0.46992671
#> 2         weapon  1  2.9389847  2.9389847 0.82574523 0.45942428
#> 3        feature  1 14.7386258 14.7386258 4.14100487 0.17882986
#> 4    proc:weapon  2  0.5959853  0.2979926 0.08372483 0.92274346
#> 5   proc:feature  2 10.4172426  5.2086213 1.46342858 0.40593830
#> 6 weapon:feature  1 34.8121395 34.8121395 9.78091453 0.08882829
#> 7      Residuals  2  7.1183813  3.5591906         NA         NA
# random effects from standard errors
r <- pmeta(c(0.2, 0.5, 0.1, 0.4), se = c(0.1, 0.2, 0.15, 0.1),
           method = "dl")
r$pool
#>         est         se        lo       hi     stat            p
#> 1 0.2856272 0.08019062 0.1284565 0.442798 3.561853 0.0003682459
op <- par(no.readonly = TRUE)
plot(r)

par(op)
```
