# Budget and cost curves of a treatment rule

Traces what a rule that treats rows in order of a priority gains as more
rows are treated or more money is spent: the cumulative gain (the sum of
the doubly robust effect scores of the rows treated, per row of the
data) against the share treated and against the cumulative cost, with
half-sample bootstrap bands, and the area between the normalised cost
curve and the diagonal (Sun, Du and Wager 2021; Golub Capital Social
Impact Lab 2023, sec. 6.5). When costs differ between rows, ranking by
predicted effect per unit of predicted cost spends a budget best: pass
that ratio as `pri`.

## Usage

``` r
cstcrv(
  pri,
  y = NULL,
  d = NULL,
  m1 = NULL,
  m0 = NULL,
  ps = NULL,
  score = NULL,
  cost = 1,
  q = seq(0.1, 1, 0.1),
  nboot = 200,
  seed = 1,
  level = 0.95
)

# S3 method for class 'cstcrv'
print(x, ...)

# S3 method for class 'cstcrv'
plot(x, by = c("cost", "share"), ...)
```

## Arguments

- pri:

  The priority of each row: larger is treated first (for a budget, the
  predicted effect over the predicted cost).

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

- cost:

  The cost of treating each row, or a score of it: one number for every
  row or one per row, none negative. Default `1`.

- q:

  The shares treated at which the curve is reported: above 0, at most 1.
  Default `seq(0.1, 1, 0.1)`.

- nboot:

  The half-sample replicates: a whole number, 0 or 1 for no standard
  errors. Default `200`.

- seed:

  The seed of the replicates; the random number state is restored
  afterwards. Default `1`.

- level:

  The level of the intervals: above 0, below 1. Default 0.95.

- x:

  A result of `cstcrv()`.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  graphical parameters passed on.

- by:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): `"cost"`
  to draw the gain against the cumulative cost (the default), `"share"`
  against the share treated.

## Value

An object of class `cstcrv`, a list: `curve`, a data frame with a row
per share: `q`, `cost` (cumulative cost per row of the data), `cse` (its
standard error), `gain` (cumulative gain per row), `se`, `lo`, `hi`;
`est`, a data frame with the row `area`: `term`, `est`, `se`, `lo`,
`hi`, `z`, `p`; `tot`, the mean score (`gain`) and the mean cost
(`cost`); `n`; `nboot`; `level`.

## Details

The priority must be fitted on rows other than those evaluated (the
function cannot check this). The function does not fit the rule, the
effects or the costs, and does not choose the budget. With one cost for
every row the cost curve is the Qini curve of
[`ratetc()`](https://rootcoder007.github.io/crimlab/reference/ratetc.md).

## Setting and notation

Row \\i\\ has covariates \\X_i\\, potential outcomes \\Y_i(0), Y_i(1)\\
(SUTVA), a cost of treatment \\C_i \ge 0\\ and a priority \\S_i =
S(X_i)\\ with distribution function \\F_S\\. Treating the share \\u\\ of
highest priority gains and costs, per row of the population, \$\$G(u) =
E\[\\Y_i(1) - Y_i(0)\\\\ 1\\F_S(S_i) \ge 1 - u\\\], \quad K(u) =
E\[C_i\\ 1\\F_S(S_i) \ge 1 - u\\\].\$\$ The cost curve is the path
\\(K(u), G(u))\\; a rule is better the higher its curve at a given
spend. Under a budget \\B\\ the rule treats up to the share \\u_B\\ with
\\K(u_B) = B\\; Sun, Du and Wager (2021) show that the ranking \\S(x) =
\tau(x) / \gamma(x)\\, effect over expected cost \\\gamma(x) = E\[C_i
\mid X_i = x\]\\, maximises the gain for every budget. The area \$\$A =
\int_0^1 \left\\\frac{G(u)}{G(1)} - \frac{K(u)}{K(1)} \right\\
d\\\frac{K(u)}{K(1)}\$\$ between the normalised curve and the diagonal
(the curve of a rule that ignores the covariates) summarises it: above 0
when the rule buys gain faster than at random.

## Estimator

With effect scores \\\hat\Gamma_i\\ (see
[`blproj()`](https://rootcoder007.github.io/crimlab/reference/blproj.md))
and costs \\c_i\\ sorted by decreasing priority (rows of equal priority
each given the means of their tie), \$\$\hat G(j / n) = \frac{1}{n}
\sum\_{i \le j} \hat\Gamma\_{(i)}, \quad \hat K(j / n) = \frac{1}{n}
\sum\_{i \le j} c\_{(i)},\$\$ interpolated within the next row at a
share \\u\\ of `q` that is not a multiple of \\1 / n\\, as the TOC of
[`ratetc()`](https://rootcoder007.github.io/crimlab/reference/ratetc.md).
The area is the trapezoid rule over the points \\(x_j, y_j) = (\hat K(j
/ n) / \hat K(1), \hat G(j / n) / \hat G(1))\\, \\j = 0, \dots, n\\:
\$\$\hat A = \sum\_{j = 1}^n (x_j - x\_{j - 1})\\ \frac{y_j + y\_{j -
1}}{2} - \frac{1}{2}.\$\$ With equal costs and no ties \\\hat A\\ is the
Qini coefficient of
[`ratetc()`](https://rootcoder007.github.io/crimlab/reference/ratetc.md)
over the mean score. The normalisation by \\\hat G(1)\\, the mean score,
makes the area unstable when the average effect is near 0; the curve
itself is not normalised.

`cost` is the cost of treating each row when it is known for every row.
When the cost is seen only for treated rows (it depends on their
take-up), pass a score whose expectation given \\X_i\\ is
\\\gamma(X_i)\\, such as the inverse-probability weighted \\D_i C_i /
e(X_i)\\ the tutorial uses.

## Standard errors, intervals and test

As in
[`ratetc()`](https://rootcoder007.github.io/crimlab/reference/ratetc.md):
`nboot` half-samples of \\\lfloor n / 2 \rfloor\\ rows without
replacement, the standard error the standard deviation of the
replicates, normal intervals; for the area, `z` and the two-sided normal
`p` of \\H_0: A = 0\\. The bands are pointwise, for the gain at a fixed
share. Validity needs unconfoundedness, overlap, cross-fitted nuisances
and a priority fitted on other rows.

## Algorithm

\(1\) The scores (or `score`) and costs; (2) the rows ordered by
decreasing priority with ties averaged; (3) the cumulative sums, the
curves at `q` by interpolation and the trapezoid area; (4) the same on
`nboot` half-samples drawn at `seed`. \\O(n \log n)\\ per replicate.

## Assumptions

Unconfoundedness, overlap, independent rows, nuisances cross-fitted and
a priority fitted on other rows; costs known (or estimated without bias)
for every row. The half-sample standard error is for a sample of size
\\n\\ by the scaling of the half-sample bootstrap; it ignores the error
of the fitted priority.

## Edge cases

Missing values are refused, as are negative costs and a total cost of 0,
and fewer than four rows. A mean score of exactly 0 gives an area that
is not a number. Constant priorities give the diagonal (area 0).

## References

Sun, H., Du, S. and Wager, S. (2021). Treatment allocation under
uncertain costs. arXiv:2103.11066v1.
[doi:10.48550/arXiv.2103.11066](https://doi.org/10.48550/arXiv.2103.11066)

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## See also

[`ratetc()`](https://rootcoder007.github.io/crimlab/reference/ratetc.md),
[`polval()`](https://rootcoder007.github.io/crimlab/reference/polval.md),
[`poltr()`](https://rootcoder007.github.io/crimlab/reference/poltr.md),
[`cfrst()`](https://rootcoder007.github.io/crimlab/reference/cfrst.md).

## Examples

``` r
set.seed(7)
n <- 500
x <- runif(n)
d <- rbinom(n, 1, 0.5)
y <- d * 2 * x + rnorm(n)
cost <- 1 + 3 * (x > 0.7)
r <- cstcrv(pri = 2 * x / cost, y, d, m1 = 1, m0 = 0, ps = 0.5,
            cost = cost, nboot = 50)
r
#> cstcrv: gain and cost of treating by priority, 500 rows, 50 half-sample replicates
#>    q  cost     cse   gain      se      lo     hi
#>  0.1 0.100 0.00000 0.1051 0.02609 0.05401 0.1563
#>  0.2 0.200 0.00000 0.1784 0.03261 0.11450 0.2423
#>  0.3 0.300 0.00000 0.2841 0.05067 0.18477 0.3834
#>  0.4 0.400 0.00000 0.3431 0.04916 0.24680 0.4395
#>  0.5 0.584 0.04682 0.4481 0.06131 0.32791 0.5682
#>  0.6 0.960 0.05649 0.5668 0.07673 0.41637 0.7171
#>  0.7 1.312 0.05824 0.6965 0.07900 0.54167 0.8513
#>  0.8 1.610 0.05570 0.8065 0.09483 0.62068 0.9924
#>  0.9 1.836 0.05410 0.8835 0.10312 0.68138 1.0856
#>  1.0 1.936 0.05410 0.8967 0.10497 0.69099 1.1025
#>  term    est      se      lo     hi     z        p
#>  area 0.1157 0.03492 0.04721 0.1841 3.312 0.000927
plot(r)
```
