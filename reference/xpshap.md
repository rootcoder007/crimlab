# Sampling Shapley values of single predictions

Shares out one person's prediction among the inputs: the Shapley value
of input `j` is its contribution averaged over every order in which the
inputs could be revealed, the inputs not yet revealed taking values from
the rows of `x` (the reference data). Strumbelj and Kononenko (2014)
estimate it by sampling: each sample draws an order of the inputs and a
row `w` of `x`, and takes the prediction at the person's values on `j`
and the inputs before it (`w`'s on the rest) less the prediction with
`j` too taken from `w`. The value is the mean over `nsamp` samples, its
standard error their standard deviation over `sqrt(nsamp)`. Over all the
inputs the values add up, in expectation, to the person's prediction
less the mean prediction over `x`. In symbols, for sample \\t\\ with
order \\\pi_t\\ and reference row \\w_t\\, let \\b_1\\ take the person's
values on \\j\\ and the inputs before it in \\\pi_t\\ and \\w_t\\'s
elsewhere, and \\b_2\\ the same with \\j\\ from \\w_t\\; then
\$\$\hat\phi_j = \frac{1}{M} \sum\_{t=1}^M \[\hat f(b_1) - \hat
f(b_2)\], \quad se_j = s / \sqrt{M},\$\$ \\M\\ = `nsamp`, \\s\\ the
standard deviation of the \\M\\ differences. The draws of the inputs are
independent, so the values add up to the prediction less the mean
prediction only up to sampling error: the gap has standard error about
\\\sqrt{\sum_j se_j^2}\\ and shrinks as \\1/\sqrt{M}\\ (efficiency holds
exactly for the exact values, a sum over the \\2^p\\ subsets of inputs,
which are not computed). A value describes the tool's arithmetic for
this person, not a reason in the world: correlated inputs share credit
in ways that depend on the reference data.

## Usage

``` r
xpshap(
  x,
  f,
  newx = x[1L, , drop = FALSE],
  y = NULL,
  nsamp = 200,
  seed = 1,
  lctl = list()
)

# S3 method for class 'xpshap'
print(x, ...)
```

## Arguments

- x:

  The reference data: a numeric matrix, its column names those `f` sees,
  no missing values (the rows the learners in `f` are fitted to); for
  [`print()`](https://rdrr.io/r/base/print.html), a result of
  `xpshap()`.

- f:

  The prediction function: a function of a numeric matrix returning one
  finite number per row, or the names of learners of
  [`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md)
  (`"glm"`, `"lasso"`, `"ridge"`, `"enet"`, `"forest"`).

- newx:

  The rows to explain: a numeric matrix with the columns of `x` (by
  default its first row).

- y:

  The outcome at the rows of `x`, needed only to fit the learners named
  in `f` (default `NULL`).

- nsamp:

  The samples of each value: one whole number from 1 (default 200).

- seed:

  The seed of the draws: one number, at least 0 (default 1).

- lctl:

  The settings of the learners named in `f`: a list named by arguments
  of
  [`suplrn()`](https://rootcoder007.github.io/crimlab/reference/suplrn.md)
  (`fam`, `nfold`, `fold`, `disc`, `alpha`, `nlam`, `nfin`, `ntree`,
  `mtry`, `seed`); empty for a function (default
  [`list()`](https://rdrr.io/r/base/list.html)).

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html).

## Value

An object of class `xpshap`, a list: `phi` and `se`, the values and
their standard errors (one row per row of `newx`, one column per input);
`pred`, the prediction at each row of `newx`; `base`, the mean
prediction over the rows of `x`; and `nsamp`.

## Details

The orders and rows are drawn in the compiled core from `seed`, the same
on every platform; `f` is called once on all the rows.

**Notation.** As above: \\M\\ sampled orders and background rows,
\\b_1\\, \\b_2\\ the two hybrid rows of each draw.

**Algorithm.** Monte Carlo over random input orders and rows of `x` (the
compiled core's generator from `seed`), two calls of `f` per draw and
input; the standard error is that of the Monte Carlo mean.

**Assumptions.** The explanation describes the prediction function `f`
on these rows, not the world: it is not causal, and where inputs are
correlated, setting one while holding the others makes rows the data
never contain.

## References

Strumbelj, E. and Kononenko, I. (2014). Explaining prediction models and
individual predictions with feature contributions. *Knowledge and
Information Systems*, 41(3), 647-665.
[doi:10.1007/s10115-013-0679-x](https://doi.org/10.1007/s10115-013-0679-x)

Shapley, L. S. (1953). A value for n-person games. In Kuhn, H. W. and
Tucker, A. W. (eds), *Contributions to the Theory of Games II*, 307-318.
Princeton University Press.
[doi:10.1515/9781400881970-018](https://doi.org/10.1515/9781400881970-018)

## Examples

``` r
set.seed(5)
x <- cbind(prior = rpois(100, 2), age = runif(100, 18, 60))
f <- function(m) plogis(-1 + 0.5 * m[, "prior"] - 0.03 * m[, "age"])
xpshap(x, f, newx = x[1:2, ], nsamp = 100)
#> xpshap: sampling Shapley values, 100 samples each; mean prediction 0.2695
#>        pred       prior         age
#>  0.09888651 -0.10661348 -0.06044138
#>  0.27926231  0.07142368 -0.05804795
```
