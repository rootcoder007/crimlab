# Training, evaluation and test sets

Deals \\n\\ rows at random into three disjoint sets: training data to
fit a learner, evaluation data to tune it (choose its complexity), and
test data, used once, to estimate the error of the forecasts of the
tuned learner (Berk 2016, ch. 1). Within strata when `strata` is given,
so that each stratum (for example the outcome class, or the court) is
split in the same shares.

## Usage

``` r
tvtspl(n, frac = c(0.5, 0.25, 0.25), strata = NULL, seed = 1)

# S3 method for class 'tvtspl'
print(x, ...)
```

## Arguments

- n:

  The number of rows: one whole number, at least 3.

- frac:

  The shares of the training, evaluation and test sets: three numbers,
  the first positive, none negative (scaled to sum 1). Default
  `c(0.5, 0.25, 0.25)`.

- strata:

  `NULL` (default; one stratum), or one value per row (factor, text or
  numbers): each stratum is split in the shares `frac`. No missing
  values.

- seed:

  The seed of the draws: one whole number from 0 to 2147483647 (default
  1).

- x:

  A `tvtspl` object (for
  [`print()`](https://rdrr.io/r/base/print.html)).

- ...:

  Not used.

## Value

An object of class `tvtspl`, a list: `set`, a factor with levels
`train`, `eval`, `test`, one value per row; `idx`, a list of the row
numbers of each set; `count`, the sizes of the three sets; `frac`, the
shares used (summing to 1).
[`print()`](https://rdrr.io/r/base/print.html) returns its argument
invisibly.

## Setting and definition

Rows \\i = 1, \dots, n\\, shares \\f = (f_1, f_2, f_3)\\ scaled to sum
to one, strata \\h\\ with \\m_h\\ rows (one stratum when `strata` is
`NULL`). In stratum \\h\\ the rows are put in a random order \\\pi_h\\;
with \\r(v) = \lfloor v + 1/2 \rfloor\\, \$\$c_1 = r(f_1 m_h), \quad c_2
= r((f_1 + f_2) m_h),\$\$ the rows \\\pi_h(1), \dots, \pi_h(c_1)\\ form
the training set, \\\pi_h(c_1 + 1), \dots, \pi_h(c_2)\\ the evaluation
set and the rest the test set. Each set holds a simple random sample
(without replacement) of each stratum, of fixed size.

## Algorithm

One generator, seeded with `seed`, draws the strata in increasing order
of their codes (the sorted distinct values of `strata`); each
permutation is the one `sample.int(m_h)` draws in R: with
`set.seed(seed)` and
`RNGkind("Mersenne-Twister", "Inversion", "Rejection")`, R's defaults,
`sample.int(n)` without strata gives the same order (tested). The
generator is the compiled one: R's random state is neither read nor
changed. Time \\O(n \log n)\\.

## Assumptions and what is not done

The three sets estimate the same population only when rows are
exchangeable; rows that are not independent (several arrests of one
person, several calls at one address) belong in one set, which this
split does not ensure: split the persons, then expand. A share of 0 for
evaluation or test leaves that set empty. Berk's advice is that the test
set be used once, after all tuning; nothing here enforces it.
Cross-validation (`fold` of the learners,
[`lrncmp()`](https://rootcoder007.github.io/crimlab/reference/lrncmp.md))
uses the data more fully when \\n\\ is small.

## References

Berk, R. A. (2016). *Statistical Learning from a Regression
Perspective*, 2nd ed. Springer, Cham, ch. 1, pp. 1-53.
[doi:10.1007/978-3-319-44048-4](https://doi.org/10.1007/978-3-319-44048-4)

Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of
Statistical Learning*, 2nd ed. Springer, New York, ch. 7.
[doi:10.1007/978-0-387-84858-7](https://doi.org/10.1007/978-0-387-84858-7)

## See also

[`lrncmp()`](https://rootcoder007.github.io/crimlab/reference/lrncmp.md)
for nested cross-validation,
[`strsmp()`](https://rootcoder007.github.io/crimlab/reference/strsmp.md).

## Examples

``` r
s <- tvtspl(20, c(0.5, 0.25, 0.25), seed = 3)
s$count
#> train  eval  test 
#>    10     5     5 
table(s$set, rep(c("a", "b"), 10))
#>        
#>         a b
#>   train 5 5
#>   eval  2 3
#>   test  3 2
tvtspl(20, strata = rep(c("a", "b"), 10), seed = 3)$count
#> train  eval  test 
#>    10     6     4 
```
