# Naive Bayes classifier

Classifies rows by Bayes' rule under the assumption that the predictors
are independent within each class: a normal density per class for a
numeric column, class-conditional shares (with optional Laplace
smoothing) for a categorical one. A baseline for forests and boosting
(James et al. 2021, ch. 4).

## Usage

``` r
nbfit(x, y, laplace = 0, prior = NULL, newx = NULL)

# S3 method for class 'nbfit'
predict(object, newx, ...)

# S3 method for class 'nbfit'
print(x, digits = 4L, ...)
```

## Arguments

- x:

  The predictors: a numeric matrix or a data frame (numeric columns, and
  factor, text or logical columns as categories), no missing values.

- y:

  The class of each row: a factor, or text, logical or numeric values.

- laplace:

  The pseudo-count \\a\\ added to every category count: one number from
  0.

- prior:

  `NULL` for the class shares of `y`, or one probability per class,
  positive and summing to 1.

- newx:

  `NULL`, or rows to forecast, with the columns of `x`.

- object:

  A `nbfit` object.

- ...:

  Not used.

- digits:

  Significant digits printed. Default `4`.

## Value

An object of class `nbfit`, a list: `lev`, `prior`; `tab`, one element
per column: a matrix of class means and standard deviations (numeric) or
of the probabilities \\f\_{kj}(l)\\ (classes by categories); `post` and
`class`, the in-sample posteriors and forecasts; `conf`; with `newx`,
`ppost` and `pred`; `xi`, the columns; `mdl`, the kept model (format
"crimlab model", kind "nbfit": `ncat`, `prior`, `tab` (the tables side
by side, two columns per numeric column), `lev`, `xlev`), from which
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`lrprd()`](https://rootcoder007.github.io/crimlab/reference/lrprd.md),
the command line and Python forecast by the same kernel.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns a list of
`class` and `post`; [`print()`](https://rdrr.io/r/base/print.html)
returns the object invisibly.

## Estimator

For classes \\k\\ with \\n_k\\ rows and prior \\\pi_k\\: \$\$\log P(Y =
k \mid x) = \mathrm{const} + \log \pi_k + \sum_j \log f\_{kj}(x_j)\$\$
with, for a numeric column, \\f\_{kj}\\ the normal density of mean
\\\bar x\_{kj}\\ and standard deviation \\s\_{kj}\\ (divisor \\n_k -
1\\), and for a column of \\L\\ categories \\f\_{kj}(l) = (n\_{kjl} + a)
/ (n_k + L a)\\, \\n\_{kjl}\\ the rows of class \\k\\ in category \\l\\.
The posterior is normalised after subtracting the largest log score; the
forecast is the class of largest posterior (the first among ties). These
are the estimates of `e1071::naiveBayes()`, which, unlike this function,
replaces densities below 0.001 by 0.001.

## Assumptions and failure cases

Independence of the columns within classes rarely holds; the class
forecasts are often good all the same, the probabilities are usually too
extreme (recalibrate them with
[`rcalib()`](https://rootcoder007.github.io/crimlab/reference/rcalib.md)).
A numeric column that is constant within a class (\\s\_{kj} = 0\\) or a
class with one row is refused, naming them; with `laplace = 0` a
category unseen in a class gives that class probability 0. A category of
`newx` not seen in `x` is refused.

## References

James, G., Witten, D., Hastie, T. and Tibshirani, R. (2021). *An
Introduction to Statistical Learning with Applications in R*, 2nd ed.
Springer, New York, ch. 4.
[doi:10.1007/978-1-0716-1418-1](https://doi.org/10.1007/978-1-0716-1418-1)

Hastie, T., Tibshirani, R. and Friedman, J. (2009). *The Elements of
Statistical Learning*, 2nd ed. Springer, New York, ch. 6.
[doi:10.1007/978-0-387-84858-7](https://doi.org/10.1007/978-0-387-84858-7)

## See also

[`ldafit()`](https://rootcoder007.github.io/crimlab/reference/ldafit.md),
[`knnfit()`](https://rootcoder007.github.io/crimlab/reference/knnfit.md),
[`rcalib()`](https://rootcoder007.github.io/crimlab/reference/rcalib.md).

## Examples

``` r
set.seed(1)
x <- data.frame(age = rnorm(200, 30, 8),
                prior = factor(sample(c("none", "some"), 200, TRUE)))
y <- factor(ifelse(x$age < 28 & x$prior == "some", "fail", "none"))
f <- nbfit(x, y, laplace = 1)
f
#> Naive Bayes: 2 classes, 2 columns
#> Priors:
#>  fail  none 
#> 0.165 0.835 
#> In-sample error: 0.055 
#>       forecast
#> actual fail none
#>   fail   22   11
#>   none    0  167
predict(f, data.frame(age = 22, prior = factor("some")))$post
#>           fail      none
#> [1,] 0.7009276 0.2990724
```
