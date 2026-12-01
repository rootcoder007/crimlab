# Print and plot a ratio or regression estimate

[`print()`](https://rdrr.io/r/base/print.html) writes the kind of
estimator, the respondents and the degrees of freedom, then the table of
estimates of a
[`svyrat()`](https://rootcoder007.github.io/crimlab/reference/svyrat.md)
result. [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
the sample (`y` against the auxiliary `x`), the fitted line (through the
origin for the ratio estimator, the least-squares line for the
regression estimator), the sample means (a plus sign) and, when the
population mean of `x` is known, a dashed line at it and the estimate on
the line (a cross).

## Usage

``` r
# S3 method for class 'svyrat'
print(x, ...)

# S3 method for class 'svyrat'
plot(x, ..., main = NULL, col = NULL, pal = NULL)
```

## Arguments

- x:

  A result of
  [`svyrat()`](https://rootcoder007.github.io/crimlab/reference/svyrat.md).

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html); passed to
  the plot frame by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- main:

  `NULL` (a title naming the estimator) or one string.

- col:

  `NULL` (the palette) or two colours: the points and the line.

- pal:

  `NULL` (the session palette, see
  [`plotopt()`](https://rootcoder007.github.io/crimlab/reference/blpal.md))
  or a palette name for
  [`blpal()`](https://rootcoder007.github.io/crimlab/reference/blpal.md).

## Value

[`print()`](https://rdrr.io/r/base/print.html): `x`, invisibly.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html): the data drawn
(a data frame of `x` and `y`), invisibly.

## See also

[`svyrat()`](https://rootcoder007.github.io/crimlab/reference/svyrat.md).

## Examples

``` r
x <- c(10, 12, 7, 13, 13, 6, 17, 16, 15, 10, 14, 12, 10, 5, 12, 10, 10,
       9, 6, 11, 7, 9, 11, 10, 10)
y <- c(15, 14, 9, 14, 8, 5, 18, 15, 13, 15, 11, 15, 12, 8, 13, 9, 11, 12,
       9, 12, 13, 11, 10, 9, 8)
r <- svyrat(y, x, tx = 1130, w = rep(4, 25), fpc = rep(100, 25),
            type = "reg", N = 100)
print(r)
#> svyrat: regression estimator, 25 respondents, 24 df
#>    par          est         se          lo           hi
#>  slope    0.6132743  0.1259284    0.353371    0.8731777
#>  total 1198.9292035 40.7983114 1114.725627 1283.1327797
#>   mean   11.9892920  0.4079831   11.147256   12.8313278
plot(r)
```
