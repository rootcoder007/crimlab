# Print a simulation of minimisation methods in the paper's layout

Print a simulation of minimisation methods in the paper's layout

## Usage

``` r
# S3 method for class 'smxsim'
print(x, table = "mean", digits = 3, ...)
```

## Arguments

- x:

  A
  [`smxsim()`](https://rootcoder007.github.io/crimlab/reference/smxsim.md)
  result.

- table:

  `"mean"` (mean and sd: Table 1), `"min"` (Tables 3 and 4), or `"aov"`
  (Table 2). Default `"mean"`.

- digits:

  Digits printed (default 3).

- ...:

  Not used.

## Value

Invisibly, `x`.

## Examples

``` r
print(smxsim(n = 6, p = c(1, 2), nstart = 3, smooth = 3), table = "min")
#>  p n e q=1 smooth q=1 smacof q=1 kyst q=2 smooth q=2 smacof q=2 kyst
#>  2 6 0      0.011       0.13        0          0          0        0
```
