# Which deterrence effects a design identifies

For the response \\y = \beta_0 + \beta_1 p + \beta_2 s + \beta_3 c\\ to
the certainty \\p\\, severity \\s\\ and celerity (delay) \\c\\ of the
sanction regimes observed, a dimension that never varies has no
identified coefficient, and the coefficients are identified exactly when
the design `(1, p, s, c)` has full rank. Gives the rank and, for each
dimension, whether its effect is identified given the others (full rank,
or the rank falls without it). With `log = TRUE` the design is
`(1, log p, log s, c)`: the expected cost of an offence \\p s e^{-\rho
c}\\ has the log \\\log p + \log s - \rho c\\, linear on that scale, so
a response to the expected cost has \\\beta_3 = -\rho \beta_1\\, and
\\-\beta_3 / \beta_1\\ is the discount rate \\\rho\\ the response
implies. The rate is identified only under that model of the response.

## Usage

``` r
dtrid(p, s, c, y = NULL, log = FALSE, rho = NULL)
```

## Arguments

- p, s, c:

  The certainty, severity and delay of each regime: finite numbers, one
  per regime (`p` and `s` positive with `log = TRUE`).

- y:

  `NULL`, or the response of each regime: finite numbers (the design
  must then have full rank). With `NULL`, the default, no coefficients
  are fitted (`coef` and `disc` are `NULL`).

- log:

  `TRUE` for the log design, `FALSE` for the plain one. Default `FALSE`.

- rho:

  `NULL`, or a discount rate at which to give the expected cost of each
  regime: one finite number. With `NULL`, the default, `cost` is `NULL`.

## Value

A list: `rank`; `ident` and `const`, for `certainty`, `severity` and
`celerity`, whether the effect is identified and whether the dimension
is constant; `coef`, `NULL` or the least-squares coefficients; `disc`,
`NULL`, or the implied discount rate (`NA` but for the log design);
`cost`, `NULL` or `p * s * exp(-rho * c)`.

## Setting and notation

Regimes \\r = 1, \dots, n\\ with \\(p_r, s_r, c_r)\\ and, when given,
responses \\y_r\\; \\X\\ the \\n \times 4\\ design.

## Algorithm

The rank of \\X\\ column by column, a column whose part not explained by
those before it is below \\10^{-7}\\ of its norm adding nothing; each
dimension's identification by the rank with and without its column; with
`y` and full rank, the least-squares coefficients and \\\hat\rho =
-\hat\beta_3 / \hat\beta_1\\.

## Assumptions

A linear response in the design's terms; identification here is
algebraic (rank), not statistical: collinear but not exactly so
dimensions are reported identified while their estimates are imprecise.

## References

Nagin, D. S. (2013). Deterrence in the twenty-first century. *Crime and
Justice*, 42(1), 199-263.
[doi:10.1086/670398](https://doi.org/10.1086/670398)

## Examples

``` r
# certainty varied at fixed severity and celerity
dtrid(p = c(0.1, 0.3, 0.5), s = c(2, 2, 2), c = c(30, 30, 30))
#> $rank
#> [1] 2
#> 
#> $ident
#> certainty  severity  celerity 
#>      TRUE     FALSE     FALSE 
#> 
#> $const
#> certainty  severity  celerity 
#>     FALSE      TRUE      TRUE 
#> 
#> $coef
#> NULL
#> 
#> $disc
#> NULL
#> 
#> $cost
#> NULL
#> 
set.seed(2)
p <- runif(40, 0.1, 0.9)
s <- runif(40, 1, 10)
c <- runif(40, 0, 12)
y <- 2 - 0.8 * log(p) - 0.8 * log(s) + 0.08 * c + rnorm(40, sd = 0.1)
dtrid(p, s, c, y, log = TRUE)$disc
#> [1] 0.09283505
```
