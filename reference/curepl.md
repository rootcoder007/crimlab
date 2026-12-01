# Cumulative residual (CURE) plot of a crash-frequency model

The cumulative residuals of a count model (a safety performance
function, a regression of collisions or calls) in increasing order of a
covariate or of the fitted values, with the limits a well-fitting
model's cumulative residuals stay within: where the curve leaves the
band or drifts steadily, the model's form in that variable is wrong.

## Usage

``` r
curepl(y, mu, x = NULL, z = 2, adj = FALSE)
```

## Arguments

- y:

  Observed counts.

- mu:

  Fitted means, one per count.

- x:

  `NULL` (the fitted values), or the variable to order by.

- z:

  The multiplier of the limits. Default `2`.

- adj:

  `TRUE` for the curve adjusted to start and end at 0. Default `FALSE`.

## Value

A data frame of class `curepl`, sorted by `x`: `x`, `res`, `cum`, `s2`
(cumulative squared residuals), `sd` (\\\sigma^\*\\), `lo`, `hi`, `out`
(`cum` outside the limits).

## Notation and estimator

Observations \\i\\, observed \\y_i\\, fitted \\\hat\mu_i\\, and the
variable \\x_i\\ (`x`; by default the fitted values). Sort by \\x\\
(ties kept in input order) and let \\r\_{(j)} = y\_{(j)} -
\hat\mu\_{(j)}\\. Then \$\$S_j = \sum\_{l \le j} r\_{(l)},\quad
\sigma^2_j = \sum\_{l \le j} r\_{(l)}^2,\quad \sigma^{\*2}\_j =
\sigma^2_j\big(1 - \sigma^2_j / \sigma^2_n\big),\$\$ and the limits are
\\\pm z\\\sigma^\*\_j\\ with \\z = 2\\ by default (Lord et al. 2021, eq.
2.25-2.26, after Hauer and Bamfo 1997): \\\sigma^{\*2}\_j\\ is the
variance of the cumulative residual at \\j\\ given its value at \\n\\ (a
random walk conditioned to end at \\S_n\\), estimated with each
residual's square as its variance. With `adj = TRUE` the curve is the
cumulative residual less the straight line from \\(x\_{(1)}, S_1)\\ to
\\(x\_{(n)}, S_n)\\ in \\x\\, so that it starts and ends at 0 (the
adjustment Lord et al. describe for comparing models).

## Algorithm

Order the rows by \\x\\ (a stable sort), then the cumulative sums of the
residuals and of their squares, \\\sigma^\*\_j\\ and the limits; with
`adj`, the straight line taken off (when all \\x\\ are equal, \\S_1\\
alone). One pass after the sort. A set of residuals that are all 0 is
refused: there is no band.

## Assumptions and use

Residuals independent; the band is pointwise and approximate (about 95
per cent at \\z = 2\\ for a Gaussian walk). A curve outside the band
over a range of \\x\\, or long runs up or down, show bias of the fitted
values there. The model is not refitted here: pass the fitted values of
[`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md),
[`cntreg()`](https://rootcoder007.github.io/crimlab/reference/cntreg.md)
or
[`spfprd()`](https://rootcoder007.github.io/crimlab/reference/spfprd.md).

Reproduces Lord, Qin and Geedipally (2021) Table 2.9 (the limits at
ranks 1 and 2: 24.7 and 64.9 from cumulative squared residuals 152.6 and
1,054.7 of a total 1,660,753.9).

## References

Lord, D., Qin, X. and Geedipally, S. R. (2021). *Highway Safety
Analytics and Modeling*. Elsevier, Amsterdam. ISBN 978-0-12-816818-9.
Section 2.7.2.8, pp. 50-53, equations 2.25 and 2.26, table 2.9.

Hauer, E. and Bamfo, J. (1997). Two tools for finding what function
links the dependent variable to the explanatory variables. In
*Proceedings of the ICTCT 1997 Conference*, Lund, Sweden (cited from
Lord et al.; not read here).

## See also

[`nbreg()`](https://rootcoder007.github.io/crimlab/reference/nbreg.md),
[`spfprd()`](https://rootcoder007.github.io/crimlab/reference/spfprd.md).

## Examples

``` r
set.seed(2)
f <- runif(200, 500, 20000)
y <- rpois(200, 0.002 * f^0.8)
r <- curepl(y, 0.002 * f^0.8, x = f)
plot(r)
```
