# The judge-leniency instrument

When cases are assigned to judges at random, the judge's leniency is an
instrument for the decision (detention, a custodial sentence): the
difference in outcomes between lenient and strict judges over the
difference in decisions is the Wald ratio (Imbens and Angrist 1994). It
is the average effect on the compliers, the cases whose decision depends
on the judge, only if no case defies (is detained by the lenient judge
and released by the strict one). With a share of defiers `s` whose
effect is `e`, the compliers number the first stage plus `s` and their
effect is `(wald * fs + s * e) / (fs + s)`; `sens` gives it over a grid,
so a reader sees how far the conclusion rests on monotonicity (de
Chaisemartin 2017). Code `z` so that the first stage is positive (1 for
the judge whose decision is more often 1); `ceff` is `NA` wherever the
complier share `fs + s` is not above 0.

## Usage

``` r
jdgiv(z = NULL, d, y, w = NULL, dsh = c(0, 0.05, 0.1), deff = 0)
```

## Arguments

- z:

  `NULL`, or the instrument of each case: 0 or 1 (or `FALSE`, `TRUE`), 1
  for the judge whose decision is more often 1 (the lenient judge when
  the decision is release, the strict one when it is detention).

- d:

  The decision of each case: 0 or 1; with `z = NULL`, two columns (a
  matrix or data frame), the decisions under the strict and under the
  lenient judge.

- y:

  The outcome of each case: numbers; with `z = NULL`, two columns, the
  outcomes without and with the decision.

- w:

  `NULL`, or a weight from 0 for each case.

- dsh:

  Defier shares for the sensitivity grid: shares from 0 to 1. Default
  `c(0, 0.05, 0.1)`.

- deff:

  Defier effects for the sensitivity grid: numbers. Default `0`.

## Value

An object of class `jdgiv`, a list: `type` (`"obs"` or `"pop"`); `est`,
a named vector (observed: `fs` the first stage, `itt`, `wald`;
population: `itt`, `fs`, `wald`, `ate`); `shares` (observed: `complier`,
`always`, `never` if no one defies; population: also `defier`); and
`sens` (observed: `dsh`, `deff`, `cshare` the complier share, `ceff`
their effect) or `effects` (population: the mean effect of each type,
`NA` for an empty one).

## Details

In symbols, with \\\bar y_z\\ and \\\bar d_z\\ the (weighted) mean
outcome and decision of the cases of judge \\z\\, \$\$\mathrm{fs} = \bar
d_1 - \bar d_0, \quad \mathrm{itt} = \bar y_1 - \bar y_0, \quad
\mathrm{wald} = \frac{\mathrm{itt}}{\mathrm{fs}}, \quad \mathrm{ceff}(s,
e) = \frac{\mathrm{wald} \cdot \mathrm{fs} + s e}{\mathrm{fs} + s},\$\$
with complier share \\\mathrm{fs} + s\\; without defiers the
always-takers are \\\bar d_0\\ and the never-takers \\1 - \bar d_1\\.
The ratio is causal only if assignment to judges is as good as random
and the judge affects the outcome only through the decision (exclusion);
neither is tested here.

Given the decisions and outcomes of a whole population under both judges
(`z = NULL`, `d` and `y` two columns each), the exact decomposition: the
shares and mean effects of compliers, defiers, always- and never-takers,
the intention-to-treat effect and the first stage, whose ratio is the
compliers' effect when there are no defiers. See `proof("jdgiv")`.

Kleinberg et al. (2018, sec. IV.B) use the same as-good-as-random
assignment to judges not as an instrument for the effect of the decision
but to compare release rules with the decisions of judges of different
leniency.

## Setting and notation

Cases \\i\\ with instrument \\z_i \in \\0, 1\\\\ (the strict or the
lenient judge), decision \\d_i\\, outcome \\y_i\\, weight \\w_i\\;
\\\bar y_z\\, \\\bar d_z\\ the weighted means by \\z\\; \\s\\ a defier
share and \\e\\ the defiers' effect. The estimand is the local average
treatment effect \\E\[Y(1) - Y(0) \mid \text{complier}\]\\.

## Algorithm

Weighted means and the closed forms above; the grid is every pair of
`dsh` and `deff`. No standard error is computed.

## Assumptions

As-good-as-random assignment, exclusion, a non-zero first stage and, for
`wald` to be the compliers' effect, monotonicity (no defiers); the grid
shows what a violation of the last does.

## References

Imbens, G. W. and Angrist, J. D. (1994). Identification and estimation
of local average treatment effects. *Econometrica*, 62(2), 467-475.
[doi:10.2307/2951620](https://doi.org/10.2307/2951620)

de Chaisemartin, C. (2017). Tolerating defiance? Local average treatment
effects without monotonicity. *Quantitative Economics*, 8(2), 367-396.
[doi:10.3982/QE601](https://doi.org/10.3982/QE601)

Kleinberg, J., Lakkaraju, H., Leskovec, J., Ludwig, J. and Mullainathan,
S. (2018). Human decisions and machine predictions. *The Quarterly
Journal of Economics*, 133(1), 237-293.
[doi:10.1093/qje/qjx032](https://doi.org/10.1093/qje/qjx032)

## See also

[`jmono()`](https://rootcoder007.github.io/crimlab/reference/jmono.md)
to check monotonicity across judges.

## Examples

``` r
set.seed(7)
z <- rbinom(1000, 1, 0.5)
d <- rbinom(1000, 1, ifelse(z == 1, 0.5, 0.3))
y <- rbinom(1000, 1, 0.2 + 0.1 * d)
jdgiv(z, d, y)
#> jdgiv: observed 
#>         fs        itt       wald 
#> 0.17540926 0.03159655 0.18013046 
#>  complier    always     never 
#> 0.1754093 0.3043478 0.5202429 
#>   dsh deff    cshare      ceff
#>  0.00    0 0.1754093 0.1801305
#>  0.05    0 0.2254093 0.1401741
#>  0.10    0 0.2754093 0.1147258
```
