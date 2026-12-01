# Rosenbaum sensitivity bounds for matched pairs

How strong would hidden bias have to be to explain away a matched-pairs
result? `gam` is Gamma, the most the odds of treatment can differ within
a pair because of an unobserved covariate (1: no hidden bias). `rswp()`
gives the bounds on the one-sided p-value of Wilcoxon's signed-rank test
at each Gamma (Rosenbaum 1987), from the normal approximation, and the
Gamma at which the upper bound reaches `alpha`. `rshl()` gives the
bounds on the Hodges-Lehmann estimate of the effect (Rosenbaum 1993),
computed exactly from the Walsh averages, with no grid.

## Usage

``` r
rswp(d, gam = 1, alpha = 0.05)

rshl(d, gam = 1)
```

## Arguments

- d:

  The treated-minus-control differences: finite numbers, one per pair.

- gam:

  Values of Gamma: numbers from 1 (default 1).

- alpha:

  The level for the critical Gamma, strictly between 0 and 0.5 (default
  0.05).

## Value

`rswp()`: a list of `p` (a data frame of `gam`, `plo`, `pup`), `gcrit`
(the critical Gamma, below 1 when the test is not significant without
bias) and `t` (the signed-rank statistic). `rshl()`: a data frame of
`gam`, `lo`, `hi`. `NaN` when every difference is 0.

## Details

Zero differences are dropped and the \\m\\ others ranked by absolute
value (midranks for ties), ranks \\q_i\\. With \\T\\ the sum of the
ranks of positive differences, \\S_1 = \sum q_i\\, \\S_2 = \sum q_i^2\\,
\\p^+ = \Gamma / (1 + \Gamma)\\ and \\p^- = 1 / (1 + \Gamma)\\,
\$\$p\_{up} = 1 - \Phi\left(\frac{T - p^+ S_1}{\sqrt{p^+ p^- S_2}}
\right), \quad p\_{lo} = 1 - \Phi\left(\frac{T - p^- S_1}{\sqrt{p^+ p^-
S_2}}\right),\$\$ with no continuity correction; \\\Gamma = 1\\ gives
the usual normal approximation (with ties) of the signed-rank test.
`gcrit` solves \\p\_{up} = \alpha\\ in closed form: with \\z\\ the upper
\\\alpha\\ normal quantile and \\T^- = S_1 - T\\, \$\$\Gamma_c = \frac{2
T^2}{2 T T^- + z^2 S_2 + z \sqrt{S_2 (z^2 S_2 + 4 T T^-)}}.\$\$ For
`rshl()`, with \\W\_{(1)} \le \ldots \le W\_{(M)}\\ the \\M = n (n + 1)
/ 2\\ Walsh averages \\(d_i + d_j) / 2\\, \\i \le j\\, of all \\n\\
differences, each bound is \\(W\_{(\lceil a \rceil)} + W\_{(\lfloor a
\rfloor + 1)}) / 2\\, with \\a = M \Gamma / (1 + \Gamma)\\ for `hi` and
\\a = M / (1 + \Gamma)\\ for `lo`. A large `gcrit` means only a strong
hidden bias could explain the result away; it does not show that no such
bias exists.

**Notation.** Pairs \\i = 1, \dots, n\\ with treated-minus-control
differences \\d_i\\; \\m\\ the nonzero ones; \\\Gamma \ge 1\\ the
sensitivity parameter.

**Algorithm.** Closed form: one sort for the ranks. For `rshl()` the
Walsh averages are not stored: the \\k\\-th smallest is the smallest
double \\t\\ with at least \\k\\ averages \\\le t\\, found by bisection
on the ordered doubles between the smallest and largest difference (at
most 64 counts of \\O(n)\\ each on the sorted differences), so it is
exact and needs \\O(n)\\ memory.

**Assumptions.** Pairs independent, matched exactly on the observed
covariates, with treatment assigned within a pair with odds at most
\\\Gamma\\ (Rosenbaum's model). The p-value bounds use the normal
approximation to the signed-rank law (with ties), so they are
asymptotic, one-sided (upper: larger \\T\\ is evidence of a positive
effect), and not exact for small \\m\\.

Errors: non-finite `d`, a Gamma below 1 or infinite, `alpha` outside (0,
0.5), more than \\2^{26}\\ differences in `rshl()`.

## References

Rosenbaum, P. R. (1987). Sensitivity analysis for certain permutation
inferences in matched observational studies. *Biometrika*, 74(1), 13-26.
[doi:10.1093/biomet/74.1.13](https://doi.org/10.1093/biomet/74.1.13)

Rosenbaum, P. R. (1993). Hodges-Lehmann point estimates of treatment
effect in observational studies. *Journal of the American Statistical
Association*, 88(424), 1250-1253.
[doi:10.1080/01621459.1993.10476405](https://doi.org/10.1080/01621459.1993.10476405)

## Examples

``` r
set.seed(1)
d <- rnorm(50, 0.5)
rswp(d, gam = c(1, 1.5, 2))
#> $p
#>   gam          plo          pup
#> 1 1.0 7.807040e-06 7.807040e-06
#> 2 1.5 7.347225e-09 8.087079e-04
#> 3 2.0 7.012883e-12 8.061278e-03
#> 
#> $gcrit
#> [1] 2.741017
#> 
#> $t
#> [1] 1085
#> 
rshl(d, gam = c(1, 1.5, 2))
#>   gam        lo        hi
#> 1 1.0 0.6526343 0.6526343
#> 2 1.5 0.4985346 0.7876529
#> 3 2.0 0.3952356 0.8803900
```
