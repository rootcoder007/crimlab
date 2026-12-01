# Evidence factors: combine independent tests, with partial-rank factors

An observational study has evidence factors when it gives two or more
tests of the same null hypothesis of no effect that are independent
under that null and open to different biases: tannery workers against
controls and, among the workers, high against low exposure; a
treated-minus-control difference and its rise with dose. `evfac()`
combines the P-values (or the upper bounds on P-values of a sensitivity
analysis at chosen biases \\\Gamma\\) of the factors by the truncated
product of Zaykin et al. (2002), Fisher's method at `trunc = 1`, over
every combination of the biases given, and reads the result by closed
testing (Karmakar et al. 2019). Given `y`, blocks of individuals in
ordered groups, it first forms the factors itself: Renyi's partial
ranks, as stratified Wilcoxon rank sum tests.

## Usage

``` r
evfac(
  p = NULL,
  y = NULL,
  trunc = 1,
  alpha = 0.05,
  alt = c("less", "greater"),
  narm = FALSE
)
```

## Arguments

- p:

  `NULL`, or the P-values: a vector of one value per factor, or a list
  of one vector per factor, its values the bounds at the biases named by
  its names (in the order given).

- y:

  `NULL`, or a numeric matrix (or data frame) of blocks (rows) by groups
  (columns), from the most exposed group to the control.

- trunc:

  The truncation point \\\tau\\: a number above 0 up to 1; 1 (the
  default) is Fisher's method.

- alpha:

  The level of the closed test. Default `0.05`.

- alt:

  For `y`: `"less"` (each later group lower, the default) or
  `"greater"`.

- narm:

  `TRUE` to drop blocks of `y` with a missing value. Default `FALSE`.

## Value

An object of class `evfac`, a list: `fac`, a data frame of the
partial-rank factors (`fac`, `stat`, `mean`, `var`, `z`, `p`; `NULL`
when `p` is given); `grid`, a data frame with one row per combination of
the biases (the first factor varying fastest): `g1`, ..., the bias
labels, `p1`, ..., the factors' P-values, `comb`, the combined P-value,
`rej` (`comb <= alpha`) and `corr`, the corroborating factors (their
numbers, comma separated; `""` for none); `tab`, for two factors, the
matrix of `comb` (rows the first factor's biases, columns the second's),
else `NULL`; `trunc` and `alpha`.

## Notation

\\K \ge 2\\ factors with P-values (or bounds) \\p_1, \dots, p_K\\; for a
sensitivity analysis, factor \\k\\ has a bound \\p_k(\Gamma_k)\\ at each
bias \\\Gamma_k\\ listed (the names of the vector of `p` for that
factor). The null hypothesis \\H_0\\ is the same for every factor; under
\\H_0\\ the factors' P-values are independent (exactly for partial ranks
in a randomised block design, Rosenbaum 2020, sec. 20.2.4; the bounds of
a sensitivity analysis combine as if independent, Prop. 20.2).

## Combination

With \\\tau\\ = `trunc`, \\W = \prod\_{k: p_k \le \tau} p_k\\ (\\W = 1\\
when none is), the truncated product P-value is the exact \\P(W \le w)\\
for \\K\\ independent uniforms (Zaykin et al. 2002, eq. 1): \$\$P(W \le
w) = \sum\_{k = 1}^{K} \binom{K}{k} (1 - \tau)^{K - k} \begin{cases} w
\sum\_{s = 0}^{k - 1} \frac{(k \log\tau - \log w)^s}{s!} & w \le \tau^k
\\ \tau^k & w \> \tau^k \end{cases}\$\$ and 1 when no \\p_k \le \tau\\.
At \\\tau = 1\\ only \\k = K\\ remains: Fisher's \\w \sum\_{s \< K}
(-\log w)^s / s!\\, the tail of \\-2 \log W\\ on \\\chi^2\_{2K}\\. Each
term is formed as \\\exp(\log w + s \log q - \log s!)\\, so a tiny \\w\\
does not underflow; a \\p_k = 0\\ gives 0. Truncation (\\\tau\\ 0.1 or
0.2) gives more power in sensitivity analyses, where a bound near 1
would dilute Fisher's product (Hsu et al. 2013). Closed testing
(Karmakar et al. 2019): at a combination of biases, \\H_0\\ is rejected
at level \\\alpha\\ when the combined P-value is at most \\\alpha\\, and
the rejection is corroborated by each factor whose own P-value is at
most \\\alpha\\. For \\K = 2\\ this controls the family-wise error of
the three statements; for \\K \> 2\\ the corroboration given here is
that of the marginal tests and does not run the full closed procedure
over subsets.

## Partial-rank factors from `y`

`y` has one row per block \\b = 1, \dots, B\\ and one column per group,
ordered from the most exposed (column 1) to the control (column \\J\\).
Factor \\j = J, J - 1, \dots, 2\\ compares group \\j\\ with groups \\1,
\dots, j\\: in each block, \\a\_{b1}, \dots, a\_{bj}\\ are the ranks of
\\y\_{b1}, \dots, y\_{bj}\\ (mid-ranks on ties) and the statistic is
\\T_j = \sum_b a\_{bj}\\, the stratified Wilcoxon rank sum of group
\\j\\ among the first \\j\\. Under random assignment within blocks,
\$\$E T_j = \sum_b \bar a_b, \qquad \mathrm{Var}\\ T_j = \sum_b
\frac{1}{j} \sum\_{i = 1}^{j} (a\_{bi} - \bar a_b)^2,\$\$ \\\bar a_b =
(j + 1)/2\\ without ties, and \\p_j = \Phi((T_j - E
T_j)/\sqrt{\mathrm{Var}\\ T_j})\\ for `alt = "less"` (the later group
lower; \\1 - \Phi\\ for `"greater"`), the normal approximation Rosenbaum
uses. The \\J - 1\\ statistics are independent under \\H_0\\ in a
randomised block design (Renyi's partial ranks). These are randomisation
tests (\\\Gamma = 1\\); the sensitivity bounds at \\\Gamma \> 1\\ of
each factor come from a sensitivity analysis of that test (see
[`rswp()`](https://rootcoder007.github.io/crimlab/reference/rswp.md) for
paired data) and are given back through `p`. Exact null distributions
are not computed.

## Assumptions

The combination is valid when the factors are independent (or, for
bounds, satisfy Proposition 20.2) under the same \\H_0\\; factors chosen
after seeing several tests, or tests sharing a bias, are not evidence
factors and the combined P-value then means nothing. A small combined
P-value says that biases of the sizes given in every factor together do
not explain the association; it does not measure the effect.

Reproduces Rosenbaum (2020) section 20.2.4 (Fisher's method on 1.134e-8
and 0.00174 gives 5.07e-10; the tannery moments 60, 20 and 45, 7.5),
section 20.2.6 (0.0505 and 0.0601: 0.0206 by Fisher, 0.012 truncated at
0.1) and Table 20.4 (the truncated products at 0.1 of the U-statistic
and crosscut bounds).

Errors: neither or both of `p` and `y`; `p` not one P-value per factor
or a list of two or more vectors of numbers from 0 to 1; `y` not a
numeric matrix of three or more columns and one or more rows, or with
missing values without `narm`; `trunc` not above 0 up to 1; `alpha` not
between 0 and 1; `alt` not one of the two.

## References

Rosenbaum, P. R. (2020). *Design of Observational Studies*, 2nd ed.
Springer, Cham. Chapter 20, pp. 415-445.
[doi:10.1007/978-3-030-46405-9](https://doi.org/10.1007/978-3-030-46405-9)

Rosenbaum, P. R. (2010). Evidence factors in observational studies.
*Biometrika*, 97(2), 333-345.
[doi:10.1093/biomet/asq019](https://doi.org/10.1093/biomet/asq019)

Zaykin, D. V., Zhivotovsky, L. A., Westfall, P. H. and Weir, B. S.
(2002). Truncated product method for combining P-values. *Genetic
Epidemiology*, 22(2), 170-185.
[doi:10.1002/gepi.0042](https://doi.org/10.1002/gepi.0042)

Hsu, J. Y., Small, D. S. and Rosenbaum, P. R. (2013). Effect
modification and design sensitivity in observational studies. *Journal
of the American Statistical Association*, 108(501), 135-148.
[doi:10.1080/01621459.2012.742018](https://doi.org/10.1080/01621459.2012.742018)

Karmakar, B., French, B. and Small, D. S. (2019). Integrating the
evidence from evidence factors in observational studies. *Biometrika*,
106(2), 353-367.
[doi:10.1093/biomet/asz003](https://doi.org/10.1093/biomet/asz003)

Zubizarreta, J. R., Stuart, E. A., Small, D. S. and Rosenbaum, P. R.
(eds.) (2023). *Handbook of Matching and Weighting Adjustments for
Causal Inference*. Chapman and Hall/CRC. Chapter 26, Evidence factors,
pp. 583 ff. ISBN 978-0-367-60952-8.

## See also

[`rswp()`](https://rootcoder007.github.io/crimlab/reference/rswp.md) for
the sensitivity bound of a paired comparison,
[`smdbal()`](https://rootcoder007.github.io/crimlab/reference/smdbal.md)
for balance.

## Examples

``` r
# two factors, each a sensitivity analysis at three biases
f <- evfac(list(c(`1` = 0.0001, `3` = 0.0136, `3.5` = 0.0304),
                c(`1` = 0.0022, `1.4` = 0.0214, `1.8` = 0.0781)),
           trunc = 0.1)
f$tab
#>                1         1.4          1.8
#> 1   2.975383e-06 0.000024074 7.774805e-05
#> 3   2.576655e-04 0.001844285 5.355709e-03
#> 3.5 5.221616e-04 0.003599228 1.006181e-02
# blocks of three: tannery, finishing, control
set.seed(1)
y <- cbind(e1 = rexp(30, 1 / 5), e2 = rexp(30, 1 / 3), c = rexp(30))
evfac(y = y)$fac
#>            fac stat mean  var         z            p
#> 1   c vs e1..c   42   60 20.0 -4.024922 2.849706e-05
#> 2 e2 vs e1..e2   38   45  7.5 -2.556039 5.293569e-03
try(evfac(c(0.2, 1.5)))
#> Error : evfac: `p` must be two or more P-values from 0 to 1.
```
