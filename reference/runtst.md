# Runs test of randomness: above and below, or up and down

Tests whether a sequence in time order (daily counts of calls, the order
of cases on a docket, hits and misses of a patrol) is random, by its
number of runs. `"ab"` counts the runs of a sequence of two kinds: the
two values of `x`, or the values above and below `thr` (by default the
median); `"ud"` counts the runs up and down, the runs of the signs of
the successive differences. Too few runs point to clustering or a trend,
too many to alternation. The exact null distribution is computed for
every sample size, and the normal approximation with a continuity
correction is given beside it.

## Usage

``` r
runtst(
  x,
  thr = NULL,
  type = c("ab", "ud"),
  alt = c("two", "less", "greater"),
  narm = FALSE
)
```

## Arguments

- x:

  The sequence in time order: numbers, or labels of two kinds (text, a
  factor, TRUE and FALSE).

- thr:

  `NULL`, or for numbers the value that splits them into below and above
  (`"ab"` only); `NULL` (the default) takes the median, or the two
  values themselves when `x` has only two.

- type:

  `"ab"` (runs above and below, the default) or `"ud"` (runs up and
  down; numbers only).

- alt:

  `"two"` (the default), `"less"` (too few runs) or `"greater"` (too
  many).

- narm:

  `TRUE` to drop missing values; `FALSE` (the default) refuses them.

## Value

An object of class `runtst`, a list: `stat` the runs \\r\\; `n1`, `n2`
(`NA` for `"ud"`) and `n` (\\m\\ for `"ud"`); `lab`, the two kinds
(`"below"`, `"above"` for numbers split at `thr`, `"down"`, `"up"` for
`"ud"`); `thr`; `mean` and `sd`, the null moments of \\R\\; `z` and
`pz`, the corrected normal deviate and its p-value; `p`, the exact
p-value; `dist`, a data frame of the exact null distribution (`r`,
`prob`); `type` and `alt`.

## Notation

A sequence of \\n\\ values in the order given. For `"ab"` each value is
of type 1 or type 2: the first or the second of the two sorted values
(levels, for a factor) of a two-valued `x`, or for numbers with more
than two values, \\x_i \< thr\\ (type 1) and \\x_i \> thr\\ (type 2);
values equal to `thr` are dropped, and \\n_1\\, \\n_2\\ and \\n = n_1 +
n_2\\ count what is left. A run is a maximal block of consecutive values
of one type; \\R\\ is the number of runs. For `"ud"`, \\D_i = x\_{i +
1} - x_i\\; zero differences are dropped, \\m\\ is the number of
non-zero differences plus one, and \\R\\ the number of runs of equal
signs among them. \\H_0\\: every arrangement of the values is equally
likely (for `"ab"`: every arrangement of the \\n_1\\ and \\n_2\\
symbols; for `"ud"`: every ordering of \\m\\ distinct values).

## Exact null distribution

Runs above and below (Gibbons and Chakraborti 2011, eq. 3.2.3; Wald and
Wolfowitz 1940, eqs. 7 and 8, p. 150), for \\k \ge 1\\: \$\$P(R = 2k) =
\frac{2 \binom{n_1 - 1}{k - 1} \binom{n_2 - 1}{k - 1}}{\binom{n}{n_1}},
\qquad P(R = 2k + 1) = \frac{\binom{n_1 - 1}{k} \binom{n_2 - 1}{k - 1} +
\binom{n_1 - 1}{k - 1} \binom{n_2 - 1}{k}}{\binom{n}{n_1}},\$\$ with
\\\binom{a}{b} = 0\\ for \\b \< 0\\ or \\b \> a\\; each term is formed
as the exponential of a sum of logarithms of binomial coefficients,
\\\log \binom{a}{b} = \log\Gamma(a + 1) - \log\Gamma(b + 1) -
\log\Gamma(a - b + 1)\\, so that no factorial overflows. Runs up and
down: with \\P_m(r)\\ the probability of \\r\\ runs among the \\m - 1\\
signs of a random ordering of \\m\\ distinct values, \\P_2(1) = 1\\ and
\$\$P_m(r) = \frac{r P\_{m-1}(r) + 2 P\_{m-1}(r - 1) + (m - r)
P\_{m-1}(r - 2)}{m}, \quad r = 1, \dots, m - 1,\$\$ terms outside \\1,
\dots, m - 2\\ being 0 (the recursion of the counts of permutations by
their runs up and down, André 1884, divided by \\m!\\); it takes
\\O(m^2)\\ operations.

## Tests

`alt = "less"` (too few runs: clustering, trend) has the exact \\p = P(R
\le r)\\, `"greater"` (too many runs: alternation) \\p = P(R \ge r)\\,
and `"two"` (the default) \\p = \min\\1, 2 \min(P(R \le r), P(R \ge
r))\\\\, \\r\\ the observed runs. The normal approximation uses the
exact moments, \$\$E R = 1 + \frac{2 n_1 n_2}{n}, \qquad \mathrm{Var}\\
R = \frac{2 n_1 n_2 (2 n_1 n_2 - n)}{n^2 (n - 1)}\$\$ for `"ab"`
(Gibbons and Chakraborti 2011, eq. 3.2.6, 3.2.8; Wald and Wolfowitz
1940, eqs. 12 and 13, p. 151) and \\E R = (2m - 1)/3\\, \\\mathrm{Var}\\
R = (16 m - 29) / 90\\ for `"ud"` (Levene and Wolfowitz 1944; exact for
\\m \ge 4\\, and 2/9 is used at \\m = 3\\), with the continuity
correction of eq. 3.2.11: \\z_l = (r + 0.5 - E R) / \mathrm{sd}\\ and
\\p_z = \Phi(z_l)\\ for `"less"`, \\z_g = (r - 0.5 - E R) /
\mathrm{sd}\\ and \\p_z = 1 - \Phi(z_g)\\ for `"greater"`, and \\p_z =
\min\\1, 2 \min(\Phi(z_l), 1 - \Phi(z_g))\\\\ for `"two"` (`z` is then
\\z_l\\ when \\r \< E R\\ and \\z_g\\ otherwise). The exact `p` is the
one to report; `pz` is for comparison with software that gives only the
approximation (`tseries::runs.test()` gives `"ab"` at the mean of a
two-valued factor without the continuity correction, so its p differs).

## Assumptions and edge cases

The test needs only the order of the values. It has power against many
departures (trend, clustering, cycles) and is the best against none of
them; for a monotone trend a rank test of trend has more power. Values
equal to `thr` and zero differences carry no type and are dropped (the
convention of the book), which conditions on their positions. Missing
values are refused unless `narm = TRUE`, which drops them and joins the
values on each side. Type 1 and type 2 can be swapped without changing
\\R\\ or its distribution.

Reproduces Gibbons and Chakraborti (2011) Example 3.2.1 (R = 6, n1 = 4,
n2 = 6: exact P(R \>= 6) = 0.5952, P(R = 6) = 0.2857, mean 5.8, sd
1.424, normal 0.5835) and Example 3.4.1, p. 94 (13 annual counts, R = 2
runs up and down; the book's left-tail critical value at the 0.01 level
is R = 4, exact level P(R \<= 4) = 0.0026, so R = 2 rejects).

Errors: `x` not numbers, text, a factor or TRUE and FALSE; missing
values without `narm`; `thr` not one finite number, or given for `"ud"`
or for labels; labels of other than two kinds; one kind only after
dropping the values equal to `thr`; fewer than three values with
non-zero differences for `"ud"`.

## References

Gibbons, J. D. and Chakraborti, S. (2011). *Nonparametric Statistical
Inference*, 5th ed. Chapman and Hall/CRC, Boca Raton. Chapter 3,
sections 3.2 and 3.4, pp. 76-95.

Wald, A. and Wolfowitz, J. (1940). On a test whether two samples are
from the same population. *The Annals of Mathematical Statistics*,
11(2), 147-162.
[doi:10.1214/aoms/1177731909](https://doi.org/10.1214/aoms/1177731909)

Levene, H. and Wolfowitz, J. (1944). The covariance matrix of runs up
and down. *The Annals of Mathematical Statistics*, 15(1), 58-69.
[doi:10.1214/aoms/1177731314](https://doi.org/10.1214/aoms/1177731314)

## See also

[`rndtst()`](https://rootcoder007.github.io/crimlab/reference/rndtst.md)
for a randomisation test of two groups;
[`stpcp()`](https://rootcoder007.github.io/crimlab/reference/stpcp.md)
for change points in a series.

## Examples

``` r
# above (A) or below (B) the usual high, ten days in a row
runtst(c("A", "A", "B", "A", "B", "B", "A", "A", "A", "B"),
       alt = "greater")
#> runtst: runs above and below, greater-sided
#>   n1 = 6 (A), n2 = 4 (B)
#>   runs = 6, null mean 5.8, sd 1.424
#>   exact p = 0.5952; normal z = -0.2107, p = 0.5835
# a trend in yearly counts: runs up and down
runtst(c(12362, 12739, 13057, 13955, 14123, 15698, 17523, 18610,
         19842, 20310, 22500, 23080, 21916), type = "ud", alt = "less")
#> runtst: runs up and down, less-sided
#>   m = 13 values with non-zero differences
#>   runs = 2, null mean 8.333, sd 1.41
#>   exact p = 1.315e-06; normal z = -4.136, p = 1.765e-05
# daily calls about the median
set.seed(2)
runtst(rpois(60, 20))$p
#> [1] 0.6022799
try(runtst(c("a", "b", "c")))
#> Error : runtst: `x` must hold labels of two kinds, not 3.
```
