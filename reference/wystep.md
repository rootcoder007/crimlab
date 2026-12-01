# Westfall-Young stepdown p-values

Adjusted p-values for several hypotheses tested together, from the joint
null distribution of their statistics (permutations or bootstrap draws),
holding the family-wise error rate while using the correlation between
the tests.

## Usage

``` r
wystep(obs, null)
```

## Arguments

- obs:

  The observed statistics: finite numbers, one per hypothesis.

- null:

  The statistics under the null: a numeric matrix, one row per draw and
  one column per hypothesis.

## Value

A data frame, one row per hypothesis in the order of `obs`: `stat`, `p`
(the share of draws of that statistic at least as large in absolute
value) and `padj` (the stepdown p-value).

## Details

The statistics are ordered by size, `|t_(1)| >= ... >= |t_(K)|`. For
each null draw `b`, `q_bj = max_{r >= j} |t*_b(r)|`; the adjusted
p-value of the `j`-th is the share of draws with `q_bj >= |t_(j)|`, made
monotone: `p~_(j) = max(p~_(j-1), p_(j))` (Westfall and Young 1993,
algorithm 2.8). Draws with a missing or infinite statistic are left out.
With \\B\\ draws: \$\$q\_{bj} = \max\_{r \ge j} \|t^\*\_{b(r)}\|, \quad
\tilde p\_{(j)} = \max\_{l \le j} \frac{1}{B} \sum_b 1(q\_{bl} \ge
\|t\_{(l)}\|).\$\$ There is no \\+1\\ in numerator or denominator;
equality is judged within \\10^{-12}\\.

**Notation.** Hypotheses \\j = 1, \dots, K\\ with statistics \\t_j\\,
null draws \\t^\*\_{bj}\\, \\b = 1, \dots, B\\.

**Algorithm.** One sort of the statistics and a running maximum per
draw, \\O(B K)\\ after the sort.

**Assumptions.** The draws are from the joint null distribution of the
statistics (subset pivotality), as permutations of a randomised design
give it.

## Romano-Wolf correction

With `null` holding draws from the estimated joint normal distribution
of the t-statistics (each draw of the estimates taken from a normal with
mean 0 and the estimated covariance, then divided by the standard
errors), this is the Romano-Wolf correction as the Golub Capital Social
Impact Lab (2023, sec. 4.1) applies it.

## References

Westfall, P. H. and Young, S. S. (1993). *Resampling-Based Multiple
Testing: Examples and Methods for p-Value Adjustment*. Wiley, New York.
ISBN 978-0-471-55761-6.

Golub Capital Social Impact Lab (2023). *Machine Learning-based Causal
Inference Tutorial* (version of 11 May 2023).
<https://bookdown.org/stanfordgsbsilab/ml-ci-tutorial/>

## Examples

``` r
set.seed(1)
null <- matrix(rnorm(3000), ncol = 3)
wystep(c(2.5, 0.4, -2.1), null)
#>   stat     p  padj
#> 1  2.5 0.012 0.044
#> 2  0.4 0.694 0.694
#> 3 -2.1 0.040 0.081
```
