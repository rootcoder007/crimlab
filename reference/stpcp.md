# Change point: a step in a series and Pettitt's test

Asks whether a series moved to a new level, and where. The step scan
takes every split after period `k` with at least `minseg` periods on
each side, and the largest between-segment sum of squares \$\$T = \max_k
T_k, \qquad T_k = \frac{k (n - k)}{n} (\bar y_a - \bar y_b)^2,\$\$ with
\\\bar y_a\\ and \\\bar y_b\\ the means before and after the split. Its
p-value comes from the same maximum over reorderings of the series:
every ordering when \\n!\\ is at most `nperm`, giving the exact share of
orderings with \\T^\* \ge T\\; otherwise `nperm` = \\B\\ random ones,
\\p = (1 + \\\\T^\* \ge T\\) / (1 + B)\\. So it is a test of a step
anywhere, not of the best split alone. Pettitt's rank test takes the
split with the largest \\\|U_t\|\\, with \$\$U_t = \sum\_{i \le t}
\sum\_{j \> t} \mathrm{sign}(y_j - y_i), \qquad K = \max_t \|U_t\|,
\qquad p \approx 2 \exp\Big(\frac{-6 K^2}{n^3 + n^2}\Big)\$\$ (capped at
1; the approximation is for \\p\\ below about 0.5). Both assume
exchangeable periods under no change: a steady trend can read as a step.
A step found is a change in level, not its cause.

## Usage

``` r
stpcp(y, x = NULL, minseg = 2, nperm = 9999, seed = NULL)
```

## Arguments

- y:

  The series, in period order: finite numbers.

- x:

  `NULL` (default; no `at` column), or the periods (any vector, one per
  value): `at` then names the last period before each change.

- minseg:

  The fewest periods on either side of a step: one whole number from 1
  (default 2).

- nperm:

  The reorderings of the step scan's null: one whole number from 1
  (default 9999).

- seed:

  `NULL` to draw the seed from R's generator, or one whole number from
  0.

## Value

An object of class `stpcp`, a list: `tab`, one row for each test
(`test`, `k`, the last period before the change, the means `before` and
`after`, the statistic `stat` (T or K) and `p`, with `at` from `x`);
`nperm`, the orderings used; `exact`; and `n`.

## Details

Errors: `y` not finite or with fewer than `2 * minseg` values; `minseg`
or `nperm` not a whole number from 1; `x` of another length.

**Notation.** Values \\y_1, \dots, y_n\\ in period order; \\k\\ the
split; \\K = \max_t \|U_t\|\\.

**Algorithm.** One scan of the splits for \\T\\ and for \\K\\; the
reorderings enumerated, or drawn at random from `seed`.

**Assumptions.** Exchangeable periods under no change (above); one step
at most; Pettitt's p-value is approximate.

## References

Pettitt, A. N. (1979). A non-parametric approach to the change-point
problem. *Journal of the Royal Statistical Society, Series C*, 28(2),
126-135. [doi:10.2307/2346729](https://doi.org/10.2307/2346729)

## Examples

``` r
stpcp(c(100, 104, 98, 60, 63, 58), x = 2018:2023)
#> stpcp: 6 periods; step p-value exact over 720 orderings
#>     test k   before    after     stat         p   at
#>     step 3 100.6667 60.33333 2440.167 0.1000000 2020
#>  pettitt 3 100.6667 60.33333    9.000 0.2907114 2020
stpcp(c(100, 104, 98, 101, 97, 60, 63, 58, 61, 59), nperm = 999, seed = 1)
#> stpcp: 10 periods; step p-value from 999 orderings
#>     test k before after   stat         p
#>     step 5    100  60.2 3960.1 0.0100000
#>  pettitt 5    100  60.2   25.0 0.0661425
```
