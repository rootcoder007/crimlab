# Morisita's index of dispersion

Morisita's (1959) index of the counts \\x_1, \dots, x_n\\ in \\n\\ equal
quadrats, \$\$I = n \\ \frac{\sum_i x_i^2 - S}{S^2 - S}, \qquad S =
\sum_i x_i,\$\$ is 1 for a random pattern, above for clumping (\\n\\
when all fall in one quadrat), below for an even spread. With
\\\chi^2\_{u}\\ and \\\chi^2\_{c}\\ the quantiles of chi-square on \\n -
1\\ degrees of freedom with \\1 - crit/2\\ and \\crit/2\\ of the
distribution above them, the uniform and clumped indices are \$\$M_u =
\frac{\chi^2_u - n + S}{S - 1}, \qquad M_c = \frac{\chi^2_c - n + S}{S -
1},\$\$ and the standardised index of Smith-Gill (1975) maps \\I\\ onto
\\\[-1, 1\]\\ with \\M_u\\ at \\-0.5\\ and \\M_c\\ at \\0.5\\: \\0.5 +
0.5 (I - M_c) / (n - M_c)\\ when \\I \ge M_c \> 1\\, \\0.5 (I - 1) /
(M_c - 1)\\ when \\M_c \> I \ge 1\\, \\-0.5 (I - 1) / (M_u - 1)\\ when
\\1 \> I \> M_u\\, and \\-0.5 + 0.5 (I - M_u) / M_u\\ when \\1 \> M_u \>
I\\. \\\chi^2 = I (S - 1) + n - S\\ has the chi-square distribution on
\\n - 1\\ degrees of freedom under randomness; `p` is its upper tail. A
standardised index beyond \\\pm 0.5\\ marks clumping (above) or an even
spread (below) at level `crit`. These are the values of
`vegan::dispindmorisita()`.

## Usage

``` r
morsta(counts, crit = 0.05)
```

## Arguments

- counts:

  The counts: numbers from 0, at least two, adding up to more than 1 (a
  [`qdrtst()`](https://rootcoder007.github.io/crimlab/reference/qdrtst.md)
  count matrix will do).

- crit:

  The level of the critical indices, above 0 and below 1. Default
  `0.05`.

## Value

A named vector: `imor`, `mclu`, `muni`, `imst`, `chi` and `p` (its upper
chi-square tail).

## Setting and notation

Quadrats \\i = 1, \dots, n\\ with counts \\x_i\\, \\S = \sum_i x_i\\;
the symbols above.

## Algorithm

Closed forms with the two chi-square quantiles
([`qchisq()`](https://rdrr.io/r/stats/Chisquare.html)), the standardised
index by the four cases above, and \\p = P(\chi^2\_{n-1} \ge \chi^2)\\.

## Assumptions

Equal quadrats, counts of individuals (not measurements), and under
randomness a multinomial allocation of the \\S\\ points; the chi-square
reference is asymptotic and poor for small \\S\\.

## References

Morisita, M. (1959). Measuring of the dispersion of individuals and
analysis of the distributional patterns. *Memoirs of the Faculty of
Science, Kyushu University, Series E (Biology)*, 2, 215-235.

Smith-Gill, S. J. (1975). Cytophysiological basis of disruptive
pigmentary patterns in the leopard frog *Rana pipiens*. II. Wild type
and mutant cell-specific patterns. *Journal of Morphology*, 146(1),
35-54.
[doi:10.1002/jmor.1051460103](https://doi.org/10.1002/jmor.1051460103)

## See also

[`qdrtst()`](https://rootcoder007.github.io/crimlab/reference/qdrtst.md)
for the counts

## Examples

``` r
morsta(c(3, 0, 7, 12, 1, 4, 0, 9))
#>         imor         mclu         muni         imst          chi            p 
#> 1.676190e+00 1.257508e+00 8.482820e-01 5.310481e-01 3.066667e+01 7.161935e-05 
```
