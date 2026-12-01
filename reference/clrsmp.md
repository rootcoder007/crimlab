# Clearance-rate decomposition and Simpson's paradox

Splits the change in an aggregate clearance rate between two periods,
areas or services (A and B) into a rate effect, from each offence type
clearing more or less, and a mix effect, from the workload moving
between types that clear at different rates (Kitagawa's decomposition).
The two always add up to the change. When every type clears better in B
and the aggregate still falls, the fall is all mix: Simpson's paradox,
and the reason an aggregate clearance rate cannot be read as performance
without the split by type. See `proof("clrsmp")`.

## Usage

``` r
clrsmp(clra, reca, clrb, recb)
```

## Arguments

- clra:

  Offences cleared in A, by type: non-negative numbers, as a numeric
  vector, a 1-d table, a list of single numbers or a one-row data frame.

- reca:

  Offences recorded in A, by type: positive numbers, in the forms of
  `clra`; named inputs are matched to `clra` by name, unnamed ones by
  position (only names protect against a mismatch).

- clrb:

  Offences cleared in B, by type: non-negative numbers, in the forms of
  `clra`, matched by name.

- recb:

  Offences recorded in B, by type: positive numbers, in the forms of
  `clra`, matched by name.

## Value

A list. `parts`, a data frame with one row per type, in the order of
`clra`: `part`, `ratea`, `rateb` (clearance rates), `sharea`, `shareb`
(shares of the recorded workload), `rateeff` and `mixeff`. `total`, a
named numeric vector: `ratea`, `rateb` (aggregate rates), `change`,
`rateeff`, `mixeff` (with `change = rateeff + mixeff`), `up` and `down`
(types whose rate rose or fell) and `simpson`: 2 when every type moved
one way and the aggregate the other, 1 when the aggregate change and the
rate effect differ in sign, 0 otherwise.

## Details

With \\r\_{Ak}\\ and \\r\_{Bk}\\ the clearance rates of type \\k\\
(cleared over recorded), \\w\_{Ak}\\ and \\w\_{Bk}\\ its shares of the
recorded workload, \\R_A\\ and \\R_B\\ the aggregate rates and \\\bar R
= (R_A + R_B) / 2\\, \$\$\mathrm{rateeff}\_k = \frac{w\_{Ak} +
w\_{Bk}}{2} (r\_{Bk} - r\_{Ak}), \quad \mathrm{mixeff}\_k =
\Big(\frac{r\_{Ak} + r\_{Bk}}{2} - \bar R\Big) (w\_{Bk} - w\_{Ak}),\$\$
and \\R_B - R_A = \sum_k \mathrm{rateeff}\_k + \sum_k
\mathrm{mixeff}\_k\\ exactly. Each part's mix term is measured from the
mean of the two aggregate rates, so a part's term is negative when work
moved toward a part that clears below average; the centre changes how
the mix effect is shared among the parts, never its total (the shares
sum to 1 in each period). `rateeff` and `mixeff` are Kitagawa's split
with midpoint weights, not the natural direct and indirect effects of a
causal model: for those, see
[`medpth()`](https://rootcoder007.github.io/crimlab/reference/medpth.md).

**Notation and algorithm.** Types \\k = 1, \dots, K\\ with cleared
counts \\c\_{Ak}\\, \\c\_{Bk}\\ and recorded counts \\n\_{Ak}\\,
\\n\_{Bk}\\: \\r\_{Ak} = c\_{Ak} / n\_{Ak}\\, \\w\_{Ak} = n\_{Ak} /
\sum_l n\_{Al}\\, \\R_A = \sum_k c\_{Ak} / \sum_k n\_{Ak} = \sum_k
w\_{Ak} r\_{Ak}\\, likewise for B. `up` and `down` count the types with
\\r\_{Bk} \> r\_{Ak}\\ and \\r\_{Bk} \< r\_{Ak}\\. Closed form, one
pass; nothing is estimated, so the parts carry no sampling error. The
split assumes the same types in both periods; a type absent from one
cannot enter.

A clearance rate counts what the police recorded as cleared; a rise can
come from changes in recording or charging practice as well as from more
cases solved.

Errors: a cleared count below 0 or a recorded count not above 0, inputs
that do not match by name or length.

With the 1973 Berkeley admissions of Barocas, Hardt and Narayanan (2023,
Table 5.1) (men as A, women as B, departments as types, admissions as
clearances) it gives aggregate rates 0.4365 and 0.3033, a positive rate
effect and `simpson = 1`.

## References

Kitagawa, E. M. (1955). Components of a difference between two rates.
*Journal of the American Statistical Association*, 50(272), 1168-1194.
[doi:10.1080/01621459.1955.10501299](https://doi.org/10.1080/01621459.1955.10501299)

Barocas, S., Hardt, M. and Narayanan, A. (2023). *Fairness and Machine
Learning: Limitations and Opportunities*. MIT Press.
<https://fairmlbook.org>

## Examples

``` r
# both types clear better in B, yet the aggregate falls
clrsmp(clra = c(minor = 90, serious = 20), reca = c(100, 50),
       clrb = c(19, 60), recb = c(20, 140))
#> $parts
#>      part ratea     rateb    sharea shareb    rateeff     mixeff
#> 1   minor   0.9 0.9500000 0.6666667  0.125 0.01979167 -0.1687066
#> 2 serious   0.4 0.4285714 0.3333333  0.875 0.01726190 -0.1079303
#> 
#> $total
#>       ratea       rateb      change     rateeff      mixeff          up 
#>  0.73333333  0.49375000 -0.23958333  0.03705357 -0.27663690  2.00000000 
#>        down     simpson 
#>  0.00000000  2.00000000 
#> 
```
