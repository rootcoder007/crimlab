# Calibrated likelihood ratios

Recalibrates a set of likelihood ratios against the truth with the
pool-adjacent-violators algorithm, keeping their order. The result can
hold 0 and `Inf`: the data never contradicted those ratios. See
`proof("lrcal")`.

## Usage

``` r
lrcal(same, diff)
```

## Arguments

- same:

  Likelihood ratios from same-source comparisons: positive numbers.

- diff:

  Likelihood ratios from different-source comparisons: positive numbers.

## Value

A list: `same` and `diff`, the calibrated ratios in the order given.

## Details

All the ratios are sorted together (ties kept as one block) and each is
given the share \\\hat q\\ of same-source comparisons in its block, the
blocks pooled until those shares never fall as the ratio grows (Ayer et
al. 1955). The calibrated ratio is that share turned back into a ratio,
with the prior odds of the set removed: \$\$\mathrm{LR}^{\mathrm{cal}} =
\frac{\hat q}{1 - \hat q} \frac{N_d}{N_s},\$\$ with \\N_s\\ and \\N_d\\
the numbers of same-source and different-source ratios. The calibration
is fitted to these data: on the same data it flatters a system, so judge
it on a separate set.

Ramos, Meuwly, Haraksim and Berger (2020, ch. 7, sec. 7.3.2) give the
pool-adjacent-violators algorithm as the means of separating
discrimination from calibration.

## Setting and notation

\\N_s\\, \\N_d\\ as in
[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md);
\\\hat q\\ the share of same-source comparisons in a pooled block of the
sorted ratios.

## Algorithm

Sort all \\N_s + N_d\\ ratios, form a block per distinct value, then
merge adjacent blocks while a share falls (pool adjacent violators);
each ratio takes its block's share, mapped as above.

## Assumptions

The truth of every comparison is known and the set represents casework;
only the order of the ratios is used.

## References

Ayer, M., Brunk, H. D., Ewing, G. M., Reid, W. T. and Silverman, E.
(1955). An empirical distribution function for sampling with incomplete
information. *The Annals of Mathematical Statistics*, 26(4), 641-647.
[doi:10.1214/aoms/1177728423](https://doi.org/10.1214/aoms/1177728423)

Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020).
Validation of forensic automatic likelihood ratio methods. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, chapter 7. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-7](https://doi.org/10.1201/9780367527709-7)

## Examples

``` r
lrcal(same = c(50, 200, 8), diff = c(0.01, 0.2, 1.5))
#> $same
#> [1] Inf Inf Inf
#> 
#> $diff
#> [1] 0 0 0
#> 
```
