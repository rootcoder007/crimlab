# Log-likelihood-ratio cost

Scores a set of likelihood ratios against the truth. Ratios from
same-source comparisons should be large and ratios from different-source
comparisons small. The cost is 1 for a system that always answers 1. It
is above 0 for any set of ratios, and tends to 0 as the ratios of a
system that separates the two kinds perfectly grow without bound. See
`proof("cllr")` and
[`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md).

## Usage

``` r
cllr(same, diff)
```

## Arguments

- same:

  Likelihood ratios from same-source comparisons: positive numbers.

- diff:

  Likelihood ratios from different-source comparisons: positive numbers.

## Value

One number, the cost in bits.

Errors: either set empty, or a ratio that is not a positive number.

## Details

With \\N_s\\ same-source ratios \\\mathrm{LR}\_i\\ and \\N_d\\
different-source ratios \\\mathrm{LR}\_j\\, \$\$C\_{\mathrm{llr}} =
\frac{1}{2} \Big(\frac{1}{N_s} \sum_i \log_2(1 + 1/\mathrm{LR}\_i) +
\frac{1}{N_d} \sum_j \log_2(1 + \mathrm{LR}\_j)\Big).\$\$ A same-source
ratio below 1 or a different-source ratio above 1 adds more than 1 bit;
a value above 1 overall means the ratios do worse than reporting 1.
[`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md)
splits the cost into discrimination and calibration.

Ramos, Meuwly, Haraksim and Berger (2020, ch. 7, secs. 7.3.1 to 7.3.3)
set out \\C\_{llr}\\ as the empirical cross-entropy at even prior odds,
its split by the pool-adjacent-violators algorithm into discrimination
and calibration, and its place in validation.

## Setting and notation

\\\mathrm{LR}\_i\\, \\i = 1, \dots, N_s\\, the ratios of comparisons
known to be of the same source (`same`) and \\\mathrm{LR}\_j\\, \\j = 1,
\dots, N_d\\, of different sources (`diff`).

## Algorithm

A closed form: two means of \\\log_2(1 + x)\\ (computed as `log1p` over
\\\log 2\\).

## Assumptions

The comparisons are a fair sample of the casework conditions the system
will meet, and the truth of each is known; the cost weighs the two kinds
equally (prior odds 1).

## References

Brummer, N. and du Preez, J. (2006). Application-independent evaluation
of speaker detection. *Computer Speech and Language*, 20(2-3), 230-275.
[doi:10.1016/j.csl.2005.08.001](https://doi.org/10.1016/j.csl.2005.08.001)

Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020).
Validation of forensic automatic likelihood ratio methods. In Banks, D.,
Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, chapter 7. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-7](https://doi.org/10.1201/9780367527709-7)

## Examples

``` r
cllr(same = c(50, 200, 8), diff = c(0.01, 0.2, 1.5))
#> [1] 0.3008346
```
