# Log-likelihood-ratio cost after recalibration

Splits the cost of a set of likelihood ratios into `min`, their cost
after recalibration with the pool-adjacent-violators algorithm, which
keeps their order and gives each block of pooled ratios the value that
costs that block least, and `cal`, the rest (`cllr - min`). That `min`
is the least cost of every order-keeping recalibration, so that `cal` is
never negative, is not proved. A system can separate the two kinds of
comparison well and still report ratios that are too large or too small.
See `proof("cllrmin")` and `proof("lrcal")`.

## Usage

``` r
cllrmin(same, diff)
```

## Arguments

- same:

  Likelihood ratios from same-source comparisons: positive numbers.

- diff:

  Likelihood ratios from different-source comparisons: positive numbers.

## Value

A named numeric vector: `cllr`, `min` and `cal`, with
`cllr = min + cal`.

## Details

With \\N_s\\ same-source and \\N_d\\ different-source ratios,
\$\$C\_{\mathrm{llr}} = \frac{1}{2 \log 2} \Big(\frac{1}{N_s} \sum\_{i}
\log(1 + 1/\mathrm{LR}\_i) + \frac{1}{N_d} \sum\_{j} \log(1 +
\mathrm{LR}\_j)\Big),\$\$ the first sum over the same-source and the
second over the different-source ratios, and `min` is the same cost of
the ratios of
[`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md).
The values are in bits: 0 is perfect, 1 is a system that always reports
1.

Ramos, Meuwly, Haraksim and Berger (2020, ch. 7, secs. 7.3.2 and 7.3.3)
set out this split into discrimination and calibration and its place in
validation.

## Setting and notation

\\\mathrm{LR}\_i\\ (\\N_s\\ same-source) and \\\mathrm{LR}\_j\\ (\\N_d\\
different-source) as in
[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md);
`min` the cost of the calibrated ratios of
[`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md).

## Algorithm

The pool-adjacent-violators fit of
[`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md)
(one pass over the sorted ratios, \\O(N \log N)\\ for the sort), then
the cost of both sets of ratios in closed form.

## Assumptions

As for
[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md); in
addition the calibration is fitted to the same data, so `min` is
optimistic for new data.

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
cllrmin(same = c(50, 200, 8), diff = c(0.01, 0.2, 1.5))
#>      cllr       min       cal 
#> 0.3008346 0.0000000 0.3008346 
```
