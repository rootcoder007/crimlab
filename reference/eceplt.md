# Empirical cross-entropy plot

The information a set of likelihood ratios still leaves missing, across
prior odds: for the ratios as reported, for the same ratios after
calibration, and for a system that always reports 1. Reported ratios
above the last curve do harm at that prior. At even prior odds the first
two curves pass through the values of
[`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md).
[`proof()`](https://rootcoder007.github.io/crimlab/reference/proof.md)
records no theorem for this plot.

## Usage

``` r
eceplt(same, diff, lo = seq(-2.5, 2.5, by = 0.05), ...)
```

## Arguments

- same:

  Likelihood ratios from same-source comparisons: positive numbers.

- diff:

  Likelihood ratios from different-source comparisons: positive numbers.

- lo:

  The prior log10 odds to draw at. Default `seq(-2.5, 2.5, by = 0.05)`.

- ...:

  Passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

Invisibly, a data frame: `lo` (the prior log10 odds), `ece`, `min` and
`ref` (each in bits, as above).

## Details

With prior log10 odds \\o\\, prior odds \\O = 10^o\\ and prior
probability \\\pi = O / (1 + O)\\, the empirical cross-entropy is
\$\$\mathrm{ECE}(o) = \frac{\pi}{N_s} \sum_i \log_2\Big(1 +
\frac{1}{\mathrm{LR}\_i O}\Big) + \frac{1 - \pi}{N_d} \sum_j \log_2(1 +
\mathrm{LR}\_j O),\$\$ the first sum over the same-source and the second
over the different-source ratios. `ece` uses the ratios as given, `min`
those of
[`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md),
and `ref` a ratio of 1 for every comparison. At \\o = 0\\ `ece` and
`min` equal `cllr` and `min` of
[`cllrmin()`](https://rootcoder007.github.io/crimlab/reference/cllrmin.md).

The empirical cross-entropy is the formula of Aitken and Taroni (2020,
ch. 1, sec. 1.12) and of Ramos et al. (2020, ch. 7, sec. 7.3.1).

## Setting and notation

\\o\\ the prior log10 odds (`lo`), \\O = 10^o\\, \\\pi\\ the prior
probability, \\N_s\\, \\N_d\\ as in
[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md).

## Algorithm

The calibrated ratios once
([`lrcal()`](https://rootcoder007.github.io/crimlab/reference/lrcal.md)),
then the closed form at each \\o\\: \\O(N)\\ per point.

## Assumptions

As for
[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md):
the comparisons represent casework; `min` is fitted to the same data.

## References

Ramos, D. and Gonzalez-Rodriguez, J. (2013). Reliable support: measuring
calibration of likelihood ratios. *Forensic Science International*,
230(1-3), 156-169.
[doi:10.1016/j.forsciint.2013.04.014](https://doi.org/10.1016/j.forsciint.2013.04.014)

Aitken, C. and Taroni, F. (2020). The history of forensic inference and
statistics: a thematic perspective. In Banks, D., Kafadar, K., Kaye, D.
H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 1.
Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-1](https://doi.org/10.1201/9780367527709-1)

Ramos, D., Meuwly, D., Haraksim, R. and Berger, C. E. H. (2020).
Validation of forensic automatic likelihood ratio methods. In the same
handbook, chapter 7.
[doi:10.1201/9780367527709-7](https://doi.org/10.1201/9780367527709-7)

## Examples

``` r
eceplt(same = c(50, 200, 8, 0.5), diff = c(0.01, 0.2, 1.5, 0.001))
```
