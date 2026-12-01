# Tippett plot

For each value on the axis, the share of same-source and of
different-source likelihood ratios above it. A good system keeps the
same-source curve high to the right of 0 and the different-source curve
low; where each crosses 0 shows the rate of misleading evidence.
[`proof()`](https://rootcoder007.github.io/crimlab/reference/proof.md)
records no theorem for this plot.

## Usage

``` r
tipplt(same, diff, ...)
```

## Arguments

- same:

  Likelihood ratios from same-source comparisons: positive numbers.

- diff:

  Likelihood ratios from different-source comparisons: positive numbers.

- ...:

  Passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

Invisibly, a list of two data frames, `same` and `diff`, each with
`log10lr` and `share` (the share of ratios at or above it).

## Details

The curves are drawn against \\\log\_{10}\\ of the ratio: a point at
\\t\\ has height \\\frac{1}{N}\\\\i : \log\_{10}\mathrm{LR}\_i \ge t\\\\
over the \\N\\ ratios of that kind. The height of the different-source
curve at 0 is the rate of misleading evidence in favour of the same
source; one minus the height of the same-source curve just above 0 is
the rate in favour of different sources.

Aitken and Taroni (2020, ch. 1, sec. 1.12) describe Tippett plots and
the rates of misleading evidence read off them; they count the values
greater than a point, the curves here those at or above it, which
differs only at ties.

## Setting and notation

\\\mathrm{LR}\_i\\ of each kind as in
[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md),
\\t\\ a point on the \\\log\_{10}\\ axis, \\N\\ the ratios of the kind.

## Algorithm

Each kind sorted; the share at or above each of its distinct values (a
step function), in closed form.

## Assumptions

The curves describe the given comparisons; read as rates of misleading
evidence they assume the comparisons represent casework.

## References

Meuwly, D., Ramos, D. and Haraksim, R. (2017). A guideline for the
validation of likelihood ratio methods used for forensic evidence
evaluation. *Forensic Science International*, 276, 142-153.
[doi:10.1016/j.forsciint.2016.03.048](https://doi.org/10.1016/j.forsciint.2016.03.048)

Aitken, C. and Taroni, F. (2020). The history of forensic inference and
statistics: a thematic perspective. In Banks, D., Kafadar, K., Kaye, D.
H. and Tackett, M. (eds.), *Handbook of Forensic Statistics*, chapter 1.
Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-1](https://doi.org/10.1201/9780367527709-1)

## See also

[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md),
[`eceplt()`](https://rootcoder007.github.io/crimlab/reference/eceplt.md).

## Examples

``` r
tipplt(same = c(50, 200, 8, 0.5), diff = c(0.01, 0.2, 1.5, 0.001))
```
