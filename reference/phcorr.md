# Phase-only and normalised cross-correlation of two images

Scores the similarity of a questioned impression and a reference image
and finds the translation that aligns them, by phase-only correlation
(Kuglin and Hines 1975) or normalised cross-correlation, computed with
the package's FFT in two dimensions. This goes beyond the methods of
Wiesner, Kaplan-Damary, Eltzner and Huckemann (2020, ch. 17), which
describe no comparison score; it is offered for score-based likelihood
ratios built from same-source and different-source scores
([`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md)).
The plot draws the correlation surface with its peak.

## Usage

``` r
phcorr(a, b, mthd = c("poc", "ncc"))

# S3 method for class 'phcorr'
print(x, ...)

# S3 method for class 'phcorr'
plot(x, ...)
```

## Arguments

- a, b:

  Two grey images of the same size: numeric matrices, or
  [`pnmrd()`](https://rootcoder007.github.io/crimlab/reference/pnmrd.md),
  [`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md)
  or
  [`thrbin()`](https://rootcoder007.github.io/crimlab/reference/thrbin.md)
  results.

- mthd:

  `"poc"` (phase-only, the default) or `"ncc"`.

- x:

  A `"phcorr"` object.

- ...:

  Ignored (print) or passed to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html) (plot).

## Value

An object of class `"phcorr"`: `peak` (the score), `shift` (rows,
columns), `surf` (the surface, shifts \\0, 1, \dots\\ along each side),
`mthd`, `dim` (the padded size).

## Setting and notation

Images \\a, b\\ of \\H \times W\\ pixels (padded to powers of 2, see
below), \\x = (r, c)\\ taken modulo the size, \\A, B\\ their discrete
Fourier transforms. Normalised cross-correlation (the Pearson
correlation of \\a\\ with \\b\\ shifted circularly by \\s\\):
\$\$\rho(s) = \frac{\sum_x (a(x) - \bar a)(b(x - s) - \bar b)}{HW
\sigma_a \sigma_b},\$\$ \\\sigma\\ with divisor \\HW\\. Phase-only
correlation: \$\$q(s) = \frac{1}{HW} \sum_k
\frac{A(k)\overline{B(k)}}{\|A(k) \overline{B(k)}\|} e^{2\pi \mathrm{i}
\langle k, s\rangle},\$\$ terms with \\\|A\bar B\|\\ below \\10^{-12}\\
of its maximum set to 0. If \\b\\ is \\a\\ shifted circularly by \\-d\\,
both peak at \\s = d\\, with value 1. `shift` reports the peak as signed
offsets in \\(-H/2, H/2\]\\ rows and \\(-W/2, W/2\]\\ columns: moving
\\b\\ by `shift` aligns it with \\a\\.

## Algorithm

Images whose sides are not powers of 2 are padded at the bottom and
right to the next powers of 2 with each image's mean (so the padding
adds nothing to the centred products of the NCC). Two forward 2-D FFTs
(radix-2 along columns, then rows), the cross-power spectrum, one
inverse: \\O(HW \log(HW))\\. The peak is the first maximum in
column-major order.

## Assumptions and limits

Circular shifts: content leaving one side re-enters on the other, so
with large shifts and padding the peak value falls below what a linear
overlap would give. Rotation and scale are not searched (no
Fourier-Mellin or log-polar step): align the images first. A high peak
says the two images are similar; it says nothing by itself about how
many other shoes would give as high a peak. For a likelihood ratio,
compute the score for many known same-source and different-source pairs
from a relevant population and calibrate
([`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md),
[`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md),
[`tipplt()`](https://rootcoder007.github.io/crimlab/reference/tipplt.md)).

## References

Kuglin, C. D. and Hines, D. C. (1975). The phase correlation image
alignment method. In *Proceedings of the IEEE International Conference
on Cybernetics and Society*, New York, 163-165. Equations (1) and (2),
p. 163.

Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020).
Shoeprints: the path from practice to science. In Banks, D., Kafadar,
K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, 391-410. Chapman and Hall/CRC, Boca Raton.
[doi:10.1201/9780367527709-17](https://doi.org/10.1201/9780367527709-17)

## See also

[`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md),
[`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md)

## Examples

``` r
a <- outer(1:32, 1:64, function(i, j) sin(i / 3) * cos(j / 5) + (i > 20))
b <- a[c(5:32, 1:4), c(9:64, 1:8)]  # a shifted by -(4, 8)
p <- phcorr(a, b)
p
#> Phase-only correlation: peak 1.0000 at a shift of 4 rows, 8 columns (64 x 32)
plot(p)
```
