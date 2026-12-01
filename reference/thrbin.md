# Binarisation by minimum cross entropy or Otsu thresholds

Sets every pixel of a grey image to white (pattern) or black
(background) by one global threshold, chosen by the minimum cross
entropy criterion of Li and Lee (1993) as in the ElementAccidentalSensor
of Wiesner, Kaplan-Damary, Eltzner and Huckemann (2020, sec. 17.7.1), or
by Otsu's (1979) between-class variance. The plot shows the binary image
and the criterion against the threshold.

## Usage

``` r
thrbin(x, mthd = c("li", "otsu"))

# S3 method for class 'thrbin'
print(x, ...)

# S3 method for class 'thrbin'
plot(x, ...)
```

## Arguments

- x:

  A grey image: a numeric matrix in \\\[0, 1\]\\, or a
  [`pnmrd()`](https://rootcoder007.github.io/crimlab/reference/pnmrd.md)
  or
  [`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md)
  result. For [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), a `thrbin`
  result.

- mthd:

  `"li"` (minimum cross entropy, the chapter's choice) or `"otsu"`
  (default `"li"`).

- ...:

  Ignored (print) or passed to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html) (plot).

## Value

An object of class `"thrbin"`: `img` (logical matrix, `TRUE` white),
`thr`, `crit` (the criterion for \\t = 2, \dots, 256\\, `NaN` where a
class is empty), `mthd`.

## Setting and notation

Grey values \\I \in \[0, 1\]\\ are put on the levels \\i = \lfloor 255 I
\rfloor + 1 \in \\1, \dots, 256\\\\ with counts \\h_i\\. For a threshold
\\t \in \\2, \dots, 256\\\\ the classes are \\i \< t\\ (background) and
\\i \ge t\\ (pattern), with sizes \\n_1, n_2\\, shares \\\omega_k =
n_k/N\\ and mean levels \\\mu_1(t), \mu_2(t)\\. Minimum cross entropy
(the cross entropy between the image and its two-level version, its
constant term dropped; levels start at 1 so the logarithms exist):
\$\$\eta(t) = -\sum\_{i\<t} i h_i \log\mu_1(t) - \sum\_{i \ge t} i h_i
\log\mu_2(t), \qquad t^\* = \arg\min_t \eta(t);\$\$ Otsu: \\t^\* =
\arg\max_t \omega_1\omega_2(\mu_1 - \mu_2)^2\\. Only thresholds with
both classes non-empty; the smallest on ties. A pixel is white when its
level is at least \\t^\*\\, that is when \\I \ge (t^\* - 1)/255\\
(`thr`).

## Algorithm

The 256-bin histogram and its cumulative sums, every threshold in turn:
\\O(N + 256)\\. Exhaustive search, not the iterative scheme of later
papers, so the global optimum on the levels is found.

## Assumptions and limits

One threshold for the whole image assumes the pattern and background
have separable grey levels after preprocessing
([`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md));
uneven lighting left in the image becomes false pattern or false
background, and so false candidate accidentals. Quantisation to 256
levels is applied to 16-bit images too.

## References

Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020).
Shoeprints: the path from practice to science. In Banks, D., Kafadar,
K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, 391-410. Chapman and Hall/CRC, Boca Raton. Section 17.7.1.
[doi:10.1201/9780367527709-17](https://doi.org/10.1201/9780367527709-17)

Li, C. H. and Lee, C. K. (1993). Minimum cross entropy thresholding.
*Pattern Recognition*, 26(4), 617-625.
[doi:10.1016/0031-3203(93)90115-D](https://doi.org/10.1016/0031-3203%2893%2990115-D)

Otsu, N. (1979). A threshold selection method from gray-level
histograms. *IEEE Transactions on Systems, Man, and Cybernetics*, 9(1),
62-66.
[doi:10.1109/TSMC.1979.4310076](https://doi.org/10.1109/TSMC.1979.4310076)

## See also

[`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md),
[`cclab()`](https://rootcoder007.github.io/crimlab/reference/cclab.md)

## Examples

``` r
set.seed(1)
m <- outer(1:40, 1:40, function(i, j) 0.2 + 0.6 * ((i %/% 5) %% 2))
m[] <- pmin(1, pmax(0, m + rnorm(1600, sd = 0.05)))
b <- thrbin(m)
b
#> Binary image 40 x 40, minimum cross entropy threshold 0.3529: 50.0% white
plot(b)
```
