# Preprocessing of shoeprint images: contrast and filters

The preprocessing of the ElementAccidentalSensor of Wiesner,
Kaplan-Damary, Eltzner and Huckemann (2020, sec. 17.7.1): inversion so
that the pattern is bright on a dark background, global or local
contrast adjustment by brightness maps \\I\_-\\ and \\I\_+\\, and
Gaussian and Laplacian filters in either order. The result goes to
[`thrbin()`](https://rootcoder007.github.io/crimlab/reference/thrbin.md).
The plot shows the original and the processed image side by side (as the
columns of figure 17.1).

## Usage

``` r
shprep(
  x,
  inv = NA,
  mthd = c("local", "global", "none"),
  blk = 32,
  dmin = 0.1,
  L = NULL,
  sig = 0,
  lap = 0,
  ord = c("gl", "lg")
)

# S3 method for class 'shprep'
print(x, ...)

# S3 method for class 'shprep'
plot(x, ...)
```

## Arguments

- x:

  A grey image: a numeric matrix with values in \\\[0, 1\]\\, or a
  [`pnmrd()`](https://rootcoder007.github.io/crimlab/reference/pnmrd.md)
  result. For [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), a `shprep`
  result.

- inv:

  `NA` (decide as above), `TRUE` or `FALSE`.

- mthd:

  `"local"`, `"global"` or `"none"` (no contrast step). Default
  `"local"`.

- blk:

  Block size in pixels (local contrast). Default 32.

- dmin:

  Minimal contrast \\d\_{min}\\, in \\(0, 1\]\\ (default 0.1).

- L:

  Interpolation length in pixels; `NULL` (the default) takes `blk`.

- sig:

  Standard deviation of the Gaussian filter in pixels (0: none). Default
  0.

- lap:

  Laplacian magnitude \\\lambda\\ (0: none). Default 0.

- ord:

  `"gl"` (Gaussian first) or `"lg"` (default `"gl"`).

- ...:

  Ignored (print) or passed to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html) (plot).

## Value

An object of class `"shprep"`: `img` (the processed image), `orig`, `lo`
and `hi` (the maps \\I\_-, I\_+\\; 0 and 1 for `"none"`), `inv` (whether
inverted), and the settings.

## Setting and notation

A grey image \\I(x, y) \in \[0, 1\]\\, rows \\x\\, columns \\y\\.
Inversion: \\I \leftarrow 1 - I\\ (with `inv = NA` when the median pixel
is brighter than the mid-range \\(\min I + \max I)/2\\, that is when the
bright pixels are the majority and so taken for background: a heuristic;
set `inv` when it errs). Contrast (the chapter's formulas): the image is
cut into square blocks of `blk` pixels (the last row and column of
blocks may be smaller); for block centre \\(x, y)\\ with minimum,
maximum and mean brightness \\B\_{min}, B\_{max}, B\_{mean}\\, \$\$B\_+
= \min(B\_{max}, 2B\_{mean} - B\_{min}), \quad B\_- = B\_{min};\$\$ when
\\B\_+ - B\_{min} \< d\_{min}\\, \$\$B\_+ \leftarrow (B\_+ + B\_{min} +
d\_{min})/2, \quad B\_- \leftarrow (B\_+ + B\_{min} - d\_{min})/2,\$\$
shifted to \\\[1 - d\_{min}, 1\]\\ or \\\[0, d\_{min}\]\\ when they
leave \\\[0, 1\]\\. Local maps (Gaussian interpolation over the block
centres \\(x, y)\\): \$\$I\_\pm(a, b) = \frac{\sum\_{(x, y)} e^{-\|(a,
b) - (x, y)\|^2/(2L^2)} B\_\pm(x, y)}{\sum\_{(x, y)} e^{-\|(a, b) - (x,
y)\|^2/(2L^2)}};\$\$ global: one block, the whole image. Then \\\tilde I
= (I - I\_-)/(I\_+ - I\_-)\\. Filters: Gaussian smoothing with standard
deviation `sig` pixels, and Laplacian sharpening \\I - \lambda \nabla^2
I\\ with \\\nabla^2 I(a, b) = I(a{\pm}1, b) + I(a, b{\pm}1) - 4I(a, b)\\
(\\\lambda\\ = `lap`). The result is clipped to \\\[0, 1\]\\.

## Algorithm

Block statistics in one pass; interpolation over all block centres for
every pixel, \\O(hw \cdot hw/\mathrm{blk}^2)\\; the Gaussian filter
separable with radius \\\lceil 3\sigma \rceil\\ and weights summing to
1; edges replicated for both filters. The chapter gives the Gaussian and
Laplacian filters only as "generic" with adjustable variance and
magnitude: the sharpening form above is this function's reading, and the
"global" contrast is the chapter's block rule with one block.

## Assumptions and limits

The chapter notes that local adjustment suits a homogeneous background
with an unevenly bright print, and global adjustment a background of
varying brightness (local adjustment then amplifies the background).
Preprocessing changes what the later steps see: report the settings with
any result, and expect spurious accidentals from noise.

## References

Wiesner, S., Kaplan-Damary, N., Eltzner, B. and Huckemann, S. (2020).
Shoeprints: the path from practice to science. In Banks, D., Kafadar,
K., Kaye, D. H. and Tackett, M. (eds.), *Handbook of Forensic
Statistics*, 391-410. Chapman and Hall/CRC, Boca Raton. Section 17.7.1.
[doi:10.1201/9780367527709-17](https://doi.org/10.1201/9780367527709-17)

Eltzner, B., Wollnik, C., Gottschlich, C., Huckemann, S. and Rehfeldt,
F. (2015). The filament sensor for near real-time detection of
cytoskeletal fiber structures. *PLoS ONE*, 10(5), e0126346.
[doi:10.1371/journal.pone.0126346](https://doi.org/10.1371/journal.pone.0126346)

## See also

[`pnmrd()`](https://rootcoder007.github.io/crimlab/reference/pnmrd.md),
[`thrbin()`](https://rootcoder007.github.io/crimlab/reference/thrbin.md),
[`cclab()`](https://rootcoder007.github.io/crimlab/reference/cclab.md),
[`shacc()`](https://rootcoder007.github.io/crimlab/reference/shacc.md)

## Examples

``` r
# a synthetic tread: bright bars on a dark ground, lit unevenly
m <- outer(1:60, 1:40, function(i, j) {
  (0.2 + 0.5 * ((i %/% 6) %% 2)) * (0.5 + j / 80)
})
p <- shprep(m, inv = FALSE, blk = 10)
p
#> Preprocessed image 40 x 60 (width x height)
#> contrast local (blocks 10, d_min 0.1, L 10); Gaussian sigma 0, Laplacian 0, order gl
plot(p)
```
