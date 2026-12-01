# Rotation- and scale-invariant registration (Fourier-Mellin)

Estimates the rotation, scale and translation that carry a reference
image onto a questioned impression, by the Fourier-Mellin method (Reddy
and Chatterji 1996): the magnitude spectrum ignores translation, and in
log-polar coordinates rotation and scale become shifts found by
phase-only correlation; the image is then rotated and scaled back and
the translation found by a cross-correlation on the common support. An
aid for comparing shoeprints beyond the methods of Wiesner,
Kaplan-Damary, Eltzner and Huckemann (2020, ch. 17). The plot shows `a`,
`b` and `b` brought back.

## Usage

``` r
fmreg(a, b, na = 256, nr = 128)

# S3 method for class 'fmreg'
print(x, ...)

# S3 method for class 'fmreg'
plot(x, ...)
```

## Arguments

- a, b:

  Two grey images (numeric matrices, or
  [`pnmrd()`](https://rootcoder007.github.io/crimlab/reference/pnmrd.md),
  [`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md)
  or
  [`thrbin()`](https://rootcoder007.github.io/crimlab/reference/thrbin.md)
  results) of the same size.

- na, nr:

  Numbers of angles and radii of the log-polar grid (powers of 2).
  Defaults `na = 256`, `nr = 128`.

- x:

  An `"fmreg"` object.

- ...:

  Ignored (print) or passed to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html) (plot).

## Value

An object of class `"fmreg"`: `angle` (degrees, in \\(-180, 180\]\\),
`scale`, `shift` (rows, columns: \\\hat t\\), `qual` (\\q\\), `lpeak`
(of the log-polar correlation), `res` (the angle step and the scale
factor step), `aligned` (`b` warped back, on the padded grid), `a` and
`b` (padded).

## Setting and notation

Images on an \\n \times n\\ grid (padded, below), centre \\c = (n/2,
n/2)\\, points \\p = (x, y)\\ with \\x\\ the column and \\y\\ the row.
The model \$\$b(p) = a\big(T^{-1}(p - t - c) + c\big), \quad T = s
\begin{pmatrix} \cos\theta & -\sin\theta \\ \sin\theta & \cos\theta
\end{pmatrix},\$\$ (\\a\\ rotated by \\\theta\\ and scaled by \\s\\
about \\c\\, then moved by \\t\\), so \\\|B(k)\| = s^2 \|A(s R(-\theta)
k)\|\\: on log-polar coordinates \\(\varphi, \log \lVert k\rVert)\\ of
the magnitude spectra, \\b\\ is \\a\\ shifted by \\(\theta, -\log s)\\
up to sign. Estimates: with the phase-only peak at \\(u, v)\\ (signed,
refined by a parabola through the peak and its two neighbours in each
direction), \$\$\hat\theta = -\frac{180\\u}{n_a}, \quad \hat s =
\exp\Big(\frac{v \log(n/2 - 1)}{n_r}\Big).\$\$ The magnitude spectrum is
symmetric (\\\|A(-k)\| = \|A(k)\|\\), so angles are only found modulo
180 degrees: both \\\hat\theta\\ and \\\hat\theta + 180\\ are tried. For
each, \\b\\ is warped back, \\b'(p) = b(T(p - c) + c)\\ (so that \\b'(p)
= a(p - T^{-1}t)\\), on the support \\S\\ where its source lies in the
frame; both images are centred by their weighted means and multiplied by
the same weight \\m = 1_S w\\, \\w\\ the separable Hann window (one
common apodisation), and cross-correlated circularly: \$\$\rho(e) =
\frac{\sum_x \tilde a(x) \tilde b'(x - e)}{\lVert \tilde a\rVert \lVert
\tilde b'\rVert}.\$\$ The angle with the higher \\q = \max_e \rho(e)\\
is kept; its peak \\\hat e\\ is refined by a parabola in each direction
around that peak, and `shift` is \\\hat t = -T\hat e\\, in pixels of
\\b\\ (rows down, columns right). `qual` is \\q\\, a correlation in
\\\[-1, 1\]\\.

## Algorithm

Images padded to an \\n \times n\\ power of 2 with their means; centred,
multiplied by a separable Hann window, 2-D FFT, \\\log(1 + \|F\|)\\,
centred; resampled by bilinear interpolation on \\n_a\\ angles in \\\[0,
\pi)\\ and \\n_r\\ radii \\\rho_j = (n/2 - 1)^{j/n_r}\\; phase-only
correlation; two bilinear warps and two more correlations: \\O(n^2 \log
n + n_a n_r \log(n_a n_r))\\.

## Assumptions and limits

Resolution: one log-polar step is \\180/n_a\\ degrees and a factor
\\(n/2 - 1)^{1/n_r}\\ of scale (0.70 degrees and 3.3% with the defaults
at \\n = 128\\); the parabolic refinement usually does better, but
errors of half a step remain possible, more for small or low-texture
images. Scales far from 1 (beyond about 2) and large translations lose
common content and fail. The 180-degree choice fails when the pattern
itself is symmetric under a half turn (both peaks then agree). Do not
trust a registration with `qual` below 0.85: on the synthetic treads of
the tests (aperiodic blobs on bars, 128 pixels) correct registrations
gave 0.91 to 0.97, and registrations against ten unrelated images
carrying the same bars 0.54 to 0.73; 0.85 lies between. A strongly
periodic pattern can align at a wrong period with a high `qual`, which
no threshold detects: compare `aligned` with `a`. The images must show
the same surface: partial, smeared or noisy crime-scene marks lower the
peaks. A registration is a step before a comparison, not evidence of a
common source.

## References

Reddy, B. S. and Chatterji, B. N. (1996). An FFT-based technique for
translation, rotation, and scale-invariant image registration. *IEEE
Transactions on Image Processing*, 5(8), 1266-1271.
[doi:10.1109/83.506761](https://doi.org/10.1109/83.506761)

## See also

[`phcorr()`](https://rootcoder007.github.io/crimlab/reference/phcorr.md),
[`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md)

## Examples

``` r
f <- function(x, y) {
  sin(x / 2.3) * cos(y / 3.1) + ((x %/% 6 + y %/% 9) %% 2)
}
a <- outer(0:63, 0:63, function(r, c) f(c, r))
t <- 20 * pi / 180
b <- outer(0:63, 0:63, function(r, c) {
  x <- c - 32
  y <- r - 32
  f((cos(t) * x + sin(t) * y) / 1.1 + 32, (-sin(t) * x + cos(t) * y) / 1.1 +
    32)
})
g <- fmreg(a, b)
g
#> Fourier-Mellin: rotation 19.91 degrees, scale 1.1102, then shift 0.360509 rows, 0.201817 columns
#> quality 0.947 (log-polar peak 0.047); resolution 0.70 degrees, scale factor 1.0272 per step
plot(g)
```
