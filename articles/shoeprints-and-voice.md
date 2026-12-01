# Shoeprints, images and voice comparison

Shoeprint and image comparison, and the likelihood ratios of forensic
voice comparison.

Each section is one help page: what the function is for, the example of
its help page as it runs, and the plot of its result where the package
draws one. [`?name`](https://rdrr.io/r/base/name.html) gives the
arguments and the value in full.

## Shoeprints and images

### Read a PNG image

[`pngrd()`](https://rootcoder007.github.io/crimlab/reference/pngrd.md):
Reads a PNG file into a grey-level matrix in \[0, 1\], with a decoder
written in the package’s core (no image library): the input of the
shoeprint functions
([`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md),
[`thrbin()`](https://rootcoder007.github.io/crimlab/reference/thrbin.md),
[`phcorr()`](https://rootcoder007.github.io/crimlab/reference/phcorr.md),
[`fmreg()`](https://rootcoder007.github.io/crimlab/reference/fmreg.md)),
which also take a PNG or PGM/PPM file path directly. The file is read on
this machine only; nothing is sent anywhere.

``` r

if (capabilities("png")) {
  f <- tempfile(fileext = ".png")
  grDevices::png(f, width = 40, height = 30)
  graphics::par(mar = c(0, 0, 0, 0))
  graphics::image(matrix(1:12, 3), col = grDevices::gray.colors(12))
  grDevices::dev.off()
  p <- pngrd(f)
  print(p)
  plot(p)
  unlink(f)
}
#> PNG image 40 x 30 pixels (width x height), 8-bit palette to grey
```

![](shoeprints-and-voice_files/figure-html/pngrd-1.png)

``` r

plot(p)
```

![](shoeprints-and-voice_files/figure-html/pngrd-plot-1.png)

### Draw an SVG plot as a PNG image

[`svgpng()`](https://rootcoder007.github.io/crimlab/reference/svgpng.md):
Draws an SVG document of the kind `plotsvg()` writes (the plots of the
command line, Python and the other bindings) as a PNG image, with the
package’s own rasteriser, stroke font and PNG writer: no graphics
device, font or image library is used. It is the picture crimlab plotpng
gives for the same plot. In R the
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods draw on
any graphics device, so a PNG of them is had with
[`grDevices::png()`](https://rdrr.io/r/grDevices/png.html);
[`svgpng()`](https://rootcoder007.github.io/crimlab/reference/svgpng.md)
is for an SVG made elsewhere (for example by crimlab plotsvg) that is
wanted as PNG.

``` r

s <- paste0(
  '<svg xmlns="http://www.w3.org/2000/svg" width="120" height="60">',
  '<rect width="100%" height="100%" fill="#FFFFFF"/>',
  '<path d="M10 50L60 10L110 50" fill="none" stroke="#2f72b8"',
  ' stroke-width="3"/>',
  '<text x="60" y="56" text-anchor="middle" font-size="10">Rate</text>',
  "</svg>")
b <- svgpng(s)
attr(b, "size")
#> [1] 240 120
f <- tempfile(fileext = ".png")
svgpng(s, f, scale = 1)
print(pngrd(f))
#> PNG image 120 x 60 pixels (width x height), 8-bit RGB to grey
unlink(f)
```

### Read a PGM or PPM image

[`pnmrd()`](https://rootcoder007.github.io/crimlab/reference/pnmrd.md):
Reads a portable greymap or pixmap (PGM, PPM; ASCII or binary, 8 or 16
bits) into a grey-level matrix in \[0, 1\], the input of the shoeprint
preprocessing of Wiesner, Kaplan-Damary, Eltzner and Huckemann (2020,
sec. 17.7.1), which starts by converting the image to grey scale. The
file is read on this machine only; nothing is sent anywhere. PNG files
are read by
[`pngrd()`](https://rootcoder007.github.io/crimlab/reference/pngrd.md);
JPEG and TIFF are not decoded (crimlab takes no dependency): convert
them to PNG or PGM with any image tool, or pass a numeric matrix to
[`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md)
directly.

``` r

f <- tempfile(fileext = ".pgm")
m <- outer(1:20, 1:30, function(i, j) 255 * ((i + j) %% 7 < 3))
writeBin(c(charToRaw("P5\n30 20\n255\n"), as.raw(t(m))), f)
p <- pnmrd(f)
p
#> Image 30 x 20 pixels (width x height), grey, maxval 255
plot(p)
```

![](shoeprints-and-voice_files/figure-html/pnmrd-1.png)

``` r

unlink(f)
```

``` r

plot(p)
```

![](shoeprints-and-voice_files/figure-html/pnmrd-plot-1.png)

### Preprocessing of shoeprint images: contrast and filters

[`shprep()`](https://rootcoder007.github.io/crimlab/reference/shprep.md):
The preprocessing of the ElementAccidentalSensor of Wiesner,
Kaplan-Damary, Eltzner and Huckemann (2020, sec. 17.7.1): inversion so
that the pattern is bright on a dark background, global or local
contrast adjustment by brightness maps I- and I+, and Gaussian and
Laplacian filters in either order. The result goes to
[`thrbin()`](https://rootcoder007.github.io/crimlab/reference/thrbin.md).
The plot shows the original and the processed image side by side (as the
columns of figure 17.1).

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

![](shoeprints-and-voice_files/figure-html/shprep-1.png)

``` r

plot(p)
```

![](shoeprints-and-voice_files/figure-html/shprep-plot-1.png)

### Binarisation by minimum cross entropy or Otsu thresholds

[`thrbin()`](https://rootcoder007.github.io/crimlab/reference/thrbin.md):
Sets every pixel of a grey image to white (pattern) or black
(background) by one global threshold, chosen by the minimum cross
entropy criterion of Li and Lee (1993) as in the ElementAccidentalSensor
of Wiesner, Kaplan-Damary, Eltzner and Huckemann (2020, sec. 17.7.1), or
by Otsu’s (1979) between-class variance. The plot shows the binary image
and the criterion against the threshold.

``` r

set.seed(1)
m <- outer(1:40, 1:40, function(i, j) 0.2 + 0.6 * ((i %/% 5) %% 2))
m[] <- pmin(1, pmax(0, m + rnorm(1600, sd = 0.05)))
b <- thrbin(m)
b
#> Binary image 40 x 40, minimum cross entropy threshold 0.3529: 50.0% white
plot(b)
```

![](shoeprints-and-voice_files/figure-html/thrbin-1.png)

``` r

plot(b)
```

![](shoeprints-and-voice_files/figure-html/thrbin-plot-1.png)

### Connected regions of a binary shoeprint image

[`cclab()`](https://rootcoder007.github.io/crimlab/reference/cclab.md):
Segments the white (pattern) pixels of a binary image into contiguous
regions, the “contiguous (arbitrarily shaped) white regions” of the
element detection of Wiesner, Kaplan-Damary, Eltzner and Huckemann
(2020, sec. 17.7.2), with each region’s size, position, extent and
convexity. The plot colours the regions and numbers them.

``` r

b <- matrix(FALSE, 20, 30)
b[3:8, 3:12] <- TRUE
b[12:18, 15:25] <- TRUE
b[14:16, 18:20] <- FALSE
r <- cclab(b)
r$reg
#>   id area  row      col rmin rmax cmin cmax hull     solid
#> 1  1   60  5.5  7.50000    3    8    3   12   60 1.0000000
#> 2  2   68 15.0 20.13235   12   18   15   25   77 0.8831169
plot(r)
```

![](shoeprints-and-voice_files/figure-html/cclab-1.png)

``` r

plot(r)
```

![](shoeprints-and-voice_files/figure-html/cclab-plot-1.png)

### Single-linkage clusters of image regions (“cluster elements”)

[`rgsl()`](https://rootcoder007.github.io/crimlab/reference/rgsl.md):
Groups the regions of a binary shoeprint image by single-linkage
clustering and cuts the tree at its largest distance gap, as Wiesner,
Kaplan-Damary, Eltzner and Huckemann (2020, sec. 17.7.2) propose for
patterned elements that break into many small regions (a dotted square,
a checkerboard: figure 17.5); the convex hull of each cluster is then
the candidate element. The plot shows the sorted merge heights with the
cut, and the image coloured by cluster.

``` r

b <- matrix(FALSE, 30, 40)
for (i in seq(3, 11, 4)) for (j in seq(3, 11, 4)) b[i, j] <- TRUE
b[20:26, 25:35] <- TRUE
g <- rgsl(b)
g
#> 10 regions in 2 single-linkage clusters, cut at 10.3217 px
#>   id nreg area hull  solid
#> 1  1    9    9   81 0.1111
plot(g)
```

![](shoeprints-and-voice_files/figure-html/rgsl-1.png)

``` r

plot(g)
```

![](shoeprints-and-voice_files/figure-html/rgsl-plot-1.png)

### Candidates for accidentals and wear on a shoeprint

[`shacc()`](https://rootcoder007.github.io/crimlab/reference/shacc.md):
Proposes candidate randomly acquired characteristics (accidentals) and
wear on a binary shoeprint image in the way of the early
ElementAccidentalSensor of Wiesner, Kaplan-Damary, Eltzner and Huckemann
(2020, sec. 17.7.3): pixels where a region and the element fitted to it
disagree (holes and notches in an element, parts sticking out of it) are
accidental candidates; irregularly shaped regions are wear candidates.
All are proposals for an examiner to confirm or reject, as the chapter
insists. The plot overlays the candidates on the image.

``` r

# a synthetic tread: two bars, one with a nick and a hole
b <- matrix(FALSE, 30, 40)
b[5:12, 5:35] <- TRUE
b[18:25, 5:35] <- TRUE
b[8:9, 15:16] <- FALSE
b[18:19, 28:30] <- FALSE
a <- shacc(b)
a
#> 2 accidental candidates (2 missing, 0 excess; element = hull), 0 wear candidates
#> Candidates only: each must be confirmed or rejected by an examiner.
#>   id region    type area  row  col orient elong
#> 1  1      1 missing    4  8.5 15.5      0   1.0
#> 2  2      2 missing    6 18.5 29.0      0   1.5
plot(a)
```

![](shoeprints-and-voice_files/figure-html/shacc-1.png)

``` r

plot(a)
```

![](shoeprints-and-voice_files/figure-html/shacc-plot-1.png)

## Voice comparison

### Read a PCM WAV recording

[`wavrd()`](https://rootcoder007.github.io/crimlab/reference/wavrd.md):
Reads an uncompressed RIFF/WAVE file (integer PCM of 8, 16, 24 or 32
bits, or IEEE floats of 32 or 64 bits, any number of channels) into one
mono signal, the input of the feature extraction of automatic forensic
voice comparison (Morrison, Enzinger, Ramos, Gonzalez-Rodriguez and
Lozano-Diez 2020, sec. 20.2). The file is read on this machine only;
nothing is sent anywhere. No other audio format is decoded.

``` r

# a synthetic 16-bit mono file: 0.1 s of a 440 Hz tone
f <- tempfile(fileext = ".wav")
s <- round(0.5 * 32767 * sin(2 * pi * 440 * (0:799) / 8000))
con <- file(f, "wb")
writeBin(charToRaw("RIFF"), con)
writeBin(36L + 2L * length(s), con, size = 4, endian = "little")
writeBin(charToRaw("WAVEfmt "), con)
writeBin(16L, con, size = 4, endian = "little")
writeBin(c(1L, 1L), con, size = 2, endian = "little")
writeBin(c(8000L, 16000L), con, size = 4, endian = "little")
writeBin(c(2L, 16L), con, size = 2, endian = "little")
writeBin(charToRaw("data"), con)
writeBin(2L * length(s), con, size = 4, endian = "little")
writeBin(as.integer(s), con, size = 2, endian = "little")
close(con)
w <- wavrd(f)
w
#> WAV recording: 800 samples at 8000 Hz (0.100 s), 1 channel averaged,
#> 16-bit pcm; range of the signal -0.5 to  0.5
unlink(f)
```

``` r

plot(w)
```

![](shoeprints-and-voice_files/figure-html/wavrd-plot-1.png)

### Voice activity detection by RMS amplitude

[`vadrm()`](https://rootcoder007.github.io/crimlab/reference/vadrm.md):
Marks the frames of a recording whose root-mean-square (RMS) amplitude
is within `thr` decibels of the loudest frame: the simple voice-activity
detector of Morrison, Enzinger, Ramos, Gonzalez-Rodriguez and
Lozano-Diez (2020, sec. 20.2.3), which “simply finds louder parts of the
recording”. The frames are those of
[`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md)
and
[`mfccx()`](https://rootcoder007.github.io/crimlab/reference/mfccx.md)
with the same `wlen` and `step`, so `m$c[v$keep, ]` keeps the
coefficients of the active frames. The plot method draws the level track
and the threshold.

``` r

t <- (0:15999) / 8000
x <- sin(2 * pi * 200 * t) * (t > 0.5 & t < 1.5) + 0.001 * sin(t)
v <- vadrm(x, 8000)
v
#> RMS voice activity: 101 of 199 frames kept (50.8%), -30 dB
plot(v)
```

![](shoeprints-and-voice_files/figure-html/vadrm-1.png)

``` r

plot(v)
```

![](shoeprints-and-voice_files/figure-html/vadrm-plot-1.png)

### Framed power spectra (spectrogram) of a recording

[`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md):
Cuts a signal into overlapping frames, multiplies each by a Hamming
window and computes its power spectrum by a fast Fourier transform:
steps 1 and 2 of the extraction of mel-frequency cepstral coefficients
in Morrison, Enzinger, Ramos, Gonzalez-Rodriguez and Lozano-Diez (2020,
sec. 20.2.1, figure 20.1). The plot method draws the spectrogram.

``` r

t <- (0:7999) / 8000
x <- sin(2 * pi * 500 * t) + 0.5 * sin(2 * pi * 1500 * t)
s <- spgrm(x, 8000)
s
#> Spectrogram: 99 frames of 160 samples (20 ms), advance 80, FFT of 256 points
#> 129 frequencies from 0 to 4000 Hz; pre-emphasis 0
plot(s)
```

![](shoeprints-and-voice_files/figure-html/spgrm-1.png)

``` r

plot(s)
```

![](shoeprints-and-voice_files/figure-html/spgrm-plot-1.png)

### Mel-frequency cepstral coefficients with deltas

[`mfccx()`](https://rootcoder007.github.io/crimlab/reference/mfccx.md):
Computes mel-frequency cepstral coefficients (MFCCs) and their deltas
and double deltas from a recording or from its
[`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md)
spectra: steps 3 to 6 of Morrison, Enzinger, Ramos, Gonzalez-Rodriguez
and Lozano-Diez (2020, sec. 20.2.1-20.2.2, figure 20.1), following Davis
and Mermelstein (1980) for the coefficients and Furui (1986) for the
deltas. The plot method draws the coefficients as a heat map over time.

``` r

t <- (0:7999) / 8000
x <- sin(2 * pi * 300 * t) * (1 + t) + 0.3 * sin(2 * pi * 1200 * t)
m <- mfccx(x, 8000, band = c(100, 3800))
m
#> MFCCs: 99 frames by 42 values (14 coefficients + deltas + double deltas)
#> 26 mel filters from 100 to 3800 Hz; delta window +-2 frames
#>          c1    c2    c3    c4     c5      c6     c7    c8     c9    c10    c11   c12
#> [1,] 13.550 1.822 8.081 7.923 -3.686 -10.740 -4.734 0.637 -3.874 -7.831 -2.916 2.672
#> [2,] 13.583 1.841 8.062 7.891 -3.692 -10.716 -4.710 0.634 -3.899 -7.847 -2.905 2.697
#> [3,] 13.616 1.861 8.044 7.860 -3.698 -10.692 -4.687 0.630 -3.922 -7.863 -2.895 2.721
#>        c13    c14    d1    d2     d3     d4     d5    d6    d7     d8     d9    d10
#> [1,] 1.428 -1.401 0.017 0.010 -0.009 -0.016 -0.003 0.012 0.012 -0.002 -0.012 -0.008
#> [2,] 1.434 -1.425 0.026 0.015 -0.014 -0.025 -0.005 0.019 0.019 -0.003 -0.019 -0.013
#> [3,] 1.440 -1.448 0.033 0.019 -0.018 -0.031 -0.006 0.024 0.023 -0.003 -0.024 -0.016
#>        d11   d12   d13    d14   dd1   dd2    dd3    dd4    dd5   dd6   dd7 dd8    dd9
#> [1,] 0.005 0.012 0.003 -0.012 0.004 0.003 -0.002 -0.004 -0.001 0.003 0.003   0 -0.003
#> [2,] 0.009 0.020 0.005 -0.018 0.005 0.003 -0.002 -0.005 -0.001 0.003 0.003   0 -0.003
#> [3,] 0.010 0.024 0.006 -0.023 0.004 0.002 -0.002 -0.003 -0.001 0.003 0.003   0 -0.003
#>        dd10  dd11  dd12  dd13   dd14
#> [1,] -0.002 0.001 0.003 0.001 -0.003
#> [2,] -0.002 0.001 0.004 0.001 -0.003
#> [3,] -0.002 0.001 0.003 0.001 -0.003
plot(m)
```

![](shoeprints-and-voice_files/figure-html/mfccx-1.png)

``` r

plot(m)
```

![](shoeprints-and-voice_files/figure-html/mfccx-plot-1.png)

### Cepstral mean and variance normalisation and feature warping

[`cepnm()`](https://rootcoder007.github.io/crimlab/reference/cepnm.md):
Mismatch compensation in the feature domain (Morrison, Enzinger, Ramos,
Gonzalez-Rodriguez and Lozano-Diez 2020, sec. 20.3): cepstral mean
subtraction (CMS; Furui 1981), cepstral mean and variance normalisation
(CMVN; Viikki and Laurila 1998) and feature warping to a standard normal
distribution (Pelecanos and Sridharan 2001), globally or over a sliding
window, each dimension separately. The plot method compares the
distribution of one dimension before and after (as figure 20.3).

``` r

set.seed(1)
x <- cbind(rnorm(500, 3, 2), rexp(500))
w <- cepnm(x, "warp", win = 101)
w
#> Feature warping of 500 frames by 2 dimensions, window of 101 frames
plot(w)
```

![](shoeprints-and-voice_files/figure-html/cepnm-1.png)

``` r

plot(w)
```

![](shoeprints-and-voice_files/figure-html/cepnm-plot-1.png)

### i-vectors: total variability matrix and extraction

[`ivtrn()`](https://rootcoder007.github.io/crimlab/reference/ivtrn.md):
Trains the total variability matrix T of the i-vector model on a set of
recordings and extracts one i-vector per recording, as in Morrison,
Enzinger, Ramos, Gonzalez-Rodriguez and Lozano-Diez (2020, sec. 20.5.1
and appendix 20A), after Dehak, Kenny, Dehak, Dumouchel and Ouellet
(2011) and Kenny, Boulianne and Dumouchel (2005). The universal
background model is that of
[`gmmubm()`](https://rootcoder007.github.io/crimlab/reference/gmmubm.md).

``` r

set.seed(1)
rec <- lapply(1:8, function(j) {
  matrix(rnorm(200, rep(c(j %% 2, -1), each = 100)), 100)
})
ubm <- list(w = c(0.5, 0.5), mu = rbind(c(0, -1), c(1, -1)),
            var = matrix(1, 2, 2))
iv <- ivtrn(ubm, rec, r = 2, maxit = 5)
iv
#> i-vectors of dimension 2 from a UBM of 2 components in 2 dimensions
#> 8 training recordings, 5 EM iterations with minimum divergence
plot(iv)
```

![](shoeprints-and-voice_files/figure-html/ivtrn-1.png)

``` r

plot(iv)
```

![](shoeprints-and-voice_files/figure-html/ivtrn-plot-1.png)

### Canonical linear discriminant functions for i-vectors

[`cldfr()`](https://rootcoder007.github.io/crimlab/reference/cldfr.md):
The i-vector domain mismatch compensation of Morrison, Enzinger, Ramos,
Gonzalez-Rodriguez and Lozano-Diez (2020, sec. 20.5.2), called “LDA” in
the speaker-recognition literature: canonical linear discriminant
functions (Fisher 1936; Klecka 1980) trained on vectors of several
recordings per speaker, used to project vectors onto the few directions
with the largest ratio of between-speaker to within-speaker variance. No
classification is done. The plot draws the training vectors on the first
two functions by speaker (as figure 20.7).

``` r

set.seed(1)
spk <- rep(1:6, each = 5)
x <- matrix(rnorm(90), 30) + rnorm(6 * 3, sd = 3)[(spk - 1) * 3 + 1]
f <- cldfr(x, spk, k = 2)
f
#> Canonical discriminant functions: 2 of 3 dimensions
#> between / within speaker variance ratios: 148.5339   0.4776
plot(f)
```

![](shoeprints-and-voice_files/figure-html/cldfr-1.png)

``` r

plot(f)
```

![](shoeprints-and-voice_files/figure-html/cldfr-plot-1.png)

### Two-covariance PLDA likelihood ratio for pairs of i-vectors

[`pldalr()`](https://rootcoder007.github.io/crimlab/reference/pldalr.md):
The probabilistic linear discriminant analysis (PLDA) of Morrison,
Enzinger, Ramos, Gonzalez-Rodriguez and Lozano-Diez (2020, sec. 20.5.3,
eq. 20.10-20.17) in its two-covariance version: Gaussian within- and
between-speaker distributions estimated from a sample of the relevant
population, and for each pair of a questioned- and a known-speaker
vector the ratio of their joint density under a common speaker to the
product of their densities under different speakers. The output is used
as a score, to be calibrated
([`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md)),
as the chapter says.

``` r

# the chapter's univariate example: likelihood ratio 2.4
pldalr(-1, -1.5, par = list(mu = 0, sw = 0.25, sb = 1))$lr
#> [1] 2.378289
set.seed(1)
spk <- rep(1:20, each = 4)
x <- rnorm(20)[spk] + rnorm(80, sd = 0.5)
p <- pldalr(cbind(c(0.2, 2)), cbind(c(0.3, -1)), x = cbind(x),
            spk = spk)
p
#> Two-covariance PLDA, 1 dimension, 2 pairs
#>  pair     llr        lr
#>     1  0.5634 1.7565597
#>     2 -8.7517 0.0001582
plot(p)
```

![](shoeprints-and-voice_files/figure-html/pldalr-1.png)

``` r

plot(p)
```

![](shoeprints-and-voice_files/figure-html/pldalr-plot-1.png)
