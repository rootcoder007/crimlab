# Framed power spectra (spectrogram) of a recording

Cuts a signal into overlapping frames, multiplies each by a Hamming
window and computes its power spectrum by a fast Fourier transform:
steps 1 and 2 of the extraction of mel-frequency cepstral coefficients
in Morrison, Enzinger, Ramos, Gonzalez-Rodriguez and Lozano-Diez (2020,
sec. 20.2.1, figure 20.1). The plot method draws the spectrogram.

## Usage

``` r
spgrm(x, rate = NULL, wlen = 0.02, step = 0.01, pre = 0, nfft = NULL)

# S3 method for class 'spgrm'
print(x, ...)

# S3 method for class 'spgrm'
plot(x, db = 80, ...)
```

## Arguments

- x:

  The signal: a numeric vector, or a
  [`wavrd()`](https://rootcoder007.github.io/crimlab/reference/wavrd.md)
  result (its rate is then used).

- rate:

  Sampling rate in Hz (ignored for a
  [`wavrd()`](https://rootcoder007.github.io/crimlab/reference/wavrd.md)
  result).

- wlen:

  Frame length in seconds (0.02 in the chapter). Default 0.02.

- step:

  Frame advance in seconds (0.01: 50% overlap). Default 0.01.

- pre:

  Pre-emphasis coefficient \\a\\, from 0 to below 1 (default 0).

- nfft:

  `NULL` for the smallest power of 2 at least the frame length, or a
  power of 2 at least that.

- ...:

  Ignored (print) or passed to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html) (plot).

- db:

  Floor of the plot in decibels below the largest power (default 80).

## Value

An object of class `"spgrm"`: `P` (frames by `nfft / 2 + 1` power
values), `freq` (Hz), `time` (s, frame centres), `win` (the window),
`rate`, `len` (\\L\\), `hop` (\\H\\), `nfft`, `pre`.

## Setting and notation

A signal \\x_0, \dots, x\_{n-1}\\ sampled at \\f_s\\ Hz. Optional
pre-emphasis with coefficient \\a\\ (`pre`): \\y_0 = x_0\\, \\y_t =
x_t - a x\_{t-1}\\. Frame length \\L\\ = `round(wlen * rate)` samples,
advance \\H\\ = `round(step * rate)`, number of frames \\F = 1 + \lfloor
(n - L)/H \rfloor\\; samples after the last whole frame are not used.
The Hamming window (Harris 1978) \$\$w_i = 0.54 - 0.46
\cos\left(\frac{2\pi i}{L - 1}\right), \quad i = 0, \dots, L - 1.\$\$
Frame \\f\\ padded with zeros to \\K\\ = `nfft` points (a power of 2 at
least \\L\\) has the discrete Fourier transform and power spectrum
\$\$X\_{fk} = \sum\_{i=0}^{L-1} w_i y\_{fH+i} e^{-2\pi \mathrm{i} k
i/K}, \quad P\_{fk} = \|X\_{fk}\|^2, \quad k = 0, \dots, K/2,\$\$ at
frequencies \\k f_s / K\\ Hz. No scaling by \\K\\ or by the window
energy: \\P\\ is what R's `Mod(fft(c(w * y, zeros)))^2` gives, rows of
frames, columns of frequencies. Phase is discarded, as in the chapter.

## Algorithm

An in-place radix-2 decimation-in-time FFT of its own (twiddle factors
from the cosine and sine of each angle), \\O(F K \log K)\\; it agrees
with R's [`fft()`](https://rdrr.io/r/stats/fft.html) to rounding. Times
reported are frame centres, \\(fH + (L-1)/2)/f_s\\ seconds.

## Assumptions and limits

The spectrum of a frame describes the frame only; speech is treated as
stationary within about 20 ms, the usual premise of short-time analysis.
The chapter does not use pre-emphasis; `pre = 0.97` is the common choice
of speech toolkits and is offered, not the default. The spectrogram is a
description of the recording: it is not evidence of who is speaking by
itself.

## References

Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
Lozano-Diez, A. (2020). Statistical models in forensic voice comparison.
In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook
of Forensic Statistics*, 451-497. Chapman and Hall/CRC, Boca Raton.
Section 20.2.1.
[doi:10.1201/9780367527709-20](https://doi.org/10.1201/9780367527709-20)

Harris, F. J. (1978). On the use of windows for harmonic analysis with
the discrete Fourier transform. *Proceedings of the IEEE*, 66(1), 51-83.
[doi:10.1109/PROC.1978.10837](https://doi.org/10.1109/PROC.1978.10837)

## See also

[`mfccx()`](https://rootcoder007.github.io/crimlab/reference/mfccx.md),
[`wavrd()`](https://rootcoder007.github.io/crimlab/reference/wavrd.md),
[`vadrm()`](https://rootcoder007.github.io/crimlab/reference/vadrm.md)

## Examples

``` r
t <- (0:7999) / 8000
x <- sin(2 * pi * 500 * t) + 0.5 * sin(2 * pi * 1500 * t)
s <- spgrm(x, 8000)
s
#> Spectrogram: 99 frames of 160 samples (20 ms), advance 80, FFT of 256 points
#> 129 frequencies from 0 to 4000 Hz; pre-emphasis 0
plot(s)
```
