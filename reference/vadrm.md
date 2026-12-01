# Voice activity detection by RMS amplitude

Marks the frames of a recording whose root-mean-square (RMS) amplitude
is within `thr` decibels of the loudest frame: the simple voice-activity
detector of Morrison, Enzinger, Ramos, Gonzalez-Rodriguez and
Lozano-Diez (2020, sec. 20.2.3), which "simply finds louder parts of the
recording". The frames are those of
[`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md)
and
[`mfccx()`](https://rootcoder007.github.io/crimlab/reference/mfccx.md)
with the same `wlen` and `step`, so `m$c[v$keep, ]` keeps the
coefficients of the active frames. The plot method draws the level track
and the threshold.

## Usage

``` r
vadrm(x, rate = NULL, thr = -30, wlen = 0.02, step = 0.01)

# S3 method for class 'vadrm'
print(x, ...)

# S3 method for class 'vadrm'
plot(x, ...)
```

## Arguments

- x:

  A numeric signal or a
  [`wavrd()`](https://rootcoder007.github.io/crimlab/reference/wavrd.md)
  result. For [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), a `vadrm`
  result.

- rate:

  Sampling rate (Hz) of a numeric signal; `NULL` (default) when `x` is a
  [`wavrd()`](https://rootcoder007.github.io/crimlab/reference/wavrd.md)
  result, which carries its rate.

- thr:

  Threshold \\\theta\\ in dB below the loudest frame (at most 0).
  Default -30.

- wlen, step:

  Frame length and advance in seconds, as
  [`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md).

- ...:

  Ignored by [`print()`](https://rdrr.io/r/base/print.html); passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html) by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

An object of class `"vadrm"`: `db` (\\D_t\\), `keep` (logical \\a_t\\),
`time` (frame centres, s), `thr`, `rate`, `len`, `hop`.

## Setting and notation

Frames of \\L\\ samples advanced by \\H\\ as in
[`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md)
(no window, no pre-emphasis). For frame \\t\\ \$\$r_t = \Big(\frac{1}{L}
\sum\_{i=0}^{L-1} x\_{tH+i}^2\Big)^{1/2}, \quad D_t = 20 \log\_{10}
\frac{r_t}{\max_s r_s}, \quad a_t = 1\\D_t \ge \theta\\,\$\$ \\\theta
\le 0\\ = `thr` (dB); a frame of zeros has \\D_t = -\infty\\.

## Algorithm

One pass for \\r_t\\ and its maximum, one for \\D_t\\: \\O(n L / H)\\.
No smoothing of the decisions and no hangover.

## Assumptions and limits

Loudness is not speech: background noise, music, other talkers and
transients louder than `thr` below the peak are kept, and quiet speech
is dropped. The chapter warns that such detectors may perform poorly
with the background noise common in forensic recordings (Mandasari,
McLaren and van Leeuwen 2012); check the marked frames by listening and
correct them by hand. Separating the speaker of interest from other
speakers (diarization) is not done.

## References

Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
Lozano-Diez, A. (2020). Statistical models in forensic voice comparison.
In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook
of Forensic Statistics*, 451-497. Chapman and Hall/CRC, Boca Raton.
Section 20.2.3.
[doi:10.1201/9780367527709-20](https://doi.org/10.1201/9780367527709-20)

Mandasari, M. I., McLaren, M. and van Leeuwen, D. A. (2012). The effect
of noise on modern automatic speaker recognition systems. In
*Proceedings of the 2012 IEEE International Conference on Acoustics,
Speech and Signal Processing (ICASSP)*, 4249-4252.
[doi:10.1109/ICASSP.2012.6288857](https://doi.org/10.1109/ICASSP.2012.6288857)

## See also

[`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md),
[`mfccx()`](https://rootcoder007.github.io/crimlab/reference/mfccx.md)

## Examples

``` r
t <- (0:15999) / 8000
x <- sin(2 * pi * 200 * t) * (t > 0.5 & t < 1.5) + 0.001 * sin(t)
v <- vadrm(x, 8000)
v
#> RMS voice activity: 101 of 199 frames kept (50.8%), -30 dB
plot(v)
```
