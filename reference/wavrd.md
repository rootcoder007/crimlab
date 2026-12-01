# Read a PCM WAV recording

Reads an uncompressed RIFF/WAVE file (integer PCM of 8, 16, 24 or 32
bits, or IEEE floats of 32 or 64 bits, any number of channels) into one
mono signal, the input of the feature extraction of automatic forensic
voice comparison (Morrison, Enzinger, Ramos, Gonzalez-Rodriguez and
Lozano-Diez 2020, sec. 20.2). The file is read on this machine only;
nothing is sent anywhere. No other audio format is decoded.

## Usage

``` r
wavrd(file)

# S3 method for class 'wavrd'
print(x, ...)

# S3 method for class 'wavrd'
plot(x, ...)
```

## Arguments

- file:

  Path of the WAV file on this machine.

- x:

  A `"wavrd"` object.

- ...:

  Ignored (print) or passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html)
  (plot).

## Value

An object of class `"wavrd"`: a list with `x` (the mono signal, \\N\\
values), `rate` (sampling rate, Hz), `chan` (channels in the file),
`bits` and `enc` (`"pcm"` or `"float"`).

## Setting and notation

A file of \\C\\ channels and \\N\\ frames holds integer codes
\\v\_{tc}\\, \\t = 1, \dots, N\\, \\c = 1, \dots, C\\, of \\b\\ bits (or
floats). Each code is scaled to \\\[-1, 1)\\: \$\$u\_{tc} =
\begin{cases} (v\_{tc} - 128)/128 & b = 8 \text{ (unsigned)} \\
v\_{tc}/2^{b-1} & b = 16, 24, 32 \text{ (signed)} \\ v\_{tc} &
\text{floats,} \end{cases}\$\$ and the mono signal is the channel mean
\$\$x_t = \frac{1}{C} \sum\_{c=1}^{C} u\_{tc}.\$\$

## Algorithm

The RIFF chunks are walked from byte 12 (each chunk padded to an even
length); the `fmt ` chunk gives the encoding, channels, rate and bits
(for WAVE_FORMAT_EXTENSIBLE the encoding is read from the sub-format);
the first `data` chunk holds the frames, little-endian, channels
interleaved. A partial last frame is dropped; a block alignment that
disagrees with bits times channels is recomputed from them. Chunks after
`data` are not read. Cost \\O(NC)\\.

## Assumptions and limits

Averaging the channels is right for a recording of one talker made with
several microphones; when channels carry different talkers (a telephone
call recorded on two channels), split them before this function (read
the file in other software) or the talkers are mixed. No resampling, no
level normalisation, no removal of a direct-current offset: the values
are those of the file. Refused, each in words: a file that is not
RIFF/WAVE, compressed encodings (A-law, mu-law, ADPCM, MP3 inside WAV:
convert to PCM WAV first), other bit depths, a missing `fmt ` or `data`
chunk, a truncated file.

## References

Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
Lozano-Diez, A. (2020). Statistical models in forensic voice comparison.
In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook
of Forensic Statistics*, 451-497. Chapman and Hall/CRC, Boca Raton.
Section 20.2.
[doi:10.1201/9780367527709-20](https://doi.org/10.1201/9780367527709-20)

## See also

[`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md),
[`mfccx()`](https://rootcoder007.github.io/crimlab/reference/mfccx.md),
[`vadrm()`](https://rootcoder007.github.io/crimlab/reference/vadrm.md)

## Examples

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
