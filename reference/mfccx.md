# Mel-frequency cepstral coefficients with deltas

Computes mel-frequency cepstral coefficients (MFCCs) and their deltas
and double deltas from a recording or from its
[`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md)
spectra: steps 3 to 6 of Morrison, Enzinger, Ramos, Gonzalez-Rodriguez
and Lozano-Diez (2020, sec. 20.2.1-20.2.2, figure 20.1), following Davis
and Mermelstein (1980) for the coefficients and Furui (1986) for the
deltas. The plot method draws the coefficients as a heat map over time.

## Usage

``` r
mfccx(x, rate = NULL, nfilt = 26, band = NULL, ncep = 14, ord = 2, k = 2, ...)

# S3 method for class 'mfccx'
print(x, ...)

# S3 method for class 'mfccx'
plot(x, ...)
```

## Arguments

- x:

  A numeric signal, a
  [`wavrd()`](https://rootcoder007.github.io/crimlab/reference/wavrd.md)
  result or a
  [`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md)
  result.

- rate:

  Sampling rate (Hz) of a numeric signal.

- nfilt:

  Number of mel filters \\J\\: 26 by default, as in the chapter.

- band:

  `NULL` (0 to the Nyquist frequency) or two frequencies in Hz, e.g.
  `c(300, 3400)` for landline telephone speech.

- ncep:

  Number of coefficients \\R\\ kept, below `nfilt`. Default 14.

- ord:

  0 (coefficients only), 1 (with deltas) or 2 (with deltas and double
  deltas, the default).

- k:

  Half-width of the delta regression window (2 or 3 in the chapter).
  Default 2.

- ...:

  Framing arguments of
  [`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md)
  (`wlen`, `step`, `pre`, `nfft`) for a signal; ignored for a
  [`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md)
  result.

## Value

An object of class `"mfccx"`: `c` (frames by \\R(1 + ord)\\, columns
`c1`.., `d1`.., `dd1`..), `time` (s), `fb` (the filter weights, `nfilt`
by bins), `lE` (the log energies, frames by `nfilt`), `freq` (bin
frequencies), `band`, `ord`, `k`.

## Setting and notation

\\P\_{tk}\\, the power of frame \\t = 1, \dots, T\\ at frequency
\\\varphi_k = k f_s/K\\
([`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md)).
The mel scale \\m(f) = 2595 \log\_{10}(1 + f/700)\\ (the usual formula;
the chapter cites Stevens, Volkmann and Newman 1937 for the scale).
\\J\\ = `nfilt` filters with edges \\e_0 \< \dots \< e\_{J+1}\\ equally
spaced in mel from \\f\_{lo}\\ to \\f\_{hi}\\ (`band`), so each filter
overlaps half of each neighbour: \$\$H_j(\varphi) = \begin{cases}
\frac{\varphi - e\_{j-1}}{e_j - e\_{j-1}} & e\_{j-1} \le \varphi \le e_j
\\ \frac{e\_{j+1} - \varphi}{e\_{j+1} - e_j} & e_j \< \varphi \le
e\_{j+1} \\ 0 & \text{otherwise.} \end{cases}\$\$ Log filter-bank
energies and the orthonormal discrete cosine transform (DCT-II),
coefficient 0 (the mean level) dropped: \$\$\begin{aligned} E\_{tj} &=
\log \max\Big(\sum_k H_j(\varphi_k) P\_{tk}, 10^{-300}\Big), \\ c\_{tr}
&= \sqrt{\frac{2}{J}} \sum\_{j=1}^{J} E\_{tj} \cos\Big(\frac{\pi r (j -
1/2)}{J}\Big), \\ r &= 1, \dots, R. \end{aligned}\$\$ Deltas are the
least-squares slopes over \\\pm k\\ frames, the end frames repeated
beyond the ends; double deltas the same applied to the deltas:
\$\$\Delta c\_{tr} = \frac{\sum\_{i=1}^{k} i\\(c\_{t+i,r} -
c\_{t-i,r})}{2 \sum\_{i=1}^{k} i^2}.\$\$

## Algorithm

Filter weights on the FFT bins (not rounded to bins), a weighted sum per
frame and filter, the DCT by direct summation: \\O(T J (K + R))\\.
Natural logarithms. Energies below \\10^{-300}\\ (digital silence) are
floored there, so such frames give large negative values rather than
\\-\infty\\; remove them first
([`vadrm()`](https://rootcoder007.github.io/crimlab/reference/vadrm.md)).
A filter that covers no FFT bin (a band too narrow for the frequency
resolution) has zero energy: a warning is given.

## Assumptions and limits

MFCCs summarise the spectral envelope of each frame; they carry
information about the speaker, but also about the channel, the language,
the speaking style and the noise. The chapter notes there is no
principled reason for mel scaling in speaker recognition; it is the
common choice. Apply mismatch compensation
([`cepnm()`](https://rootcoder007.github.io/crimlab/reference/cepnm.md))
after this function (deltas are computed on the raw coefficients, as the
chapter says) and model the vectors with
[`gmmubm()`](https://rootcoder007.github.io/crimlab/reference/gmmubm.md)
or
[`ivtrn()`](https://rootcoder007.github.io/crimlab/reference/ivtrn.md);
a likelihood ratio needs calibration
([`scrlr()`](https://rootcoder007.github.io/crimlab/reference/scrlr.md))
and validation
([`cllr()`](https://rootcoder007.github.io/crimlab/reference/cllr.md),
[`tipplt()`](https://rootcoder007.github.io/crimlab/reference/tipplt.md)).
Choices of other toolkits that differ: HTK's liftering, its \\c_0\\ or
energy term, filters with unit area.

## References

Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
Lozano-Diez, A. (2020). Statistical models in forensic voice comparison.
In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook
of Forensic Statistics*, 451-497. Chapman and Hall/CRC, Boca Raton.
Sections 20.2.1-20.2.2.
[doi:10.1201/9780367527709-20](https://doi.org/10.1201/9780367527709-20)

Davis, S. and Mermelstein, P. (1980). Comparison of parametric
representations for monosyllabic word recognition in continuously spoken
sentences. *IEEE Transactions on Acoustics, Speech, and Signal
Processing*, 28(4), 357-366.
[doi:10.1109/TASSP.1980.1163420](https://doi.org/10.1109/TASSP.1980.1163420)

Furui, S. (1986). Speaker-independent isolated word recognition using
dynamic features of speech spectrum. *IEEE Transactions on Acoustics,
Speech, and Signal Processing*, 34(1), 52-59.
[doi:10.1109/TASSP.1986.1164788](https://doi.org/10.1109/TASSP.1986.1164788)

## See also

[`spgrm()`](https://rootcoder007.github.io/crimlab/reference/spgrm.md),
[`cepnm()`](https://rootcoder007.github.io/crimlab/reference/cepnm.md),
[`vadrm()`](https://rootcoder007.github.io/crimlab/reference/vadrm.md),
[`gmmubm()`](https://rootcoder007.github.io/crimlab/reference/gmmubm.md)

## Examples

``` r
t <- (0:7999) / 8000
x <- sin(2 * pi * 300 * t) * (1 + t) + 0.3 * sin(2 * pi * 1200 * t)
m <- mfccx(x, 8000, band = c(100, 3800))
m
#> MFCCs: 99 frames by 42 values (14 coefficients + deltas + double deltas)
#> 26 mel filters from 100 to 3800 Hz; delta window +-2 frames
#>          c1    c2    c3    c4     c5      c6     c7    c8     c9    c10    c11
#> [1,] 13.550 1.822 8.081 7.923 -3.686 -10.740 -4.734 0.637 -3.874 -7.831 -2.916
#> [2,] 13.583 1.841 8.062 7.891 -3.692 -10.716 -4.710 0.634 -3.899 -7.847 -2.905
#> [3,] 13.616 1.861 8.044 7.860 -3.698 -10.692 -4.687 0.630 -3.922 -7.863 -2.895
#>        c12   c13    c14    d1    d2     d3     d4     d5    d6    d7     d8
#> [1,] 2.672 1.428 -1.401 0.017 0.010 -0.009 -0.016 -0.003 0.012 0.012 -0.002
#> [2,] 2.697 1.434 -1.425 0.026 0.015 -0.014 -0.025 -0.005 0.019 0.019 -0.003
#> [3,] 2.721 1.440 -1.448 0.033 0.019 -0.018 -0.031 -0.006 0.024 0.023 -0.003
#>          d9    d10   d11   d12   d13    d14   dd1   dd2    dd3    dd4    dd5
#> [1,] -0.012 -0.008 0.005 0.012 0.003 -0.012 0.004 0.003 -0.002 -0.004 -0.001
#> [2,] -0.019 -0.013 0.009 0.020 0.005 -0.018 0.005 0.003 -0.002 -0.005 -0.001
#> [3,] -0.024 -0.016 0.010 0.024 0.006 -0.023 0.004 0.002 -0.002 -0.003 -0.001
#>        dd6   dd7 dd8    dd9   dd10  dd11  dd12  dd13   dd14
#> [1,] 0.003 0.003   0 -0.003 -0.002 0.001 0.003 0.001 -0.003
#> [2,] 0.003 0.003   0 -0.003 -0.002 0.001 0.004 0.001 -0.003
#> [3,] 0.003 0.003   0 -0.003 -0.002 0.001 0.003 0.001 -0.003
plot(m)
```
