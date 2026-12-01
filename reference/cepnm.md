# Cepstral mean and variance normalisation and feature warping

Mismatch compensation in the feature domain (Morrison, Enzinger, Ramos,
Gonzalez-Rodriguez and Lozano-Diez 2020, sec. 20.3): cepstral mean
subtraction (CMS; Furui 1981), cepstral mean and variance normalisation
(CMVN; Viikki and Laurila 1998) and feature warping to a standard normal
distribution (Pelecanos and Sridharan 2001), globally or over a sliding
window, each dimension separately. The plot method compares the
distribution of one dimension before and after (as figure 20.3).

## Usage

``` r
cepnm(x, mthd = c("cms", "cmvn", "warp"), win = NULL)

# S3 method for class 'cepnm'
print(x, ...)

# S3 method for class 'cepnm'
plot(x, dim = 1, ...)
```

## Arguments

- x:

  A numeric matrix of frames by dimensions, or an
  [`mfccx()`](https://rootcoder007.github.io/crimlab/reference/mfccx.md)
  result (its `c`). For [`print()`](https://rdrr.io/r/base/print.html)
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html), a
  `cepnm` result.

- mthd:

  `"cms"` (the default), `"cmvn"` or `"warp"`.

- win:

  `NULL` (the whole recording for CMS and CMVN, 301 frames for warping,
  as in the chapter), 0 (the whole recording) or an odd number of
  frames.

- ...:

  Ignored (print) or passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html)
  (plot).

- dim:

  The dimension (column) to draw. Default `1`.

## Value

An object of class `"cepnm"`: `x` (the normalised matrix, the input's
dimension names), `raw` (the input), `mthd`, `win`.

## Setting and notation

Feature values \\x\_{tj}\\, frames \\t = 1, \dots, n\\, dimensions
\\j\\. The window of frame \\t\\ is \\W_t = \\s : \|s - t\| \le h, 1 \le
s \le n\\\\ with \\h = (w - 1)/2\\ (`win` = \\w\\, odd; truncated at the
ends) or all frames (`win = 0`), \\N_t = \|W_t\|\\, \\\bar x\_{tj}\\ and
\\s^2\_{tj} = N_t^{-1} \sum\_{s \in W_t} (x\_{sj} - \bar x\_{tj})^2\\
its mean and variance (divisor \\N_t\\). Then \$\$\text{CMS: } x\_{tj} -
\bar x\_{tj}, \qquad \text{CMVN: } \frac{x\_{tj} - \bar
x\_{tj}}{s\_{tj}}, \qquad \text{warping: } \Phi^{-1}\Big(\frac{r\_{tj} -
1/2}{N_t}\Big),\$\$ \\r\_{tj} = \\\\s \in W_t : x\_{sj} \< x\_{tj}\\ +
(\\\\s \in W_t : x\_{sj} = x\_{tj}\\ + 1)/2\\ the mid-rank of the value
in its window: the empirical distribution function mapped to the target
normal one (steps 1-5 of sec. 20.3.2).

## Algorithm

Direct sums over each window, \\O(n w d)\\ (\\O(n^2 d)\\ for global
warping). The rank offset \\1/2\\ keeps the probability inside \\(0,
1)\\; with \\N\\ distinct values the warped values are the normal
quantiles at \\(i - 1/2)/N\\. Pelecanos and Sridharan state the rank
mapping in an equivalent form; their exact offset convention may differ
by this half rank.

## Assumptions and limits

CMS assumes a channel that is linear and time invariant, additive in the
log spectral (cepstral) domain; it also removes the speaker's own mean,
and can lower performance when there is no channel mismatch (sec.
20.3.1). Warping assumes the channel and noise change slowly compared
with the window (about 3 s). None of these removes differences of
speaking style, language or noise that vary quickly. Compute deltas
([`mfccx()`](https://rootcoder007.github.io/crimlab/reference/mfccx.md))
before normalising, as the chapter says.

## References

Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
Lozano-Diez, A. (2020). Statistical models in forensic voice comparison.
In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook
of Forensic Statistics*, 451-497. Chapman and Hall/CRC, Boca Raton.
Section 20.3.
[doi:10.1201/9780367527709-20](https://doi.org/10.1201/9780367527709-20)

Furui, S. (1981). Cepstral analysis technique for automatic speaker
verification. *IEEE Transactions on Acoustics, Speech, and Signal
Processing*, 29(2), 254-272.
[doi:10.1109/TASSP.1981.1163530](https://doi.org/10.1109/TASSP.1981.1163530)

Viikki, O. and Laurila, K. (1998). Cepstral domain segmental feature
vector normalization for noise robust speech recognition. *Speech
Communication*, 25(1-3), 133-147.
[doi:10.1016/S0167-6393(98)00033-8](https://doi.org/10.1016/S0167-6393%2898%2900033-8)

Pelecanos, J. and Sridharan, S. (2001). Feature warping for robust
speaker verification. In *Proceedings of Odyssey 2001: The Speaker
Recognition Workshop*, 213-218. International Speech Communication
Association.

## See also

[`mfccx()`](https://rootcoder007.github.io/crimlab/reference/mfccx.md),
[`gmmubm()`](https://rootcoder007.github.io/crimlab/reference/gmmubm.md)

## Examples

``` r
set.seed(1)
x <- cbind(rnorm(500, 3, 2), rexp(500))
w <- cepnm(x, "warp", win = 101)
w
#> Feature warping of 500 frames by 2 dimensions, window of 101 frames
plot(w)
```
