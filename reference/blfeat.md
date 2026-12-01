# Bullet signatures: cross-correlation, distance and the sequence average maximum

Compares two bullet land signatures (striation heights along the land
engraved area, already extracted and detrended) by their largest
cross-correlation over relative shifts, the shift where it is reached
and the root-mean-square height difference there; and summarises a
land-by-land matrix of similarity scores between two bullets by its
sequence averages and their maximum, SAM (VanderPlas, Carriquiry,
Hofmann, Hamby and Tai 2020, sec. 16.5.1).

## Usage

``` r
blfeat(a = NULL, b = NULL, scr = NULL, maxlag = NULL)
```

## Arguments

- a, b:

  Two signatures: numeric vectors (missing values allowed), or both
  `NULL` when only `scr` is given.

- scr:

  `NULL` (no sequence averages), or a square numeric matrix of
  land-to-land scores.

- maxlag:

  Largest shift \\L\\ in positions: a whole number at least 0; `NULL`
  for half the shorter signature.

## Value

A list with, when `a` and `b` are given, `ccf`, `lag`, `d`, `n`
(\\m\_\ell\\ at `lag`) and `prof`, a data frame of `lag`, `ccf` and `n`
over the shifts tried; and, when `scr` is given, `sa` (named by `k`),
`sam` and `kmax`.

## Details

Errors: non-numeric signatures; fewer than three overlapping present
pairs at every shift; a signature with no variation over every overlap;
`scr` not square or with missing values.

## Setting and notation

Signatures \\a_1, \dots, a\_{n_a}\\ and \\b_1, \dots, b\_{n_b}\\:
heights at equally spaced positions (the same spacing for both), missing
values allowed (`NA`, typically at the ends). At the shift \\\ell\\ the
pairs compared are \\(a_i, b\_{i - \ell})\\ for every \\i\\ where both
are present; \\O\_\ell\\ is that set of indices and \\m\_\ell =
\|O\_\ell\|\\. A positive \\\ell\\ moves \\b\\ to the right.

## Signature features

\$\$r\_\ell = \frac{\sum\_{O\_\ell} (a_i - \bar a\_\ell)(b\_{i-\ell} -
\bar b\_\ell)}{\sqrt{\sum\_{O\_\ell} (a_i - \bar a\_\ell)^2
\sum\_{O\_\ell} (b\_{i-\ell} - \bar b\_\ell)^2}},\$\$ the Pearson
correlation of the overlapping pairs (means over \\O\_\ell\\), for
\\\|\ell\| \le L\\ (`maxlag`) and \\m\_\ell \ge 3\\. `ccf` is
\\\max\_\ell r\_\ell\\, `lag` the \\\ell\\ attaining it (the smallest
\\\|\ell\|\\, then the smaller \\\ell\\, on ties), and \$\$D =
\Big(\frac{1}{m\_\ell} \sum\_{O\_\ell} (a_i -
b\_{i-\ell})^2\Big)^{1/2}\$\$ at that shift, in the units of the
heights. The default \\L\\ is half the shorter signature, so that a
correlation rests on at least about half of it; correlations over short
overlaps are large by chance.

These are the cross-correlation and distance features in the form stated
here. Hare, Hofmann and Carriquiry (2017) define seven features
(including consecutive matching striae and counts of matching and
non-matching striae, from peaks and valleys of smoothed signatures); the
handbook names them without their definitions, and the striae features
are not computed here. Their random-forest score is not provided either
([`rfcls()`](https://rootcoder007.github.io/crimlab/reference/rfcls.md)
fits a random forest to features the user supplies).

## Sequence average maximum

For a \\p \times p\\ matrix \\A\\ of land-to-land scores (rows the lands
of bullet 1 in scan order, columns those of bullet 2),
\$\$\mathrm{SA}(A, k) = \frac{1}{p} \sum\_{i=1}^{p} a\_{i, ((i - 1 + k)
\bmod p) + 1}, \quad k = 0, \dots, p - 1, \qquad \mathrm{SAM}(A) =
\max_k \mathrm{SA}(A, k):\$\$ the mean score along each of the \\p\\
cyclic land alignments. (The handbook writes the index as \\(i + k)
\bmod p + 1\\, which shifts \\k\\ by one; the set of alignments, and so
SAM, is the same.) Hare et al. (2017) declared bullets from the same
barrel when the SAM of random-forest scores exceeded 0.5; no threshold
is applied here. `kmax` is the alignment attaining SAM (the first on
ties).

## Algorithm

For each shift \\\ell = -L, \dots, L\\, the index set \\O\_\ell\\ is
formed, the means and sums of squares and products computed over it (two
passes), and \\r\_\ell\\ kept when \\m\_\ell \ge 3\\ and both sums of
squares are positive; the maximum is found with the tie rule above, and
\\D\\ computed at that shift. \\O((2L + 1) \min(n_a, n_b))\\. SAM: the
\\p\\ cyclic diagonal means, then their maximum, \\O(p^2)\\; missing
scores are not allowed.

## Assumptions

The two signatures are sampled at the same spacing and in the same
direction along the land, and were detrended alike; the features compare
shapes, so a difference in scale (calibration) lowers \\D\\'s meaning
but not \\r\\. The lands of both bullets are in scan order, so that the
true alignment is one of the cyclic ones. The features carry no error
rates by themselves: their distribution under same and different sources
must come from reference studies.

## What is not done

Extraction of signatures from 3D scans (choice of the stable
cross-section, groove removal, loess detrending) is not done; see
[`chmb()`](https://rootcoder007.github.io/crimlab/reference/chmb.md) for
detrending and
[`cmpsc()`](https://rootcoder007.github.io/crimlab/reference/cmpsc.md)
for the CMPS score of two signatures.

## References

VanderPlas, S., Carriquiry, A., Hofmann, H., Hamby, J. and Tai, X. H.
(2020). An introduction to firearms examination for researchers in
statistics. In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M.
(eds.), *Handbook of Forensic Statistics*, 365-390. Chapman and
Hall/CRC, Boca Raton. Section 16.5.1.
[doi:10.1201/9780367527709-16](https://doi.org/10.1201/9780367527709-16)

Hare, E., Hofmann, H. and Carriquiry, A. (2017). Automatic matching of
bullet land impressions. *Annals of Applied Statistics*, 11(4),
2332-2356.
[doi:10.1214/17-AOAS1080](https://doi.org/10.1214/17-AOAS1080)

## See also

[`cmpsc()`](https://rootcoder007.github.io/crimlab/reference/cmpsc.md),
[`chmb()`](https://rootcoder007.github.io/crimlab/reference/chmb.md)

## Examples

``` r
set.seed(1)
s <- cumsum(rnorm(300))
a <- s[21:280] + rnorm(260, 0, 0.3)
b <- s[31:290] + rnorm(260, 0, 0.3)
r <- blfeat(a, b)
r[c("ccf", "lag", "d")]
#> $ccf
#> [1] 0.9919406
#> 
#> $lag
#> [1] 10
#> 
#> $d
#> [1] 0.4455137
#> 
scr <- matrix(0.1, 6, 6)
scr[cbind(1:6, c(3:6, 1:2))] <- 0.8
blfeat(scr = scr)[c("sam", "kmax")]
#> $sam
#> [1] 0.8
#> 
#> $kmax
#> [1] 2
#> 
```
