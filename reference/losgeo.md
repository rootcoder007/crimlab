# Line-of-sight geometry of a pair of objects

For ideal points \\V_i\\ of individuals and objects \\C_j\\ in the
plane, with ratings \\r\_{ij} = d(V_i, C_j)\\ (Euclidean), computes in
the core what Rabinowitz (1976, Figures 1-3) draws for a pair \\(a,
b)\\: the line through \\C_a\\ and \\C_b\\, and per individual the
difference \\\|r\_{ia} - r\_{ib}\|\\ and the sum \\r\_{ia} + r\_{ib}\\;
and
[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)
of the ratings beside the true distances of all pairs.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws both.

## Usage

``` r
losgeo(V, C, pair = c(1, 2), expo = 3)
```

## Arguments

- V:

  An \\n \times 2\\ matrix of ideal points.

- C:

  A \\q \times 2\\ matrix of objects.

- pair:

  Two rows of `C`. Default `c(1, 2)`.

- expo:

  Passed to
  [`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md).
  Default `3`.

## Value

A list of class `losgeo`: `R`, `dif`, `sum`, `dab` (\\d(C_a, C_b)\\),
`imax`, `imin`, `lx`, `ly` (the line's ends), `lv` (the anchors of the
labels of `V`), `box` (the range of all points: x0, x1, y0, y1),
`dtrue`, `diss`, `rho`, `rtrue`; the inputs in the attribute `in`.

## Details

**Line of sight.** By the triangle inequality \\\|r\_{ia} - r\_{ib}\|
\le d(C_a, C_b) \le r\_{ia} + r\_{ib}\\, the first an equality exactly
when \\V_i\\ lies on the line through the two objects outside the
segment, the second exactly on the segment (for the Euclidean norm):
individuals near the line "see" the distance of the pair, which is why
the largest differences and smallest sums order the pairs (their
line-of-sight theorem). `imax` and `imin` are the individuals attaining
the largest difference and the smallest sum.

**Order.** `diss` is
[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)'s
\\\hat b\_{gm}\\ of the ratings (`rev = FALSE`: small is near), `dtrue`
the distances \\d(C_j, C_k)\\ in the same pair order, `rtrue` their
Spearman correlation and `rho`
[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)'s
goodness of fit.

Figure 5 (the three distributions of the simulation) and Tables 2 and 3
are
[`lossim()`](https://rootcoder007.github.io/crimlab/reference/lossim.md);
Figures 7-13 and Table 4 (the 1968 election study, whose data the paper
does not print) are
[`losjnt()`](https://rootcoder007.github.io/crimlab/reference/losjnt.md)
on other data. Figure 4 (the construction of the proof of the
line-of-sight theorem: a conceptual drawing of points named in the
proof, no data or computation behind it) and Figure 6 (a picture of the
interviewers' feeling-thermometer card) are not displays of a procedure
and are not drawn.

## References

Rabinowitz, G. (1976). A procedure for ordering object pairs consistent
with the multidimensional unfolding model. Psychometrika, 41(3),
349-373. [doi:10.1007/BF02293560](https://doi.org/10.1007/BF02293560)

## See also

[`losord()`](https://rootcoder007.github.io/crimlab/reference/losord.md)

## Examples

``` r
set.seed(4)
V <- matrix(runif(400, -2, 2), 200)
C <- rbind(c(-1, 0), c(1, 0.5), c(0, -1), c(0.5, 1.2))
g <- losgeo(V, C, pair = c(1, 2))
c(g$dab, max(g$dif), min(g$sum))
#> [1] 2.061553 2.060800 2.061673
plot(g)
```
