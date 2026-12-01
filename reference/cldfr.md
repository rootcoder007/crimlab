# Canonical linear discriminant functions for i-vectors

The i-vector domain mismatch compensation of Morrison, Enzinger, Ramos,
Gonzalez-Rodriguez and Lozano-Diez (2020, sec. 20.5.2), called "LDA" in
the speaker-recognition literature: canonical linear discriminant
functions (Fisher 1936; Klecka 1980) trained on vectors of several
recordings per speaker, used to project vectors onto the few directions
with the largest ratio of between-speaker to within-speaker variance. No
classification is done. The plot draws the training vectors on the first
two functions by speaker (as figure 20.7).

## Usage

``` r
cldfr(x, spk, k = NULL, new = NULL)

# S3 method for class 'cldfr'
print(x, ...)

# S3 method for class 'cldfr'
plot(x, ...)
```

## Arguments

- x:

  Training vectors: a numeric matrix, one row per recording. For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), a `cldfr`
  result.

- spk:

  Speaker of each row (any atomic vector; at least two speakers).

- k:

  Number of functions kept (default \\\min(p, S - 1)\\).

- new:

  `NULL` (`new` of the result is `NULL`) or a matrix of further vectors
  to project.

- ...:

  Ignored by [`print()`](https://rdrr.io/r/base/print.html); passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html) by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

An object of class `"cldfr"`: `W` (\\p \times k\\), `ev` (the
\\\lambda_r\\), `ctr` (\\\bar x\\), `z` (projected training vectors),
`new` (projected `new` or `NULL`), `spk`.

## Setting and notation

Vectors \\x_i \in \mathbb{R}^p\\, \\i = 1, \dots, n\\, of \\S\\
speakers; speaker \\s\\ has \\n_s\\ vectors with mean \\\bar x_s\\;
\\\bar x\\ the overall mean. Within- and between-speaker covariances
\$\$S_w = \frac{1}{n - S} \sum_i (x_i - \bar x\_{s(i)})(x_i - \bar
x\_{s(i)})^\top, \quad S_b = \frac{1}{S - 1} \sum_s n_s (\bar x_s - \bar
x)(\bar x_s - \bar x)^\top.\$\$ The functions \\v_1, \dots, v_k\\ solve
\\S_b v = \lambda S_w v\\, \\\lambda_1 \ge \lambda_2 \ge \dots\\, scaled
so \\v^\top S_w v = 1\\: \\\lambda_r\\ is the ratio of between- to
within-speaker variance along \\v_r\\. Projections \\z = W^\top (x -
\bar x)\\, \\W = (v_1, \dots, v_k)\\, \\k \le \min(p, S - 1)\\.

## Algorithm

\\S_w = U^\top U\\ (Cholesky); the symmetric problem \\U^{-\top} S_b
U^{-1} u = \lambda u\\ by cyclic Jacobi; \\v = U^{-1} u\\. The sign of
each function is arbitrary (fixed by the largest component of \\u\\
being positive). The directions and the scaling are those of
`MASS::lda()$scaling` (up to sign). Cost \\O(n p^2 + p^3)\\.

## Assumptions and limits

Needs several recordings per speaker, in the conditions to be
compensated, and \\n - S \ge p\\ for \\S_w\\ to be invertible (refused
otherwise). Compensation reduces, it does not remove, condition effects;
directions trained on one population of speakers and conditions need not
suit another.

## References

Morrison, G. S., Enzinger, E., Ramos, D., Gonzalez-Rodriguez, J. and
Lozano-Diez, A. (2020). Statistical models in forensic voice comparison.
In Banks, D., Kafadar, K., Kaye, D. H. and Tackett, M. (eds.), *Handbook
of Forensic Statistics*, 451-497. Chapman and Hall/CRC, Boca Raton.
Section 20.5.2.
[doi:10.1201/9780367527709-20](https://doi.org/10.1201/9780367527709-20)

Fisher, R. A. (1936). The use of multiple measurements in taxonomic
problems. *Annals of Eugenics*, 7(2), 179-188.
[doi:10.1111/j.1469-1809.1936.tb02137.x](https://doi.org/10.1111/j.1469-1809.1936.tb02137.x)

Klecka, W. R. (1980). *Discriminant Analysis*. Sage, Beverly Hills.
[doi:10.4135/9781412983938](https://doi.org/10.4135/9781412983938)

## See also

[`ivtrn()`](https://rootcoder007.github.io/crimlab/reference/ivtrn.md),
[`pldalr()`](https://rootcoder007.github.io/crimlab/reference/pldalr.md)

## Examples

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
