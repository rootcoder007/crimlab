# Empirical orthogonal functions of a space-time matrix

`eofst()` decomposes a matrix of counts or rates, one row per period and
one column per place, into empirical orthogonal functions (EOFs):
spatial patterns (the columns of `eofs`) whose weights over time (the
principal component series, the columns of `pcs`) reproduce the centred
matrix, ordered by the share of its variance each explains. A leading
pattern that loads on a cluster of places, with a series that rises, is
a hot spot that grows; a second pattern of opposite signs is a shift of
crime from one set of places to another.

## Usage

``` r
eofst(z, k = NULL)

# S3 method for class 'eofst'
print(x, ...)
```

## Arguments

- z:

  A numeric matrix (or a data frame of numeric columns) with no missing
  values: one row per period (at least two), one column per place.

- k:

  `NULL` (every component) or the most components to keep: one whole
  number from 1.

- x:

  For [`print()`](https://rdrr.io/r/base/print.html), an `eofst` result.

- ...:

  Not used by [`print()`](https://rdrr.io/r/base/print.html).

## Value

An object of class `eofst`, a list: `eofs` (places by components), `pcs`
(periods by components), `explained` (the share of the variance of each
component), `sdev` and `center` (the column means taken out).

## Details

**Setting and notation.** \\z\_{ts}\\ is the value of period \\t = 1,
\dots, n\\ at place \\s = 1, \dots, p\\; the matrix is fixed (no
sampling model). Each column is centred on its mean over the periods,
\$\$A\_{ts} = z\_{ts} - \bar z_s, \quad \bar z_s = \frac{1}{n}
\sum\_{t=1}^n z\_{ts},\$\$ and the centred \\n \times p\\ matrix \\A\\
is decomposed as \$\$A = U D V^\top\$\$ (Lorenz 1956; Hannachi, Jolliffe
and Stephenson 2007), with \\D\\ the diagonal of singular values \\d_1
\ge d_2 \ge \dots\\. The EOFs are the columns \\v_j\\ of \\V\\, the
series the columns of \\A V = U D\\, and `explained` is \$\$d_j^2 \Big/
\sum\_{t,s} A\_{ts}^2,\$\$ the share of the total sum of squares; `sdev`
is \\d_j / \sqrt{n - 1}\\, the standard deviation of each series, as
[`stats::prcomp()`](https://rdrr.io/r/stats/prcomp.html) gives it.

**Algorithm.** With \\q = \min(n, p)\\, the compiled kernel forms the
\\q \times q\\ cross-product \\A^\top A\\ when \\p \le n\\, else \\A
A^\top\\, and finds its eigenvalues \\d_j^2\\ (decreasing) and unit
eigenvectors by cyclic Jacobi rotations until the off-diagonal mass is
below \\10^{-30}\\ of the total; non-convergence is an error. In the
wide case \\v_j = A^\top u_j / d_j\\. Components with \\d_j^2 \le
10^{-10} d_1^2\\ are dropped, so a matrix of \\n\\ periods has at most
\\n - 1\\ components; `k` keeps the first \\\min(k, \cdot)\\ of the
rest. An EOF is defined up to its sign: each is signed so that its
largest loading in absolute value (the first such place on a tie) is
positive, and its series is \\A v_j\\ after the sign is set. The work is
\\O(n p q)\\ for the cross-product plus \\O(q^3)\\ per Jacobi sweep.

**Assumptions.** None beyond a finite matrix: the decomposition is
descriptive. EOFs describe how the variation is arranged; they are not
separate causes, and a pattern can mix two processes that share a time
course. Components with equal or nearly equal \\d_j\\ are not separately
identified (any rotation within their span fits as well). Places with
large counts dominate the decomposition of counts: use rates, or
standardise the columns first, to give places equal weight.

Errors: `z` not a numeric matrix or data frame of numbers, with a
missing or infinite value, or with fewer than two rows; every column
constant (no variation); `k` not `NULL` or one whole number from 1.

## References

Lorenz, E. N. (1956). *Empirical Orthogonal Functions and Statistical
Weather Prediction*. Statistical Forecasting Project, Scientific
Report 1. Massachusetts Institute of Technology.

Hannachi, A., Jolliffe, I. T. and Stephenson, D. B. (2007). Empirical
orthogonal functions and related techniques in atmospheric science: a
review. *International Journal of Climatology*, 27(9), 1119-1152.
[doi:10.1002/joc.1499](https://doi.org/10.1002/joc.1499)

## See also

[`stats::prcomp()`](https://rdrr.io/r/stats/prcomp.html).

## Examples

``` r
set.seed(3)
yr <- 1:10
z <- outer(yr, c(1, 1, 1, 0, 0, 0)) + matrix(rnorm(60), 10)
colnames(z) <- paste0("ward", 1:6)
e <- eofst(z)
e
#> eofst: 6 components of 10 periods by 6 places
#>  component   sdev explained cumulative
#>          1 5.8950  0.893300     0.8933
#>          2 1.4340  0.052830     0.9461
#>          3 1.0370  0.027640     0.9737
#>          4 0.7186  0.013270     0.9870
#>          5 0.6166  0.009773     0.9968
#>          6 0.3538  0.003218     1.0000
round(e$eofs[, 1], 2)
#> ward1 ward2 ward3 ward4 ward5 ward6 
#>  0.58  0.57  0.57 -0.05 -0.05  0.03 
```
