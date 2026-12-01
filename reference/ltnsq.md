# Latin and Graeco-Latin squares

Builds a randomised Latin square, or a Graeco-Latin square, for an
experiment with two blocking factors (rows and columns: officers and
shifts, districts and months), and analyses one that was run. In a Latin
square of order \\k\\ each of \\k\\ treatments appears once in every row
and every column; a Graeco-Latin square adds a second set of \\k\\
symbols (a third blocking factor, written in lower case), each once in
every row and column and once with every treatment (Montgomery 2013, ch.
4; Taback 2022, ch. 5).

## Usage

``` r
ltnsq(
  k = NULL,
  y = NULL,
  row = NULL,
  col = NULL,
  trt = NULL,
  greek = NULL,
  graeco = FALSE,
  level = 0.95,
  seed = NULL
)
```

## Arguments

- k:

  The order of the square to build: a whole number from 2 to 26; `NULL`
  (default) when `y` is given.

- y:

  `NULL` to build a square, or the outcome of each cell of one that was
  run: finite numbers.

- row, col, trt:

  The row, the column and the treatment of each value of `y`: labels
  (default `NULL`; needed with `y`).

- greek:

  `NULL` (default; a Latin square) or the Greek symbol of each value of
  `y`: labels.

- graeco:

  `TRUE` to build a Graeco-Latin square (default `FALSE`).

- level:

  The level of Tukey's intervals: one number strictly between 0 and 1
  (default 0.95).

- seed:

  `NULL` (drawn from R's generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) fixes it) or a
  whole number from 0 to 2147483647; used only to build a square.

## Value

To build: a list with `sq`, the square of treatments (capital letters, a
matrix), `gk`, the square of Greek symbols (lower-case letters; `NULL`
without `graeco`), `design`, a data frame with a row per cell (`row`,
`col`, `trt` and `greek`), and `seed`. To analyse: a list with `tab`,
the analysis of variance (`source`, `df`, `ss`, `ms`, `f`, `p`);
`means`, the treatment means (`trt`, `mean`); `hsd`, Tukey's intervals
for every pair (`pair`, `diff`, `lo`, `hi`, `p`); `k`; and `level`.

## Details

To build one, give `k`. The square starts as the cyclic square \\L\_{ij}
= (i + j) \bmod k\\; its rows, columns and symbols are then permuted at
random (the orders of uniforms from
[`cunif()`](https://rootcoder007.github.io/crimlab/reference/cunif.md)
at `seed`: rows, columns, Latin symbols, Greek symbols, \\k\\ each). The
result is a random square isotopic to the cyclic one, the usual
practical randomisation; for \\k \ge 4\\ it is not a uniform draw from
all the Latin squares of order \\k\\ (at \\k = 4\\, the 144 squares of
the Klein group are never drawn; Fisher and Yates 1934 enumerate the
squares of order 6). A Graeco-Latin square needs two orthogonal squares.
For odd \\k\\ they are \\(i + j)\\ and \\(2i + j) \bmod k\\; for \\k =
2^a\\, \\a \ge 2\\, \\i + j\\ and \\\alpha i + j\\ in the field of
\\2^a\\ elements (\\\alpha\\ the class of \\x\\); for \\k = 2^a o\\ the
product of the two. These cover every order from 3 to 26 that is odd or
a multiple of 4. No pair exists of order 2 or 6; pairs exist of every
other order (Bose, Shrikhande and Parker 1960), but those of orders 10,
14, 18, 22 and 26 need constructions not built here.

To analyse one, give `y` with its `row`, `col` and `trt` (and `greek`).
With \\\bar y\\ the grand mean and \\\bar y\_{r}\\, \\\bar y\_{c}\\,
\\\bar y\_{t}\\ the means of a row, a column and a treatment, each
factor's sum of squares is \\k \sum (\bar y\_{\cdot} - \bar y)^2\\ on
\\k - 1\\ degrees of freedom, and the error is what is left of the
total, on \\(k - 1)(k - 2)\\ degrees of freedom (\\(k - 1)(k - 3)\\ with
Greek symbols). Each factor is tested by \\F = MS / MS_E\\. Tukey's
intervals for every pair of treatments (Montgomery 2013, ch. 3) are
\\\bar y\_{t'} - \bar y_t \pm q\_{1 - \alpha; k, \nu} \sqrt{MS_E / k}\\,
with \\q\\ the quantile of the studentised range and \\\nu\\ the error's
degrees of freedom; the adjusted p-value is the upper tail of the range
at \\\|\bar y\_{t'} - \bar y_t\| / \sqrt{MS_E / k}\\. The distribution
of the range is computed here by Gauss-Legendre quadrature of its double
integral (16 points on each of 16 panels of \\\[-8, 8\]\\ for the normal
range, 32 panels for the scale), and its quantile by 60 bisections, so
that every language gives the same numbers; they agree with
[`stats::ptukey()`](https://rdrr.io/r/stats/Tukey.html) to about
\\10^{-6}\\, the accuracy of that function, and with a quadrature on
four times as many points to about \\10^{-12}\\.

Errors: neither `k` nor `y`; `k` not a whole number from 2 to 26;
`graeco` not `TRUE` or `FALSE`, or a Graeco-Latin square asked of an
order without one here; `y` not finite numbers whose count is a square
from 9 (16 with `greek`); `row`, `col`, `trt` or `greek` not labels, one
per value, or not \\k\\ distinct ones; data that are not a Latin (or
Graeco-Latin) square; `level` not strictly between 0 and 1.

**Notation.** Order \\k\\; rows \\r\\, columns \\c\\, treatments \\t\\
(and Greek symbols); \\\nu\\ the error degrees of freedom.

**Algorithm.** Building: the cyclic or orthogonal squares permuted as
above. Analysis: closed-form sums of squares; the studentised range by
the quadrature stated above.

**Assumptions.** Additive effects of rows, columns and treatments (no
interactions), independent normal errors of one variance.

## References

Fisher, R. A. and Yates, F. (1934). The 6 x 6 Latin squares.
*Mathematical Proceedings of the Cambridge Philosophical Society*,
30(4), 492-507.
[doi:10.1017/S0305004100012731](https://doi.org/10.1017/S0305004100012731)

Bose, R. C., Shrikhande, S. S. and Parker, E. T. (1960). Further results
on the construction of mutually orthogonal Latin squares and the falsity
of Euler's conjecture. *Canadian Journal of Mathematics*, 12, 189-203.
[doi:10.4153/CJM-1960-016-5](https://doi.org/10.4153/CJM-1960-016-5)

Montgomery, D. C. (2013). *Design and Analysis of Experiments*, 8th ed.
Wiley. ISBN 978-1-118-14692-7.

Taback, N. (2022). *Design and Analysis of Experiments and Observational
Studies using R*, ch. 5. Chapman and Hall/CRC.
[doi:10.1201/9781003033691](https://doi.org/10.1201/9781003033691)

## See also

[`rndalc()`](https://rootcoder007.github.io/crimlab/reference/rndalc.md)
for randomisation lists;
[`fct2k()`](https://rootcoder007.github.io/crimlab/reference/fct2k.md)
for factorial designs.

## Examples

``` r
s <- ltnsq(5, seed = 1)
s$sq
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,] "C"  "E"  "B"  "D"  "A" 
#> [2,] "E"  "A"  "D"  "C"  "B" 
#> [3,] "D"  "C"  "A"  "B"  "E" 
#> [4,] "B"  "D"  "E"  "A"  "C" 
#> [5,] "A"  "B"  "C"  "E"  "D" 
ltnsq(4, graeco = TRUE, seed = 2)$gk
#>      [,1] [,2] [,3] [,4]
#> [1,] "d"  "b"  "a"  "c" 
#> [2,] "c"  "a"  "b"  "d" 
#> [3,] "a"  "c"  "d"  "b" 
#> [4,] "b"  "d"  "c"  "a" 
# analyse the square that was built, with made-up outcomes
d <- s$design
set.seed(3)
d$y <- 10 + match(d$trt, LETTERS) + rnorm(25)
a <- ltnsq(y = d$y, row = d$row, col = d$col, trt = d$trt)
a$tab
#>     source df        ss         ms         f            p
#> row    row  4  2.992855  0.7482139  1.334241 3.130690e-01
#> col    col  4  3.013380  0.7533450  1.343391 3.100826e-01
#> trt    trt  4 49.418574 12.3546435 22.031238 1.861467e-05
#>      resid 12  6.729341  0.5607785        NA           NA
a$hsd
#>    pair      diff          lo       hi            p
#> 1   B-A 0.5138479 -0.99576850 2.023464 8.108374e-01
#> 2   C-A 1.4953117 -0.01430477 3.004928 5.262999e-02
#> 3   D-A 2.3811857  0.87156930 3.890802 2.226315e-03
#> 4   E-A 3.9551324  2.44551596 5.464749 1.968593e-05
#> 5   C-B 0.9814637 -0.52815272 2.491080 2.918745e-01
#> 6   D-B 1.8673378  0.35772135 3.376954 1.369888e-02
#> 7   E-B 3.4412845  1.93166802 4.950901 7.972580e-05
#> 8   D-C 0.8858741 -0.62374237 2.395491 3.816097e-01
#> 9   E-C 2.4598207  0.95020429 3.969437 1.702992e-03
#> 10  E-D 1.5739467  0.06433022 3.083563 3.966754e-02
try(ltnsq(6, graeco = TRUE))
#> Error : ltnsq: no Graeco-Latin square of order 6 exists.
```
