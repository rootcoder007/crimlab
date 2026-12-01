# Two-level factorial designs and their effects

Builds the \\2^k\\ factorial design, or the \\2^{k-p}\\ fraction given
its generators, with its defining relation, aliases and resolution, and
estimates the main effects and interactions from the responses (Box,
Hunter and Hunter 2005, ch. 5-6; Taback 2022, ch. 6).

## Usage

``` r
fct2k(k, gen = NULL, y = NULL, level = 0.95)
```

## Arguments

- k:

  The number of factors: a whole number from 2 to 15.

- gen:

  `NULL` (the full factorial) or the generators of a fraction: one word
  per added factor (the last factors), in the letters of the first ones,
  optionally signed and named (`"D = -ABC"`).

- y:

  `NULL` (default; the design only), or the responses: one per run in
  standard order, then one per run for each further replicate.

- level:

  The level of the margins of error: one number strictly between 0 and 1
  (default 0.95).

## Value

A list: `design`, the runs (a data frame of -1 and +1, one column per
factor); `gen`, the generators as words; `defrel`, the defining relation
(`""` for a full factorial); `res`, the resolution (`NA` for a full
factorial); `alias`, a data frame with the estimable `effect`s and their
`alias` chains; and with `y` also `eff`, a data frame (`effect`, `est`,
`se`, `t`, `p`; `se` is Lenth's pseudo standard error and `p` is `NA`
without replicates), `mean`, `df` (\\R (r - 1)\\, or \\m / 3\\ for
Lenth's method), `method` (`"replicates"` or `"lenth"`), `me` and `sme`
(`NA` with replicates).

## Details

The factors are named `A`, `B`, ... and coded -1 and +1; the runs are in
standard (Yates) order, `A` changing fastest. A fraction keeps the first
\\k - p\\ factors as a full factorial and sets each added factor to the
product of a word of them (`gen`, one word per added factor, such as
`"ABC"` or `"E = -ABD"`). The words of the generators and all their
products form the defining relation \\I = \ldots\\; its shortest word is
the design's resolution, and each estimable effect is aliased with its
products with every word.

With responses `y` (the runs in standard order, then again for each
replicate), the effect of a column \\x\\ of \\\pm 1\\ is \\\hat\theta =
\frac{2}{N} \sum_i x_i y_i\\, the mean response at +1 less the mean at
-1 (\\N\\ observations); it equals twice the least-squares coefficient
of the coded column. With \\r \ge 2\\ replicates of each of \\R\\ runs,
the standard error is \\2 s / \sqrt{N}\\ with \\s^2\\ the pooled
variance within runs on \\R (r - 1)\\ degrees of freedom, and each
effect has a t test. Without replicates the \\m = R - 1\\ effects are
judged by Lenth's (1989) pseudo standard error: \\s_0 = 1.5 \\
\mathrm{median} \|\hat\theta_j\|\\, \\PSE = 1.5 \\ \mathrm{median} \\
\|\hat\theta_j\| : \|\hat\theta_j\| \< 2.5 s_0 \\\\, the margin of error
\\ME = t\_{1 - (1 - level) / 2, m / 3} PSE\\ and the simultaneous margin
\\SME = t\_{\gamma, m / 3} PSE\\ with \\\gamma = (1 + level^{1/m}) /
2\\; an effect beyond \\ME\\ is active, one beyond \\SME\\ active with
all the others considered together. Daniel's (1959) half-normal plot of
the effects is the graphical form of the same judgement.

Errors: `k` not a whole number from 2 to 15; `gen` not words of the
first \\k - p\\ factors, at most \\k - 2\\ of them, or one naming the
wrong added factor; `y` not finite numbers whose count is a multiple of
the runs; `level` not strictly between 0 and 1.

**Notation.** Factors \\A, B, \dots\\, runs \\R = 2^{k - p}\\,
replicates \\r\\, \\N = R r\\ observations, effects \\\hat\theta_j\\.

**Algorithm.** Closed form: the design by the Yates order and the
generators, the defining relation as all products of the generator
words, each effect as the contrast above.

**Assumptions.** Independent errors of one variance; with Lenth's
method, effect sparsity (most effects null); aliased effects cannot be
told apart.

## References

Box, G. E. P., Hunter, J. S. and Hunter, W. G. (2005). *Statistics for
Experimenters: Design, Innovation, and Discovery*, 2nd ed. Wiley,
Hoboken, NJ. ISBN 978-0-471-71813-0.

Daniel, C. (1959). Use of half-normal plots in interpreting factorial
two-level experiments. *Technometrics*, 1(4), 311-341.
[doi:10.1080/00401706.1959.10489866](https://doi.org/10.1080/00401706.1959.10489866)

Lenth, R. V. (1989). Quick and easy analysis of unreplicated factorials.
*Technometrics*, 31(4), 469-473.
[doi:10.1080/00401706.1989.10488595](https://doi.org/10.1080/00401706.1989.10488595)

Taback, N. (2022). *Design and Analysis of Experiments and Observational
Studies using R*, ch. 6. Chapman and Hall/CRC.
[doi:10.1201/9781003033691](https://doi.org/10.1201/9781003033691)

## See also

[`ltnsq()`](https://rootcoder007.github.io/crimlab/reference/ltnsq.md)
for Latin squares;
[`pwranv()`](https://rootcoder007.github.io/crimlab/reference/pwranv.md)
for the power of an analysis of variance.

## Examples

``` r
fct2k(3)$design
#>    A  B  C
#> 1 -1 -1 -1
#> 2  1 -1 -1
#> 3 -1  1 -1
#> 4  1  1 -1
#> 5 -1 -1  1
#> 6  1 -1  1
#> 7 -1  1  1
#> 8  1  1  1
# a half fraction of five factors, resolution V
f <- fct2k(5, gen = "E = ABCD")
f$defrel
#> [1] "I = ABCDE"
f$res
#> [1] 5
head(f$alias)
#>   effect alias
#> 1      A  BCDE
#> 2      B  ACDE
#> 3     AB   CDE
#> 4      C  ABDE
#> 5     AC   BDE
#> 6     BC   ADE
# an unreplicated 2^4 (filtration rates)
y <- c(45, 71, 48, 65, 68, 60, 80, 65, 43, 100, 45, 104, 75, 86, 70, 96)
e <- fct2k(4, y = y)
e$eff[abs(e$eff$est) > e$me, ]
#>   effect     est    se         t  p
#> 1      A  21.625 2.625  8.238095 NA
#> 4      C   9.875 2.625  3.761905 NA
#> 5     AC -18.125 2.625 -6.904762 NA
#> 8      D  14.625 2.625  5.571429 NA
#> 9     AD  16.625 2.625  6.333333 NA
try(fct2k(4, gen = "AE"))
#> Error : fct2k: the word of `gen` for factor D must hold distinct letters of ABC.
```
