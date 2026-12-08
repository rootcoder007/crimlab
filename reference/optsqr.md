# The optimal search square for a circular normal datum

For a point datum with a circular normal distribution of position error,
the square centred on the datum that a given effort, spread evenly,
should cover to make the probability of success as large as possible
(Frost 1996, chapter 6). With several efforts, each search is optimized
in turn against the distribution as earlier unsuccessful searches left
it.

## Usage

``` r
optsqr(
  effort,
  model = c("invcube", "random", "definite", "mbeta"),
  m = 1,
  E = 1
)

# S3 method for class 'optsqr'
print(x, ...)
```

## Arguments

- effort:

  Positive numeric vector: the effort (sweep width times track length)
  of each search in turn, in the square of the units of `E`.

- model:

  `"invcube"` (the default; Frost's ideal search conditions), `"random"`
  (poor conditions), `"definite"` or `"mbeta"`.

- m:

  Number in (0, 1\]: the M-Beta height. Default 1.

- E:

  Positive number: the total probable error of position. Default 1.

- x:

  An `optsqr` result.

- ...:

  Not used here.

## Value

A data frame of class `optsqr` with one row per search: `search`,
`effort`, `releff` (effort over `E^2`), `cumeff` (cumulative relative
effort), `factor`, `side` (`2 f E`), `poc`, `coverage`, `pod`, `pos` and
`cumpos` (the probability that one of the searches so far succeeded).

## Details

**Setting and notation.** The object lies at \\X \sim N_2(0, \sigma^2
I)\\ about the datum; \\E = \sqrt{2 \log 2}\\\sigma \approx
1.1774\\\sigma\\ is the radius of the circle holding half of it. Search
\\s\\ spreads the effort \\Z_s\\ (sweep width times track length) evenly
over the square \\Q_s\\ of half side \\f_s E\\ centred on the datum,
with relative effort \\z_s = Z_s / E^2\\ and coverage
\$\$\begin{aligned} C_s &= \frac{z_s}{(2 f_s)^2}, \\ \mathrm{POD}(C) &=
\begin{cases} 1 - e^{-C} & \text{random} \\ \min(C, 1) & \text{definite}
\\ \operatorname{erf}(\sqrt{\pi}\\ C / 2) & \text{inverse cube} \\ C\\
(C \< m),\\ 1 - (1 - m)^{C/m}\\ (C \ge m) & \text{M-Beta} \end{cases}
\end{aligned}\$\$

**Optimisation.** With \\g_s(h)\\ the (unnormalised) mass of the
position density left after searches \\1, \dots, s - 1\\ inside the
centred square of half side \\h\\, \$\$\begin{aligned} g_1(h) &=
\big(2\Phi(h/\sigma) - 1\big)^2, \\ & \text{the density in } Q_r \text{
multiplied by } 1 - \mathrm{POD}(C_r) \text{ after search } r,
\end{aligned}\$\$ (computed exactly over the nested shells between the
earlier squares), \\f_s\\ maximises \\g_s(f E)\\ \mathrm{POD}(z_s /
(2f)^2)\\: the best of 241 values of \\f\\ equally spaced in \\\log f\\
on \\\[0.02, 10\]\\, refined by Brent's minimiser on the two
neighbouring grid points (tolerance \\10^{-10}\\); a maximum outside
\\\[0.02, 10\]\\ is not found. With \\\ell\_{s}\\ the mass not yet found
before search \\s\\ (\\\ell_1 = 1\\), \$\$\begin{aligned}
\mathrm{poc}\_s &= \frac{g_s(f_s E)}{\ell_s}, \\ \mathrm{pos}\_s &=
\mathrm{poc}\_s\\ \mathrm{POD}(C_s), \\ \ell\_{s+1} &= \ell_s - g_s(f_s
E)\\\mathrm{POD}(C_s), \\ \mathrm{cumpos}\_s &= 1 - \ell\_{s+1},
\end{aligned}\$\$ so `poc` and `pos` are conditional on the earlier
searches having failed and `cumpos` is unconditional. Each search is
optimal given the ones before (a greedy sequence), which need not be
optimal for the total effort; for that, see
[`opteffort()`](https://rootcoder007.github.io/crimlab/reference/ltrlrng.md).
The answer depends on the effort only through \\z_s\\, so `E` scales
`side` alone.

**Assumptions.** A stationary object with a circular normal position,
effort spread evenly over each square, detection by the chosen POD curve
with independent searches; the square shape and the greedy order are
Frost's simplification.

## References

Frost, J. R. (1996). The Theory of Search: A Simplified Explanation.
Soza and Company and U.S. Coast Guard Office of Search and Rescue.
Chapter 6.

Koopman, B. O. (1957). The theory of search. III. The optimum
distribution of searching effort. Operations Research 5(5), 613-626.
[doi:10.1287/opre.5.5.613](https://doi.org/10.1287/opre.5.5.613)

Brent, R. P. (1973). Algorithms for Minimization without Derivatives.
Prentice-Hall. Chapter 5.

## Examples

``` r
# Frost's example: an effort of 4 E^2 on a point datum
optsqr(4)
#> Optimal square searches: 1, total effort 4, chance found by the end 0.4578
#>  search effort releff cumeff factor  side   poc coverage    pod    pos cumpos
#>       1      4      4      4  1.021 2.042 0.594   0.9592 0.7707 0.4578 0.4578
#> Each search covers the square (of side 'side') that gives it the best chance of
#> success after the searches before it. poc is the chance the object is in that
#> square, pod the chance of detecting it there, pos their product and cumpos
#> the running chance it has been found.
# poor search conditions: the random search curve
optsqr(4, model = "random")
#> Optimal square searches: 1, total effort 4, chance found by the end 0.3664
#>  search effort releff cumeff factor  side    poc coverage    pod    pos cumpos
#>       1      4      4      4  1.028 2.055 0.5986    0.947 0.6121 0.3664 0.3664
#> Each search covers the square (of side 'side') that gives it the best chance of
#> success after the searches before it. poc is the chance the object is in that
#> square, pod the chance of detecting it there, pos their product and cumpos
#> the running chance it has been found.
# three searches in a row, each optimal for what the last ones left
optsqr(c(4, 4, 8), E = 2)
#> Optimal square searches: 3, total effort 16, chance found by the end 0.419
#>  search effort releff cumeff factor  side    poc coverage    pod    pos cumpos
#>       1      4      1      1 0.6432 2.573 0.3038   0.6043 0.5511 0.1674 0.1674
#>       2      4      1      2 0.9360 3.744 0.4382   0.2854 0.2794 0.1224 0.2694
#>       3      8      2      4 1.1183 4.473 0.5339   0.3998 0.3837 0.2049 0.4190
#> Each search covers the square (of side 'side') that gives it the best chance of
#> success after the searches before it. poc is the chance the object is in that
#> square, pod the chance of detecting it there, pos their product and cumpos
#> the running chance it has been found.
try(optsqr(-1))
#> Error : optsqr: `effort` must be positive.
```
