# Simulation of circle fits to points on an arc

The simulation of Van Deun and Groenen (2005, section 3): for each
number of points `n`, error level `err` and coverage angle `angle`,
`nrep` times, `n` points at angles uniform on \\\[0, a\]\\ degrees and
radius \\1 + e Z\\ (\\Z\\ standard normal) round the origin, a start
uniform on the unit disc, the majorisation of
[`shpnr()`](https://rootcoder007.github.io/crimlab/reference/shpnr.md)
to `tol`, and the distance of the centre found to the true centre (0,
0). The table is the analysis of variance of the log distances with
\\n\\ random (their Table 3). The paper's random data are not published:
the numbers differ, the design is theirs. The paper does not say how
"radius one plus e" draws the error; a normal radial error with standard
deviation `err` is assumed.

## Usage

``` r
shpsim(
  n = c(3, 4, 6, 10, 20),
  err = c(0, 0.05),
  angle = c(90, 180, 360),
  nrep = 100,
  tol = 1e-05,
  maxit = 10000,
  seed = 42
)
```

## Arguments

- n, err, angle:

  The design factors (theirs and the defaults: 3, 4, 6, 10, 20; 0 and
  5%; 90, 180 and 360 degrees).

- nrep:

  Replications per cell (theirs: 100). Default 100.

- tol, maxit:

  The stopping rule (theirs: the centre moves less than \\10^{-5}\\).
  Defaults 1e-5 and 10000.

- seed:

  The seed (default 42).

## Value

A list of class `shpsim`: `runs` (`n`, `err`, `angle`, `dist`), `cells`
and `box` (box statistics of \\\log\_{10}\\ distance per cell), `out`
and `outc` (the values beyond the whiskers and their cell) and `table`
(`source`, `SS`, `df`, `MS`, `F`, `effect`).

## Details

**Analysis of variance.** For \\y = \log(\mathrm{distance})\\ in the
balanced \\e \times a \times n\\ design with \\r\\ replications, the
sums of squares of the main effects and interactions from the cell and
margin means, \\\mathrm{df}\\ the products of (levels - 1), and, with
\\n\\ random and \\e, a\\ fixed, \\F_e = MS_e/MS\_{e\times n}\\, \\F_a =
MS_a/MS\_{a\times n}\\, \\F\_{e\times a} = MS\_{e\times a}/MS\_{e\times
a\times n}\\, the others against the residual mean square; the effect
size is \\SS/SS\_{\mathrm{total}}\\. Their F values match these
denominators.

## References

Van Deun, K. and Groenen, P. J. F. (2005). Majorization algorithms for
inspecting circles, ellipses, squares, rectangles, and rhombi.
Operations Research, 53(6), 957-967.
[doi:10.1287/opre.1050.0253](https://doi.org/10.1287/opre.1050.0253)

## See also

[`shpnr()`](https://rootcoder007.github.io/crimlab/reference/shpnr.md),
[`shpfit()`](https://rootcoder007.github.io/crimlab/reference/shpfit.md)

## Examples

``` r
s <- shpsim(n = c(3, 6), angle = c(90, 360), nrep = 5)
as.data.frame(s$table)
#>      source          SS df          MS            F       effect
#> 1         e 387.4717256  1 387.4717256 2.321302e+05 5.377122e-01
#> 2         a 114.4109617  1 114.4109617 2.381448e+01 1.587733e-01
#> 3         n   9.4669931  1   9.4669931 2.156309e+00 1.313778e-02
#> 4     e x a  50.5047975  1  50.5047975 3.757557e+00 7.008782e-02
#> 5     e x n   0.0016692  1   0.0016692 3.801958e-04 2.316425e-06
#> 6     a x n   4.8042595  1   4.8042595 1.094272e+00 6.667091e-03
#> 7 e x a x n  13.4408599  1  13.4408599 3.061441e+00 1.865250e-02
#> 8  Residual 140.4918317 32   4.3903697           NA           NA
#> 9     Total 720.5930982 39          NA           NA           NA
```
