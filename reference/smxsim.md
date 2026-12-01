# Simulation design of distance smoothing against SMACOF and descent

The simulation studies of Groenen, Heiser and Meulman (1999, sections
5.1 and 5.2): for every number of objects `n`, dimensionality `ndim`,
Minkowski exponent `p` and error level `err` (and `nrep` configurations
each), a configuration is drawn, its (perturbed) distances are scaled by
each method from `nstart` random starts
([`smxcmp()`](https://rootcoder007.github.io/crimlab/reference/smxcmp.md)),
and the stress-1 values are summarised per cell: the shape of their
Tables 1 and 3 and Figures 6-8. Random numbers come from the package's
generator, so the paper's own random data (not published) are not
reproduced and the numbers differ; the design is theirs.

## Usage

``` r
smxsim(
  n = 10,
  ndim = 2,
  p = c(1, 2, Inf),
  err = 0,
  nstart = 100,
  nrep = 1,
  methods = c("smooth", "smacof", "kyst"),
  smooth = 20,
  maxit = 1000,
  seed = 42,
  upd = "auto",
  relax = TRUE,
  btol = 1e-04,
  init = "random",
  lambda = 1/3,
  omega = NULL,
  ntun = 100
)
```

## Arguments

- n, ndim, p, err:

  The design factors: numbers of objects, dimensions, Minkowski
  exponents (their \\q\\) and error variances \\e\\ (their 0.15 and
  0.30; 0 for error-free data).

- nstart, methods, smooth, maxit, upd, relax, btol, init, lambda, omega,
  ntun:

  As for
  [`smxcmp()`](https://rootcoder007.github.io/crimlab/reference/smxcmp.md)
  (`init = "classical"`: one run per cell from the classical scaling
  start, their Table 4).

- nrep:

  Configurations per cell (one in the paper). Default 1.

- seed:

  The seed of the whole design (default 42).

## Value

A list of class `smxsim`: `cells` (a data frame: `n`, `ndim`, `p`,
`err`, `rep`, `method`, `mean`, `sd`, `min`, `nbest`), `box` (5 by
cells: the box-plot statistics of the starts), `out` and `outc` (the
starts beyond the whiskers and their row of `cells`), `starts` (`cell`,
the row of `cells`, and `stress`), `aov` (a data frame: `source`, `ss`,
`df`, `ms`, `F`) and `wide` (`ndim`, `n`, `err` of the rows, `p`,
`method` of the columns, matrices `mean`, `sd`, `min`).

## Details

**Error-free data** (`err = 0`, section 5.1): coordinates uniform on
\\\[0, 1\]\\, \\\delta\_{ij}\\ the \\q\\-Minkowski distances, so the
global minimum is stress 0; they used \\n = 10\\, \\p = 1, 2, 3\\, \\q =
1, 2, 3, 4, 5, \infty\\ and 100 starts.

**Error-perturbed data** (`err > 0`, section 5.2): points uniform in the
unit ball and \$\$\delta\_{ij} = \Big(\sum\_{s=1}^p \|x\_{is}^{(e)} -
x\_{js}^{(e)}\|^q\Big)^{1/q},\quad x\_{is}^{(e)} = x\_{is} + N(0, e)\$\$
(their eq. 15), a new perturbation for each \\i, j, s\\; they used \\n =
10, 20\\, \\p = 2, 3\\, \\q = 1, 2, \infty\\, \\e = .15, .30\\.

**Analysis of variance** (`aov`, their Table 2). The stress-1 \\y_o\\ of
every start is the response; the factors are `n`, `err`, `method`, `p`
(their \\q\\) and `ndim` (their \\p\\); the terms are the five main
effects and the interactions method by `p` and `ndim` by `p`, as in
their table. The design is crossed and balanced, so the sums of squares
are orthogonal: \$\$SS_A = \sum_a N_a(\bar y_a - \bar y)^2,\quad
SS\_{AB} = \sum\_{a,b} N\_{ab}(\bar y\_{ab} - \bar y_a - \bar y_b + \bar
y)^2\$\$ with degrees of freedom \\L_A - 1\\ and \\(L_A - 1)(L_B - 1)\\;
the residual is the total minus the model, \\F = MS/MS\_{res}\\. A
factor with one level drops out with its terms. With 2 by 2 by 3 by 2 by
2 cells and 100 starts (their design) the degrees of freedom are theirs:
13 for the model, 7186 for the residual.

**Tables in the paper's layout** (`wide`): rows `ndim`, `n`, `err`
(their \\p, n, e\\\\), columns `p` by `method`; `mean`, `sd` and `min`
of the stress over the starts of a cell (Tables 1 and 3; Table 4 with
`init = "classical"`, one start per cell).
[`print.smxsim()`](https://rootcoder007.github.io/crimlab/reference/print.smxsim.md)
prints them.

The empirical data sets of their section 5 (cola, ethnic groups,
telecommunication) are not printed in the paper: see
[`smxcmp()`](https://rootcoder007.github.io/crimlab/reference/smxcmp.md)
for their tables' shape on other data.

## References

Groenen, P. J. F., Heiser, W. J. and Meulman, J. J. (1999). Global
optimization in least-squares multidimensional scaling by distance
smoothing. Journal of Classification, 16(2), 225-254.
[doi:10.1007/s003579900055](https://doi.org/10.1007/s003579900055)

## See also

[`smxcmp()`](https://rootcoder007.github.io/crimlab/reference/smxcmp.md)

## Examples

``` r
s <- smxsim(n = 6, p = c(1, 2), nstart = 4, smooth = 4)
s$cells
#>   n ndim p err rep method         mean           sd          min nbest
#> 1 6    2 1   0   1 smooth 1.062148e-02 4.153354e-05 1.056974e-02     0
#> 2 6    2 1   0   1 smacof 1.957069e-01 1.111462e-01 1.301268e-01     0
#> 3 6    2 1   0   1   kyst 6.594665e-02 7.701369e-02 0.000000e+00     2
#> 4 6    2 2   0   1 smooth 5.521200e-04 1.223971e-04 4.503406e-04     0
#> 5 6    2 2   0   1 smacof 6.965251e-05 1.404763e-05 5.664033e-05     4
#> 6 6    2 2   0   1   kyst 0.000000e+00 0.000000e+00 0.000000e+00     4
# Table 2 and Table 4 shapes on a small design
s2 <- smxsim(n = c(6, 8), p = c(1, 2), err = c(0.15, 0.3), nstart = 3,
             smooth = 3, methods = c("smooth", "smacof"))
print(s2, table = "aov")
#>    source      ss df      ms     F
#>         n 0.03876  1 0.03876 23.46
#>       err 0.00171  1 0.00171  1.04
#>    method 0.05017  1 0.05017 30.37
#>         p 0.08792  1 0.08792 53.22
#>  method:p 0.04488  1 0.04488 27.16
#>   (Model) 0.22345  5 0.04469 27.05
#>  Residual 0.06939 42 0.00165    NA
#>   (Total) 0.29284 47 0.00623    NA
s4 <- smxsim(n = 6, p = c(1, 2), err = 0.15, smooth = 3,
             init = "classical")
print(s4, table = "min")
#>  p n    e q=1 smooth q=1 smacof q=1 kyst q=2 smooth q=2 smacof q=2 kyst
#>  2 6 0.15       0.19      0.237    0.237      0.144      0.144    0.144
```
