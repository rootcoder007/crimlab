# Compare distance smoothing, SMACOF, descent and tunnelling over starts

Runs each method from the same random starts (or from the classical
scaling start) and reports, per method, the mean, standard deviation,
quantiles and minimum of Kruskal's stress-1 and how many starts reach
the lowest stress found by any method: the comparison of Groenen, Heiser
and Meulman (1999, section 5). Their Tables 5 (best stress of 10 starts
for several Minkowski exponents: `ptab`) and 6 (quantiles of the stress
over the starts with missing dissimilarities: `qtab`) have this shape;
the tunnelling method of Groenen and Heiser (1996, the algorithm of
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md))
is a fourth strategy. Computed in the C++ core.

## Usage

``` r
smxcmp(
  D,
  ndim = 2,
  p = 2,
  nstart = 100,
  methods = c("smooth", "smacof", "kyst"),
  smooth = 20,
  maxit = 1000,
  seed = 42,
  upd = "auto",
  relax = TRUE,
  btol = 1e-04,
  w = NULL,
  init = "random",
  lambda = 1/3,
  omega = NULL,
  ntun = 100
)
```

## Arguments

- D:

  An \\n \times n\\ matrix of dissimilarities; `NA` for a missing one
  (weight 0).

- ndim:

  The dimensionality \\p\\ of the solution (their \\p\\). Default 2.

- p:

  The Minkowski exponent (their \\q\\; `Inf` allowed). Default 2.

- nstart:

  The number of random starts (standard normal coordinates), or one
  number per method: method \\k\\ uses the first `nstart[k]` of the same
  starts (their Table 6: 10 and 100). Default 100.

- methods:

  Any of `"smooth"` (distance smoothing), `"smacof"`, `"kyst"` and
  `"tunnel"` (default `c("smooth", "smacof", "kyst")`).

- smooth:

  The number of smoothing steps \\r\_{\max}\\ (20 in the paper). Default
  20.

- maxit:

  The most iterations of each fit (1000 in the paper). Default 1000.

- seed:

  The seed of the random starts (default 42).

- upd, relax:

  The update of
  [`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
  (`"auto"`: their eq. 22 when \\n \> 50\\) and the relaxed update (both
  used in the paper). Defaults `"auto"` and `TRUE`.

- btol:

  A start reaches the lowest stress when its stress-1 is within `btol`
  of it (default 1e-4).

- w:

  `NULL` (the default) for weight 1 on every pair whose dissimilarity is
  not `NA`, or a symmetric matrix of non-negative weights \\w\_{ij}\\
  (0: missing).

- init:

  `"random"`, or `"classical"`: one start, the classical scaling of `D`
  (Torgerson 1958; Gower 1966), as their Table 4 (default `"random"`).

- lambda, omega, ntun:

  The tunnelling method
  ([`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)):
  pole strength \\\lambda\\ (1/3), pole width \\\omega\\ (`NULL`:
  \\n/4\\, both recommended by Groenen and Heiser 1996, section 5) and
  the most tunnelling steps (default 100).

## Value

A list of class `smxcmp`: `methods`, `stress` (starts by methods, `NA`
for a start a method did not use), `mean`, `sd`, `min`, `nbest` (starts
within `btol` of `best`), `box` (5 by methods: whisker ends, quartiles
and median, as
[`graphics::boxplot()`](https://rdrr.io/r/graphics/boxplot.html) draws
them), `best` and `eps0` (all for `p[1]`), `p`, `ptab` (`p` by methods:
the minimum stress) and `qtab` (9 by methods: max, q90, q75, q50, q25,
q10, min, mean, sd).

## Details

**Stress reported.** For a solution \\X\\ with distances \\d\_{ij}\\
(\\q\\-Minkowski), Kruskal's stress-1 at the optimal dilation \$\$\sigma
= \Big(1 - \frac{(\sum\_{i\<j} \delta\_{ij} d\_{ij})^2}{\sum\_{i\<j}
d\_{ij}^2 \sum\_{i\<j} \delta\_{ij}^2}\Big)^{1/2} =
\Big(\frac{\sigma^2(bX)}{\eta\_\delta^2}\Big)^{1/2}\$\$ with \\b = \sum
\delta d/\sum d^2\\ (their p. 238).

**Methods.** `"smooth"`: \\r\_{\max}\\ smoothed fits with
\\\varepsilon_r = \varepsilon_0 (r\_{\max} - r + 1)/r\_{\max}\\, each
stopped after `maxit` iterations or when
\\\sigma^2\_\varepsilon/\eta\_\delta^2\\ changes by less than
\\10^{-6}\\, then the unsmoothed fit (as
[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
with `smooth`). `"smacof"`: the majorisation of
[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md)
for the Minkowski exponent, stopped when \\\sigma^2/\eta\_\delta^2\\
changes by less than \\10^{-8}\\. `"kyst"`: steepest descent on
\\\sigma^2\\ of the line above (the step doubled after a success, halved
until the stress falls), stopped when the ratio of successive values
lies in \\\[.999999, 1\]\\. With `p = Inf` (the dominance metric) it
descends with \\q = 21\\, as the paper ran KYST, and reports the stress
for `p = Inf`. This is a heuristic in the manner of KYST (Kruskal 1964;
Kruskal, Young and Seery 1977), not that program: its numbers are not
the paper's.

**Tunnelling** (`"tunnel"`, Minkowski \\1 \le q \le 2\\): the method of
Groenen and Heiser (1996), exactly as
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)
runs it from each start: SMACOF to a local minimum \\X^\*\\, then
tunnelling steps, each minimising their tunnelling function (eq. 12) by
iterative majorization (eq. 27) until a configuration with the stress of
\\X^\*\\ or lower is found (SMACOF from there gives the next, not
higher, \\X^\*\\); the method stops at the first failed step (1000
iterations or more than 10 poles) or after `ntun` steps. See
[`smxtnl()`](https://rootcoder007.github.io/crimlab/reference/smxtnl.md)
for the formulas. The stress-1 of the last \\X^\*\\ is reported; it is
never above that of the SMACOF solution from the same start.

**Missing dissimilarities** (`NA` or weight 0): the stress sums run over
the observed pairs, weighted; `"kyst"` and the classical start need
complete data (the paper, section 5.5, did not run KYST there).

**Tables.** `ptab`: with several `p`, the minimum stress-1 per exponent
and method over the same starts (Table 5, cola data with \\q = 1, 1.33,
1.66, 2\\); `qtab`: per method the maximum, the 90, 75, 50, 25 and 10
percent quantiles (type 7 of
[`stats::quantile()`](https://rdrr.io/r/stats/quantile.html); the paper
does not say which definition it used), the minimum, mean and standard
deviation of the stress-1 over the starts (Table 6, telecommunication
data). The paper's cola (Green, Carmone and Smith 1989) and
telecommunication (R. Mathar, personal communication) dissimilarities
are not printed in it: the examples use synthetic data.

## References

Groenen, P. J. F., Heiser, W. J. and Meulman, J. J. (1999). Global
optimization in least-squares multidimensional scaling by distance
smoothing. Journal of Classification, 16(2), 225-254.
[doi:10.1007/s003579900055](https://doi.org/10.1007/s003579900055)

Kruskal, J. B. (1964). Nonmetric multidimensional scaling: a numerical
method. Psychometrika, 29(2), 115-129.
[doi:10.1007/BF02289694](https://doi.org/10.1007/BF02289694)

Groenen, P. J. F. and Heiser, W. J. (1996). The tunneling method for
global optimization in multidimensional scaling. Psychometrika, 61(3),
529-550. [doi:10.1007/BF02294553](https://doi.org/10.1007/BF02294553)

Borg, I. and Groenen, P. J. F. (2005). Modern Multidimensional Scaling:
Theory and Applications, 2nd ed. Springer, New York, section 13.7 (pp.
283-284).
[doi:10.1007/0-387-28981-X](https://doi.org/10.1007/0-387-28981-X)

Torgerson, W. S. (1958). Theory and Methods of Scaling. Wiley, New York.

Gower, J. C. (1966). Some distance properties of latent root and vector
methods used in multivariate analysis. Biometrika, 53(3-4), 325-338.
[doi:10.1093/biomet/53.3-4.325](https://doi.org/10.1093/biomet/53.3-4.325)

## See also

[`smacf()`](https://rootcoder007.github.io/crimlab/reference/smacf.md),
[`smxsim()`](https://rootcoder007.github.io/crimlab/reference/smxsim.md)

## Examples

``` r
set.seed(2)
D <- as.matrix(dist(matrix(runif(20), 10)))
r <- smxcmp(D, nstart = 5, smooth = 5)
r$mean
#> [1] 1.898153e-04 5.741104e-05 0.000000e+00
# Table 5 shape: best of the same starts for several exponents
smxcmp(D, p = c(1, 1.5, 2), nstart = 3, smooth = 3,
       methods = c("smooth", "smacof"))$ptab
#>           smooth       smacof
#> 1.0 0.0692514082 1.998636e-01
#> 1.5 0.0310763130 2.799167e-02
#> 2.0 0.0002122135 5.049954e-05
# tunnelling in one dimension
t1 <- smxcmp(as.matrix(dist(1:6)), ndim = 1, nstart = 3,
             methods = c("smacof", "tunnel"))
t1$min
#> [1] 0.5962848 0.0000000
```
